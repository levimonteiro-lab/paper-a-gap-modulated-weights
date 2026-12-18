"""Atribuição retrospectiva nas permutações históricas de P2. Usa NumPy."""
import argparse
import csv
from hashlib import sha256
import importlib.util
import json
import math
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parent / "2026-12-03_revisao_papers_A_C/reproducao/paper_a"
VERIFIER = PACKAGE / "verify.py"
VERIFIER_HASH = "e1ed2b4f53f4444cd00a69acd2818f3e81e72480a15ec52b73cf25e2830b64d3"
COMPONENTS = ("pesos_do_par", "peso_do_vizinho", "normalizacao")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def close(measured, reference):
    np.testing.assert_allclose(measured, reference, atol=2e-13, rtol=2e-13)


def mean_of_other_factors(b0, b1, c0, c1):
    """Multiplicador da mudança em a para abc, média das seis ordens."""
    return (2*b0*c0 + b1*c0 + b0*c1 + 2*b1*c1) / 6


def describe(values):
    q05, q95 = np.quantile(values, [0.05, 0.95])
    return {"media": float(np.mean(values)), "dp_das_permutacoes": float(np.std(values)),
            "q05": float(q05), "q95": float(q95)}


def independent_control(pair_weights, neighbor_weights, inv_energy, geometry, groups, mass):
    """Produto das duas marginais de massa geométrica em cada estrato."""
    left = np.bincount(groups, weights=geometry * pair_weights)
    right = np.bincount(groups, weights=geometry * neighbor_weights)
    return np.sum(left * right / mass) * inv_energy


def one_size(primes, reference, rng, streams, verifier, csv_writer):
    n = len(primes)
    logp = list(map(math.log, primes))
    gaps = np.diff(primes, prepend=1)
    gap_scale = gaps / np.asarray(logp)
    w = np.array(verifier.gap_weights(logp, gaps))
    triads = verifier.Triads(primes)
    terms = np.array(triads.terms)
    i, j, h = terms[:, :3].astype(int).T
    geometry = terms[:, 3]
    c = np.array(triads.c)
    square = i == j
    if np.any((h == i) | (h == j)):
        raise ValueError("Vizinho coincide com um dos fatores.")
    _, groups = np.unique(2*i + square, return_inverse=True)
    mass = np.bincount(groups, weights=geometry)

    left0, right0 = w[i]*w[j], w[h]
    energy_natural = float(np.sum((c*w)**2))
    mean_energy_permutation = float(np.sum(c*c) * np.mean(w*w))
    z0 = energy_natural**(-1.5)
    term0 = geometry*left0*right0*z0
    natural = float(term0.sum())
    H0 = independent_control(left0, right0, z0, geometry, groups, mass)
    uniform = geometry.sum()/np.sum(c*c)**1.5
    close(natural, reference["a_como_esta"]["gap"])
    close(uniform, reference["a_como_esta"]["uni"])

    perm_hash = sha256()
    weights_control = reference["d_permuta_pesos"]
    draws = np.empty((1000, 7))
    term_sum = np.zeros(len(i))
    component_sum = np.zeros((3, len(i)))
    max_errors = np.zeros(3)
    for row in draws:
        order = rng.permutation(n)
        verifier.add_indices_to_hash(perm_hash, order)
        v = w[order]
        left1, right1 = v[i]*v[j], v[h]
        z1 = np.sum((c*v)**2)**(-1.5)
        term1 = geometry*left1*right1*z1
        score = term1.sum()
        H1 = independent_control(left1, right1, z1, geometry, groups, mass)
        parts = np.stack((
            geometry*(left1-left0)*mean_of_other_factors(right0,right1,z0,z1),
            geometry*(right1-right0)*mean_of_other_factors(left0,left1,z0,z1),
            geometry*(z1-z0)*mean_of_other_factors(left0,left1,right0,right1)))
        delta = score-natural
        row[:] = [score, *parts.sum(axis=1), H1-H0, (score-H1)-(natural-H0), H1]
        term_sum += term1
        component_sum += parts
        max_errors = np.maximum(max_errors, [np.max(np.abs(parts.sum(axis=0)-(term1-term0))),
                                 abs(row[1:4].sum()-delta), abs(row[4:6].sum()-delta)])
    if perm_hash.hexdigest() != streams[f"{n}_weights"]:
        raise ValueError("Fluxo de índices diferente de P2.")
    close(max_errors, 0)
    close(draws[:,0].mean(), weights_control["media"])
    close(draws[:,0].std(), weights_control["sd"])
    close(np.mean(draws[:,0]<=natural), weights_control["p_emp_perm_le_gap"])
    mean_terms = term_sum/len(draws)
    contributions = mean_terms - term0
    delta = float(contributions.sum())
    close(delta, draws[:,0].mean()-natural)
    parts = component_sum/len(draws)
    close(parts.sum(axis=0), contributions)

    def grouped(mask):
        count = int(mask.sum())
        return {"n_pares": count, "massa_geometrica_relativa": float(geometry[mask].sum()/geometry.sum()),
                "escore_natural": float(term0[mask].sum()), "escore_permutado_medio": float(mean_terms[mask].sum()),
                "diferenca": float(contributions[mask].sum()), "fracao_do_saldo": float(contributions[mask].sum()/delta),
                "diferenca_media_por_par": float(contributions[mask].mean())}

    for ix in range(len(i)):
        csv_writer.writerow([n, primes[i[ix]], primes[j[ix]], primes[h[ix]], term0[ix],
                             mean_terms[ix], contributions[ix], *parts[:,ix]])
    # A fronteira superior só acrescenta pares cujo produto fica acima do último primo.
    # Para esses pares o vizinho fica abaixo e não há um intervalo fechado no prefixo.
    product = primes[i]*primes[j]
    neighbor = primes[h]
    side = {}
    for name, mask in (("acima", neighbor>product), ("abaixo", neighbor<product)):
        side[name] = {"pares": int(mask.sum()), "massa_relativa": float(geometry[mask].sum()/geometry.sum()),
                      "gap_normalizado_medio_por_massa": float(np.average(gap_scale[h[mask]], weights=geometry[mask])),
                      "peso_medio_por_massa": float(np.average(w[h[mask]], weights=geometry[mask]))}
    self_groups = np.bincount(groups)
    # Número de trios em estratos com pelo menos dois cofatores e dois vizinhos.
    variable = np.array([self_groups[g]>=2 and len(set(h[groups==g]))>=2 for g in range(len(mass))])
    lower = primes[i]
    return {"n": n, "pares_totais": n*(n+1)//2, "trios": len(i), "permutacoes": len(draws),
            "sha256_indices_uint16le": perm_hash.hexdigest(), "uniforme": float(uniform), "natural": natural,
            "permutado": describe(draws[:,0]), "abaixo_ou_iguais_ao_natural": int(np.sum(draws[:,0]<=natural)),
            "ganho_total_uniforme_menos_natural": float(uniform-natural),
            "parcela_multiconjunto": float(uniform-draws[:,0].mean()), "parcela_ordem": delta,
            "fracao_ordem_do_contraste": float(delta/(uniform-natural)),
            "trocas_simetricas": {name:describe(draws[:,1+k]) for k,name in enumerate(COMPONENTS)},
            "controle_condicional": {"estratos":len(mass),"trios_em_estratos_com_suporte_duplo":int(self_groups[variable].sum()),
                "H_natural":float(H0),"H_permutado_medio":float(draws[:,6].mean()),
                "R_menos_H_natural":float(natural-H0),"R_menos_H_permutado_medio":float((draws[:,0]-draws[:,6]).mean()),
                "diferenca_das_marginais":describe(draws[:,4]),"diferenca_de_pareamento":describe(draws[:,5]),
                "fracao_pareamento_do_saldo":float(draws[:,5].mean()/delta)},
            "quadrados_e_distintos":{"quadrados":grouped(square),"distintos":grouped(~square)},
            "menor_primo":{k:grouped(mask) for k,mask in
                           [(str(x),lower==x) for x in (2,3,5,7)]+[("11_ou_mais",lower>=11)]},
            "energia_natural":energy_natural,"energia_media_todas_permutacoes":mean_energy_permutation,
            "vizinhos":side, "gap_normalizado_medio_alfabeto":float(gap_scale.mean()),
            "peso_medio_alfabeto":float(w.mean()),"erros_maximos_identidades":max_errors.tolist()}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--saida", type=Path, default=HERE)
    out = p.parse_args().saida
    out.mkdir(parents=True, exist_ok=True)
    if digest(VERIFIER)!=VERIFIER_HASH:
        raise ValueError("O verificador não é a edição aprovada.")
    spec = importlib.util.spec_from_file_location("paper_a_verificado", VERIFIER)
    verifier = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(verifier)
    data = PACKAGE/"data"
    manifest = json.loads((PACKAGE/"MANIFEST.json").read_bytes())["data"]
    for name in ("p2.json","pcg64_initial.json"):
        if digest(data/name)!=manifest[name]["sha256"]:
            raise ValueError(f"Entrada alterada: {name}")
    reference = json.loads((data/"p2.json").read_bytes())
    pcg = json.loads((data/"pcg64_initial.json").read_bytes())
    rng = verifier.PcgIndices(pcg["states"]["20261005"])
    primes = np.array(verifier.primes(1000),dtype=np.int64)
    sizes = {}
    with (out/"PARES.csv").open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file,lineterminator="\n")
        writer.writerow(["n","menor_primo","maior_primo","vizinho","contrib_natural","contrib_media_permutada",
                         "diferenca","pesos_do_par","peso_do_vizinho","normalizacao"])
        for n in (100,1000):
            sizes[n] = one_size(primes[:n],reference[f"NP{n}"],rng,pcg["stream_sha256_uint16le"],verifier,writer)
            if n==100:
                # P2 consumiu estas permutações no controle de gaps antes do próximo tamanho.
                skipped=sha256()
                for _ in range(reference["nperm"]):
                    verifier.add_indices_to_hash(skipped,rng.permutation(n))
                if skipped.hexdigest()!=pcg["stream_sha256_uint16le"]["100_gaps"]:
                    raise ValueError("Posição do fluxo antes de NP1000.")
    result = {"fonte_verificador_sha256":digest(VERIFIER),"plano_sha256":digest(HERE/"PLANO.md"),
              "programa_sha256":digest(Path(__file__)), "p2_sha256":digest(data/"p2.json"),
              "pares_csv_sha256":digest(out/"PARES.csv"),"sinal":"media das permutacoes menos natural",
              "prefixos":sizes}
    (out/"RESULTADO.json").write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    for n,r in sizes.items():
        print(n,r["parcela_ordem"],[v["media"] for v in r["trocas_simetricas"].values()],
              r["controle_condicional"]["diferenca_de_pareamento"]["media"])


if __name__=="__main__":
    main()
