"""Recheck the finite order bound and the sieve comparison from portable inputs."""
import csv
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE/name).read_bytes())


def digest(name):
    return hashlib.sha256((HERE/name).read_bytes()).hexdigest()


def require(ok, label):
    if not ok:
        raise ValueError(label)


def close(got, ref):
    np.testing.assert_allclose(got,ref,atol=3e-13,rtol=3e-13)


def load(name, path):
    spec = importlib.util.spec_from_file_location(name,HERE/path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def certificate():
    expected = read("order/CERTIFICADO.json")
    require(digest("order/PLANO.md")==expected["plano_sha256"], "Order plan hash")
    require(digest("order/certificar.py")==expected["programa_sha256"], "Certifier hash")
    with tempfile.TemporaryDirectory() as tmp:
        cmd = [sys.executable,"-I","-B",str(HERE/"order/certificar.py"),"--saida",tmp]
        subprocess.run(cmd,cwd=tmp,check=True,stdout=subprocess.DEVNULL)
        fresh = json.loads((Path(tmp)/"CERTIFICADO.json").read_bytes())
    require(fresh==expected,"Interval certificate or exact six-position test changed")
    return {n:record["decimais_extremos_estritos"]["L_menos_R_natural"]
            for n,record in fresh["prefixos"].items()}


def replay_primes(p2, sources):
    order = load("order_components","order/recontar.py")
    old = read("order/RESULTADO.json")
    require(digest("p2/verify.py")==order.VERIFIER_HASH==old["fonte_verificador_sha256"],"P2 reader")
    expected = read("p2/data/p2.json")
    gen = p2.PcgIndices(sources["states"]["20261005"])
    primes = np.array(p2.primes(1000),dtype=np.int64)
    results = {}
    for n in (100,1000):
        s = order.one_size(primes[:n],expected[f"NP{n}"],gen,sources["stream_sha256_uint16le"],
                           p2,csv.writer(io.StringIO()))
        a = old["prefixos"][str(n)]
        components = ["pesos_do_par","peso_do_vizinho","normalizacao"]
        for key in components:
            close(s["trocas_simetricas"][key]["media"],a["trocas_simetricas"][key]["media"])
        for key in ("natural","uniforme","parcela_ordem","fracao_ordem_do_contraste","energia_natural",
                    "energia_media_todas_permutacoes","abaixo_ou_iguais_ao_natural"):
            close(s[key],a[key])
        cond = s["controle_condicional"]
        old_cond = a["controle_condicional"]
        for key in ("diferenca_das_marginais","diferenca_de_pareamento"):
            close(cond[key]["media"],old_cond[key]["media"])
        close(cond["fracao_pareamento_do_saldo"],old_cond["fracao_pareamento_do_saldo"])
        results[n] = {"triads":s["trios"],"order_difference":s["parcela_ordem"],
                      "weight_permutations_at_or_below_natural":s["abaixo_ou_iguais_ao_natural"],
                      "pairing_component":cond["diferenca_de_pareamento"]["media"],
                      "pairing_fraction_of_order_difference":cond["fracao_pareamento_do_saldo"]}
        if n==100:
            skipped = hashlib.sha256()
            for _ in range(1000):
                p2.add_indices_to_hash(skipped,gen.permutation(100))
            require(skipped.hexdigest()==sources["stream_sha256_uint16le"]["100_gaps"],"Intervening RNG draws")
    return results


def replay_sieve(p2, sources, prime_pairing):
    compare = load("centered_reader","sieve/conferir.py")
    output = read("sieve/RESULTADO.json")
    report = output["paineis"]["100"]
    control_seal = read("sieve/SELO.json")
    require(digest("sieve/SELO.json")==output["selo_sha256"],"Sieve seal")
    for name,source_name in (("sieve/PLANO.md","OPENAI/2026-12-03_pareamento_primos_crivo_astra/PLANO.md"),
                             ("order/RESULTADO.json","OPENAI/2026-12-03_parcela_ordem_primos_astra/RESULTADO.json")):
        require(digest(name)==control_seal["entradas_sha256"][source_name],name)
    rng = p2.PcgIndices(sources["states"]["20261005"])
    permutations = np.array([rng.permutation(100) for _ in range(1000)],dtype="<u2")
    require(hashlib.sha256(permutations.tobytes()).hexdigest()==report["sha256_permutacoes_p2"],"Panel permutation stream")
    require(digest("sieve/PAINEL_100.npz")==report["sha256_painel_npz"],"Panel hash")
    with np.load(HERE/"sieve/PAINEL_100.npz",allow_pickle=False) as saved:
        grids,recorded,natural = (saved[key] for key in ("alfabetos","A_por_permutacao","K_natural"))
    require(grids.shape==(101,100) and recorded.shape==(101,1000),"Panel dimensions")
    require(grids[0].tolist()==list(p2.primes(100)),"Prime reference")
    common,removed,retained,scores = [],[],[],[]
    largest = 0.
    for i,grid in enumerate(grids):
        d,k,hits,accepted = compare.check_grid(grid,permutations)
        row = report["por_conjunto"][i]
        overlaps = len(set(grid)&set(grids[0]))
        require(list(grid[:21])==list(grids[0,:21]) and np.all(np.diff(grid)>0),"Panel anchors/order")
        require((hits,accepted,overlaps)==(row["autoacertos_retirados"],row["trios"],row["comuns_com_primos"]),"Panel trios")
        largest=max(largest,float(np.max(np.abs(recorded[i]-d))),abs(float(natural[i])-k))
        require(largest<3e-13,"Centered covariance vs stored draw")
        close([d.mean(), d[:500].mean(), d[500:].mean()],
              [row["pareamento"],row["A_primeiras_500"],row["A_ultimas_500"]])
        scores.append(d)
        if i:
            common.append(overlaps)
            removed.append(hits)
            retained.append(accepted)
    matrix=np.array(scores)
    values=matrix.mean(axis=1)
    close(values[0],prime_pairing)
    prime,controls=values[0],values[1:]
    below,equal,above=(int(np.sum(op(controls,prime))) for op in (np.less,np.equal,np.greater))
    stats=report["estatistica"]
    percentiles=np.quantile(controls,[.05,.50,.95])
    close(percentiles,[stats["p05"],stats["mediana"],stats["p95"]])
    close([below,equal,above],[stats["abaixo"],stats["iguais"],stats["maiores_ou_iguais"]-stats["iguais"]])
    close([controls.min(),controls.max(),np.sum(controls>0)],[stats["minimo"],stats["maximo"],stats["controles_positivos"]])
    for name,part in (("primeiras",matrix[:,:500]),("ultimas",matrix[:,500:])):
        means=part.mean(axis=1)
        close(1+np.sum(means[1:]<means[0]),report["resolucao_por_metade"][name]["posto_crescente"])
    extension=prime>0 and equal+above<=4
    require(extension==report["passagem"] and set(output["paineis"])=={"100"},"Panel stop rule")
    return {"alphabets":len(grids),"assignments_per_alphabet":len(permutations),"prime":float(prime),
            "control_quantiles_5_50_95":percentiles.tolist(),"below_equal_above":[below,equal,above],
            "positive_controls":int(np.sum(controls>0)),"ascending_rank":1+below,
            "corrected_upper_tail":(1+equal+above)/len(grids),"common_range":[min(common),max(common)],
            "exact_hits_removed_range":[min(removed),max(removed)],"retained_trios_range":[min(retained),max(retained)],
            "extension_required":bool(extension),"max_absolute_difference":largest}


def main():
    for name,row in read("MANIFEST.json").items():
        require(digest(name)==row["sha256"],name)
    limits=certificate()
    p2=load("portable_p2","p2/verify.py")
    sources=read("p2/data/pcg64_initial.json")
    primes=replay_primes(p2,sources)
    sieve=replay_sieve(p2,sources,primes[100]["pairing_component"])
    print(json.dumps({"checks":"passed","strict_arb_intervals_for_jensen_minus_natural":limits,
                      "historical_prime_assignments":primes,"saved_sieve_panel":sieve},indent=2))


if __name__=="__main__":
    main()
