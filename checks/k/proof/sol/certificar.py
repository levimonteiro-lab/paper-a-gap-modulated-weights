"""Inclusões diádicas do sinal de Rδ em três prefixos finitos."""
from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
from hashlib import file_digest, sha256
import importlib.util
import json
from math import ceil, floor, isqrt
from pathlib import Path
import sys
from time import perf_counter


HERE = Path(__file__).resolve().parent
N_LIST = (100, 500, 1000)
BANDS = ((Fraction(-11, 20), Fraction(-1, 2)), (Fraction(-1, 2), Fraction(0)))
DEPTH = 20
PRECISION = 160
COPY_HASHES = {
    "metodo_papera.py": "f58282e3daba8f11860973f680702233ec110a3e492c48ee3f9cbe1e747b1a45",
    "CERTIFICADO_ORIGINAL.json": "1b5e4e5f61155d8d659dbfeccff3a266c8749cd01d91a181795a831b7bfe33ad",
}


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def save(path, data):
    content = (json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8")
    with path.open("xb") as stream:
        stream.write(content)


def files_hashes():
    local = {name: digest(HERE / name) for name in ("PROTOCOLO.md", "certificar.py", *COPY_HASHES)}
    assert all(local[name] == value for name, value in COPY_HASHES.items())
    return local


def seal():
    assert not (HERE / "RESULTADO.json").exists()
    save(HERE / "SELO.json", {"data_local": "2026-12-05", "arquivos_sha256": files_hashes(),
          "prefixos": N_LIST, "faixas": [[str(l), str(r)] for l, r in BANDS],
          "delta": "1/10", "piso": "1/20", "precisao_bits": PRECISION, "max_profundidade": DEPTH})
    print(digest(HERE / "SELO.json"), flush=True)


def method(dependency):
    if dependency is not None:
        sys.path.insert(0, str(dependency.resolve(strict=True)))
    import flint

    assert flint.__version__ == "0.9.0"
    if dependency is not None:
        assert Path(flint.__file__).resolve().is_relative_to(dependency.resolve(strict=True))
    source = importlib.util.spec_from_file_location("paper_a_geometria_original", HERE / "metodo_papera.py")
    reader = importlib.util.module_from_spec(source)
    source.loader.exec_module(reader)
    flint.ctx.prec = PRECISION
    return flint, reader


def prime_prefix():
    limit = 7919
    is_prime = bytearray([1]) * (limit + 1)
    is_prime[0] = is_prime[1] = 0
    for p in range(2, isqrt(limit) + 1):
        if is_prime[p]:
            is_prime[p*p::p] = b"\0" * ((limit - p*p) // p + 1)
    primes = [p for p, is_p in enumerate(is_prime) if is_p]
    assert len(primes) == 1000 and primes[99] == 541 and primes[499] == 3571
    return primes


def lower_decimal(arb, balls, places):
    scale = 10**places
    integer = floor(min(float(x.mid()) for x in balls) * scale)
    while not all(x > arb(integer) / scale for x in balls):
        integer -= 1
    return decimal(integer, scale, places)


def upper_decimal(arb, x, places):
    scale = 10**places
    integer = ceil(float(x.mid()) * scale)
    while not x < arb(integer) / scale:
        integer += 1
    return decimal(integer, scale, places)


def decimal(x, scale, places):
    sign = "-" if x < 0 else ""
    return f"{sign}{abs(x)//scale}.{abs(x)%scale:0{places}d}"


def derivative_parts(w, c2, terms, slope):
    du = sum(b*(slope[i]*w[j]*w[h] + w[i]*slope[j]*w[h] + w[i]*w[j]*slope[h])
             for i, j, h, b in terms)
    de = 2*sum(c*a*v for c, a, v in zip(c2, w, slope, strict=True))
    return du, de


def endpoints(arb, ref, k, x, primes, energy, numerator):
    raw = [ref.one + ref.as_ball(k)*v for v in x]
    clipped = []
    differences = []
    for p, r in zip(primes, raw, strict=True):
        if r < ref.floor:
            clipped.append(p)
        else:
            assert r > ref.floor, (str(k), p, str(r), "Peso no piso sem separação")
        differences.append(abs(r - ref.floor))
    # At these endpoints there are no equalities, as the strict tests show.
    if k == Fraction(-11, 20):
        threshold = arb(19) / 11
        assert clipped == [p for p, u in zip(primes, x, strict=True) if u > threshold]
    r = numerator / (energy * energy.sqrt())
    return {"k": str(k), "R_arb": str(r),
            "R_envoltoria_decimal_15": [lower_decimal(arb, [r], 15), upper_decimal(arb, r, 15)],
            "E_arb": str(energy), "no_piso_inclusivo": len(clipped), "igualdades_exatas_no_piso": 0,
            "primos_com_piso": clipped, "fracao_piso": str(Fraction(len(clipped), len(primes))),
            "passa_quota_20pct": 5*len(clipped) <= len(primes),
            "menor_separacao_peso_bruto_piso_excede": lower_decimal(arb, differences, 14)}


def cover(arb, left, right, evaluate, scale_at_zero):
    pending = [(left, right, 0)]
    leaves = []
    failure = None
    while pending:
        l, r, depth = pending.pop()
        u_l, e_l, du_l, _, de_l, _ = evaluate(l)
        u_r, e_r, _, du_r, _, de_r = evaluate(r)
        lower = 2*du_l*e_l - 3*u_r*de_r
        if lower > 0:
            leaves.append((l, r, depth, lower))
            continue
        upper = 2*du_r*e_r - 3*u_l*de_l
        if upper < 0 or depth == DEPTH:
            kind = "D_negativo_certificado" if upper < 0 else "cota_inferior_nao_certificada"
            failure = {"intervalo": [str(l), str(r)], "nivel": depth, "estado": kind,
                       "cota_inferior_arb": str(lower), "cota_superior_arb": str(upper)}
            break
        mid = (l + r)/2
        pending.extend(((mid, r, depth+1), (l, mid, depth+1)))

    report = {"intervalo": [str(left), str(right)], "certificado": failure is None,
              "folhas_positivas": len(leaves), "falha": failure,
              "folhas": [{"l": str(l), "r": str(r), "nivel": d, "cota_D_arb": str(b)}
                         for l, r, d, b in leaves]}
    if failure is None:
        assert leaves[0][0] == left and leaves[-1][1] == right
        assert all(a[1] == b[0] for a, b in zip(leaves, leaves[1:]))
        values = [b for _, _, _, b in leaves]
        at_min = min(leaves, key=lambda z: float(z[3].lower()))
        report.update(profundidade_maxima=max(leaf[2] for leaf in leaves),
                      D_excede=lower_decimal(arb, values, 12),
                      derivada_R_excede=lower_decimal(arb, [b/scale_at_zero for b in values], 12),
                      folha_da_menor_cota=[str(at_min[0]), str(at_min[1])])
    return report, leaves


def prefix_run(flint, ref, n, primes, old):
    arb = flint.arb
    x, c2, terms = ref.geometry(n)
    gaps = [p - prev for p, prev in zip(primes, [1] + primes[:-1], strict=True)]
    assert all(a.overlaps(g / arb(p).log()) for a, g, p in zip(x, gaps, primes, strict=True))

    @lru_cache(None)
    def evaluate(k):
        w, low, high = ref.endpoints(k, x)
        u = ref.cubic(w, terms)
        e = sum(c*a*a for c, a in zip(c2, w, strict=True))
        assert e > 0
        du_low, de_low = derivative_parts(w, c2, terms, low)
        du_high, de_high = derivative_parts(w, c2, terms, high)
        return u, e, du_low, du_high, de_low, de_high

    _, e_zero, *_ = evaluate(Fraction(0))
    denom = 2*e_zero**2*e_zero.sqrt()
    covered = [cover(arb, l, r, evaluate, denom) for l, r in BANDS]
    checks = None
    if old is not None and covered[-1][0]["certificado"]:
        earlier = old["certified_lower_bound_by_interval"]
        ref_leaves = covered[-1][1]
        assert [(str(l), str(r)) for l, r, _, _ in ref_leaves] == [tuple(t[:2]) for t in earlier]
        assert all(b.overlaps(arb(t[2])) for (_, _, _, b), t in zip(ref_leaves, earlier, strict=True))
        checks = {"folhas_iguais": len(earlier), "todas_cotas_sobrepostas": True}
    scores = []
    for k in (BANDS[0][0], BANDS[0][1], BANDS[-1][1]):
        u, e, *_ = evaluate(k)
        scores.append(endpoints(arb, ref, k, x, primes, e, u))
    if old is not None:
        assert arb(scores[-1]["R_arb"]).overlaps(arb(old["score_at_zero"]))
        assert arb(scores[1]["R_arb"]).overlaps(arb(old["score_at_minus_one_half"]))
    return {"n": n, "ultimo_primo": primes[-1],
            "sha256_prefixo_csv_sem_quebra": sha256(",".join(map(str, primes)).encode("ascii")).hexdigest(),
            "pares_totais": n*(n+1)//2, "pares_retidos": len(terms),
            "certificado_no_intervalo_total": all(x[0]["certificado"] for x in covered),
            "faixas": [x[0] for x in covered], "extremos": scores,
            "cotejo_certificado_do_paper": checks}


def run(dependency):
    started = perf_counter()
    seal_path = HERE / "SELO.json"
    frozen = load(seal_path)
    assert frozen["arquivos_sha256"] == files_hashes() and not (HERE / "RESULTADO.json").exists()
    flint, ref = method(dependency)
    old = {p["n"]: p for p in load(HERE / "CERTIFICADO_ORIGINAL.json")["prefixes"]}
    primes = prime_prefix()
    result = []
    for n in N_LIST:
        prefix = prefix_run(flint, ref, n, primes[:n], old.get(n))
        result.append(prefix)
        print(n, [(s["intervalo"], s["certificado"], s["folhas_positivas"], s.get("D_excede"))
                  for s in prefix["faixas"]], prefix["extremos"][0]["no_piso_inclusivo"], flush=True)
    save(HERE / "RESULTADO.json", {"selo_sha256": digest(seal_path), "python": sys.version.split()[0],
          "python_flint": flint.__version__, "flint_modulo": str(Path(flint.__file__).resolve()),
          "precisao_bits": flint.ctx.prec, "certificacao_integral": all(p["certificado_no_intervalo_total"] for p in result),
          "prefixos": result, "segundos": perf_counter()-started})


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("acao", choices=("selar", "certificar"))
    cli.add_argument("--flint-dir", type=Path)
    args = cli.parse_args()
    if args.acao == "selar":
        seal()
    else:
        run(args.flint_dir)
