#!/usr/bin/env python3
"""
EXP-S3-01 -- RUNNER.  Contra PREREGISTRATION_S3_01.md.  NAO ADJUDICA: imprime so' V-REPRO, gates de montagem e custo.

  python3 run_s3_01.py --smoke      # Np=20, 3 draws -> pasta descartavel
  python3 run_s3_01.py --execute    # Np in {100,500}, 200 alfabetos S3 cada

R_delta = spectral_audit_skeleton.R_delta_triad do Paper A (import verbatim; mode=log, delta=0.1).
Alfabeto S3 = Np inteiros distintos de {2..p_max} sem reposicao, prob ∝ 1/ln n (Cramer, cardinalidade fixa).
"""
import sys, json, csv, time, hashlib
import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent
SK = HERE.parent.parent / "Drafting" / "Paper_A_Arithmetic_Spectral" / "scripts"
sys.path.insert(0, str(SK))
import spectral_audit_skeleton as sk                                    # noqa: E402

SMOKE = "--smoke" in sys.argv
OUT = HERE / ("s3_01_smoke_descartado" if SMOKE else "s3_01_out")
PREREG = HERE / "PREREGISTRATION_S3_01.md"
# ---- CONGELADO (§1) -----------------------------------------------------------
K_DESIGN, FLOOR, DELTA = -0.5, 0.05, 0.1
NPS = (20,) if SMOKE else (100, 500)
NR, NSHUF_REPRO, SEED = (3, 5, 1) if SMOKE else (200, 100, 20260903)
# --------------------------------------------------------------------------------
assert sk.K_DESIGN == K_DESIGN and sk.FLOOR == FLOOR and sk.DELTA_TRIAD == DELTA, "skeleton com constantes diferentes do lock"


def Rd(w, alf): return float(sk.R_delta_triad(np.asarray(w, float), mode="log", primes_arr=np.asarray(alf, float), delta=DELTA))


def w_gap(alf, gaps): return np.maximum(1.0 + K_DESIGN*(gaps/np.log(alf)), FLOOR)


def floor_pct(w): return 100.0*float(np.mean(w <= FLOOR + 100*sk.EPS))


def cramer(rng, Np, pmax):
    n = np.arange(2, pmax + 1); pr = 1.0/np.log(n); pr /= pr.sum()
    return np.sort(rng.choice(n, size=Np, replace=False, p=pr)).astype(float)


def colisoes_exactas(alf):
    s = set(int(x) for x in alf); a = [int(x) for x in alf]; c = 0
    for i in range(len(a)):
        for j in range(i, len(a)):
            if a[i]*a[j] in s: c += 1
    return c


def medir(alf, rng):
    gaps = sk.preceding_gaps(alf); wg = w_gap(alf, gaps); ws = w_gap(alf, rng.permutation(gaps))
    return dict(Rd_gap=Rd(wg, alf), Rd_uni=Rd(np.ones_like(alf), alf), Rd_shuf=Rd(ws, alf), floor_pct=floor_pct(wg),
                mean_logn=float(np.log(alf).mean()), card=int(len(np.unique(alf))), colisoes=colisoes_exactas(alf))


def main():
    if not PREREG.exists(): sys.exit("RECUSADO: pre-registo em falta.")
    if not (SMOKE or "--execute" in sys.argv): sys.exit(__doc__)
    OUT.mkdir(exist_ok=True); rng = np.random.default_rng(SEED); t0 = time.time()
    sha_sk = hashlib.sha256((SK / "spectral_audit_skeleton.py").read_bytes()).hexdigest()[:32]
    # V-REPRO (Np=100, primos): gap / uni / media de 100 shuffles (seed 42+s) / floor%
    p100 = sk.first_primes(100).astype(float); g100 = sk.preceding_gaps(p100); wg = w_gap(p100, g100)
    shuf = [Rd(w_gap(p100, np.random.default_rng(sk.SEED + s).permutation(g100)), p100) for s in range(NSHUF_REPRO)]   # esquema do canonico: seed 42+s
    repro = dict(Rd_gap_P100=Rd(wg, p100), Rd_uni_P100=Rd(np.ones(100), p100), Rd_shuf_mean_P100=float(np.mean(shuf)), floor_P100=floor_pct(wg))
    print("   V-REPRO (Np=100 primos): " + "  ".join(f"{k}={v:.4f}" for k, v in repro.items()) + "   (lock 0.225 / 0.391 / 0.116 / 10.0)")
    cols = ("Rd_gap", "Rd_uni", "Rd_shuf", "floor_pct", "mean_logn", "card", "colisoes")
    linhas = [["Np", "alfabeto", "draw"] + list(cols)]; n = 0
    for Np in NPS:
        P = sk.first_primes(Np).astype(float); pmax = int(P[-1])
        m = medir(P, rng); linhas.append([Np, "P", 0] + [f"{m[c]:.8g}" for c in cols]); n += 1
        for i in range(NR):
            m = medir(cramer(rng, Np, pmax), rng); linhas.append([Np, "S3", i] + [f"{m[c]:.8g}" for c in cols]); n += 1
        print(f"   Np={Np} (p_max={pmax}) ok  [{time.time()-t0:.0f} s, {n} alfabetos]")
    with open(OUT / "s3_01_trials.csv", "w", newline="") as f: csv.writer(f).writerows(linhas)
    meta = dict(repro=repro, sha_skeleton=sha_sk, k=K_DESIGN, floor=FLOOR, delta=DELTA, mode="log", nr=NR, seed=SEED, smoke=SMOKE,
                recalculos=0, l2_alfabetos=n, l2_segundos=round(time.time()-t0, 1))
    (OUT / "meta.json").write_text(json.dumps(meta, indent=2))
    print(f"   alfabetos {n}   {meta['l2_segundos']} s   escrito: {OUT/'s3_01_trials.csv'}")
    print("   ADJUDICACAO: python3 analyse_s3_01.py  (runner nao adjudica)")


if __name__ == "__main__":
    main()
