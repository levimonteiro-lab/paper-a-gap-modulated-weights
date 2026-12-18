#!/usr/bin/env python3
"""EXP-TRIAD-03 — o k programa o padrao de energia no reticulado {log n}?

Protocolo congelado em PREREGISTRATION_TRIAD_03.md (2026-08-14).
Planta e analise IDENTICAS ao TRIAD-02 (importadas de run_triad.py).
Unica mudanca: amplitudes a_j ~ w_j(k), normalizadas a sum a^2 = 1.

Bracos: k=0 (ancora vs TRIAD-02 jitter_0) | k=-0.25 | k=-0.5 | 10 shuffles.
Predicoes: P-anchor (gate), P-pattern (corr>=0.90), P-dose, P-shuffle.
Sem S1.  Uso:  python run_triad03.py   (~8 min; 130 integracoes)
"""
from __future__ import annotations

import csv as _csv
import itertools
import json
import time
from pathlib import Path

import numpy as np

# analise e constantes IDENTICAS ao TRIAD-02 — importadas, nao reimplementadas
from run_triad import (PRIMES, W_DRIVE, N_PHASE, SEED_PHASE, GAMMA, W0, B2, B3,
                       F_AMP, DT, T_TRANS, T_ANAL, DELTA, TARGETS2, TARGETS3,
                       T2, T3, spectrum, peak_exists, e_target)

OUT = Path(__file__).resolve().parent / "triad03_out"
OUT.mkdir(exist_ok=True)

# ------------------------------------------------------------------ congelado
GAPS = np.array([1, 1, 2, 2, 4, 2], dtype=float)          # gap PRECEDENTE, g_2=1
FLOOR = 0.05
K_LEVELS = [0.0, -0.25, -0.5]
N_SHUF = 10
SEED_SHUF = 515151
ANCHOR_TOL = 0.01                                          # §4: reproducao TRIAD-02
CORR_CRIT = 0.90


def weights(k: float) -> np.ndarray:
    return np.maximum(1.0 + k * GAPS / np.log(PRIMES), FLOOR)


def norm_a(w: np.ndarray) -> np.ndarray:
    return w / np.sqrt((w ** 2).sum())


def predicted_logratio(a: np.ndarray) -> np.ndarray:
    """Perturbativo: potencia no alvo ~ (a_i a_j)^2; harmonica ~ a_i^4.
    Ordem dos alvos = ordem de T2 (sorted). Uniforme como referencia."""
    u = 1.0 / np.sqrt(len(a))
    pred = {}
    for i, j in itertools.combinations(range(len(PRIMES)), 2):
        pred[int(PRIMES[i] * PRIMES[j])] = 2 * (np.log(a[i] * a[j]) - 2 * np.log(u))
    for i in range(len(PRIMES)):
        pred[int(PRIMES[i] ** 2)] = 2 * (np.log(a[i] ** 2) - 2 * np.log(u))
    return np.array([pred[n] for n in T2])


def integrate_batch_amp(omegas, phases, amps) -> np.ndarray:
    """RK4 do run_triad, generalizado a amplitudes por-configuracao.
    Fisica identica (mesmo esquema, dt, transiente)."""
    B = omegas.shape[0]
    n_tot = int((T_TRANS + T_ANAL) / DT)
    n_skip = int(T_TRANS / DT)

    def drive(t):
        return F_AMP * (amps * np.cos(omegas * t + phases)).sum(axis=1)

    def acc(t, x, v):
        return drive(t) - 2 * GAMMA * v - W0 ** 2 * x - B2 * x * x - B3 * x ** 3

    x = np.zeros(B); v = np.zeros(B)
    out = np.empty((B, n_tot - n_skip))
    for i in range(n_tot):
        t = i * DT
        k1x, k1v = v, acc(t, x, v)
        k2x, k2v = v + 0.5 * DT * k1v, acc(t + 0.5 * DT, x + 0.5 * DT * k1x, v + 0.5 * DT * k1v)
        k3x, k3v = v + 0.5 * DT * k2v, acc(t + 0.5 * DT, x + 0.5 * DT * k2x, v + 0.5 * DT * k2v)
        k4x, k4v = v + DT * k3v, acc(t + DT, x + DT * k3x, v + DT * k3v)
        x = x + DT / 6 * (k1x + 2 * k2x + 2 * k3x + k4x)
        v = v + DT / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
        if i >= n_skip:
            out[:, i - n_skip] = x
    if not np.all(np.isfinite(out)) or np.abs(out).max() > 50:
        raise SystemExit("ABORTAR: blow-up")
    return out


def target_peaks(f, p, om) -> np.ndarray:
    """Potencia de pico em cada um dos 21 alvos T2 (ordem de T2)."""
    return np.array([peak_exists(f, p, float(np.log(n)), om)[1] for n in T2])


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(SEED_SHUF)
    arms: dict[str, np.ndarray] = {}
    for k in K_LEVELS:
        arms[f"k_{k:g}"] = norm_a(weights(k))
    w5 = weights(-0.5)
    for j in range(N_SHUF):
        arms[f"shuf_{j}"] = norm_a(rng.permutation(w5))
    for nm, a in arms.items():
        print(f"  {nm:<8} a = {np.round(a, 4)}")

    jobs = [(nm, a, i) for nm, a in arms.items() for i in range(N_PHASE)]
    OM = np.tile(W_DRIVE, (len(jobs), 1))
    AM = np.array([a for _, a, _ in jobs])
    PH = np.array([np.random.default_rng(SEED_PHASE + i).uniform(0, 2 * np.pi, 6)
                   for _, _, i in jobs])
    CHUNK = 26
    peaks = np.empty((len(jobs), len(T2)))
    e2 = np.empty(len(jobs)); e3 = np.empty(len(jobs))
    for c0 in range(0, len(jobs), CHUNK):
        c1 = min(c0 + CHUNK, len(jobs))
        X = integrate_batch_amp(OM[c0:c1], PH[c0:c1], AM[c0:c1])
        for r in range(c0, c1):
            f, p = spectrum(X[r - c0])
            peaks[r] = target_peaks(f, p, W_DRIVE)
            e2[r] = e_target(f, p, TARGETS2, W_DRIVE)
            e3[r] = e_target(f, p, TARGETS3, W_DRIVE)
        print(f"  integrado {c1}/{len(jobs)}", flush=True)

    idx = {nm: [j for j, (n2, _, _) in enumerate(jobs) if n2 == nm] for nm in arms}
    medpk = {nm: np.median(peaks[idx[nm]], axis=0) for nm in arms}
    medE = {nm: float(np.median(e2[idx[nm]])) for nm in arms}

    print("\n" + "=" * 70)
    print("PREDICOES — fixadas antes, nao reescritas")
    print("=" * 70)
    # P-anchor: reproduzir TRIAD-02 jitter_0
    try:
        old = list(_csv.DictReader(open(OUT.parent / "triad_out" / "triad.csv")))
        e_old = float(np.median([float(r["E"]) for r in old if r["arm"] == "jitter_0"]))
        rel = abs(medE["k_0"] - e_old) / e_old
        ok = rel < ANCHOR_TOL
        print(f"  P-anchor : E(k=0)={medE['k_0']:.5f} vs TRIAD-02 {e_old:.5f} "
              f"({rel*100:.2f}%)  -> {'PASSA' if ok else 'FALHA (GATE)'}")
        if not ok:
            raise SystemExit("gate P-anchor falhou — protocolo mudou")
    except FileNotFoundError:
        raise SystemExit("ABORTAR: triad_out/triad.csv ausente — correr TRIAD-02 antes")

    ref = medpk["k_0"]
    def corr_vs_pred(nm, a):
        meas = np.log(medpk[nm] / ref)
        pred = predicted_logratio(a)
        return float(np.corrcoef(meas, pred)[0, 1]), float(meas.std())

    c5, s5 = corr_vs_pred("k_-0.5", arms["k_-0.5"])
    c25, s25 = corr_vs_pred("k_-0.25", arms["k_-0.25"])
    print(f"  P-pattern: corr(medido, previsto) a k=-0.5 = {c5:.4f}  "
          f"(>= {CORR_CRIT})  -> {'PASSA' if c5 >= CORR_CRIT else 'FALHA'}")
    print(f"  P-dose   : contraste (std log-ratio)  k=-0.25: {s25:.3f}  "
          f"k=-0.5: {s5:.3f}  -> {'PASSA' if s5 > s25 > 0.05 else 'FALHA'}")
    cs = [corr_vs_pred(f"shuf_{j}", arms[f"shuf_{j}"])[0] for j in range(N_SHUF)]
    ms = float(np.median(cs))
    print(f"  P-shuffle: corr mediana nas 10 permutacoes = {ms:.4f}  "
          f"(>= {CORR_CRIT})  -> {'PASSA' if ms >= CORR_CRIT else 'FALHA'}")
    print(f"\n  sem veredicto: E_alvo total por braco: "
          f"{{k: round(v, 5) for k, v in medE.items() if not k.startswith('shuf')}}")
    print(f"  sem veredicto: E_alvo total = "
          + str({nm: round(medE[nm], 5) for nm in ('k_0', 'k_-0.25', 'k_-0.5')}))

    rows = []
    for j, (nm, a, i) in enumerate(jobs):
        for tix, n in enumerate(T2):
            rows.append(dict(arm=nm, phase=i, target=n, peak=peaks[j, tix],
                             E2=e2[j], E3=e3[j]))
    with (OUT / "triad03.csv").open("w", newline="", encoding="utf-8") as fh:
        w = _csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    (OUT / "triad03_meta.json").write_text(json.dumps(dict(
        weights={f"k_{k:g}": weights(k).tolist() for k in K_LEVELS},
        predicted_logratio_k05=predicted_logratio(arms["k_-0.5"]).tolist(),
        targets=T2, k_levels=K_LEVELS, n_shuf=N_SHUF,
        seeds=dict(phase=SEED_PHASE, shuf=SEED_SHUF), corr_crit=CORR_CRIT,
        anchor_tol=ANCHOR_TOL, budget="sum a^2 = 1; SEM S1",
        verdicts=dict(pattern=c5, dose=[s25, s5], shuffle_median=ms),
        elapsed_s=round(time.time() - t0, 1)), indent=2), encoding="utf-8")
    print(f"\n-> {OUT}/triad03.csv e triad03_meta.json   ({time.time()-t0:.0f}s)")
    print("Escrever RESULT_TRIAD_03.md contra as predicoes, sem as reescrever.")


if __name__ == "__main__":
    main()
