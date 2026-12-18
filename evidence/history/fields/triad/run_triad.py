#!/usr/bin/env python3
"""EXP-TRIAD-02 — o cascade nao-linear preenche o reticulado {log n}?

Protocolo congelado em PREREGISTRATION_TRIAD_02.md (2026-08-12).
NADA aqui muda depois de olhar para resultados.

Planta:  x'' + 2g x' + w0^2 x + b2 x^2 + b3 x^3 = F sum a_j cos(w_j t + ph_j)
Drive:   w_j = log p, p in {2,3,5,7,11,13}, amplitudes uniformes, sum a^2 = 1.
Bracos:  primo | jitter eps in {.005,.01,.02,.05} | 10 aleatorios band-matched.
Fases:   10 sorteios (seed 314159+i). Deterministico dado a fase.

Predicoes (§6): P-harm, P-sum, P-null (>=3x), P-jitter (monotonia), P-3 (rel.).
Sem S1. Orcamento: sum a^2 = 1 em todos os bracos.

Uso:  python run_triad.py          (~minutos; 150 integracoes RK4)
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent / "triad_out"
OUT.mkdir(exist_ok=True)

# ------------------------------------------------------------------ congelado
PRIMES = np.array([2, 3, 5, 7, 11, 13], dtype=float)
W_DRIVE = np.log(PRIMES)
BAND = (float(W_DRIVE[0]), float(W_DRIVE[-1]))
N_PHASE = 10
SEED_PHASE = 314159
SEED_JITTER = 271829
SEED_RANDOM = 424242
EPS_LEVELS = [0.0, 0.005, 0.01, 0.02, 0.05]
N_RANDOM = 10
GAMMA, W0, B2, B3, F_AMP = 0.05, 8.0, 0.5, 0.2, 0.15
DT, T_TRANS, T_ANAL = 0.01, 500.0, 6000.0
DELTA = 0.005
PEAK_FACTOR = 10.0          # pico = max local > 10x mediana do fundo local
BG_WIN = 0.1                # janela do fundo local (rad)

T2 = sorted(set([int(p * p) for p in PRIMES]
               + [int(p * q) for p, q in itertools.combinations(PRIMES, 2)]))
T3 = sorted(set(int(p * q * r) for p, q, r in itertools.combinations(PRIMES, 3)))
TARGETS2 = np.log(np.array(T2, dtype=float))
TARGETS3 = np.log(np.array(T3, dtype=float))


# ------------------------------------------------------------------- fisica
def integrate_batch(omegas: np.ndarray, phases: np.ndarray) -> np.ndarray:
    """RK4 vectorizado sobre um LOTE de configuracoes (fisica identica ao caso
    escalar: mesmo esquema, mesmo dt). omegas/phases: [B, M]. Devolve x [B, T].

    A vectorizacao e so execucao — nenhuma alteracao de protocolo."""
    B, M = omegas.shape
    amps = np.ones(M) / np.sqrt(M)                               # sum a^2 = 1
    n_tot = int((T_TRANS + T_ANAL) / DT)
    n_skip = int(T_TRANS / DT)

    def drive(t):
        return F_AMP * (amps * np.cos(omegas * t + phases)).sum(axis=1)

    def acc(t, x, v):
        return drive(t) - 2 * GAMMA * v - W0**2 * x - B2 * x * x - B3 * x**3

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
        if i % 5000 == 0 and (not np.all(np.isfinite(x)) or np.abs(x).max() > 50):
            raise SystemExit("ABORTAR: blow-up — planta mal dimensionada")
        if i >= n_skip:
            out[:, i - n_skip] = x
    if not np.all(np.isfinite(out)) or np.abs(out).max() > 50:   # pre-voo §7
        raise SystemExit("ABORTAR: blow-up no troco de analise")
    return out


def integrate(omegas: np.ndarray, phases: np.ndarray) -> np.ndarray:
    """Caso escalar (smoke tests): lote de 1."""
    return integrate_batch(omegas[None, :], phases[None, :])[0]


def spectrum(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    w = np.hanning(len(x))
    p = np.abs(np.fft.rfft(x * w)) ** 2
    f = np.fft.rfftfreq(len(x), DT) * 2 * np.pi                  # rad/s
    return f, p


def peak_exists(f, p, pos, driven) -> tuple[bool, float]:
    """Max local em +-delta vs mediana do fundo em +-BG_WIN (excluindo alvo e linhas)."""
    sel = (f >= pos - DELTA) & (f <= pos + DELTA)
    if not sel.any():
        return False, 0.0
    peak = float(p[sel].max())
    bg = (f >= pos - BG_WIN) & (f <= pos + BG_WIN) & ~sel
    for d in driven:
        bg &= ~((f >= d - 3 * DELTA) & (f <= d + 3 * DELTA))
    for tpos in np.concatenate([TARGETS2, TARGETS3]):
        if abs(tpos - pos) > 1e-12:
            bg &= ~((f >= tpos - DELTA) & (f <= tpos + DELTA))
    floor = float(np.median(p[bg])) if bg.any() else np.inf
    return peak > PEAK_FACTOR * floor, peak


def e_target(f, p, targets, driven) -> float:
    """Fraccao da energia (fora das linhas accionadas) em +-delta dos alvos."""
    mask_d = np.zeros(len(f), bool)
    for d in driven:
        mask_d |= (f >= d - 3 * DELTA) & (f <= d + 3 * DELTA)
    tot = float(p[~mask_d & (f > 0.1)].sum())
    m = np.zeros(len(f), bool)
    for tpos in targets:
        m |= (f >= tpos - DELTA) & (f <= tpos + DELTA)
    return float(p[m & ~mask_d].sum()) / tot


# --------------------------------------------------------------------- main
def main() -> None:
    t0 = time.time()
    # pre-voo geometrico (§2) — recomputado, aborta se divergir do congelado
    allf = np.sort(np.concatenate([W_DRIVE, TARGETS2]))
    gmin = float(np.diff(allf).min())
    res = 2 * np.pi / T_ANAL
    assert gmin > 4 * DELTA, f"geometria: gap {gmin:.4f} <= 4*delta"
    assert res <= DELTA / 3, f"resolucao {res:.5f} > delta/3"
    print(f"PRE-VOO geometria: gap_min={gmin:.4f}  res={res:.5f}  OK")

    rngj = np.random.default_rng(SEED_JITTER)
    eta = rngj.standard_normal(len(W_DRIVE))
    eta /= np.abs(eta).max()                                     # |eta| <= 1
    rngr = np.random.default_rng(SEED_RANDOM)
    arms: dict[str, np.ndarray] = {}
    for eps in EPS_LEVELS:
        arms[f"jitter_{eps:g}"] = W_DRIVE + eps * eta            # eps=0 -> primo
    for j in range(N_RANDOM):
        arms[f"random_{j}"] = np.sort(rngr.uniform(*BAND, len(W_DRIVE)))

    # lote: todas as (braco, fase) de uma vez, em chunks para conter memoria
    jobs = [(name, om, i) for name, om in arms.items() for i in range(N_PHASE)]
    OM = np.array([om for _, om, _ in jobs])
    PH = np.array([np.random.default_rng(SEED_PHASE + i).uniform(0, 2 * np.pi, OM.shape[1])
                   for _, _, i in jobs])
    CHUNK = 25
    X = np.empty((len(jobs), int(T_ANAL / DT)))
    for c0 in range(0, len(jobs), CHUNK):
        c1 = min(c0 + CHUNK, len(jobs))
        X[c0:c1] = integrate_batch(OM[c0:c1], PH[c0:c1])
        print(f"  integrado {c1}/{len(jobs)}", flush=True)

    rows = []
    print(f"{'braco':<14}{'fase':>5}{'E_alvo':>10}{'E_alvo3':>10}{'harm':>6}{'sum':>5}")
    for j, (name, om, i) in enumerate(jobs):
            f, p = spectrum(X[j])
            if name == "jitter_0" and i == 0:                    # sanidade FFT (§7)
                for d in om:
                    ok, _ = peak_exists(f, p, d, driven=[])
                    assert ok, f"linha accionada {d:.4f} nao aparece no espectro"
                print("  sanidade: 6 linhas accionadas visiveis  OK")
            harm = sum(peak_exists(f, p, 2 * np.log(pp), om)[0] for pp in PRIMES)
            sums = sum(peak_exists(f, p, np.log(pp * qq), om)[0]
                       for pp, qq in itertools.combinations(PRIMES, 2))
            t3n = sum(peak_exists(f, p, tpos, om)[0] for tpos in TARGETS3)
            rows.append(dict(arm=name, phase=i,
                             E=e_target(f, p, TARGETS2, om),
                             E3=e_target(f, p, TARGETS3, om),
                             n_harm=int(harm), n_sum=int(sums), n_t3=int(t3n)))
            print(f"{name:<14}{i:>5}{rows[-1]['E']:>10.5f}{rows[-1]['E3']:>10.5f}"
                  f"{harm:>6}{sums:>5}", flush=True)

    med = lambda arm, k: float(np.median([r[k] for r in rows if r["arm"] == arm]))
    print("\n" + "=" * 70)
    print("PREDICOES — fixadas antes, nao reescritas")
    print("=" * 70)
    h = med("jitter_0", "n_harm"); s = med("jitter_0", "n_sum")
    print(f"  P-harm : harmonicas {h:.0f}/6   criterio >=5   -> {'PASSA' if h >= 5 else 'FALHA (GATE — resto nao vale)'}")
    if h < 5:
        raise SystemExit("gate P-harm falhou")
    print(f"  P-sum  : semiprimos {s:.0f}/15  criterio >=12  -> {'PASSA' if s >= 12 else 'FALHA'}")
    ep = med("jitter_0", "E")
    er = float(np.median([med(f"random_{j}", "E") for j in range(N_RANDOM)]))
    print(f"  P-null : E_primo={ep:.5f}  mediana random={er:.5f}  razao={ep/max(er,1e-12):.1f}x"
          f"  criterio >=3x  -> {'PASSA' if ep >= 3 * er else 'FALHA'}")
    ej = [med(f"jitter_{e:g}", "E") for e in EPS_LEVELS]
    mono = all(ej[i] > ej[i + 1] for i in range(len(ej) - 1))
    print(f"  P-jitter: E ao longo de eps {EPS_LEVELS} = {[round(v,5) for v in ej]}")
    print(f"            monotona decrescente -> {'PASSA' if mono else 'FALHA'}")
    print(f"  P-3    : alvos pqr detectados (mediana) = {med('jitter_0','n_t3'):.0f}/6  (sem veredicto)")

    import csv as _csv
    with (OUT / "triad.csv").open("w", newline="", encoding="utf-8") as fh:
        w = _csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    (OUT / "triad_meta.json").write_text(json.dumps(dict(
        primes=[int(p) for p in PRIMES], targets2=T2, targets3=T3,
        band=list(BAND), delta=DELTA, peak_factor=PEAK_FACTOR,
        gamma=GAMMA, w0=W0, b2=B2, b3=B3, F=F_AMP, dt=DT,
        t_trans=T_TRANS, t_anal=T_ANAL, n_phase=N_PHASE,
        seeds=dict(phase=SEED_PHASE, jitter=SEED_JITTER, random=SEED_RANDOM),
        eps_levels=EPS_LEVELS, n_random=N_RANDOM,
        budget="sum a^2 = 1 (Z2); SEM S1 — reorientacao 2026-08-12",
        elapsed_s=round(time.time() - t0, 1)), indent=2), encoding="utf-8")
    print(f"\n-> {OUT}/triad.csv e triad_meta.json   ({time.time()-t0:.0f}s)")
    print("Escrever RESULT_TRIAD_02.md contra as predicoes, sem as reescrever.")


if __name__ == "__main__":
    main()
