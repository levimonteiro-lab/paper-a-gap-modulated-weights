#!/usr/bin/env python3
"""
EXP-PSI-01 — runner.  Escrito CONTRA `PREREGISTRATION_PSI_01.md`.

    python run_psi01.py --smoke      -> T curto, 1 fase: ve o psi mexer.  BARATO.
    python run_psi01.py              -> PRE-VOO (G0-G7) + calibracao de lambda
    python run_psi01.py --execute    -> campanha (recusa se algum gate vermelho)

CORRIGIDO 2026-08-16 — quatro defeitos do mesmo bloco, todos na lei do psi:
  1. L0 nunca era fixado: `(L0 or L)` dava L-L=0  -> psi==0 -> braco B == braco A
  2. o idiom `or` falha mesmo com L0 posto (0.0 e falsy)
  3. lambda estava hardcoded a 0.25; psi* = L-L0 tem a escala de <v^2> (~1e-4),
     logo k mexia ~1e-5 em vez de +-0.25.  O prereg MANDA calibrar lambda.
  4. o G4 validava uma ficcao: testava k(t) com envelope nominal sin(Omega t),
     nao com o psi que ia realmente correr.

  Causa comum: NENHUM gate exercitava psi_dot.  O G0 so testa o mapa ESTATICO
  psi -> a.  Acrescentado o G7.  EMENDA 2: normalizador = ganho da planta\n  S = |dL/dk|*0.25, nao a flutuacao sigma_L (que sobredimensiona 14x).\n  TRAVAO: uma unica tentativa; se G4 falhar, o RESULT e 'psi sem escala natural'.
"""
from __future__ import annotations

import csv
import importlib.util
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "psi01_out"
PREREG = HERE / "PREREGISTRATION_PSI_01.md"
CSV_PATH = OUT / "psi01.csv"
CAL_PATH = OUT / "calibration.json"

# ============================================================================
# CONGELADO NO PRE-REGISTO
# ============================================================================
PRIMES = np.array([2, 3, 5, 7, 11, 13], dtype=float)
OMEGA = np.log(PRIMES)
GAPS = np.array([1, 1, 2, 2, 4, 2], dtype=float)
FLOOR = 0.05

GAMMA, W0, B2, B3, F_AMP = 0.05, 8.0, 0.5, 0.2, 0.15
DT = 0.01
T_TRANS, T_ANAL = 2_000.0, 60_000.0
DELTA = 0.005

K0 = -0.5
OMEGA_PSI = 1.0e-3
BETA_PSI = OMEGA_PSI
GAMMA_PSI = OMEGA_PSI
K_CLIP = (-0.8, -0.2)
LAMBDA = 0.25                  # DECLARADO (prereg §2.2 emendado), nao calibrado
N_PHASE = 10
SEED_PHASE = 314159
ALPHA = 0.10
CROSS = 5

T_SMOKE = 2_000.0              # so para --smoke

# Amplitudes so sao recalculadas a cada AMP_STRIDE passos.  Justificacao (G8):
# k evolui na escala 1/Omega_psi = 1000 u.t. = 100_000 passos; recalcular a cada
# passo custa 13 us/passo e nao acrescenta nada.  A escada resultante tem
# harmonicas em 2pi/(AMP_STRIDE*DT), que tem de ficar ACIMA do alvo mais alto.
AMP_STRIDE = 50                # -> 12.57 rad/s  vs  log(169) = 5.13
GL = GAPS / np.log(PRIMES)

T2 = sorted(set([int(p * p) for p in PRIMES]
               + [int(p * q) for p, q in itertools.combinations(PRIMES, 2)]))
TARGETS2 = np.log(np.array(T2, dtype=float))


def weights(k):
    k = np.atleast_1d(np.asarray(k, dtype=float))[:, None]
    return np.maximum(1.0 + k * GAPS[None, :] / np.log(PRIMES)[None, :], FLOOR)


def amps(k):
    w = weights(k)
    return w / np.linalg.norm(w, axis=1, keepdims=True)


def amps_fast(k: float) -> np.ndarray:
    """Versao escalar — identica a amps(k)[0], 2.4x mais rapida no laco."""
    w = 1.0 + k * GL
    np.maximum(w, FLOOR, out=w)
    return w / np.sqrt(w @ w)


# ============================================================================
# integrador — devolve tambem o traco de L e de k (para calibrar e auditar)
# ============================================================================
def integrate(phases, lam, L0, t_anal, static_k=None, k_schedule=None,
              stride=100, sigL=1.0):
    """Uma corrida.  Exactamente UMA das tres leis:
         static_k   : k constante                       (A, C1, C2)
         k_schedule : k(t) prescrito, malha ABERTA      (C3)
         nenhuma    : laco fechado psi                  (B)
    """
    n_tot = int((T_TRANS + t_anal) / DT)
    n_skip = int(T_TRANS / DT)
    tau = 1.0 / OMEGA_PSI
    x = v = psi = 0.0
    Lsm = 0.0
    a = amps_fast(static_k if static_k is not None else K0)
    out = np.empty(n_tot - n_skip, dtype=np.float32)
    ks, Ls = [], []
    for i in range(n_tot):
        t = i * DT
        Lsm += DT * (v * v - Lsm) / tau
        if static_k is not None:
            k = static_k
        elif k_schedule is not None:
            k = float(k_schedule[min(int(t / (stride * DT)), len(k_schedule) - 1)])
        else:
            if L0 is None or sigL <= 0:
                raise SystemExit("ABORTAR: L0/sigma_L nao fixados")
            psi += DT * OMEGA_PSI * ((Lsm - L0) / sigL - psi)
            k = float(np.clip(K0 + lam * psi, *K_CLIP))
        if i % AMP_STRIDE == 0:                       # G8: escada declarada
            a = amps_fast(k)

        def acc(tt, xx, vv):
            return (F_AMP * np.sum(a * np.cos(OMEGA * tt + phases))
                    - 2 * GAMMA * vv - W0**2 * xx - B2 * xx * xx - B3 * xx**3)

        k1x, k1v = v, acc(t, x, v)
        k2x, k2v = v + .5*DT*k1v, acc(t+.5*DT, x+.5*DT*k1x, v+.5*DT*k1v)
        k3x, k3v = v + .5*DT*k2v, acc(t+.5*DT, x+.5*DT*k2x, v+.5*DT*k2v)
        k4x, k4v = v + DT*k3v,    acc(t+DT,    x+DT*k3x,    v+DT*k3v)
        x += DT/6*(k1x+2*k2x+2*k3x+k4x)
        v += DT/6*(k1v+2*k2v+2*k3v+k4v)
        if not np.isfinite(x) or abs(x) > 50:
            raise SystemExit("ABORTAR G6: blow-up")
        if i % stride == 0:
            ks.append(k); Ls.append(Lsm)
        if i >= n_skip:
            out[i - n_skip] = x
    return out, np.array(ks), np.array(Ls)


def e_target(x):
    w = np.hanning(len(x))
    p = np.abs(np.fft.rfft(x * w)) ** 2
    f = np.fft.rfftfreq(len(x), DT) * 2 * np.pi
    md = np.zeros(len(f), bool)
    for d in OMEGA:
        md |= (f >= d - 3*DELTA) & (f <= d + 3*DELTA)
    tot = float(p[~md & (f > 0.1)].sum())
    m = np.zeros(len(f), bool)
    for tp in TARGETS2:
        m |= (f >= tp - DELTA) & (f <= tp + DELTA)
    return float(p[m & ~md].sum()) / tot


def phase(i):
    return np.random.default_rng(SEED_PHASE + i).uniform(0, 2*np.pi, len(PRIMES))


# ============================================================================
# CALIBRACAO — prereg §2.2 (L0) e §4 (lambda).  Exige fisica: e pre-voo.
# ============================================================================
def calibrate(t_anal, n_ph, verbose=True):
    """Prereg §2.2 (EMENDA 2): L0 = mediana de L no braco A, e
    S = |L(k0+0.25) - L(k0-0.25)|/2 = GANHO DA PLANTA.

    Normalizar pelo ruido (sigma_L) sobredimensiona o laco 14x — medido.
    S e a unica escala que nao e inventada.  lambda = 0.25, DECLARADO.
    """
    if verbose:
        print(f"\nCALIBRACAO (prereg §2.2, EMENDA 2) — T={t_anal:.0f}")
    Ls = []
    for i in range(n_ph):
        _, _, L = integrate(phase(i), 0.0, None, t_anal, static_k=K0)
        Ls.append(L[int(0.3*len(L)):])
    allL = np.concatenate(Ls)
    L0 = float(np.median(allL)); sigL = float(np.std(allL))

    Lk = {}
    for k in (K0 - 0.25, K0 + 0.25):
        _, _, L = integrate(phase(0), 0.0, None, t_anal, static_k=k)
        Lk[k] = float(np.median(L[int(0.3*len(L)):]))
    S = abs(Lk[K0 + 0.25] - Lk[K0 - 0.25]) / 2.0

    if verbose:
        print(f"  L0 = mediana de L (braco A)          = {L0:.6e}")
        print(f"  sigma_L = flutuacao a k estatico      = {sigL:.6e}   <- NAO usado")
        print(f"  L(k0-0.25) = {Lk[K0-0.25]:.6e}   L(k0+0.25) = {Lk[K0+0.25]:.6e}")
        print(f"  S = ganho da planta = |dL|/2          = {S:.6e}   <- normalizador")
        print(f"  S / sigma_L = {S/sigL:.1f}x   (era este o factor que saturava)")
        print(f"  lambda = {LAMBDA}  DECLARADO, nao calibrado")
    return L0, S


# ============================================================================
# PRE-VOO
# ============================================================================
def preflight(t_anal=T_ANAL, verbose=True):
    G, rep = {}, {}
    lo, hi = 2*np.pi/t_anal, DELTA/2
    G["G1"] = bool(lo < OMEGA_PSI < hi)
    rep["G1"] = dict(lo=lo, hi=hi, cycles=OMEGA_PSI*t_anal/(2*np.pi), factor=hi/lo)

    tg = np.sort(TARGETS2); coll = 0
    for i, j in itertools.combinations_with_replacement(range(len(PRIMES)), 2):
        base = OMEGA[i]+OMEGA[j]; own = int(np.argmin(np.abs(tg-base)))
        for s in (-2*OMEGA_PSI, 2*OMEGA_PSI):
            d = np.abs(tg-(base+s)); d[own] = np.inf
            if d.min() <= DELTA: coll += 1
    G["G2"] = coll == 0
    rep["G2"] = dict(n=coll, gap=float(np.diff(tg).min()), band=2*OMEGA_PSI)

    a0, a1 = amps(K0)[0], amps(K0+0.25)[0]
    rel = float(np.linalg.norm(a1-a0)/np.linalg.norm(a0))
    G["G0"] = rel > 1e-6
    rep["G0"] = dict(rel=rel)

    s2 = np.sum(amps(np.linspace(*K_CLIP, 401))**2, axis=1)
    G["G3"] = bool(np.max(np.abs(s2-1)) < 1e-12)
    rep["G3"] = dict(worst=float(np.max(np.abs(s2-1))))

    # G8 — a escada de amplitudes nao contamina a banda dos alvos
    f_stair = 2*np.pi/(AMP_STRIDE*DT)
    G["G8"] = bool(f_stair > TARGETS2.max() * 1.5)
    rep["G8"] = dict(f_stair=f_stair, highest_target=float(TARGETS2.max()),
                     stride=AMP_STRIDE)
    # amps_fast tem de ser identica a amps
    kk_ = np.linspace(*K_CLIP, 51)
    G["G8"] &= bool(max(np.max(np.abs(amps_fast(k)-amps(k)[0])) for k in kk_) < 1e-14)

    if verbose:
        print("="*76); print("EXP-PSI-01 — PRE-VOO"); print("="*76)
        print(f"\nG0  mapa psi->a ligado: |da|/|a| = {rel:.4f}   "
              f"{'PASSA' if G['G0'] else 'FALHA'}")
        r = rep["G1"]; print(f"G1  Omega em [{r['lo']:.2e},{r['hi']:.2e}] "
              f"({r['factor']:.1f}x, {r['cycles']:.1f} ciclos)   "
              f"{'PASSA' if G['G1'] else 'FALHA'}")
        r = rep["G2"]; print(f"G2  bandas laterais: {r['n']} colisoes "
              f"({r['gap']/r['band']:.0f}x folga)   {'PASSA' if G['G2'] else 'FALHA'}")
        print(f"G3  Sigma a^2 = 1: {rep['G3']['worst']:.1e}   "
              f"{'PASSA' if G['G3'] else 'FALHA'}")
        r = rep["G8"]
        print(f"G8  escada de amplitudes (stride {r['stride']}): harmonica a "
              f"{r['f_stair']:.2f} rad/s vs alvo mais alto {r['highest_target']:.2f}"
              f"   {'PASSA' if G['G8'] else 'FALHA'}")

    L0, sigL = calibrate(t_anal, 1, verbose)

    # G7/G4 — laço fechado no HORIZONTE DECLARADO (não encurtar: a ressalva
    # T=6k vs T=60k era exactamente isto).  Custo = 1x integrate(t_anal).
    _, kk, _ = integrate(phase(0), LAMBDA, L0, t_anal, sigL=sigL)
    sat = float(np.mean((kk <= K_CLIP[0]+1e-12) | (kk >= K_CLIP[1]-1e-12)))
    G["G7"] = float(np.std(kk)) > 1e-4
    G["G4"] = sat <= 0.05
    rep["G7"] = dict(std_k=float(np.std(kk)), rng=[float(kk.min()), float(kk.max())])
    rep["G4"] = dict(sat=sat)
    if verbose:
        r = rep["G7"]
        print(f"\nG7  *** o laco fechado move o k? ***")
        print(f"    k(t) em [{r['rng'][0]:+.4f}, {r['rng'][1]:+.4f}]  std = {r['std_k']:.4e}")
        print(f"    {'PASSA' if G['G7'] else 'FALHA — psi morto, B seria == A'}")
        print(f"    (era este o gate em falta: o G0 so testa o mapa ESTATICO)")
        print(f"G4  saturacao do clip: {100*sat:.1f}%   {'PASSA' if G['G4'] else 'FALHA'}")
        ok = all(G.values())
        print("\n"+"="*76)
        print("PRE-VOO VERDE — pronto para --execute." if ok else
              "PRE-VOO VERMELHO — STOP (§8).")
        print("="*76)

    OUT.mkdir(exist_ok=True)
    CAL_PATH.write_text(json.dumps(dict(L0=L0, sigma_L=sigL, lam=LAMBDA,
                                        gates=G, detail=rep), indent=2), encoding="utf-8")
    return G, L0, sigL


# ============================================================================
def smoke():
    print("SMOKE — T curto, 1 fase.  So para ver o psi mexer.  NAO e o EXP.\n")
    L0, sigL = calibrate(T_SMOKE, 1)
    _, kA, _ = integrate(phase(0), 0.0, L0, T_SMOKE, static_k=K0)
    _, kB, _ = integrate(phase(0), LAMBDA, L0, T_SMOKE, sigL=sigL)
    print(f"\n  A: k constante  std = {np.std(kA):.2e}")
    print(f"  B: k(t) em [{kB.min():+.4f}, {kB.max():+.4f}]  std = {np.std(kB):.4e}")
    print(f"\n  {'OK — o laco esta vivo' if np.std(kB) > 1e-4 else '*** psi MORTO ***'}")


def execute():
    G, L0, sigL = preflight(verbose=False)
    if not all(G.values()):
        raise SystemExit("RECUSADO: pre-voo vermelho (§8).")
    if not PREREG.exists():
        raise SystemExit("RECUSADO: pre-registo em falta.")
    OUT.mkdir(exist_ok=True)
    done = set()
    if CSV_PATH.exists():
        done = {(r["arm"], int(r["phase"]))
                for r in csv.DictReader(open(CSV_PATH, encoding="utf-8"))}
        print(f"RETOMA: {len(done)} corridas em disco.\n")
    new = not CSV_PATH.exists()
    fh = open(CSV_PATH, "a", newline="", encoding="utf-8"); wr = csv.writer(fh)
    if new:
        wr.writerow(["arm", "phase", "E_target", "k_eff", "k_std"])
    t0 = time.time(); kB = {}

    def emit(arm, i, x, kk):
        wr.writerow([arm, i, f"{e_target(x):.9g}", f"{np.mean(kk):.6f}",
                     f"{np.std(kk):.3e}"]); fh.flush()
        print(f"  {arm:<3} fase {i}  E={e_target(x):.6f}  "
              f"<k>={np.mean(kk):+.4f}  ({(time.time()-t0)/60:.0f} min)", flush=True)

    for i in range(N_PHASE):
        if ("A", i) not in done:
            x, kk, _ = integrate(phase(i), 0.0, L0, T_ANAL, static_k=K0); emit("A", i, x, kk)
    for i in range(N_PHASE):
        x, kk, _ = integrate(phase(i), LAMBDA, L0, T_ANAL, sigL=sigL); kB[i] = kk
        if ("B", i) not in done: emit("B", i, x, kk)
    for i in range(N_PHASE):
        if ("C1", i) not in done:
            x, kk, _ = integrate(phase(i), 0.0, L0, T_ANAL,
                                 static_k=float(kB[i].mean())); emit("C1", i, x, kk)
    for i in range(N_PHASE):
        if ("C2", i) not in done:
            ab = amps(kB[i]).mean(axis=0); ab /= np.linalg.norm(ab)
            gr = np.linspace(*K_CLIP, 2001)
            keq = float(gr[int(np.argmin([np.max(np.abs(amps(k)[0]-ab)) for k in gr]))])
            x, kk, _ = integrate(phase(i), 0.0, L0, T_ANAL, static_k=keq); emit("C2", i, x, kk)
    for i in range(N_PHASE):
        if ("C3", i) not in done:
            x, kk, _ = integrate(phase(i), 0.0, L0, T_ANAL,
                                 k_schedule=kB[(i+CROSS) % N_PHASE]); emit("C3", i, x, kk)
    fh.close()
    print(f"\n[escrito {CSV_PATH}]  {(time.time()-t0)/60:.0f} min")
    print("ANALISE SEPARADA: escrever `analyse_psi01.py` contra a §7 "
          "(ordenacao, nao z; hierarquia C1/C2/C3).")


if __name__ == "__main__":
    if "--smoke" in sys.argv:
        smoke()
    elif "--execute" in sys.argv:
        execute()
    else:
        preflight()
