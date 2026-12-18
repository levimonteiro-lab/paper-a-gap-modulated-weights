#!/usr/bin/env python3
"""
Z11-PLANTAS — a queda `0.87 -> 0.52` e' a planta, ou a predicao incompleta?

Duas partes, ambas baratas:

  A. RE-PONTUACAO com H(omega).  ZERO integracao nova -- usa `peaks.csv` que
     ja' esta' em disco.  V0: reproduz 0.8735 / 0.8783 / 0.5180 do SMOKE.
  B. BRACO LINEAR  B2 = B3 = 0.  O piso: quanto do pico no alvo e' fuga de
     janela em vez de resposta de 2a ordem.

PREVISOES REGISTADAS ANTES DE CORRER
  A1. TRIAD: |H| quase plano (w0=8 >> w_max=5.13) => v2 ~ v1
  A2. FIELD: |H| = 1/sqrt(L0^2+w^2), L0=0.19 => v2 RECUPERA
  B1. razao NL/LINEAR grande na maioria dos alvos

    python run_z11_plantas.py            # so' a parte A (instantanea)
    python run_z11_plantas.py --linear   # A + B (integra, ~2 min)
"""
from __future__ import annotations

import csv, itertools, json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
SM = HERE / "smoke_rev2_bridge_out"
OUT = HERE / "z11_plantas_out"

P = np.array([2, 3, 5, 7, 11, 13], dtype=float)
OM = np.log(P)
GAMMA, W0, F = 0.05, 8.0, 0.15          # TRIAD, de `run_triad.py`
T_TRANS = 500.0

PAR = {}
for _i, _j in itertools.combinations(range(6), 2):
    PAR[int(P[_i] * P[_j])] = (_i, _j)
for _i in range(6):
    PAR[int(P[_i] ** 2)] = (_i, _i)
T2 = sorted(PAR)


def H_triad(w):
    """Oscilador amortecido: xdd + 2g xd + w0^2 x = F."""
    return 1.0 / np.abs(W0 ** 2 - w ** 2 + 2j * GAMMA * w)


def H_campo(L0):
    """Modo zero SH, 1a ordem no tempo: ud = L0 u + F."""
    return lambda w: 1.0 / np.abs(-L0 + 1j * w)


def pred_v1(a):
    """A predicao actual: potencia no alvo ~ (a_i a_j)^2.  SEM planta."""
    u = 1.0 / np.sqrt(len(a))
    return np.array([2 * (np.log(a[PAR[n][0]] * a[PAR[n][1]]) - 2 * np.log(u))
                     for n in T2])


def pred_v2(a, H):
    """v1 + a funcao de transferencia nos TRES pontos: w_i, w_j, w_i+w_j."""
    extra = [2 * np.log(H(OM[PAR[n][0]]) * H(OM[PAR[n][1]])
                        * H(OM[PAR[n][0]] + OM[PAR[n][1]])) for n in T2]
    return pred_v1(a) + np.array(extra)


def rk(x):
    return np.argsort(np.argsort(x)).astype(float)


def spearman(x, y):
    return float(np.corrcoef(rk(x), rk(y))[0, 1])


# ---------------------------------------------------------------- parte B
def integra(a, ph, B2, B3, T_ANAL=6000.0, DT=0.01):
    n_tot = int((T_TRANS + T_ANAL) / DT); n_skip = int(T_TRANS / DT)
    x = v = 0.0; out = np.empty(n_tot - n_skip)

    def acc(t, x, v):
        return (F * (a * np.cos(OM * t + ph)).sum()
                - 2 * GAMMA * v - W0 ** 2 * x - B2 * x * x - B3 * x ** 3)

    for i in range(n_tot):
        t = i * DT
        k1x, k1v = v, acc(t, x, v)
        k2x, k2v = v + .5*DT*k1v, acc(t+.5*DT, x+.5*DT*k1x, v+.5*DT*k1v)
        k3x, k3v = v + .5*DT*k2v, acc(t+.5*DT, x+.5*DT*k2x, v+.5*DT*k2v)
        k4x, k4v = v + DT*k3v,    acc(t+DT,    x+DT*k3x,    v+DT*k3v)
        x += DT/6*(k1x+2*k2x+2*k3x+k4x); v += DT/6*(k1v+2*k2v+2*k3v+k4v)
        if i >= n_skip:
            out[i - n_skip] = x
    n = len(out); w = np.hanning(n)
    Y = np.abs(np.fft.rfft(out * w)) * 2 / np.sum(w)
    fr = np.fft.rfftfreq(n, DT) * 2 * np.pi
    return {t: float(Y[np.argmin(abs(fr - (OM[PAR[t][0]] + OM[PAR[t][1]])))])
            for t in T2}


def main():
    OUT.mkdir(exist_ok=True)
    meta = json.load(open(SM / "meta.json"))
    a = np.array(meta["amps"]); ph = np.array(meta["phases"])
    L0 = meta["field"]["r"] - meta["field"]["D"]
    rows = list(csv.DictReader(open(SM / "peaks.csv")))
    HT, HF = H_triad, H_campo(L0)
    v1, v2t, v2f = pred_v1(a), pred_v2(a, HT), pred_v2(a, HF)

    print("=" * 76)
    print("  Z11-PLANTAS — A. re-pontuacao com H(omega), sem integracao nova")
    print("=" * 76)
    ser = {}
    for arm in ("TRIAD_live", "TRIAD_ref", "FIELD_1D"):
        d = {int(r["target"]): float(r["peak"]) for r in rows if r["arm"] == arm}
        ser[arm] = np.log(np.array([d[n] for n in T2]))

    # ---- V0 --------------------------------------------------------------
    alvo = {"TRIAD_live": 0.8735, "TRIAD_ref": 0.8783, "FIELD_1D": 0.5180}
    print("  V0 (reproduz o SMOKE_RESULT):")
    ok = True
    for arm, t in alvo.items():
        c = float(np.corrcoef(ser[arm], v1)[0, 1])
        bom = abs(c - t) < 5e-4
        ok &= bom
        print(f"    {arm:>11}  v1 = {c:.4f}   alvo {t:.4f}   "
              f"{'OK' if bom else 'FALHA'}")
    if not ok:
        raise SystemExit("V0 FALHOU — nao prosseguir.")

    print(f"\n  {'arm':>12}{'v1':>10}{'v2(H_T)':>10}{'v2(H_F)':>10}"
          f"{'  |  ':>5}{'v1':>8}{'v2(H_T)':>10}{'v2(H_F)':>10}")
    print(f"  {'':>12}{'--- Pearson ---':>30}{'  |  ':>5}"
          f"{'--- Spearman ---':>28}")
    res = {}
    for arm, y in ser.items():
        p = [float(np.corrcoef(y, z)[0, 1]) for z in (v1, v2t, v2f)]
        s = [spearman(y, z) for z in (v1, v2t, v2f)]
        res[arm] = dict(pearson=p, spearman=s)
        print(f"  {arm:>12}{p[0]:>10.4f}{p[1]:>10.4f}{p[2]:>10.4f}"
              f"{'  |  ':>5}{s[0]:>8.4f}{s[1]:>10.4f}{s[2]:>10.4f}")

    print("\n  dispersao do preditor (a corr beneficia de maior amplitude):")
    for nm, z in (("v1", v1), ("v2(H_T)", v2t), ("v2(H_F)", v2f)):
        print(f"    {nm:>8}  sd = {z.std():.3f}   amplitude = {z.max()-z.min():.3f}")
    print("  -> por isso a leitura assenta no SPEARMAN, imune a dispersao.")

    # ------------------------------------------------------------ parte B
    lin = None
    if "--linear" in sys.argv:
        print("\n" + "=" * 76)
        print("  B. braco LINEAR  B2 = B3 = 0  — o piso de fuga de janela")
        print("=" * 76)
        lin = {}
        for T_ANAL, tag in ((3000.0, "smoke T=3000"), (6000.0, "TRIAD T=6000")):
            pn = integra(a, ph, 0.5, 0.2, T_ANAL)
            pl = integra(a, ph, 0.0, 0.0, T_ANAL)
            r = np.array([pn[t] / pl[t] for t in T2])
            mau = [(t, float(pn[t] / pl[t])) for t in T2 if pn[t] / pl[t] < 10]
            lin[tag] = dict(mediana=float(np.median(r)), minimo=float(r.min()),
                            abaixo_de_10x=mau)
            print(f"  {tag}:  mediana {np.median(r):9.1f}x   min {r.min():6.1f}x"
                  f"   alvos <10x: {len(mau)}/21  {[(t, round(v,1)) for t,v in mau]}")

    (OUT / "z11_plantas.json").write_text(json.dumps(
        {"V0_ok": ok, "correlacoes": res, "L0": L0, "linear": lin}, indent=2))


if __name__ == "__main__":
    main()
