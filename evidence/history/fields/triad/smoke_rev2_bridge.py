#!/usr/bin/env python3
"""SMOKE-REV2-BRIDGE-01 — exploratory only (NOT a frozen EXP).

Question: with the SAME drive {p}={2,3,5,7,11,13}, k=-0.5, Σa²=1, ω=ln p,
do 2nd-order addresses {log n} and the (a_i a_j)² contrast pattern still appear
in a 1D / N=64 2D field plant (REV2-style SH + local NL), or only in TRIAD 0D?

Soft gates (locked before run — do not rewrite after looking):
  GO:         (corr_pred>=0.70 OR corr_triad>=0.70) AND n_clear>=10/21
  NO-GO:      corr_pred<0.30 AND corr_triad<0.30 AND n_clear<6
  AMBIGUOUS:  otherwise

Out of scope: RH, zeros, BK, Connes, hybrid Montgomery, CHAIN-03.
Drive is TEMPORAL and spatially uniform (controller story), not spatial k~p.
"""
from __future__ import annotations

import csv
import json
import time
from pathlib import Path

import numpy as np
from numpy.fft import fft, ifft, fft2, ifft2, fftfreq

from run_triad import (
    PRIMES,
    W_DRIVE,
    SEED_PHASE,
    F_AMP,
    DT,
    DELTA,
    T2,
    spectrum,
    peak_exists,
)
from run_triad03 import (
    weights,
    norm_a,
    predicted_logratio,
    integrate_batch_amp,
    target_peaks,
)

OUT = Path(__file__).resolve().parent / "smoke_rev2_bridge_out"
OUT.mkdir(exist_ok=True)

# ---- locked smoke protocol -------------------------------------------------
K = -0.5
N_PHASE_LIVE = 1
T_TRANS = 500.0
T_ANAL = 3000.0          # soft vs TRIAD 6000; still resolves δ=0.005
NX_1D = 64
N_2D = 64
L = 2.0 * np.pi
# SH + local NL (quadratic needed for sum tones; cubic as in REV2 spirit)
D_DIFF = 0.01
R_LIN = 0.2
B2_F = 0.5               # quadratic → ωi+ωj
B3_F = 0.2
F_FIELD = F_AMP          # same drive scale as TRIAD
SEED_IC = 7
GO_CORR = 0.70
GO_CLEAR = 10
NOGO_CORR = 0.30
NOGO_CLEAR = 6


def drive_amps() -> np.ndarray:
    return norm_a(weights(K))


def phase0() -> np.ndarray:
    rng = np.random.default_rng(SEED_PHASE)
    return rng.uniform(0.0, 2.0 * np.pi, size=len(PRIMES))


def forcing_scalar(t: float, amps: np.ndarray, phases: np.ndarray) -> float:
    return float(F_FIELD * np.sum(amps * np.cos(W_DRIVE * t + phases)))


def clear_count(f, p, omegas) -> int:
    n = 0
    for tgt in T2:
        ok, _ = peak_exists(f, p, float(np.log(tgt)), omegas)
        if ok:
            n += 1
    return n


def log_peaks_safe(peaks: np.ndarray) -> np.ndarray:
    return np.log(np.maximum(peaks, 1e-30))


def corr(a: np.ndarray, b: np.ndarray) -> float:
    if a.std() < 1e-15 or b.std() < 1e-15:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def load_triad03_median_peaks() -> np.ndarray | None:
    path = Path(__file__).resolve().parent / "triad03_out" / "triad03.csv"
    if not path.exists():
        return None
    by_t: dict[int, list[float]] = {int(t): [] for t in T2}
    with path.open(newline="") as fh:
        for row in csv.DictReader(fh):
            if row["arm"] != "k_-0.5":
                continue
            by_t[int(row["target"])].append(float(row["peak"]))
    if any(len(by_t[t]) == 0 for t in T2):
        return None
    return np.array([float(np.median(by_t[t])) for t in T2])


def triad_live_peaks(amps: np.ndarray, phases: np.ndarray) -> np.ndarray:
    """One TRIAD integration (same plant as TRIAD-03), analysis window T_ANAL."""
    # integrate_batch_amp uses full TRIAD T_TRANS/T_ANAL from run_triad —
    # for smoke parity with field we re-implement a short window clone.
    from run_triad import GAMMA, W0, B2, B3

    n_tot = int((T_TRANS + T_ANAL) / DT)
    n_skip = int(T_TRANS / DT)
    x = 0.0
    v = 0.0
    out = np.empty(n_tot - n_skip)

    def acc(t, xx, vv):
        drv = F_AMP * np.sum(amps * np.cos(W_DRIVE * t + phases))
        return drv - 2 * GAMMA * vv - W0**2 * xx - B2 * xx * xx - B3 * xx**3

    for i in range(n_tot):
        t = i * DT
        k1x, k1v = v, acc(t, x, v)
        k2x, k2v = v + 0.5 * DT * k1v, acc(t + 0.5 * DT, x + 0.5 * DT * k1x, v + 0.5 * DT * k1v)
        k3x, k3v = v + 0.5 * DT * k2v, acc(t + 0.5 * DT, x + 0.5 * DT * k2x, v + 0.5 * DT * k2v)
        k4x, k4v = v + DT * k3v, acc(t + DT, x + DT * k3x, v + DT * k3v)
        x = x + DT / 6 * (k1x + 2 * k2x + 2 * k3x + k4x)
        v = v + DT / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
        if i >= n_skip:
            out[i - n_skip] = x
    f, p = spectrum(out)
    return target_peaks(f, p, W_DRIVE)


# ---- field integrators (ETD / exponential Euler on linear piece) ------------
def sh_L_hat_1d(nx: int) -> np.ndarray:
    dx = L / nx
    kx = fftfreq(nx, d=dx / (2 * np.pi)) * 2 * np.pi
    k2 = kx**2
    return -D_DIFF * (1.0 + k2) ** 2 + R_LIN


def sh_L_hat_2d(n: int) -> np.ndarray:
    dx = L / n
    kx = fftfreq(n, d=dx / (2 * np.pi)) * 2 * np.pi
    ky = kx.copy()
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    k2 = KX**2 + KY**2
    return -D_DIFF * (1.0 + k2) ** 2 + R_LIN


def integrate_field_1d(amps: np.ndarray, phases: np.ndarray) -> np.ndarray:
    """Return center-probe time series on analysis window."""
    nx = NX_1D
    Lhat = sh_L_hat_1d(nx)
    E = np.exp(DT * Lhat)
    # ETD: u_hat <- E*u_hat + dt*E * N_hat  (simple ETD1; fine for smoke)
    rng = np.random.default_rng(SEED_IC)
    u = 0.01 * rng.standard_normal(nx)
    u_hat = fft(u)
    n_tot = int((T_TRANS + T_ANAL) / DT)
    n_skip = int(T_TRANS / DT)
    mid = nx // 2
    out = np.empty(n_tot - n_skip)
    for i in range(n_tot):
        t = i * DT
        u = np.real(ifft(u_hat))
        N = -B2_F * u * u - B3_F * u**3 + forcing_scalar(t, amps, phases)
        u_hat = E * u_hat + DT * E * fft(N)
        if i >= n_skip:
            out[i - n_skip] = float(np.real(ifft(u_hat))[mid])
        if i % 50000 == 0 and (not np.isfinite(u).all() or np.abs(u).max() > 50):
            raise SystemExit("ABORTAR 1D: blow-up")
    if not np.isfinite(out).all() or np.abs(out).max() > 50:
        raise SystemExit("ABORTAR 1D: blow-up na janela")
    return out


def integrate_field_2d(amps: np.ndarray, phases: np.ndarray) -> np.ndarray:
    n = N_2D
    Lhat = sh_L_hat_2d(n)
    E = np.exp(DT * Lhat)
    rng = np.random.default_rng(SEED_IC + 1)
    u = 0.01 * rng.standard_normal((n, n))
    u_hat = fft2(u)
    n_tot = int((T_TRANS + T_ANAL) / DT)
    n_skip = int(T_TRANS / DT)
    mid = n // 2
    out = np.empty(n_tot - n_skip)
    for i in range(n_tot):
        t = i * DT
        u = np.real(ifft2(u_hat))
        N = -B2_F * u * u - B3_F * u**3 + forcing_scalar(t, amps, phases)
        u_hat = E * u_hat + DT * E * fft2(N)
        if i >= n_skip:
            out[i - n_skip] = float(np.real(ifft2(u_hat))[mid, mid])
        if i % 20000 == 0 and (not np.isfinite(u).all() or np.abs(u).max() > 50):
            raise SystemExit("ABORTAR 2D: blow-up")
    if not np.isfinite(out).all() or np.abs(out).max() > 50:
        raise SystemExit("ABORTAR 2D: blow-up na janela")
    return out


def analyse_probe(series: np.ndarray) -> tuple[np.ndarray, int]:
    f, p = spectrum(series)
    peaks = target_peaks(f, p, W_DRIVE)
    return peaks, clear_count(f, p, W_DRIVE)


def verdict(corr_pred: float, corr_triad: float, n_clear: int) -> str:
    cp = corr_pred if np.isfinite(corr_pred) else -1.0
    ct = corr_triad if np.isfinite(corr_triad) else -1.0
    if (cp >= GO_CORR or ct >= GO_CORR) and n_clear >= GO_CLEAR:
        return "GO"
    if cp < NOGO_CORR and ct < NOGO_CORR and n_clear < NOGO_CLEAR:
        return "NO-GO"
    return "AMBIGUOUS"


def main() -> None:
    t0 = time.time()
    amps = drive_amps()
    phases = phase0()
    pred = predicted_logratio(amps)

    print("SMOKE-REV2-BRIDGE-01")
    print(f"  k={K}, Σa²={float(np.sum(amps**2)):.12f}, M={len(PRIMES)}")
    print(f"  T_trans={T_TRANS}, T_anal={T_ANAL}, dt={DT}")
    print(f"  field: D={D_DIFF}, r={R_LIN}, B2={B2_F}, B3={B3_F}, F={F_FIELD}")

    # --- TRIAD reference ----------------------------------------------------
    peaks_csv = load_triad03_median_peaks()
    t1 = time.time()
    peaks_live = triad_live_peaks(amps, phases)
    print(f"  TRIAD live done in {time.time()-t1:.1f}s")
    peaks_triad = peaks_csv if peaks_csv is not None else peaks_live
    triad_src = "triad03_csv_median" if peaks_csv is not None else "live"
    f_live, p_live = None, None
    # clear count on live short window
    ser = None
    # recompute clear on live spectrum
    from run_triad import GAMMA, W0, B2, B3

    n_tot = int((T_TRANS + T_ANAL) / DT)
    n_skip = int(T_TRANS / DT)
    x = 0.0
    v = 0.0
    out = np.empty(n_tot - n_skip)

    def acc(t, xx, vv):
        drv = F_AMP * np.sum(amps * np.cos(W_DRIVE * t + phases))
        return drv - 2 * GAMMA * vv - W0**2 * xx - B2 * xx * xx - B3 * xx**3

    for i in range(n_tot):
        t = i * DT
        k1x, k1v = v, acc(t, x, v)
        k2x, k2v = v + 0.5 * DT * k1v, acc(t + 0.5 * DT, x + 0.5 * DT * k1x, v + 0.5 * DT * k1v)
        k3x, k3v = v + 0.5 * DT * k2v, acc(t + 0.5 * DT, x + 0.5 * DT * k2x, v + 0.5 * DT * k2v)
        k4x, k4v = v + DT * k3v, acc(t + DT, x + DT * k3x, v + DT * k3v)
        x = x + DT / 6 * (k1x + 2 * k2x + 2 * k3x + k4x)
        v = v + DT / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
        if i >= n_skip:
            out[i - n_skip] = x
    fT, pT = spectrum(out)
    clear_T = clear_count(fT, pT, W_DRIVE)
    peaks_live = target_peaks(fT, pT, W_DRIVE)
    corr_T_pred = corr(log_peaks_safe(peaks_live), pred)

    # --- 1D -----------------------------------------------------------------
    t1 = time.time()
    ser1 = integrate_field_1d(amps, phases)
    peaks_1d, clear_1d = analyse_probe(ser1)
    print(f"  1D done in {time.time()-t1:.1f}s  |u|_max={np.abs(ser1).max():.4g}")

    # --- 2D -----------------------------------------------------------------
    t1 = time.time()
    ser2 = integrate_field_2d(amps, phases)
    peaks_2d, clear_2d = analyse_probe(ser2)
    print(f"  2D done in {time.time()-t1:.1f}s  |u|_max={np.abs(ser2).max():.4g}")

    lp_T = log_peaks_safe(peaks_live)
    lp_1 = log_peaks_safe(peaks_1d)
    lp_2 = log_peaks_safe(peaks_2d)
    lp_ref = log_peaks_safe(peaks_triad)

    rows = []
    for label, peaks, nclear in (
        ("TRIAD_live", peaks_live, clear_T),
        ("TRIAD_ref", peaks_triad, -1),
        ("FIELD_1D", peaks_1d, clear_1d),
        ("FIELD_2D", peaks_2d, clear_2d),
    ):
        lp = log_peaks_safe(peaks)
        rows.append(
            dict(
                arm=label,
                n_clear=nclear,
                corr_pred=corr(lp, pred),
                corr_triad_live=corr(lp, lp_T),
                corr_triad_ref=corr(lp, lp_ref),
            )
        )

    v1 = verdict(rows[2]["corr_pred"], rows[2]["corr_triad_live"], clear_1d)
    v2 = verdict(rows[3]["corr_pred"], rows[3]["corr_triad_live"], clear_2d)
    # overall: best of field arms
    if v1 == "GO" or v2 == "GO":
        overall = "GO"
    elif v1 == "NO-GO" and v2 == "NO-GO":
        overall = "NO-GO"
    else:
        overall = "AMBIGUOUS"

    elapsed = time.time() - t0
    print("\n=== results ===")
    for r in rows:
        print(
            f"  {r['arm']:<12} clear={r['n_clear']:>3}  "
            f"corr_pred={r['corr_pred']:+.4f}  "
            f"corr_TRIAD={r['corr_triad_live']:+.4f}"
        )
    print(f"\n  verdict 1D={v1}  2D={v2}  OVERALL={overall}  ({elapsed:.0f}s)")

    # artifacts
    with (OUT / "peaks.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["arm", "target", "peak"])
        for arm, peaks in (
            ("TRIAD_live", peaks_live),
            ("TRIAD_ref", peaks_triad),
            ("FIELD_1D", peaks_1d),
            ("FIELD_2D", peaks_2d),
        ):
            for t, pk in zip(T2, peaks):
                w.writerow([arm, int(t), float(pk)])

    meta = dict(
        id="SMOKE-REV2-BRIDGE-01",
        k=K,
        amps=amps.tolist(),
        phases=phases.tolist(),
        triad_ref_source=triad_src,
        T_trans=T_TRANS,
        T_anal=T_ANAL,
        field=dict(D=D_DIFF, r=R_LIN, B2=B2_F, B3=B3_F, F=F_FIELD, Nx=NX_1D, N2d=N_2D),
        gates=dict(GO_CORR=GO_CORR, GO_CLEAR=GO_CLEAR, NOGO_CORR=NOGO_CORR, NOGO_CLEAR=NOGO_CLEAR),
        rows=rows,
        verdict_1d=v1,
        verdict_2d=v2,
        overall=overall,
        elapsed_s=elapsed,
        note="Exploratory smoke. Does not alter TRIAD/CHAIN locks or Paper C.",
    )
    (OUT / "meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")

    md = []
    md.append("# SMOKE-REV2-BRIDGE-01 — result\n")
    md.append(f"**Overall: `{overall}`** · 1D=`{v1}` · 2D=`{v2}` · {elapsed:.0f}s\n")
    md.append("Gates locked in script header before run. Not a formal EXP.\n")
    md.append("| arm | n_clear | corr vs prediction | corr vs TRIAD live |\n|---|---:|---:|---:|\n")
    for r in rows:
        md.append(
            f"| `{r['arm']}` | {r['n_clear']} | {r['corr_pred']:+.4f} | {r['corr_triad_live']:+.4f} |\n"
        )
    md.append("\n## Reading\n")
    if overall == "GO":
        md.append(
            "Field plant shows address/contrast alignment under the same drive. "
            "**Worth writing** `PROVENIENCIA_REV2_PARA_CONTROLLER.md` as reduction-supported.\n"
        )
    elif overall == "NO-GO":
        md.append(
            "Addresses/contrast do **not** carry under this field plant. "
            "Do **not** claim REV2→controller continuity of mechanism; provenance must mark an open gap.\n"
        )
    else:
        md.append(
            "Inconclusive under locked soft gates. Optional: one retune of `D,r,F` only — "
            "or stop. No Paper C claim.\n"
        )
    md.append(
        "\n## Non-claims\n"
        "- Not RH / zeros / BK / Connes.\n"
        "- Drive is temporal+uniform, not spatial prime wavenumbers.\n"
        "- Absolute `E_alvo` need not match TRIAD (different linear operator).\n"
    )
    (OUT / "SMOKE_RESULT.md").write_text("".join(md), encoding="utf-8")
    print(f"\n  wrote {OUT}")


if __name__ == "__main__":
    main()
