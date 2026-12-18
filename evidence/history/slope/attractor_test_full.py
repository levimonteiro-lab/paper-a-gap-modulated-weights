#!/usr/bin/env python3
"""
Complete attractor test: spectral slope a_infinity under varied ICs and k_corr
==============================================================================

Purpose
-------
Test whether the late-time spectral slope a_infinity behaves as a macroscopic
attractor selected by the prime-gap correlation k_corr.

For each k_corr (fine sweep, including the exact golden-ratio values
k = ±1/φ), the code evolves the system from qualitatively different initial
conditions and records a_infinity.

If, for fixed k_corr, different ICs converge to the same a_infinity (within
error), the slope is attractor-like. If a_infinity still shifts systematically
with k_corr, the gap correlation acts as a selection parameter.

Protocol
--------
- Fourier pseudospectral method
- Exact linear integrating factor
- 2/3-rule dealiasing
- Multiplicative prime-gap forcing (energy-normalised; strength set by eps)
- Spectral slope a(t): log-log fit of E(k) on k in [4, 35]
- a_infinity = mean of a(t) over the final 30% of each run

Author: numerical proof script for the spectral-attractor analysis
"""

import numpy as np
from scipy.fft import fft, ifft, fftfreq
import time
import csv
import os

np.random.seed(2026)

# Exact golden-ratio related values
PHI = (1.0 + np.sqrt(5.0)) / 2.0          # φ ≈ 1.6180339887
K_GOLD_NEG = -1.0 / PHI                   # ≈ -0.6180339887
K_GOLD_POS = +1.0 / PHI                   # ≈ +0.6180339887


# =============================================================================
# Forcing
# =============================================================================
def prime_gap_forcing_1d(Nx, k_corr=0.0, energy=1.0, L=2.0 * np.pi):
    from sympy import primerange

    primes = list(primerange(2, 150))[:30]
    gaps = np.diff(primes)
    g_tilde = (gaps - np.mean(gaps)) / (np.std(gaps) + 1e-8)

    amps = 1.0 + k_corr * g_tilde[: len(primes) - 1]
    amps = np.maximum(amps, 0.12)
    amps = amps / np.sqrt(np.sum(amps ** 2) + 1e-12) * np.sqrt(energy)

    x = np.linspace(0.0, L, Nx, endpoint=False)
    Lf = np.zeros(Nx)
    for i, p in enumerate(primes[1 : len(amps) + 1]):
        phase = np.random.uniform(0.0, 2.0 * np.pi)
        Lf += amps[i] * np.sin(p * x + phase)
    return Lf


def dealiased_product(u, v, dealias):
    return np.real(ifft(fft(u * v) * dealias))


def spectral_slope(phi, k, kmin=4.0, kmax=35.0):
    E = np.abs(fft(phi)) ** 2
    pos = k > 0
    kk, EE = k[pos], E[pos]
    mask = (kk >= kmin) & (kk <= kmax) & (EE > 0.0)
    if np.sum(mask) < 6:
        return np.nan
    logk = np.log(kk[mask] + 1e-15)
    logE = np.log(EE[mask] + 1e-15)
    return float(np.polyfit(logk, logE, 1)[0])


# =============================================================================
# Initial conditions (all modes)
# =============================================================================
def make_IC(kind, Nx, L=2.0 * np.pi):
    """
    Qualitatively different initial conditions.

    weak_noise      : small Gaussian noise
    strong_noise    : large Gaussian noise
    gaussian_pulse  : localised bump
    few_mode        : 2–3 modes near the preferred scale k ~ 1
    broadband       : random field with mild spectral decay
    single_mode     : pure sinusoid at k = 1
    zero            : almost vanishing field (forcing builds the state)
    """
    x = np.linspace(0.0, L, Nx, endpoint=False)

    if kind == "weak_noise":
        return 0.05 * np.random.randn(Nx), 0.05 * np.random.randn(Nx)

    if kind == "strong_noise":
        return 0.50 * np.random.randn(Nx), 0.50 * np.random.randn(Nx)

    if kind == "gaussian_pulse":
        x0 = L / 2.0
        sig = 0.35
        g = np.exp(-0.5 * ((x - x0) / sig) ** 2)
        return 0.8 * g, 0.6 * np.roll(g, Nx // 5)

    if kind == "few_mode":
        u = 0.40 * np.sin(1.0 * x + np.random.uniform(0, 2 * np.pi))
        u += 0.25 * np.sin(1.2 * x + np.random.uniform(0, 2 * np.pi))
        v = 0.35 * np.sin(0.9 * x + np.random.uniform(0, 2 * np.pi))
        v += 0.20 * np.sin(1.1 * x + np.random.uniform(0, 2 * np.pi))
        return u, v

    if kind == "broadband":
        # random phases with mild k^{-0.5} amplitude envelope
        k = fftfreq(Nx, d=L / Nx) * 2.0 * np.pi
        amp = 1.0 / (1.0 + np.abs(k)) ** 0.5
        noise1 = np.random.randn(Nx) + 1j * np.random.randn(Nx)
        noise2 = np.random.randn(Nx) + 1j * np.random.randn(Nx)
        u = 0.3 * np.real(ifft(amp * noise1))
        v = 0.3 * np.real(ifft(amp * noise2))
        return u, v

    if kind == "single_mode":
        phase = np.random.uniform(0, 2 * np.pi)
        u = 0.5 * np.sin(1.0 * x + phase)
        v = 0.4 * np.sin(1.0 * x + phase + 0.7)
        return u, v

    if kind == "zero":
        return 1e-4 * np.random.randn(Nx), 1e-4 * np.random.randn(Nx)

    raise ValueError(f"Unknown IC kind: {kind}")


# =============================================================================
# Single (k_corr, IC) run
# =============================================================================
def run_case(
    k_corr,
    ic_kind,
    N_ens=10,
    Nx=192,
    T_final=100.0,
    dt=0.005,
    eps=0.50,
    r1=0.60,
    r2=0.50,
    D1=0.05,
    D2=0.18,
    mu=1.0,
    C12=0.85,
    C21=0.35,
    beta=0.65,
):
    L = 2.0 * np.pi
    k = fftfreq(Nx, d=L / Nx) * 2.0 * np.pi
    dealias = (np.abs(k) < (2.0 / 3.0) * np.max(np.abs(k))).astype(float)
    L1 = np.exp(dt * (r1 - D1 * k ** 2))
    L2 = np.exp(dt * (r2 - D2 * k ** 2))

    a_inf_list = []
    a_early_list = []

    for ens in range(N_ens):
        phi1, phi2 = make_IC(ic_kind, Nx, L)
        Lf = prime_gap_forcing_1d(Nx, k_corr=k_corr, energy=1.0)

        n_steps = int(T_final / dt)
        a_series = []

        for step in range(n_steps):
            # Field 1
            phi1_hat = L1 * (fft(phi1) * dealias)
            phi1_r = np.real(ifft(phi1_hat))
            cub = dealiased_product(
                phi1_r, dealiased_product(phi1_r, phi1_r, dealias), dealias
            )
            cross = dealiased_product(phi1_r, phi2, dealias)
            phi1 = phi1_r + dt * (
                -mu * cub - beta * cross + C12 * phi2 + eps * Lf * phi1_r
            )

            # Field 2
            phi2_hat = L2 * (fft(phi2) * dealias)
            phi2_r = np.real(ifft(phi2_hat))
            cub = dealiased_product(
                phi2_r, dealiased_product(phi2_r, phi2_r, dealias), dealias
            )
            cross = dealiased_product(phi1, phi2_r, dealias)
            phi2 = phi2_r + dt * (
                -mu * cub - beta * cross + C21 * phi1 + eps * Lf * phi2_r
            )

            if step % 15 == 0:
                a1 = spectral_slope(phi1, k)
                a2 = spectral_slope(phi2, k)
                a_series.append(np.nanmean([a1, a2]))

        a_series = np.array(a_series)
        early = max(1, int(0.20 * len(a_series)))
        late = int(0.70 * len(a_series))

        a_early_list.append(np.nanmean(a_series[:early]))
        a_inf_list.append(np.nanmean(a_series[late:]))

    return {
        "a_early_mean": float(np.nanmean(a_early_list)),
        "a_early_std": float(np.nanstd(a_early_list)),
        "a_inf_mean": float(np.nanmean(a_inf_list)),
        "a_inf_std": float(np.nanstd(a_inf_list)),
    }


# =============================================================================
# Main sweep
# =============================================================================
if __name__ == "__main__":
    # ---- user-adjustable parameters ----
    N_ENS = 10          # ensemble size per (k, IC) pair
    NX = 192
    T_FINAL = 100.0     # long run
    DT = 0.005
    EPS = 0.50

    # Fine k_corr sweep + exact golden-ratio values
    k_values = [
        -1.5,
        -1.0,
        K_GOLD_NEG,      # -1/φ ≈ -0.6180339887
        -0.5,
        -0.25,
        0.0,
        0.25,
        0.5,
        K_GOLD_POS,      # +1/φ ≈ +0.6180339887
        1.0,
        1.5,
    ]

    ic_kinds = [
        "weak_noise",
        "strong_noise",
        "gaussian_pulse",
        "few_mode",
        "broadband",
        "single_mode",
        "zero",
    ]

    print("=" * 90)
    print("COMPLETE ATTRACTOR TEST")
    print("Spectral slope a_infinity | fine k_corr sweep | all IC modes")
    print(f"Exact golden values: k = -1/φ = {K_GOLD_NEG:.10f}")
    print(f"                     k = +1/φ = {K_GOLD_POS:.10f}")
    print(f"N_ens = {N_ENS} | Nx = {NX} | T_final = {T_FINAL} | dt = {DT}")
    print("=" * 90)

    rows = []
    t_global = time.time()

    header = (
        f"{'k_corr':<14} {'IC':<16} {'a_early':<12} {'a_inf':<12} "
        f"{'std_inf':<10}"
    )
    print(header)
    print("-" * 70)

    for kc in k_values:
        for ic in ic_kinds:
            label = f"{kc:+.6f}"
            if abs(kc - K_GOLD_NEG) < 1e-9:
                label = f"-1/φ ({kc:+.6f})"
            if abs(kc - K_GOLD_POS) < 1e-9:
                label = f"+1/φ ({kc:+.6f})"

            print(f"Running k={label} | IC={ic} ...", end=" ", flush=True)
            t0 = time.time()
            res = run_case(
                k_corr=kc,
                ic_kind=ic,
                N_ens=N_ENS,
                Nx=NX,
                T_final=T_FINAL,
                dt=DT,
                eps=EPS,
            )
            elapsed = time.time() - t0
            print(f"done {elapsed:.0f}s")

            print(
                f"{kc:+.6f}       {ic:<16} "
                f"{res['a_early_mean']:<12.3f} "
                f"{res['a_inf_mean']:<12.3f} "
                f"{res['a_inf_std']:<10.3f}"
            )

            rows.append(
                {
                    "k_corr": kc,
                    "IC": ic,
                    "a_early": res["a_early_mean"],
                    "a_early_std": res["a_early_std"],
                    "a_infinity": res["a_inf_mean"],
                    "a_infinity_std": res["a_inf_std"],
                }
            )

    # ---- summary per k_corr (spread across ICs) ----
    print()
    print("=" * 90)
    print("SUMMARY per k_corr (mean and spread of a_infinity across all ICs)")
    print("=" * 90)
    print(f"{'k_corr':<14} {'mean a_inf':<14} {'std across IC':<14} {'min':<10} {'max'}")
    print("-" * 70)

    from collections import defaultdict

    by_k = defaultdict(list)
    for r in rows:
        by_k[r["k_corr"]].append(r["a_infinity"])

    for kc in k_values:
        vals = np.array(by_k[kc])
        label = f"{kc:+.6f}"
        if abs(kc - K_GOLD_NEG) < 1e-9:
            label = f"-1/φ = {kc:+.6f}"
        if abs(kc - K_GOLD_POS) < 1e-9:
            label = f"+1/φ = {kc:+.6f}"
        print(
            f"{label:<14} {vals.mean():<14.3f} {vals.std():<14.3f} "
            f"{vals.min():<10.3f} {vals.max():.3f}"
        )

    # ---- save CSV ----
    out_name = "attractor_test_results.csv"
    with open(out_name, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "k_corr",
                "IC",
                "a_early",
                "a_early_std",
                "a_infinity",
                "a_infinity_std",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)

    print()
    print(f"Results saved to: {os.path.abspath(out_name)}")
    print(f"Total wall time: {time.time() - t_global:.0f} s")
    print()
    print("Interpretation guide")
    print("--------------------")
    print("1. For fixed k_corr: if 'std across IC' is small, a_infinity is")
    print("   robust to initial conditions (attractor-like behaviour).")
    print("2. Across k_corr: if mean a_infinity shifts systematically,")
    print("   k_corr acts as a selection parameter of the attractor.")
    print("3. Compare especially k = -1/φ, k = -0.5, k = 0, k = +1/φ.")
    print("=" * 90)