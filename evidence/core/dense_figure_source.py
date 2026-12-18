#!/usr/bin/env python3
"""
Dense U-curve: for each cumulative prime count N_p = 2..N,
compute E_gap, E_uniform, R_E, R_grad, mean_w at sigma=1/2
averaged over many zeta zeros (low noise).

Primes: sieve up to p_max (user list intended all primes to ~1e6;
        pasted list had line-break corruption, so sieve is canonical).
Zeros: user_zeros_list.txt (100k) or _common zeta_zeros_500.txt.

Incremental O(N_p * n_zeros) complex updates.
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from _common import FIGURES_DIR, K_DESIGN, REPORTS_DIR, DATA_DIR, primes_up_to  # noqa: E402

SIGMA = 0.5


def load_user_zeros(n: int | None, zeros_path: Path | None) -> np.ndarray:
    candidates = []
    if zeros_path is not None:
        candidates.append(Path(zeros_path))
    candidates.extend(
        [
            DATA_DIR / "user_zeros_list.txt",
            DATA_DIR / "zeta_zeros_500.txt",
        ]
    )
    for p in candidates:
        if p.is_file():
            z = np.loadtxt(p, dtype=np.float64)
            z = np.unique(z[z > 0])
            if n is not None:
                z = z[: int(n)]
            print(f"[zeros] {p}  n={z.size}  t0={z[0]:.6f}  tmax={z[-1]:.6f}")
            return z
    raise FileNotFoundError("no zeros file found")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--p-max", type=int, default=999983, help="sieve primes up to this")
    ap.add_argument(
        "--n-zeros",
        type=int,
        default=1000,
        help="how many zeros from the list (more => less noise; full list=100000)",
    )
    ap.add_argument("--k", type=float, default=K_DESIGN)
    ap.add_argument("--floor", type=float, default=0.05)
    ap.add_argument("--no-floor", action="store_true")
    ap.add_argument(
        "--record-every",
        type=int,
        default=1,
        help="store a sample every m primes (1 = every prime)",
    )
    ap.add_argument("--zeros-path", type=str, default=None)
    args = ap.parse_args()

    w_floor = None if args.no_floor else float(args.floor)
    zeros = load_user_zeros(args.n_zeros, Path(args.zeros_path) if args.zeros_path else None)
    n_z = zeros.size

    primes = primes_up_to(args.p_max).astype(np.float64)
    # need at least 2 primes for a gap
    if primes.size < 2:
        raise SystemExit("need at least 2 primes")
    n_p = primes.size
    print(f"[primes] sieve p<= {args.p_max}: N={n_p}  p_max={int(primes[-1])}")
    print(f"[params] k={args.k}  floor={w_floor}  sigma={SIGMA}  record_every={args.record_every}")

    # preceding gaps (paper convention)
    gaps = np.empty(n_p, dtype=np.float64)
    gaps[0] = primes[1] - primes[0]
    gaps[1:] = np.diff(primes)
    logp = np.log(primes)
    w_raw = 1.0 + args.k * (gaps / logp)
    if w_floor is not None:
        w = np.maximum(w_raw, w_floor)
    else:
        w = w_raw

    # incremental T for each zero
    T_g = np.zeros(n_z, dtype=np.complex128)
    T_u = np.zeros(n_z, dtype=np.complex128)
    # also Ts = dT/ds = sum w (-log p) p^{-s}
    Ts_g = np.zeros(n_z, dtype=np.complex128)
    Ts_u = np.zeros(n_z, dtype=np.complex128)

    rec_n = []
    rec_p = []
    rec_Eg = []
    rec_Eu = []
    rec_RE = []
    rec_Rg = []
    rec_Ru = []
    rec_Rgrad = []
    rec_mw = []
    rec_std_Eg = []
    rec_std_Eu = []

    t0 = time.perf_counter()
    # start from 0 terms, add primes one by one; record from N>=2
    w_sum = 0.0
    for i in range(n_p):
        p = primes[i]
        wi = w[i]
        lp = logp[i]
        # factor_z = p^{-sigma - i t} for all zeros
        # = exp((-sigma)*lp) * exp(-i * zeros * lp)
        amp = np.exp(-SIGMA * lp)
        phase = zeros * lp
        fac = amp * (np.cos(phase) - 1j * np.sin(phase))

        T_g += wi * fac
        T_u += fac
        Ts_g += wi * (-lp) * fac
        Ts_u += (-lp) * fac
        w_sum += wi
        N = i + 1
        if N < 2:
            continue
        if (N % args.record_every) != 0 and N != n_p:
            continue

        Eg_z = np.abs(T_g) ** 2
        Eu_z = np.abs(T_u) ** 2
        Eg = float(np.mean(Eg_z))
        Eu = float(np.mean(Eu_z))
        # dE/ds = 2 Re conj(T) Ts
        dEg = 2.0 * np.real(np.conj(T_g) * Ts_g)
        dEu = 2.0 * np.real(np.conj(T_u) * Ts_u)
        Rg = float(np.mean(np.abs(dEg)))
        Ru = float(np.mean(np.abs(dEu)))

        rec_n.append(N)
        rec_p.append(float(p))
        rec_Eg.append(Eg)
        rec_Eu.append(Eu)
        rec_RE.append(Eu / (Eg + 1e-30))
        rec_Rg.append(Rg)
        rec_Ru.append(Ru)
        rec_Rgrad.append(Ru / (Rg + 1e-30))
        rec_mw.append(w_sum / N)
        rec_std_Eg.append(float(np.std(Eg_z)))
        rec_std_Eu.append(float(np.std(Eu_z)))

        if N % 5000 == 0 or N == n_p:
            dt = time.perf_counter() - t0
            print(
                f"  N={N:6d} p={int(p):7d}  R_E={rec_RE[-1]:7.4f}  "
                f"R_grad={rec_Rgrad[-1]:7.4f}  mean_w={rec_mw[-1]:.4f}  [{dt:.1f}s]"
            )

    dt = time.perf_counter() - t0
    print(f"done in {dt:.1f}s  samples={len(rec_n)}")

    rows = np.column_stack(
        [
            rec_n,
            rec_p,
            rec_Eg,
            rec_Eu,
            rec_RE,
            rec_Rg,
            rec_Ru,
            rec_Rgrad,
            rec_mw,
            rec_std_Eg,
            rec_std_Eu,
        ]
    )
    tag = f"pmax{args.p_max}_z{n_z}_floor{w_floor}" if w_floor is not None else f"pmax{args.p_max}_z{n_z}_noclamp"
    csv_path = REPORTS_DIR / f"u_curve_every_prime_{tag}.csv"
    np.savetxt(
        csv_path,
        rows,
        delimiter=",",
        header="N_p,p_max,E_gap,E_uniform,R_E,grad_gap,grad_uniform,R_grad,mean_w,std_E_gap,std_E_uniform",
        comments="",
    )
    print(f"Saved {csv_path}")

    N = rows[:, 0]
    RE = rows[:, 4]
    Rgr = rows[:, 7]
    Eg = rows[:, 2]
    Eu = rows[:, 3]
    mw = rows[:, 8]
    sEg = rows[:, 9]
    sEu = rows[:, 10]

    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    ax = axes[0, 0]
    ax.plot(N, RE, "-", lw=1.0, color="C0", label=r"$R_E$")
    ax.plot(N, Rgr, "-", lw=0.9, color="C1", alpha=0.85, label=r"$R_\nabla$")
    ax.set_xscale("log")
    ax.set_xlabel(r"$N_p$")
    ax.set_ylabel("ratio")
    ax.set_title(rf"$R_E$, $R_\nabla$ vs $N_p$ (k={args.k}, {n_z} zeros)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()

    ax = axes[0, 1]
    ax.plot(N, Eg, "-", lw=1.0, label=r"$\langle E\rangle_{\mathrm{gap}}$")
    ax.plot(N, Eu, "-", lw=1.0, label=r"$\langle E\rangle_{\mathrm{uniform}}$")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$N_p$")
    ax.set_ylabel(r"$\langle E\rangle$")
    ax.set_title(r"Energies at $\sigma=1/2$")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()

    ax = axes[1, 0]
    ax.plot(N, mw, "-", color="C2", lw=1.0)
    ax.axhline(0.5, color="k", ls="--", lw=0.8, alpha=0.6, label=r"target $1/2$")
    ax.set_xscale("log")
    ax.set_xlabel(r"$N_p$")
    ax.set_ylabel(r"$\langle w\rangle$")
    ax.set_title("Mean gap weight")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()

    ax = axes[1, 1]
    # SEM of energy across zeros ~ std/sqrt(n_z) as noise proxy
    sem_g = sEg / np.sqrt(n_z)
    sem_u = sEu / np.sqrt(n_z)
    ax.plot(N, sem_g, "-", lw=1.0, label=r"SEM $E_{\mathrm{gap}}$")
    ax.plot(N, sem_u, "-", lw=1.0, label=r"SEM $E_{\mathrm{uni}}$")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$N_p$")
    ax.set_ylabel("SEM across zeros")
    ax.set_title(rf"Noise proxy (n_zeros={n_z})")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()

    fig.suptitle(
        f"Dense prime scan · p_max={args.p_max} · k={args.k} · floor={w_floor}",
        fontsize=11,
    )
    fig.tight_layout()
    png_path = FIGURES_DIR / f"u_curve_every_prime_{tag}.png"
    fig.savefig(png_path, dpi=150)
    plt.close(fig)
    print(f"Saved {png_path}")

    # second figure: R_E vs p (same data)
    fig2, ax = plt.subplots(figsize=(9, 4.5))
    ax.plot(rows[:, 1], RE, "-", lw=0.8, color="C0")
    ax.set_xscale("log")
    ax.set_xlabel(r"$p_{N}$ (largest prime in truncation)")
    ax.set_ylabel(r"$R_E$")
    ax.set_title(r"$R_E$ vs largest prime (every prime cumulative)")
    ax.grid(True, which="both", alpha=0.3)
    fig2.tight_layout()
    png2 = FIGURES_DIR / f"u_curve_every_prime_vs_p_{tag}.png"
    fig2.savefig(png2, dpi=150)
    plt.close(fig2)
    print(f"Saved {png2}")

    # summary stats
    RE_a = np.array(rec_RE)
    print("\n=== summary R_E ===")
    print(f"  min R_E = {RE_a.min():.4f} at N={rec_n[int(np.argmin(RE_a))]}")
    print(f"  final R_E (N={rec_n[-1]}) = {RE_a[-1]:.4f}")
    print(f"  mean last 10% = {RE_a[int(0.9*len(RE_a)):].mean():.4f}")


if __name__ == "__main__":
    main()
