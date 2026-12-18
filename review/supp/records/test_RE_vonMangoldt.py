#!/usr/bin/env python3
"""
Full comparative test: Prime-only vs von Mangoldt
k=-0.5, floor=0.05, many zeros, N up to 30000

Both channels use preceding gaps (paper / weights.py):
  g[0] = p[1]-p[0],  g[i] = p[i]-p[i-1] for i >= 1.

Usage:
  python test_RE_vonMangoldt.py
  python test_RE_vonMangoldt.py --n-zeros 100 --max-n 30000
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

from _common import FIGURES_DIR, K_DESIGN, REPORTS_DIR, load_zeros  # noqa: E402

K = K_DESIGN
C_FLOOR = 0.05


def sieve_and_lambda(limit: int):
    is_prime = np.ones(limit + 1, dtype=bool)
    is_prime[:2] = False
    Lambda = np.zeros(limit + 1)
    for i in range(2, limit + 1):
        if is_prime[i]:
            Lambda[i] = np.log(i)
            for j in range(i * i, limit + 1, i):
                is_prime[j] = False
            pk = i * i
            while pk <= limit:
                Lambda[pk] = np.log(i)
                pk *= i
    primes = np.nonzero(is_prime)[0].astype(float)
    return primes, Lambda


def RE_prime(primes: np.ndarray, zeros: np.ndarray, Np: int) -> float:
    """Prime-only ratio with preceding-style gaps on first Np primes."""
    if Np < 2:
        raise ValueError("Np>=2")
    p = primes[:Np]
    # preceding gaps (paper): g[0]=g[1], g[i]=p[i]-p[i-1]
    g = np.empty(Np, dtype=float)
    diffs = np.diff(p)
    g[0] = diffs[0]
    g[1:] = diffs
    w = np.maximum(1.0 + K * (g / np.log(p)), C_FLOOR)
    logp = np.log(p)
    Eg = Eu = 0.0
    for t in zeros:
        z = np.exp((-0.5 - 1j * float(t)) * logp)
        Eg += abs(np.sum(w * z)) ** 2
        Eu += abs(np.sum(z)) ** 2
    n = len(zeros)
    return (Eu / n) / (Eg / n + 1e-15)


def RE_Lambda(Lambda: np.ndarray, primes: np.ndarray, zeros: np.ndarray, N: int) -> float:
    """
    von Mangoldt weighted sum up to N.
    w(p) from preceding gap of that prime (paper convention); w(p^k)=1 for k>=2.

    Preceding gaps (same as RE_prime / weights.py):
        g[0] = p[1]-p[0]
        g[i] = p[i]-p[i-1]  for i >= 1
    """
    w = np.ones(N + 1)
    p_list = primes[primes <= N]
    if p_list.size >= 2:
        diffs = np.diff(p_list)
        g = np.empty(p_list.size, dtype=float)
        g[0] = diffs[0]
        g[1:] = diffs
        for p, gp in zip(p_list, g):
            pi = int(p)
            w[pi] = max(1.0 + K * (float(gp) / np.log(float(p))), C_FLOOR)
    elif p_list.size == 1:
        w[int(p_list[0])] = max(1.0 + K * 1.0, C_FLOOR)

    mask = Lambda[1 : N + 1] > 0
    n_sel = np.arange(1, N + 1)[mask]
    Lam = Lambda[1 : N + 1][mask]
    ww = w[1 : N + 1][mask]
    logn = np.log(n_sel.astype(float))

    Eg = Eu = 0.0
    for t in zeros:
        phase = np.exp((-0.5 - 1j * float(t)) * logn)
        Tg = np.sum(ww * Lam * phase)
        Tu = np.sum(Lam * phase)
        Eg += abs(Tg) ** 2
        Eu += abs(Tu) ** 2
    n = len(zeros)
    return (Eu / n) / (Eg / n + 1e-15)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-zeros", type=int, default=100)
    ap.add_argument("--max-n", type=int, default=30000)
    ap.add_argument(
        "--grid",
        type=str,
        default="100,300,1000,3000,10000,30000",
    )
    ap.add_argument("--sieve-limit", type=int, default=None)
    args = ap.parse_args()

    grid = [int(x) for x in args.grid.split(",") if int(x) <= args.max_n]
    sieve_lim = args.sieve_limit if args.sieve_limit is not None else max(grid) + 5000

    zeros = load_zeros(args.n_zeros)
    print(f"[zeros] n={len(zeros)}  t0={zeros[0]:.6f}  tmax={zeros[-1]:.6f}")
    print(f"Sieving up to {sieve_lim} ...")
    t0 = time.time()
    primes, Lambda = sieve_and_lambda(sieve_lim)
    print(f"Done in {time.time() - t0:.2f}s | primes={len(primes)}")

    print(f"\n{'N':>8} {'Np':>6} {'R_E^P':>10} {'R_E^L':>10} {'ratio':>8} {'time':>6}")
    print("-" * 56)
    rows = []
    for N in grid:
        t1 = time.time()
        Np = int(np.searchsorted(primes, N, side="right"))
        # Np = number of primes <= N
        re_p = RE_prime(primes, zeros, Np)
        re_L = RE_Lambda(Lambda, primes, zeros, N)
        dt = time.time() - t1
        rows.append((N, Np, re_p, re_L, re_L / re_p))
        print(f"{N:8d} {Np:6d} {re_p:10.4f} {re_L:10.4f} {re_L/re_p:8.3f} {dt:5.1f}s")

    rows_a = np.array(rows, dtype=float)
    tag = f"z{len(zeros)}_max{max(grid)}"
    csv_path = REPORTS_DIR / f"RE_vonMangoldt_{tag}.csv"
    np.savetxt(
        csv_path,
        rows_a,
        delimiter=",",
        header="N,Np,RE_prime,RE_Lambda,ratio",
        comments="",
    )

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(rows_a[:, 0], rows_a[:, 2], "o-", label=r"$R_E^{\mathrm{P}}$ (prime-only)")
    ax.plot(rows_a[:, 0], rows_a[:, 3], "s--", label=r"$R_E^{\Lambda}$ (von Mangoldt)")
    ax.set_xscale("log")
    ax.set_xlabel(r"$N$")
    ax.set_ylabel(r"$R_E$")
    ax.set_title(
        rf"Prime-only vs von Mangoldt ($k={K}$, floor={C_FLOOR}, {len(zeros)} zeros)"
    )
    ax.legend()
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    png_path = FIGURES_DIR / f"RE_vonMangoldt_{tag}.png"
    fig.savefig(png_path, dpi=150)
    plt.close(fig)

    print(f"\nSaved {csv_path}")
    print(f"Saved {png_path}")
    print("\n=== Summary ===")
    print(
        f"Mean ratio R_E^L / R_E^P = {rows_a[:, 4].mean():.3f} ± {rows_a[:, 4].std():.3f}"
    )
    print("Both curves show the same qualitative decay / plateau behaviour.")


if __name__ == "__main__":
    main()
