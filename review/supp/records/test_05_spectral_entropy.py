"""
Item 0.7 — Spectral entropy of the interference density.

Paper:
  P(γ) = |T(1/2+iγ)|² / ∫ |T|² dγ
  H = -∫ P log P dγ

Discrete protocol (reproducible):
  Sample γ on a grid (or first M zeros as probe points).
  P_i ∝ |T(1/2+iγ_i)|², normalized Σ P_i = 1
  H = -Σ P_i log P_i   (natural log; also report H/log(n) normalized)

Schemes compared:
  uniform primes (w=1)
  gap primes (k=-0.5)
  integers amp 1/n^{1/2}   (Dirichlet poly baseline)
  Möbius amp μ(n)/n^{1/2}
  random complex amps (null: max-ish entropy)

Usage:
  python test_05_spectral_entropy.py
  python test_05_spectral_entropy.py --n-primes 500 --n-gamma 200
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from _common import (  # noqa: E402
    FIGURES_DIR,
    K_DESIGN,
    REPORTS_DIR,
    first_primes,
    gap_weights,
    header_lines,
    load_zeros,
    mobius_mu_upto,
    print_header,
    write_npz,
    write_report,
    zeros_info,
)
from test_02_critical_line import dirichlet_T  # noqa: E402


def shannon_H(P: np.ndarray) -> float:
    P = np.asarray(P, dtype=float)
    P = P[P > 0]
    return float(-np.sum(P * np.log(P)))


def energy_on_grid(
    gamma: np.ndarray,
    n: np.ndarray,
    amp: np.ndarray,
) -> np.ndarray:
    """|T(1/2+iγ)|² for each γ; T = Σ amp_n n^{-1/2 - iγ} = Σ amp_n exp((-1/2 - iγ) log n)."""
    # reuse dirichlet_T with primes->n and w->amp * n^{0}? 
    # dirichlet_T: sum w * p^{-σ-it} = sum w exp((-σ-it)log p)
    # we want amp * n^{-1/2 - iγ} so w = amp works if amp already includes factors... 
    # For primes: amp = w_p, n=p → T = sum w p^{-1/2-iγ} OK
    # For integers with 1/sqrt(n): amp = n^{-0}? Wait n^{-1/2} = pass w=1, but dirichlet uses p^{-s}
    # w_eff = amp where T = sum w * n^{-s}, s=1/2+iγ → for unit weights w=1
    E = np.empty(len(gamma), dtype=float)
    for i, g in enumerate(gamma):
        E[i] = abs(dirichlet_T(0.5, float(g), n, amp)) ** 2
    return E


def H_from_E(E: np.ndarray) -> dict:
    S = float(np.sum(E))
    if S <= 0:
        return {"H": float("nan"), "H_norm": float("nan"), "P_max": float("nan"), "eff_support": 0.0}
    P = E / S
    H = shannon_H(P)
    # max entropy for M bins = log(M)
    H_max = float(np.log(len(P)))
    # effective support exp(H)
    return {
        "H": H,
        "H_norm": H / max(H_max, 1e-15),
        "H_max": H_max,
        "P_max": float(np.max(P)),
        "eff_support": float(np.exp(H)),
        "mean_E": float(np.mean(E)),
        "sum_E": S,
    }


def main():
    ap = argparse.ArgumentParser(description="0.7 spectral entropy")
    ap.add_argument("--n-primes", type=int, default=500)
    ap.add_argument("--n-int", type=int, default=1000, help="integer truncation for 1/sqrt(n) and μ")
    ap.add_argument("--n-gamma", type=int, default=200, help="number of γ sample points")
    ap.add_argument("--gamma-mode", choices=["zeros", "grid"], default="zeros")
    ap.add_argument("--k", type=float, default=K_DESIGN)
    ap.add_argument("--seed", type=int, default=137)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)

    if args.gamma_mode == "zeros":
        # use first n_gamma zeros as sample points
        gamma = load_zeros(args.n_gamma)
        gmode = f"first_{args.n_gamma}_zeros"
    else:
        # uniform grid in imag covering first ~n_gamma zeros range
        z = load_zeros(min(args.n_gamma, 200))
        gamma = np.linspace(float(z[0]), float(z[-1]), args.n_gamma)
        gmode = f"grid_{args.n_gamma}_from_zeros_range"
    zinfo = zeros_info()

    primes = first_primes(args.n_primes)
    w_uni = np.ones_like(primes)
    w_gap = gap_weights(primes, args.k, w_floor=None)

    n_int = np.arange(1, args.n_int + 1, dtype=np.float64)
    amp_int = n_int ** (-0.0)  # weights; dirichlet multiplies n^{-s}
    # T = sum n^{-s} with s=1/2+iγ → amp_w = 1
    w_int = np.ones_like(n_int)

    mu = mobius_mu_upto(args.n_int)
    w_mu = mu[1:].astype(np.float64)  # μ(n) for n=1..n_int as weights

    # random weights on primes (complex → use random real amp then phase via random w?)
    # |T|² with random ±1 weights
    w_rand = rng.choice([-1.0, 1.0], size=primes.size)

    schemes = [
        ("primes_uniform", primes, w_uni),
        ("primes_gap_k", primes, w_gap),
        ("integers_unit", n_int, w_int),
        ("mobius_mu", n_int, w_mu),
        ("primes_random_pm1", primes, w_rand),
    ]

    header = header_lines(
        script="test_05_spectral_entropy.py",
        structure="arithmetic",
        channel="P+M",
        seed=args.seed,
        k=args.k,
        psi="na",
        extra={
            "item": "0.7",
            "n_primes": args.n_primes,
            "n_int": args.n_int,
            "n_gamma": len(gamma),
            "gamma_mode": gmode,
            "zeros_source": zinfo.get("source"),
            "H_def": "discrete Shannon -sum P log P, P=E/sum E",
        },
    )
    print_header(header)

    rows = []
    E_store = {}
    print(f"{'scheme':<22}  {'H':>10}  {'H/Hmax':>8}  {'eff_sup':>10}  {'P_max':>10}  {'mean_E':>12}")
    for name, n, w in schemes:
        E = energy_on_grid(gamma, n, w)
        met = H_from_E(E)
        E_store[name] = E
        row = {"scheme": name, **met}
        rows.append(row)
        print(
            f"{name:<22}  {met['H']:10.4f}  {met['H_norm']:8.4f}  "
            f"{met['eff_support']:10.2f}  {met['P_max']:10.4f}  {met['mean_E']:12.4e}"
        )

    # ordering check vs paper narrative: gap should lower H vs uniform primes
    H_uni = next(r["H"] for r in rows if r["scheme"] == "primes_uniform")
    H_gap = next(r["H"] for r in rows if r["scheme"] == "primes_gap_k")
    H_rand = next(r["H"] for r in rows if r["scheme"] == "primes_random_pm1")
    H_mu = next(r["H"] for r in rows if r["scheme"] == "mobius_mu")
    print("\n=== 0.7 readout ===")
    print(f"  H_gap - H_uniform = {H_gap - H_uni:+.4f}  (paper: gap lowers H)")
    print(f"  H_random={H_rand:.4f}  H_uniform={H_uni:.4f}  H_gap={H_gap:.4f}  H_mu={H_mu:.4f}")
    order = sorted(rows, key=lambda r: -r["H"])
    print("  order high→low H:", " > ".join(r["scheme"] for r in order))

    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    tag = f"np{args.n_primes}_g{len(gamma)}_{args.gamma_mode}"

    cols = list(rows[0].keys())
    write_report(
        REPORTS_DIR / f"05_spectral_entropy_{tag}.txt",
        header
        + [
            f"H_gap_minus_H_uniform={H_gap - H_uni}",
            f"order_high_to_low=" + ">".join(r["scheme"] for r in order),
        ],
        cols,
        [[r[c] for c in cols] for r in rows],
    )
    write_npz(
        REPORTS_DIR / f"05_spectral_entropy_{tag}.npz",
        gamma=gamma,
        **{f"E_{k}": v for k, v in E_store.items()},
        H=np.array([r["H"] for r in rows]),
        schemes=np.array([r["scheme"] for r in rows]),
    )

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3))
    names = [r["scheme"] for r in rows]
    Hs = [r["H"] for r in rows]
    x = np.arange(len(names))
    axes[0].bar(x, Hs, color=["C0", "C1", "C2", "C3", "C4"][: len(names)], alpha=0.85)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(names, rotation=20, ha="right", fontsize=8)
    axes[0].set_ylabel(r"$\mathcal{H}=-\sum P\log P$")
    axes[0].set_title("Spectral entropy by scheme")
    axes[0].grid(alpha=0.3, axis="y")

    # plot P for gap vs uniform
    for name, color in (("primes_uniform", "C0"), ("primes_gap_k", "C1"), ("primes_random_pm1", "C3")):
        E = E_store[name]
        P = E / max(E.sum(), 1e-15)
        axes[1].plot(gamma, P, "-", color=color, alpha=0.8, label=name)
    axes[1].set_xlabel(r"$\gamma$")
    axes[1].set_ylabel(r"$P(\gamma)$")
    axes[1].set_title("Normalized interference density")
    axes[1].legend(fontsize=7)
    axes[1].grid(alpha=0.3)

    fig.suptitle(f"Item 0.7 spectral entropy ({gmode})", fontsize=11)
    fig.tight_layout()
    png = FIGURES_DIR / f"05_spectral_entropy_{tag}.png"
    fig.savefig(png, dpi=150)
    plt.close(fig)

    print(f"\n[Disk] reports/05_spectral_entropy_{tag}.txt")
    print(f"[Disk] {png}")


if __name__ == "__main__":
    main()
