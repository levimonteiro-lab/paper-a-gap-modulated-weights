"""
Item 0.2 — Critical-line diagnostics of E = |T(s)|^2.

Protocol (matches paper Section critical-line diagnostics):
  - T(s) = sum_p w_p p^{-s}  (Dirichlet polynomial; no operator claim)
  - Probe heights t = first N_zeros imaginary parts of zeta zeros
  - Analysis window σ ∈ [σ_lo, σ_hi] = [0.30, 0.80]
  - NO global argmin over wide σ
  - Metrics at σ = 1/2 and averages inside the window

Schemes:
  gap (k = K_DESIGN)     — true prime gaps
  uniform                — w_p = 1
  logarithmic            — w ∝ 1/log p, renormalized to mean 1 (fair budget)
  log-raw                — w = 1/log p, no renorm (legacy scale)
  random-gap             — same k, primes fixed; true gaps SHUFFLED (fair null)

Default n_primes=500 (fast). For paper-scale absolutes try 2000–10000;
Uniform/Gap *ratios* are the robust claim (E ~2.5–4×, |grad| ~2.2–2.7×).

Usage:
  python test_02_critical_line.py
  python test_02_critical_line.py --n-primes 10000 --n-zeros 10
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
    log_weights,
    print_header,
    random_gap_weights,
    uniform_weights,
    write_npz,
    write_report,
    zeros_info,
)


# ---------------------------------------------------------------------------
# Dirichlet polynomial and derivatives
# ---------------------------------------------------------------------------
def dirichlet_T(sigma: float, t: float, primes: np.ndarray, w: np.ndarray) -> complex:
    """T(σ+it) = Σ w_p p^{-σ-it}."""
    # p^{-s} = exp((-σ - i t) log p)
    logp = np.log(primes)
    phase = (-sigma - 1j * t) * logp
    return complex(np.sum(w * np.exp(phase)))


def energy_and_derivs(
    sigma: float,
    t: float,
    primes: np.ndarray,
    w: np.ndarray,
) -> dict:
    """
    E, ∂_σ E, ∂_t E, Hess_σσ E at (σ, t) via analytic derivatives.
    """
    logp = np.log(primes)
    z = np.exp((-sigma - 1j * t) * logp)  # p^{-s}
    T = complex(np.sum(w * z))
    T_s = complex(np.sum(w * (-logp) * z))           # ∂T/∂σ
    T_ss = complex(np.sum(w * (logp**2) * z))        # ∂²T/∂σ²
    T_t = complex(np.sum(w * (-1j * logp) * z))      # ∂T/∂t

    E = float(np.abs(T) ** 2)
    dE_ds = 2.0 * float(np.real(np.conj(T) * T_s))
    dE_dt = 2.0 * float(np.real(np.conj(T) * T_t))
    # ∂²E/∂σ² = 2|T_σ|² + 2 Re(conj(T) T_σσ)
    hess = 2.0 * float(np.abs(T_s) ** 2) + 2.0 * float(np.real(np.conj(T) * T_ss))
    grad_norm = float(np.hypot(dE_ds, dE_dt))
    return {
        "E": E,
        "dE_ds": dE_ds,
        "dE_dt": dE_dt,
        "hess": hess,
        "grad_norm": grad_norm,
        "T": T,
    }


def window_metrics(
    t: float,
    primes: np.ndarray,
    w: np.ndarray,
    *,
    sigma_lo: float = 0.30,
    sigma_hi: float = 0.80,
    n_sigma: int = 51,
) -> dict:
    """Metrics for one height t."""
    sigmas = np.linspace(sigma_lo, sigma_hi, n_sigma)
    Es = np.empty(n_sigma)
    grads = np.empty(n_sigma)
    for i, s in enumerate(sigmas):
        m = energy_and_derivs(float(s), t, primes, w)
        Es[i] = m["E"]
        grads[i] = m["grad_norm"]

    at_half = energy_and_derivs(0.5, t, primes, w)
    # σ* = argmin E inside window (grid)
    i_min = int(np.argmin(Es))
    sigma_star = float(sigmas[i_min])

    return {
        "E_half": at_half["E"],
        "dE_ds_half": at_half["dE_ds"],
        "hess_half": at_half["hess"],
        "grad_half": at_half["grad_norm"],
        "mean_grad_window": float(np.mean(grads)),
        "mean_E_window": float(np.mean(Es)),
        "sigma_star": sigma_star,
        "E_min_window": float(Es[i_min]),
        "sigmas": sigmas,
        "Es": Es,
    }


def scheme_weights(
    name: str,
    primes: np.ndarray,
    *,
    k: float,
    seed: int,
) -> np.ndarray:
    name = name.lower().replace("_", "-")
    if name == "gap":
        return gap_weights(primes, k, w_floor=None)
    if name == "uniform":
        return uniform_weights(primes)
    if name in ("logarithmic", "log-mean1"):
        # Control: w ∝ 1/log p, renormalized to mean 1 (fair amplitude budget)
        return log_weights(primes)
    if name in ("log-raw", "logarithmic-raw"):
        # Control: w = 1/log p with NO renormalization
        return 1.0 / np.log(np.asarray(primes, dtype=np.float64))
    if name in ("random", "random-gap"):
        # Fair null: shuffle true gaps onto the same primes; same k
        return random_gap_weights(primes, k, seed=seed, w_floor=None, mode="shuffle")
    raise ValueError(f"unknown scheme: {name}")


def aggregate_scheme(
    name: str,
    primes: np.ndarray,
    zeros: np.ndarray,
    *,
    k: float,
    seed: int,
    sigma_lo: float,
    sigma_hi: float,
    n_sigma: int,
) -> dict:
    w = scheme_weights(name, primes, k=k, seed=seed)
    per_t = []
    for t in zeros:
        per_t.append(
            window_metrics(
                float(t),
                primes,
                w,
                sigma_lo=sigma_lo,
                sigma_hi=sigma_hi,
                n_sigma=n_sigma,
            )
        )

    def col(key: str) -> np.ndarray:
        return np.array([m[key] for m in per_t], dtype=float)

    E_half = col("E_half")
    dE = col("dE_ds_half")
    hess = col("hess_half")
    mean_grad = col("mean_grad_window")
    sig_star = col("sigma_star")

    return {
        "scheme": name,
        "k": float(k) if name in ("gap", "random", "random-gap", "random_gap") else float("nan"),
        "n_primes": int(primes.size),
        "n_zeros": int(zeros.size),
        "mean_E_half": float(np.mean(E_half)),
        "std_E_half": float(np.std(E_half)),
        "mean_dE_ds": float(np.mean(dE)),
        "mean_hess": float(np.mean(hess)),
        "std_hess": float(np.std(hess)),
        "mean_grad_window": float(np.mean(mean_grad)),
        "mean_sigma_star": float(np.mean(sig_star)),
        "frac_sigma_star_at_hi": float(np.mean(np.isclose(sig_star, sigma_hi, atol=1.5 * (sigma_hi - sigma_lo) / max(n_sigma - 1, 1)))),
        "E_half_all": E_half,
        "sigma_star_all": sig_star,
        "per_t": per_t,
        "weights_mean": float(np.mean(w)),
    }


def main():
    ap = argparse.ArgumentParser(description="0.2 critical-line E=|T|^2")
    ap.add_argument("--n-primes", type=int, default=500)
    ap.add_argument("--n-zeros", type=int, default=10)
    ap.add_argument("--k", type=float, default=K_DESIGN)
    ap.add_argument("--seed", type=int, default=137)
    ap.add_argument("--sigma-lo", type=float, default=0.30)
    ap.add_argument("--sigma-hi", type=float, default=0.80)
    ap.add_argument("--n-sigma", type=int, default=51)
    args = ap.parse_args()

    primes = first_primes(args.n_primes)
    zeros = load_zeros(args.n_zeros)
    zinfo = zeros_info()

    schemes = ["gap", "uniform", "logarithmic", "log-raw", "random-gap"]
    results = []
    for name in schemes:
        print(f">>> scheme={name} ...")
        results.append(
            aggregate_scheme(
                name,
                primes,
                zeros,
                k=args.k,
                seed=args.seed,
                sigma_lo=args.sigma_lo,
                sigma_hi=args.sigma_hi,
                n_sigma=args.n_sigma,
            )
        )

    header = header_lines(
        script="test_02_critical_line.py",
        structure="arithmetic",
        channel="P",
        seed=args.seed,
        k=args.k,
        psi="na",
        extra={
            "item": "0.2",
            "n_primes": args.n_primes,
            "n_zeros": args.n_zeros,
            "zeros_source": zinfo.get("source"),
            "sigma_window": f"[{args.sigma_lo},{args.sigma_hi}]",
            "n_sigma": args.n_sigma,
            "w_floor": "None",
            "note": "analytic_derivs;window_argmin_only;no_global_argmin",
        },
    )
    print_header(header)

    print(
        f"{'scheme':<14}  {'<E(1/2)>':>14}  {'stdE':>10}  {'<dE/ds>':>10}  "
        f"{'<Hess>':>12}  {'mean|grad|':>12}  {'<s*>':>8}  {'<w>':>8}"
    )
    for r in results:
        print(
            f"{r['scheme']:<14}  {r['mean_E_half']:8.4f}±{r['std_E_half']:<5.2f}  "
            f"{r['mean_dE_ds']:10.3f}  {r['mean_hess']:8.1f}±{r['std_hess']:<6.1f}  "
            f"{r['mean_grad_window']:12.3f}  {r['mean_sigma_star']:8.3f}  {r['weights_mean']:8.4f}"
        )

    # ratios gap vs uniform
    gap = next(r for r in results if r["scheme"] == "gap")
    uni = next(r for r in results if r["scheme"] == "uniform")
    ratio_E = uni["mean_E_half"] / max(gap["mean_E_half"], 1e-15)
    ratio_g = uni["mean_grad_window"] / max(gap["mean_grad_window"], 1e-15)
    print(f"\nUniform/Gap  <E(1/2)> ratio = {ratio_E:.3f}")
    print(f"Uniform/Gap  mean|grad| ratio = {ratio_g:.3f}")
    print(
        f"Note: <σ*> often sits at window edge ({args.sigma_hi}) — "
        "not a claim of local min at σ=1/2."
    )

    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    tag = f"n{args.n_primes}_z{args.n_zeros}"

    cols = [
        "scheme",
        "k",
        "n_primes",
        "n_zeros",
        "mean_E_half",
        "std_E_half",
        "mean_dE_ds",
        "mean_hess",
        "std_hess",
        "mean_grad_window",
        "mean_sigma_star",
        "frac_sigma_star_at_hi",
        "weights_mean",
    ]
    rows = [[r[c] for c in cols] for r in results]
    txt = REPORTS_DIR / f"02_critical_line_{tag}.txt"
    write_report(
        txt,
        header,
        cols,
        rows,
        comment=f"ratio_E_uniform_over_gap={ratio_E:.6f}; ratio_grad_uniform_over_gap={ratio_g:.6f}",
    )

    # npz with per-zero E for gap/uniform
    write_npz(
        REPORTS_DIR / f"02_critical_line_{tag}.npz",
        schemes=np.array([r["scheme"] for r in results]),
        mean_E_half=np.array([r["mean_E_half"] for r in results]),
        std_E_half=np.array([r["std_E_half"] for r in results]),
        mean_dE_ds=np.array([r["mean_dE_ds"] for r in results]),
        mean_hess=np.array([r["mean_hess"] for r in results]),
        mean_grad_window=np.array([r["mean_grad_window"] for r in results]),
        mean_sigma_star=np.array([r["mean_sigma_star"] for r in results]),
        zeros=zeros,
        gap_E_half=gap["E_half_all"],
        uniform_E_half=uni["E_half_all"],
        ratio_E_uniform_over_gap=np.array([ratio_E]),
        ratio_grad_uniform_over_gap=np.array([ratio_g]),
    )

    # plot E(σ) for first zero, gap vs uniform
    t0 = float(zeros[0])
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    for name, color in [("gap", "C0"), ("uniform", "C1"), ("logarithmic", "C2")]:
        r = next(x for x in results if x["scheme"] == name)
        m0 = r["per_t"][0]
        axes[0].plot(m0["sigmas"], m0["Es"], "-", color=color, label=name)
    axes[0].axvline(0.5, color="k", ls="--", alpha=0.5)
    axes[0].set_xlabel(r"$\sigma$")
    axes[0].set_ylabel(r"$E(\sigma,t)$")
    axes[0].set_title(rf"$E(\sigma)$ at first zero $t={t0:.3f}$")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)

    names = [r["scheme"] for r in results]
    means = [r["mean_E_half"] for r in results]
    stds = [r["std_E_half"] for r in results]
    x = np.arange(len(names))
    axes[1].bar(x, means, yerr=stds, color=["C0", "C1", "C2", "C3"][: len(names)], alpha=0.85, capsize=4)
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(names, rotation=15)
    axes[1].set_ylabel(r"$\langle E(1/2)\rangle$")
    axes[1].set_title(f"Mean energy at σ=1/2 ({args.n_zeros} zeros)")
    axes[1].grid(alpha=0.3, axis="y")

    fig.suptitle(
        f"Item 0.2 critical-line (N_p={args.n_primes}, N_z={args.n_zeros}, k={args.k})",
        fontsize=11,
    )
    fig.tight_layout()
    png = FIGURES_DIR / f"02_critical_line_{tag}.png"
    fig.savefig(png, dpi=150)
    plt.close(fig)

    print(f"\n[Disk] {txt}")
    print(f"[Disk] {png}")


if __name__ == "__main__":
    main()
