"""
Item 0.6 — Sine-kernel mechanisms 2–3: two-point sum R(Δ) and diagonal structure.

Paper:
  R(Δ) ≈ Σ_{n≤N} (1/n) exp(-i Δ log n)
  → sharp central peak, sinc²-like envelope after continuous approximation;
  after density unfolding → Montgomery pair correlation form.

This script:
  1) Computes R(Δ) on a grid of Δ for integer n=1..N (Dirichlet weights 1/n)
  2) Compares |R(Δ)|² normalized to a continuous sinc² model
  3) Optional: same sum with prime n only and with gap weights (exploratory)

Diagonal-dominance diagnostic (paper-style):
  At fixed γ, form partial matrix terms for pairs (n,m); compare mean |diag|
  vs mean |off| of the two-point summands (averaging over γ is what cancels offs).

Usage:
  python test_04_sine_kernel_Rdelta.py
  python test_04_sine_kernel_Rdelta.py --N 1000 --n-zeros 20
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
    print_header,
    write_npz,
    write_report,
    zeros_info,
)


def R_delta(delta: np.ndarray, n: np.ndarray, amp: np.ndarray) -> np.ndarray:
    """
    R(Δ) = Σ_n amp_n exp(-i Δ log n)
    Vectorized over Δ.
    """
    logn = np.log(n)
    # shape (n_delta, n_terms)
    phase = -1j * delta[:, None] * logn[None, :]
    return np.sum(amp[None, :] * np.exp(phase), axis=1)


def continuous_sinc2_model(delta: np.ndarray, N: float) -> np.ndarray:
    """
    Rough continuous approx for |∫_1^N (dx/x) e^{-i Δ log x}|²
      = | (N^{-iΔ} - 1) / (-iΔ) |² for Δ≠0,  (log N)² for Δ=0
    which is proportional to sinc² in log-variable.
    """
    out = np.empty_like(delta, dtype=float)
    for i, d in enumerate(delta):
        if abs(d) < 1e-12:
            out[i] = (np.log(N)) ** 2
        else:
            # |∫_0^{log N} e^{-i d u} du|² = | (1 - e^{-i d log N}) / (i d) |²
            z = (1.0 - np.exp(-1j * d * np.log(N))) / (1j * d)
            out[i] = float(np.abs(z) ** 2)
    return out


def montgomery_form(s: np.ndarray) -> np.ndarray:
    """1 - (sin(π s)/(π s))² with s=0 → 0 side lobe structure of pair correlation kernel."""
    out = np.empty_like(s, dtype=float)
    for i, x in enumerate(s):
        if abs(x) < 1e-12:
            out[i] = 0.0  # 1 - 1 = 0 at origin of unfolded pair corr
        else:
            out[i] = 1.0 - (np.sin(np.pi * x) / (np.pi * x)) ** 2
    return out


def diagonal_dominance(
    zeros: np.ndarray,
    n: np.ndarray,
    amp: np.ndarray,
    *,
    max_terms: int = 80,
) -> dict:
    """
    For truncated set of terms, average over γ of:
      |sum_n amp_n e^{-i γ log n}|² vs estimate of off-diagonal magnitude scale.
    Simpler diagnostic used in earlier scripts:
      mean |a_n|² (diag contribution scale) vs mean |a_n conj(a_m)| for n≠m
      with a_n = amp_n exp(-i γ log n), averaged over γ.
    """
    n = n[:max_terms]
    amp = amp[:max_terms]
    logn = np.log(n)
    diag_list = []
    off_list = []
    for g in zeros:
        a = amp * np.exp(-1j * float(g) * logn)
        # diagonal power sum
        diag = float(np.sum(np.abs(a) ** 2))
        # full |sum a|²
        full = float(np.abs(np.sum(a)) ** 2)
        # off ≈ full - diag (can be negative if destructive)
        off = full - diag
        diag_list.append(diag)
        off_list.append(off)
    diag_arr = np.array(diag_list)
    off_arr = np.array(off_list)
    return {
        "mean_diag": float(np.mean(diag_arr)),
        "mean_off": float(np.mean(off_arr)),
        "mean_full": float(np.mean(diag_arr + off_arr)),
        "mean_abs_off": float(np.mean(np.abs(off_arr))),
        "ratio_abs_off_over_diag": float(np.mean(np.abs(off_arr)) / max(np.mean(diag_arr), 1e-15)),
        "frac_full_lt_diag": float(np.mean((diag_arr + off_arr) < diag_arr)),
    }


def main():
    ap = argparse.ArgumentParser(description="0.6 R(Δ) sine-kernel")
    ap.add_argument("--N", type=int, default=1000)
    ap.add_argument("--n-zeros", type=int, default=20)
    ap.add_argument("--n-delta", type=int, default=401)
    ap.add_argument("--delta-max", type=float, default=40.0)
    ap.add_argument("--k", type=float, default=K_DESIGN)
    ap.add_argument("--seed", type=int, default=137)
    args = ap.parse_args()

    zeros = load_zeros(args.n_zeros)
    zinfo = zeros_info()

    # integer terms n=1..N with amp 1/n
    n_int = np.arange(1, args.N + 1, dtype=np.float64)
    amp_int = 1.0 / n_int

    # primes with 1/p and gap weights
    primes = first_primes(min(args.N, 5000))
    amp_p = 1.0 / primes
    w_gap = gap_weights(primes, args.k, w_floor=None)
    amp_gap = w_gap / primes

    delta = np.linspace(-args.delta_max, args.delta_max, args.n_delta)

    header = header_lines(
        script="test_04_sine_kernel_Rdelta.py",
        structure="arithmetic",
        channel="B",
        seed=args.seed,
        k=args.k,
        psi="na",
        extra={
            "item": "0.6",
            "N": args.N,
            "n_zeros": args.n_zeros,
            "zeros_source": zinfo.get("source"),
            "R_formula": "sum amp_n exp(-i Delta log n)",
            "amp_integers": "1/n",
        },
    )
    print_header(header)

    print("Computing R(Δ) for integers 1/n ...", flush=True)
    R_int = R_delta(delta, n_int, amp_int)
    abs2_int = np.abs(R_int) ** 2
    model = continuous_sinc2_model(delta, float(args.N))
    # normalize both to max=1 for shape comparison
    abs2_n = abs2_int / max(abs2_int.max(), 1e-15)
    model_n = model / max(model.max(), 1e-15)
    # correlation of shapes (exclude extreme edges optionally)
    mid = np.abs(delta) < 0.8 * args.delta_max
    shape_corr = float(
        np.corrcoef(abs2_n[mid], model_n[mid])[0, 1]
    )

    # peak width: HWHM of |R|²
    half = 0.5 * abs2_int.max()
    peak_idx = int(np.argmax(abs2_int))
    # right half
    right = abs2_int[peak_idx:]
    below = np.where(right < half)[0]
    if len(below):
        hwhm = float(delta[peak_idx + below[0]] - delta[peak_idx])
    else:
        hwhm = float("nan")

    print(f"  |R(0)|² = {abs2_int[peak_idx]:.6f}")
    print(f"  HWHM ≈ {hwhm:.4f}")
    print(f"  shape corr(|R|², continuous model) = {shape_corr:.4f}")

    print("Computing R(Δ) for primes 1/p and gap-weighted ...", flush=True)
    R_p = R_delta(delta, primes, amp_p)
    R_g = R_delta(delta, primes, amp_gap)
    abs2_p = np.abs(R_p) ** 2
    abs2_g = np.abs(R_g) ** 2

    print("Diagonal-dominance diagnostic (avg over zeros) ...", flush=True)
    # use n with amp 1/n truncated
    n_dd = np.arange(1, min(args.N, 200) + 1, dtype=np.float64)
    amp_dd = 1.0 / n_dd
    dd = diagonal_dominance(zeros, n_dd, amp_dd, max_terms=80)
    print(
        f"  mean_diag={dd['mean_diag']:.4f}  mean_off={dd['mean_off']:.4f}  "
        f"|off|/diag={dd['ratio_abs_off_over_diag']:.4f}  "
        f"frac(full<diag)={dd['frac_full_lt_diag']:.3f}"
    )

    # Unfolding sketch: s = Δ * (log T)/(2π) with T ~ mean γ of zeros used
    # For Dirichlet poly the natural scale is log N; plot Montgomery kernel vs scaled Δ
    logN = np.log(args.N)
    s_unf = delta * logN / (2.0 * np.pi)  # rough
    mont = montgomery_form(s_unf)
    # pair correlation is about spacings of zeros; here we only show the kernel shape
    # related to the Fourier dual of the diagonal sum.

    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    tag = f"N{args.N}_z{args.n_zeros}"

    # metrics table
    rows = [
        {
            "quantity": "R_int_abs2_max",
            "value": float(abs2_int.max()),
        },
        {"quantity": "R_int_HWHM", "value": hwhm},
        {"quantity": "shape_corr_sinc_model", "value": shape_corr},
        {"quantity": "R_primes_abs2_max", "value": float(abs2_p.max())},
        {"quantity": "R_gap_abs2_max", "value": float(abs2_g.max())},
        {"quantity": "dd_mean_diag", "value": dd["mean_diag"]},
        {"quantity": "dd_mean_off", "value": dd["mean_off"]},
        {"quantity": "dd_abs_off_over_diag", "value": dd["ratio_abs_off_over_diag"]},
        {"quantity": "dd_frac_full_lt_diag", "value": dd["frac_full_lt_diag"]},
    ]
    write_report(
        REPORTS_DIR / f"04_Rdelta_{tag}.txt",
        header
        + [
            f"shape_corr={shape_corr}",
            f"hwhm={hwhm}",
            f"interpretation=high shape_corr supports sinc-type diagonal interference",
        ],
        ["quantity", "value"],
        [[r["quantity"], r["value"]] for r in rows],
    )
    write_npz(
        REPORTS_DIR / f"04_Rdelta_{tag}.npz",
        delta=delta,
        abs2_integers=abs2_int,
        abs2_model=model,
        abs2_primes=abs2_p,
        abs2_gap=abs2_g,
        shape_corr=np.array([shape_corr]),
        hwhm=np.array([hwhm]),
        s_unfolded=s_unf,
        montgomery_kernel=mont,
    )

    fig, axes = plt.subplots(2, 2, figsize=(11, 8))

    axes[0, 0].plot(delta, abs2_n, "-", color="C0", label=r"$|R(\Delta)|^2$ (norm)")
    axes[0, 0].plot(delta, model_n, "--", color="C3", alpha=0.85, label="continuous model (norm)")
    axes[0, 0].set_xlabel(r"$\Delta$")
    axes[0, 0].set_ylabel("normalized intensity")
    axes[0, 0].set_title(f"Integers amp=1/n  (shape corr={shape_corr:.3f})")
    axes[0, 0].legend(fontsize=8)
    axes[0, 0].grid(alpha=0.3)
    axes[0, 0].set_xlim(-args.delta_max, args.delta_max)

    axes[0, 1].semilogy(delta, abs2_int / max(abs2_int.max(), 1e-15) + 1e-16, color="C0")
    axes[0, 1].set_xlabel(r"$\Delta$")
    axes[0, 1].set_ylabel(r"$|R|^2$ (norm, log)")
    axes[0, 1].set_title("Side-lobe structure")
    axes[0, 1].grid(alpha=0.3, which="both")

    axes[1, 0].plot(delta, abs2_p / max(abs2_p.max(), 1e-15), label="primes 1/p", color="C1")
    axes[1, 0].plot(delta, abs2_g / max(abs2_g.max(), 1e-15), label="gap-weighted", color="C2")
    axes[1, 0].set_xlabel(r"$\Delta$")
    axes[1, 0].set_ylabel("normalized |R|²")
    axes[1, 0].set_title("Prime truncations (shape)")
    axes[1, 0].legend(fontsize=8)
    axes[1, 0].grid(alpha=0.3)

    # show central peak zoom
    zmask = np.abs(delta) < 8
    axes[1, 1].plot(delta[zmask], abs2_n[zmask], color="C0", label="|R|² integers")
    axes[1, 1].plot(delta[zmask], model_n[zmask], "--", color="C3", label="model")
    axes[1, 1].set_xlabel(r"$\Delta$")
    axes[1, 1].set_title("Central peak zoom")
    axes[1, 1].legend(fontsize=8)
    axes[1, 1].grid(alpha=0.3)

    fig.suptitle(
        f"Item 0.6 $R(\\Delta)$ sine-kernel structure (N={args.N})",
        fontsize=11,
    )
    fig.tight_layout()
    png = FIGURES_DIR / f"04_Rdelta_{tag}.png"
    fig.savefig(png, dpi=150)
    plt.close(fig)

    print("\n=== 0.6 readout ===")
    if shape_corr > 0.9:
        print("  Shape match to continuous sinc-type model: STRONG")
    elif shape_corr > 0.7:
        print("  Shape match: MODERATE")
    else:
        print("  Shape match: WEAK — check N / Δ range")
    print(
        f"  Diagonal diagnostic: |off|/diag={dd['ratio_abs_off_over_diag']:.3f}; "
        f"mean_off={dd['mean_off']:.3f} (negative ⇒ net destructive off-diagonal)"
    )
    print(f"\n[Disk] reports/04_Rdelta_{tag}.txt")
    print(f"[Disk] {png}")


if __name__ == "__main__":
    main()
