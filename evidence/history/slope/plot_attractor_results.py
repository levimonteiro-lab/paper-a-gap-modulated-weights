#!/usr/bin/env python3
"""
Plotting script for the spectral-slope attractor test
=====================================================

Reads:  attractor_test_results.csv
Writes: PNG figures with clear labels in English

Figures produced
----------------
1. fig_a_infinity_vs_kcorr.png
   Mean late-time spectral slope a_infinity versus k_corr.
   Error bars = standard deviation of a_infinity across all initial-condition
   types (measure of robustness / basin width).
   Vertical lines mark the exact golden-ratio values k = ±1/φ.

2. fig_a_infinity_by_IC.png
   a_infinity for every (k_corr, IC) pair — shows whether different
   initial conditions collapse onto the same late-time slope.

3. fig_spread_vs_kcorr.png
   Spread of a_infinity across ICs as a function of k_corr.
   Small spread  => attractor-like (same k leads to same a_infinity).
   Large spread  => residual dependence on the initial-condition basin.

Interpretation reminder
-----------------------
- If a_infinity shifts systematically with k_corr, the gap correlation
  acts as a selection parameter of the spectral attractor.
- If, for fixed k_corr, the spread across ICs is small, a_infinity
  behaves as a macroscopic attractor variable.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import os

# Exact golden-ratio values (must match the simulation script)
PHI = (1.0 + np.sqrt(5.0)) / 2.0
K_GOLD_NEG = -1.0 / PHI   # ≈ -0.6180339887
K_GOLD_POS = +1.0 / PHI   # ≈ +0.6180339887

CSV_NAME = "attractor_test_results.csv"
OUT_DIR = "attractor_plots"

os.makedirs(OUT_DIR, exist_ok=True)


def load_data(path=CSV_NAME):
    if not os.path.isfile(path):
        raise FileNotFoundError(
            f"Could not find '{path}'. Run the attractor test first."
        )
    df = pd.read_csv(path)
    required = {"k_corr", "IC", "a_infinity", "a_infinity_std"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"CSV missing columns: {missing}")
    return df


def summary_by_k(df):
    """Mean and spread of a_infinity across IC types for each k_corr."""
    rows = []
    for k, g in df.groupby("k_corr"):
        vals = g["a_infinity"].values
        rows.append(
            {
                "k_corr": k,
                "a_mean": np.mean(vals),
                "a_std_across_IC": np.std(vals),
                "a_min": np.min(vals),
                "a_max": np.max(vals),
                "n_IC": len(vals),
            }
        )
    return pd.DataFrame(rows).sort_values("k_corr")


def add_golden_lines(ax):
    ax.axvline(
        K_GOLD_NEG,
        color="darkgoldenrod",
        ls="--",
        lw=1.4,
        alpha=0.9,
        label=r"$k=-1/\varphi$",
    )
    ax.axvline(
        K_GOLD_POS,
        color="goldenrod",
        ls="--",
        lw=1.4,
        alpha=0.9,
        label=r"$k=+1/\varphi$",
    )


# =============================================================================
# Figure 1 — a_infinity vs k_corr (selection of the attractor)
# =============================================================================
def plot_a_infinity_vs_kcorr(df, summary):
    fig, ax = plt.subplots(figsize=(9, 5.5))

    ax.errorbar(
        summary["k_corr"],
        summary["a_mean"],
        yerr=summary["a_std_across_IC"],
        fmt="o-",
        color="steelblue",
        ecolor="steelblue",
        elinewidth=1.5,
        capsize=4,
        markersize=7,
        label=r"mean $a_\infty$ across IC types",
    )

    # shade min–max range across ICs
    ax.fill_between(
        summary["k_corr"],
        summary["a_min"],
        summary["a_max"],
        color="steelblue",
        alpha=0.15,
        label="min–max range across ICs",
    )

    add_golden_lines(ax)

    ax.set_xlabel(r"gap-correlation parameter $k_{\mathrm{corr}}$", fontsize=12)
    ax.set_ylabel(r"late-time spectral slope $a_\infty$", fontsize=12)
    ax.set_title(
        r"Spectral attractor $a_\infty$ selected by prime-gap correlation",
        fontsize=13,
    )
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best", fontsize=9)
    ax.invert_yaxis()  # more negative slope at the top (steeper spectrum)

    fig.tight_layout()
    path = os.path.join(OUT_DIR, "fig_a_infinity_vs_kcorr.png")
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# =============================================================================
# Figure 2 — a_infinity for every (k, IC) pair
# =============================================================================
def plot_a_infinity_by_IC(df):
    fig, ax = plt.subplots(figsize=(10, 6))

    ic_list = sorted(df["IC"].unique())
    # stable colour map per IC
    cmap = plt.cm.tab10(np.linspace(0, 1, max(len(ic_list), 10)))
    colors = {ic: cmap[i] for i, ic in enumerate(ic_list)}

    for ic in ic_list:
        sub = df[df["IC"] == ic].sort_values("k_corr")
        ax.plot(
            sub["k_corr"],
            sub["a_infinity"],
            "o-",
            color=colors[ic],
            markersize=5,
            lw=1.2,
            label=ic,
        )

    add_golden_lines(ax)

    ax.set_xlabel(r"gap-correlation parameter $k_{\mathrm{corr}}$", fontsize=12)
    ax.set_ylabel(r"$a_\infty$ (per initial-condition type)", fontsize=12)
    ax.set_title(
        r"Does the same $k_{\mathrm{corr}}$ yield the same $a_\infty$ "
        r"for different ICs?",
        fontsize=13,
    )
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best", fontsize=8, ncol=2, title="Initial condition")
    ax.invert_yaxis()

    fig.tight_layout()
    path = os.path.join(OUT_DIR, "fig_a_infinity_by_IC.png")
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# =============================================================================
# Figure 3 — spread across ICs (robustness of the attractor)
# =============================================================================
def plot_spread_vs_kcorr(summary):
    fig, ax = plt.subplots(figsize=(9, 5))

    ax.bar(
        summary["k_corr"],
        summary["a_std_across_IC"],
        width=0.12,
        color="seagreen",
        alpha=0.85,
        edgecolor="darkgreen",
        label=r"std of $a_\infty$ across IC types",
    )

    add_golden_lines(ax)

    ax.set_xlabel(r"gap-correlation parameter $k_{\mathrm{corr}}$", fontsize=12)
    ax.set_ylabel(r"spread of $a_\infty$ across initial conditions", fontsize=12)
    ax.set_title(
        r"Attractor robustness: small spread $\Rightarrow$ "
        r"same $k$ leads to same $a_\infty$",
        fontsize=13,
    )
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(loc="best", fontsize=9)

    fig.tight_layout()
    path = os.path.join(OUT_DIR, "fig_spread_vs_kcorr.png")
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# =============================================================================
# Optional: early vs late slope (organisation in time)
# =============================================================================
def plot_early_vs_late(df):
    if "a_early" not in df.columns:
        return

    fig, ax = plt.subplots(figsize=(8, 6))

    # one point per (k, IC)
    sc = ax.scatter(
        df["a_early"],
        df["a_infinity"],
        c=df["k_corr"],
        cmap="coolwarm",
        s=40,
        edgecolors="k",
        linewidths=0.4,
        alpha=0.85,
    )
    cbar = fig.colorbar(sc, ax=ax)
    cbar.set_label(r"$k_{\mathrm{corr}}$", fontsize=11)

    # diagonal: no change from early to late
    lims = [
        min(df["a_early"].min(), df["a_infinity"].min()) - 0.2,
        max(df["a_early"].max(), df["a_infinity"].max()) + 0.2,
    ]
    ax.plot(lims, lims, "k--", lw=1, alpha=0.6, label="no change (early = late)")

    ax.set_xlabel(r"early-time slope $a_{\mathrm{early}}$", fontsize=12)
    ax.set_ylabel(r"late-time slope $a_\infty$", fontsize=12)
    ax.set_title(
        r"Spectral organisation: movement from $a_{\mathrm{early}}$ to $a_\infty$",
        fontsize=13,
    )
    ax.set_aspect("equal", adjustable="box")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best", fontsize=9)

    fig.tight_layout()
    path = os.path.join(OUT_DIR, "fig_early_vs_late.png")
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# =============================================================================
# Main
# =============================================================================
if __name__ == "__main__":
    print("Loading", CSV_NAME, "...")
    df = load_data()
    summary = summary_by_k(df)

    print("\nSummary table (a_infinity across IC types):")
    print(summary.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    print("\nGenerating figures...")
    plot_a_infinity_vs_kcorr(df, summary)
    plot_a_infinity_by_IC(df)
    plot_spread_vs_kcorr(summary)
    plot_early_vs_late(df)

    print("\nDone. All figures are in the folder:", os.path.abspath(OUT_DIR))
    print(
        """
How to read the figures
-----------------------
fig_a_infinity_vs_kcorr.png
  Main result. If the curve slopes (more negative k_corr → steeper a_infinity),
  the arithmetic parameter selects the spectral attractor.
  Error bars / shaded band = variation across initial conditions.

fig_a_infinity_by_IC.png
  Detail. Curves for different ICs should lie close together for each k
  if a_infinity is attractor-like.

fig_spread_vs_kcorr.png
  Robustness. Small bars = same k leads to same a_infinity regardless of IC.
  Large bars = residual basin dependence.

fig_early_vs_late.png
  Organisation in time. Points below the diagonal mean the spectrum became
  steeper (more organised) during the run.
"""
    )