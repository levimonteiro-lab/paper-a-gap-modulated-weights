#!/usr/bin/env python3
"""
Supplemental figures:
  (1) Julia escape-time boxplots by scheme under S1 (+ zeros)
  (2) Histogram of R_delta^{S1} over shuffle seeds (gap/uniform markers)

Saves PNGs under temp/00_arithmetic/ and temp/reports/figures/.
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
TEMP = HERE.parent
DRAFT = TEMP.parent
COMMON = DRAFT / "tests_gap_toys" / "common"
sys.path.insert(0, str(COMMON))

from gap_config import K_DESIGN, N_PRIMES_TOY, N_ZEROS_PROBE  # noqa: E402
from local_common import first_primes, load_zeros  # noqa: E402
from weights_ops import spectral_suite, weights_for_run  # noqa: E402
from julia_core import JuliaConfig, escape_field  # noqa: E402
import julia_core as jc  # noqa: E402

OUT_DIR = HERE
FIG_DIR = TEMP / "reports" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

K = K_DESIGN
NORM = "S1"
N_PRIMES = N_PRIMES_TOY
N_ZEROS = N_ZEROS_PROBE
N_SHUFFLE = 40  # histogram ensemble
SEEDS_JULIA = list(range(137, 137 + 8))
WIDTH = 56
MAX_ITER = 40
AMP = 1.0
SCHEMES = ["gap_floor", "uniform", "shuffle", "exp_gap_rms"]
COLORS = {
    "gap_floor": "#2ca02c",
    "uniform": "#1f77b4",
    "shuffle": "#7f7f7f",
    "exp_gap_rms": "#d62728",
}


def collect_julia_escape_times(scheme: str, seed: int) -> np.ndarray:
    primes = first_primes(N_PRIMES)
    w, _, _ = weights_for_run(scheme, primes, K, seed, NORM)
    cfg = JuliaConfig(
        width=WIDTH,
        height=WIDTH,
        max_iter=MAX_ITER,
        seed=seed,
        k=K,
        n_primes=N_PRIMES,
        n_zeros=N_ZEROS,
        force_amp=0.02 * AMP,
        use_primes=True,
        use_zeros=True,
        weight_mode="gap",
        w_floor=0.05,
        channel_label=f"SUP[{scheme}|S1]",
    )

    def _pw(_cfg, _p):
        return w

    old = jc.prime_weights
    jc.prime_weights = _pw
    try:
        m = escape_field(cfg)
    finally:
        jc.prime_weights = old

    field = m["field"]
    esc = field[field < MAX_ITER].astype(float)
    return esc


def main():
    print("=== Supplemental: Julia escape boxplots + R_delta histogram ===")
    print(f"k={K} norm={NORM} zeros ON  n_primes={N_PRIMES} n_zeros={N_ZEROS}")

    # ---- (1) Escape-time samples per scheme (pool seeds) ----
    esc_by_scheme: dict[str, np.ndarray] = {}
    mean_esc_by_seed: dict[str, list[float]] = {s: [] for s in SCHEMES}

    for sch in SCHEMES:
        pools = []
        for seed in SEEDS_JULIA:
            # for shuffle, seed also permutes gaps
            times = collect_julia_escape_times(sch, seed)
            pools.append(times)
            mean_esc_by_seed[sch].append(float(np.mean(times)) if times.size else np.nan)
            print(
                f"  julia {sch:12s} seed={seed}  n_esc={times.size}  "
                f"mean_t={np.mean(times) if times.size else np.nan:.2f}",
                flush=True,
            )
        # subsample for plotting if huge
        cat = np.concatenate(pools) if pools else np.array([])
        if cat.size > 8000:
            rng = np.random.default_rng(0)
            cat = rng.choice(cat, size=8000, replace=False)
        esc_by_scheme[sch] = cat

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))

    # Boxplot of pixel-level escape iterations (pooled seeds)
    ax = axes[0]
    data = [esc_by_scheme[s] for s in SCHEMES]
    labels = SCHEMES
    bp = ax.boxplot(
        data,
        patch_artist=True,
        showfliers=False,
        medianprops=dict(color="k", lw=1.5),
    )
    ax.set_xticks(range(1, len(SCHEMES) + 1))
    ax.set_xticklabels(labels)
    for patch, sch in zip(bp["boxes"], SCHEMES):
        patch.set_facecolor(COLORS[sch])
        patch.set_alpha(0.65)
    # overlay seed-level means
    for i, sch in enumerate(SCHEMES, start=1):
        ys = mean_esc_by_seed[sch]
        ax.scatter(
            np.full(len(ys), i) + np.linspace(-0.08, 0.08, len(ys)),
            ys,
            color="k",
            s=18,
            zorder=5,
            alpha=0.8,
        )
    ax.set_ylabel("escape iteration")
    ax.set_title(r"(a) Julia escape times (S1, zeros ON)" "\n" r"box: pixels; dots: seed means")
    ax.grid(True, axis="y", alpha=0.3)
    ax.tick_params(axis="x", rotation=12)
    ax.text(
        0.02,
        0.98,
        rf"$k={K}$, norm=\textbf{{S1}}" "\n" rf"$N_{{\mathrm{{seed}}}}={len(SEEDS_JULIA)}$, grid ${WIDTH}^2$",
        transform=ax.transAxes,
        va="top",
        fontsize=8,
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.7", alpha=0.9),
    )

    # ---- (2) R_delta histogram over shuffles ----
    primes = first_primes(N_PRIMES)
    zeros = load_zeros(N_ZEROS)
    w_gap, w_ref, _ = weights_for_run("gap_floor", primes, K, seed=137, norm=NORM)
    rd_gap = spectral_suite(primes, w_gap, zeros, NORM, w_ref)["R_delta"]
    w_uni, _, _ = weights_for_run("uniform", primes, K, seed=137, norm=NORM)
    rd_uni = spectral_suite(primes, w_uni, zeros, NORM, w_ref)["R_delta"]

    rd_shuf = []
    for s in range(N_SHUFFLE):
        w_s, _, _ = weights_for_run("shuffle", primes, K, seed=s, norm=NORM)
        rd_shuf.append(spectral_suite(primes, w_s, zeros, NORM, w_ref)["R_delta"])
    rd_shuf = np.asarray(rd_shuf, float)

    # also seed-level R_delta from gap/uniform are constant under fixed factory seed;
    # include gap seeds if weights depend on seed (gap_floor does not; shuffle does)
    ax = axes[1]
    ax.hist(
        rd_shuf,
        bins=max(8, N_SHUFFLE // 4),
        color="#7f7f7f",
        alpha=0.75,
        edgecolor="k",
        density=True,
        label=rf"shuffle $R_\delta^{{S1}}$ ($N={N_SHUFFLE}$)",
    )
    ax.axvline(rd_gap, color=COLORS["gap_floor"], lw=2.2, label=rf"gap floor $R_\delta^{{S1}}={rd_gap:.3f}$")
    ax.axvline(rd_uni, color=COLORS["uniform"], lw=2.0, ls="--", label=rf"uniform $R_\delta^{{S1}}={rd_uni:.3f}$")
    ax.axvline(rd_shuf.mean(), color="k", lw=1.2, ls=":", label=rf"shuffle mean ${rd_shuf.mean():.3f}\pm{rd_shuf.std(ddof=1):.3f}$")
    ax.set_xlabel(r"$R_\delta^{S1}$")
    ax.set_ylabel("density")
    ax.set_title(r"(b) Histogram of $R_\delta^{S1}$ over shuffle seeds")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5, loc="best")
    ax.text(
        0.98,
        0.98,
        rf"norm=\textbf{{S1}}, $k={K}$" "\n" rf"$N_p={N_PRIMES}$, $N_z={N_ZEROS}$",
        transform=ax.transAxes,
        va="top",
        ha="right",
        fontsize=8,
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.7", alpha=0.9),
    )

    fig.suptitle(
        r"Supplemental: escape-time structure (Julia) and $R_\delta^{S1}$ shuffle ensemble",
        fontsize=11,
        y=1.02,
    )
    fig.tight_layout()

    out1 = OUT_DIR / "supplement_escape_box_Rdelta_hist.png"
    out2 = FIG_DIR / "supplement_escape_box_Rdelta_hist.png"
    fig.savefig(out1, dpi=180, bbox_inches="tight")
    fig.savefig(out2, dpi=180, bbox_inches="tight")
    plt.close(fig)

    # save numerical summary
    summary = OUT_DIR / "supplement_escape_Rdelta_summary.txt"
    with summary.open("w", encoding="utf-8") as f:
        f.write(f"k={K} norm={NORM} zeros=ON N_primes={N_PRIMES} N_zeros={N_ZEROS}\n")
        f.write(f"Julia seeds={SEEDS_JULIA} width={WIDTH} max_iter={MAX_ITER}\n")
        f.write(f"R_delta gap={rd_gap:.6f} uniform={rd_uni:.6f}\n")
        f.write(f"R_delta shuffle: mean={rd_shuf.mean():.6f} std={rd_shuf.std(ddof=1):.6f} N={N_SHUFFLE}\n")
        for sch in SCHEMES:
            t = esc_by_scheme[sch]
            f.write(
                f"escape {sch}: n_pix={t.size} mean={t.mean():.4f} "
                f"median={np.median(t):.4f} p10={np.percentile(t,10):.2f} "
                f"p90={np.percentile(t,90):.2f}\n"
            )
            f.write(f"  seed_means={mean_esc_by_seed[sch]}\n")

    print(f"Saved:\n  {out1}\n  {out2}\n  {summary}")
    print(
        f"R_delta: gap={rd_gap:.4f} uni={rd_uni:.4f} "
        f"shuf={rd_shuf.mean():.4f}±{rd_shuf.std(ddof=1):.4f}"
    )


if __name__ == "__main__":
    main()
