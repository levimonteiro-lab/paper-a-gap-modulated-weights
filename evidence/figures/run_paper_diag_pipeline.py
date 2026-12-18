#!/usr/bin/env python3
"""
Canonical diagnostic pipeline for paper figures/tables.
Findings locked by tests A–E:
  - σ-ramp is p^{-σ} amplitude (removed by A1/A2)
  - truncated T is NOT a clean ζ-zero detector
  - symmetrization S(s)=T(s)+T(1-s) forces a well at σ=1/2
  - zeros appear in ψ residual / explicit formula, not as |T| nodes

Outputs: CSVs + figures under paper_diag_out/
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Z6: real table only — never a hardcoded short list (ZERO_USAGE_AUDIT Achado 3)
sys.path.insert(0, str(Path(__file__).resolve().parent))
from zeros_catalog import as_ordinates, catalog_info  # noqa: E402

OUT = Path("paper_diag_out")
OUT.mkdir(parents=True, exist_ok=True)

CFG = dict(
    Np=150,
    Nz=20,
    k_design=-0.5,
    floor=0.05,
    n_shuffle=50,
    n_boot=1000,
    seed=42,
    sigma_window=(0.20, 0.80),
)

rng = np.random.default_rng(CFG["seed"])

ZEROS = as_ordinates(CFG["Nz"])


def first_primes(n: int) -> np.ndarray:
    if n < 6:
        return np.array([2.0, 3, 5, 7, 11][:n])
    bound = int(n * (np.log(n) + np.log(np.log(n))) + 200)
    sieve = np.ones(bound + 1, dtype=bool)
    sieve[:2] = False
    for i in range(2, int(bound**0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = False
    return np.nonzero(sieve)[0].astype(float)[:n]


PRIMES = first_primes(CFG["Np"])
LOGP = np.log(PRIMES)
GAPS = np.empty_like(PRIMES)
GAPS[0] = PRIMES[1] - PRIMES[0]
GAPS[1:] = np.diff(PRIMES)


def weights(
    kind: str = "gap",
    k: float = -0.5,
    floor: float = 0.05,
    rng=None,
) -> tuple:
    if kind == "uniform":
        return np.ones_like(PRIMES), 0.0
    g = GAPS.copy()
    if kind == "shuffle":
        assert rng is not None
        g = rng.permutation(g)
    raw = 1.0 + k * (g / LOGP)
    w = np.maximum(raw, floor)
    sat = float(np.mean(raw < floor))
    return w, sat


def E_raw(w, sigma, t):
    a = w * np.exp(-sigma * LOGP)
    return float(np.abs(np.sum(a * np.exp(-1j * t * LOGP))) ** 2)


def E_A1(w, sigma, t):
    a = w * np.exp(-sigma * LOGP)
    S = np.sum(np.exp(-sigma * LOGP)) + 1e-30
    return float(np.abs(np.sum(a * np.exp(-1j * t * LOGP)) / S) ** 2)


def E_A2(w, sigma, t):
    a = w * np.exp(-sigma * LOGP)
    return float(
        np.abs(np.sum(a * np.exp(-1j * t * LOGP)) ** 2) / (np.sum(a**2) + 1e-30)
    )


def E_S(w, sigma, t):
    af = w * np.exp(-sigma * LOGP)
    ar = w * np.exp(-(1.0 - sigma) * LOGP)
    Tf = np.sum(af * np.exp(-1j * t * LOGP))
    Tr = np.sum(ar * np.exp(+1j * t * LOGP))
    return float(np.abs(Tf + Tr) ** 2)


ENERGY_FNS = {"raw": E_raw, "A1": E_A1, "A2": E_A2, "S": E_S}


def mean_E(w, sigma, fn, ts=ZEROS):
    return float(np.mean([fn(w, sigma, t) for t in ts]))


def run_profiles():
    sigmas = np.linspace(0.15, 0.85, 71)
    w, sat = weights("gap", CFG["k_design"], CFG["floor"])
    rows = []
    profiles = {name: [] for name in ENERGY_FNS}
    for sig in sigmas:
        row = {"sigma": sig}
        for name, fn in ENERGY_FNS.items():
            e = mean_E(w, sig, fn)
            profiles[name].append(e)
            row[f"E_{name}"] = e
        rows.append(row)
    i_half = int(np.argmin(np.abs(sigmas - 0.5)))
    slopes = {}
    for name, arr in profiles.items():
        arr = np.array(arr)
        dE = np.gradient(arr, sigmas)
        slopes[name] = float(dE[i_half])
        slopes[f"{name}_smin"] = float(sigmas[np.argmin(arr)])
    with open(OUT / "profiles_E_sigma.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for name in ["raw", "A1", "A2", "S"]:
        axes[0].plot(sigmas, profiles[name], label=name)
    axes[0].axvline(0.5, color="k", ls="--", alpha=0.5)
    axes[0].set_xlabel(r"$\sigma$")
    axes[0].set_ylabel(r"$E(\sigma)$")
    axes[0].set_title("Energy profiles (mean over zeros)")
    axes[0].legend(frameon=False)
    axes[0].grid(alpha=0.3)
    for name in ["raw", "A1", "A2", "S"]:
        e = np.array(profiles[name])
        axes[1].plot(sigmas, e / (e[i_half] + 1e-30), label=name)
    axes[1].axvline(0.5, color="k", ls="--", alpha=0.5)
    axes[1].set_xlabel(r"$\sigma$")
    axes[1].set_ylabel(r"$E(\sigma)/E(1/2)$")
    axes[1].set_title("Normalized to value at 1/2")
    axes[1].legend(frameon=False)
    axes[1].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "fig_profiles_raw_A1_A2_S.png", dpi=150)
    plt.close()
    return slopes, sat


def run_smin_hist():
    sig_g = np.linspace(CFG["sigma_window"][0], CFG["sigma_window"][1], 61)
    w, _ = weights("gap", CFG["k_design"], CFG["floor"])
    rows = []
    fig, axes = plt.subplots(2, 2, figsize=(9, 7))
    axes = axes.ravel()
    summary = {}
    for ax, name in zip(axes, ["raw", "A1", "A2", "S"]):
        fn = ENERGY_FNS[name]
        smins = []
        for t in ZEROS:
            Es = np.array([fn(w, s, t) for s in sig_g])
            smins.append(float(sig_g[np.argmin(Es)]))
        smins = np.array(smins)
        for t, s in zip(ZEROS, smins):
            rows.append({"scheme": name, "gamma": float(t), "sigma_min": s})
        summary[name] = dict(
            mean=float(smins.mean()),
            std=float(smins.std()),
            median=float(np.median(smins)),
            frac_right=float(np.mean(smins >= sig_g[-1] - 1e-9)),
            frac_half=float(np.mean(np.abs(smins - 0.5) < 0.05)),
        )
        ax.hist(smins, bins=15, color="steelblue", edgecolor="k", alpha=0.85)
        ax.axvline(0.5, color="crimson", ls="--", label="1/2")
        ax.set_title(f"{name}: mean={smins.mean():.3f}")
        ax.set_xlabel(r"$\sigma_{\min}(t)$")
        ax.legend(frameon=False, fontsize=8)
    fig.suptitle(r"$\sigma_{\min}(t)$ by energy definition")
    fig.tight_layout()
    fig.savefig(OUT / "fig_smin_hist.png", dpi=150)
    plt.close()
    with open(OUT / "smin_per_zero.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=["scheme", "gamma", "sigma_min"])
        wr.writeheader()
        wr.writerows(rows)
    with open(OUT / "smin_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    return summary


def run_heatmaps():
    sig_2d = np.linspace(0.25, 0.75, 41)
    t_2d = ZEROS[:15]
    w, _ = weights("gap", CFG["k_design"], CFG["floor"])
    fig, axes = plt.subplots(1, 4, figsize=(14, 3.8), sharey=True)
    for ax, name in zip(axes, ["raw", "A1", "A2", "S"]):
        fn = ENERGY_FNS[name]
        data = np.zeros((len(t_2d), len(sig_2d)))
        for i, t in enumerate(t_2d):
            for j, s in enumerate(sig_2d):
                data[i, j] = fn(w, s, t)
        im = ax.imshow(
            data,
            aspect="auto",
            origin="lower",
            extent=[sig_2d[0], sig_2d[-1], 0, len(t_2d) - 1],
            cmap="magma",
        )
        ax.axvline(0.5, color="cyan", ls="--", lw=1, alpha=0.85)
        ax.set_xlabel(r"$\sigma$")
        ax.set_title(name)
        fig.colorbar(im, ax=ax, fraction=0.046)
    axes[0].set_ylabel("zero index")
    fig.suptitle(r"$E(\sigma,t=\gamma_n)$ raw / A1 / A2 / S", fontsize=11)
    fig.tight_layout()
    fig.savefig(OUT / "fig_heatmaps_raw_A1_A2_S.png", dpi=150)
    plt.close()


def run_k_sweep():
    Ks = np.array([-1.0, -0.75, -0.63, -0.5, -0.25, 0.0, 0.25, 0.5])
    rows = []
    mids = 0.5 * (ZEROS[:-1] + ZEROS[1:])
    for k in Ks:
        w, sat = weights("gap", k, CFG["floor"])
        valid = sat <= 0.20
        for name, fn in ENERGY_FNS.items():
            Ez = mean_E(w, 0.5, fn, ZEROS)
            Em = mean_E(w, 0.5, fn, mids)
            h = 0.01
            slope = (mean_E(w, 0.5 + h, fn) - mean_E(w, 0.5 - h, fn)) / (2 * h)
            rows.append(
                dict(
                    k=float(k),
                    scheme=name,
                    sat=sat,
                    valid=int(valid),
                    E_zero=Ez,
                    E_mid=Em,
                    mid_over_z=Em / (Ez + 1e-30),
                    dE_half=slope,
                )
            )
    with open(OUT / "ksweep_mid_over_z.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for name in ["raw", "A1", "A2", "S"]:
        sub = [r for r in rows if r["scheme"] == name and r["valid"]]
        ks = [r["k"] for r in sub]
        axes[0].plot(ks, [r["mid_over_z"] for r in sub], "o-", label=name)
        axes[1].plot(ks, [r["dE_half"] for r in sub], "o-", label=name)
    axes[0].axhline(1.0, color="k", ls="--", alpha=0.5)
    axes[0].set_xlabel("k")
    axes[0].set_ylabel("mid/zero at σ=1/2")
    axes[0].set_title("Cancellation proxy (need >1 for zero nodes)")
    axes[0].legend(frameon=False, fontsize=8)
    axes[0].grid(alpha=0.3)
    axes[1].axhline(0.0, color="k", ls="--", alpha=0.5)
    axes[1].set_xlabel("k")
    axes[1].set_ylabel(r"$\partial_\sigma E(1/2)$")
    axes[1].set_title("Slope at critical line")
    axes[1].legend(frameon=False, fontsize=8)
    axes[1].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "fig_ksweep_midz_slope.png", dpi=150)
    plt.close()
    return rows


def run_bootstrap():
    n_boot = CFG["n_boot"]

    def metric_pack(w):
        amps = w * np.exp(-0.5 * LOGP)
        Ez = np.array(
            [np.abs(np.sum(amps * np.exp(-1j * t * LOGP))) ** 2 for t in ZEROS]
        )
        mids = 0.5 * (ZEROS[:-1] + ZEROS[1:])
        Em = np.array(
            [np.abs(np.sum(amps * np.exp(-1j * t * LOGP))) ** 2 for t in mids]
        )
        nrm2 = np.sum(amps**2) + 1e-30
        return dict(
            E_raw=float(Ez.mean()),
            E_L2=float((Ez / nrm2).mean()),
            mid_over_z=float(Em.mean() / (Ez.mean() + 1e-30)),
        )

    m_gap = metric_pack(weights("gap", CFG["k_design"], CFG["floor"])[0])
    m_uni = metric_pack(weights("uniform")[0])
    shuf = {k: [] for k in m_gap}
    for _ in range(n_boot):
        w, _ = weights("shuffle", CFG["k_design"], CFG["floor"], rng=rng)
        m = metric_pack(w)
        for k in shuf:
            shuf[k].append(m[k])
    for k in shuf:
        shuf[k] = np.array(shuf[k])
    rows = []
    for k in m_gap:
        lo, hi = np.quantile(shuf[k], [0.025, 0.975])
        rows.append(
            dict(
                metric=k,
                gap=m_gap[k],
                uniform=m_uni[k],
                shuf_mean=float(shuf[k].mean()),
                shuf_lo=float(lo),
                shuf_hi=float(hi),
                p_shuf_le_gap=float(np.mean(shuf[k] <= m_gap[k])),
                p_shuf_ge_gap=float(np.mean(shuf[k] >= m_gap[k])),
            )
        )
    with open(OUT / "bootstrap_gap_shuf_uni.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)
    fig, ax = plt.subplots(figsize=(7, 4))
    metrics = [r["metric"] for r in rows]
    x = np.arange(len(metrics))
    ax.bar(x - 0.25, [r["gap"] for r in rows], 0.25, label="gap", color="C0")
    ax.bar(x, [r["uniform"] for r in rows], 0.25, label="uniform", color="C1")
    ax.bar(
        x + 0.25,
        [r["shuf_mean"] for r in rows],
        0.25,
        label="shuffle",
        color="C2",
        yerr=[
            [r["shuf_mean"] - r["shuf_lo"] for r in rows],
            [r["shuf_hi"] - r["shuf_mean"] for r in rows],
        ],
        capsize=3,
    )
    ax.set_xticks(x)
    ax.set_xticklabels(metrics)
    ax.legend(frameon=False)
    ax.set_title(f"Bootstrap n={n_boot}: gap vs uni vs shuffle")
    ax.grid(alpha=0.3, axis="y")
    fig.tight_layout()
    fig.savefig(OUT / "fig_bootstrap_gap_shuf_uni.png", dpi=150)
    plt.close()
    return rows


def run_anchor_table(slopes, sat, smin_summary):
    rows = []
    w, sat = weights("gap", CFG["k_design"], CFG["floor"])
    for name in ["raw", "A1", "A2", "S"]:
        rows.append(
            dict(
                scheme=name,
                k=CFG["k_design"],
                floor=CFG["floor"],
                sat_pct=100 * sat,
                smin_mean=smin_summary[name]["mean"],
                smin_frac_at_half=smin_summary[name]["frac_half"],
                dE_half=slopes[name],
                E_half=mean_E(w, 0.5, ENERGY_FNS[name]),
            )
        )
    with open(OUT / "table_design_anchor.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)
    return rows


def main():
    print("=== Paper diagnostic pipeline ===")
    meta = {**CFG, "zeros_catalog": catalog_info()}
    with open(OUT / "run_meta.json", "w") as f:
        json.dump(meta, f, indent=2)
    print("[1/6] profiles…")
    slopes, sat = run_profiles()
    print("[2/6] sigma_min histograms…")
    smin_summary = run_smin_hist()
    print("[3/6] heatmaps…")
    run_heatmaps()
    print("[4/6] k-sweep…")
    run_k_sweep()
    print("[5/6] bootstrap…")
    boot_rows = run_bootstrap()
    print("[6/6] design-anchor table…")
    anchor = run_anchor_table(slopes, sat, smin_summary)

    print("\n--- Design anchor ---")
    for r in anchor:
        print(
            f"  {r['scheme']:4s}  σmin={r['smin_mean']:.3f}  "
            f"∂σE={r['dE_half']:+.3f}  E(1/2)={r['E_half']:.4f}  sat%={r['sat_pct']:.1f}"
        )
    print("\n--- Bootstrap gap vs shuffle ---")
    for r in boot_rows:
        print(
            f"  {r['metric']:12s} gap={r['gap']:.4f} shuf={r['shuf_mean']:.4f} "
            f"p(≥)={r['p_shuf_ge_gap']:.3f}"
        )
    print(f"\nArtifacts → {OUT.resolve()}")
    print("Done.")


if __name__ == "__main__":
    main()
