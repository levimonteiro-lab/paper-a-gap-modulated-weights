#!/usr/bin/env python3
"""
Mandelbrot dual panel: same weight pipeline as Paper A + toy escape metrics.

Weight layer (canonical):
  gap / uni / shuf × raw / S1
  R_E^raw, R_E^S1, H_spec^S1, R_δ^S1 (log) via spectral_audit_skeleton

Toy layer (not identified with 0.225/0.391):
  escape field under additive arithmetic kick (existing MVP style)
  mean_escape, escape_frac

Outputs CSV + dual-panel figure.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
# skeleton for canonical R_δ / Dirichlet metrics
SKEL = (
    Path(__file__).resolve().parents[2]
    / "temp"
    / "00_arithmetic"
)
sys.path.insert(0, str(SKEL))

import spectral_audit_skeleton as sk  # noqa: E402
from _common.io_report import REPORTS_DIR, FIGURES_DIR, ensure_report_dirs  # noqa: E402

SEED = 137
K = sk.K_DESIGN
FLOOR = sk.FLOOR
N_SHUF = 10


def dirichlet_package(n_p: int = 100, n_z: int = 30):
    """Canonical weight-side dual audit (Paper A family)."""
    primes = sk.first_primes(n_p)
    gaps = sk.preceding_gaps(primes)
    gamma = sk.gamma[:n_z] if sk.gamma.size >= n_z else sk.gamma
    logp = np.log(primes)

    def w_gap(k):
        return np.maximum(1.0 + k * (gaps / logp), FLOOR)

    def w_shuf(k, seed):
        rng = np.random.default_rng(seed)
        return np.maximum(1.0 + k * (rng.permutation(gaps) / logp), FLOOR)

    def E(w):
        amp = w * np.exp(-0.5 * logp)
        T = np.exp(-1j * np.outer(gamma, logp)) @ amp
        return float(np.mean(T.real**2 + T.imag**2))

    def H(w):
        amp = w * np.exp(-0.5 * logp)
        T = np.exp(-1j * np.outer(gamma, logp)) @ amp
        e = T.real**2 + T.imag**2
        p = e / (float(np.sum(e)) + sk.EPS)
        p = p[p > 0]
        return float(-np.sum(p * np.log(p + sk.EPS)))

    def S1(w):
        return float(np.sum(np.abs(w) * primes ** (-0.5)))

    def S1n(w, ref):
        return w * (ref / (S1(w) + sk.EPS))

    w_g = w_gap(K)
    w_u = np.ones(n_p)
    s1_ref = S1(w_g)
    fl = 100.0 * float(np.mean(w_g <= FLOOR + 100 * sk.EPS))
    Eu, Eg = E(w_u), E(w_g)
    RE_raw = Eu / (Eg + sk.EPS)
    wg, wu = S1n(w_g, s1_ref), S1n(w_u, s1_ref)
    RE_S1 = E(wu) / (E(wg) + sk.EPS)
    Rd_g = float(sk.R_delta_triad(wg, mode="log", primes_arr=primes))
    Rd_u = float(sk.R_delta_triad(wu, mode="log", primes_arr=primes))
    H_g, H_u = H(wg), H(wu)

    rd_sh, h_sh = [], []
    for s in range(N_SHUF):
        ws = S1n(w_shuf(K, SEED + s), s1_ref)
        rd_sh.append(float(sk.R_delta_triad(ws, mode="log", primes_arr=primes)))
        h_sh.append(H(ws))

    return {
        "layer": "Dirichlet_weight",
        "N_p": n_p,
        "N_z": int(gamma.size),
        "k": K,
        "floor_pct": fl,
        "S1_REF": s1_ref,
        "RE_raw_gap": RE_raw,
        "RE_S1_gap": RE_S1,
        "H_S1_gap": H_g,
        "H_S1_uni": H_u,
        "H_S1_shuf_mean": float(np.mean(h_sh)),
        "Rd_S1_gap": Rd_g,
        "Rd_S1_uni": Rd_u,
        "Rd_S1_shuf_mean": float(np.mean(rd_sh)),
        "Rd_S1_shuf_std": float(np.std(rd_sh)),
        "gap_lt_uni_Rd": Rd_g < Rd_u,
        "shuf_lt_gap_Rd": float(np.mean(rd_sh)) < Rd_g,
        "Rdelta_impl": "skeleton.R_delta_triad mode=log",
        "claim": "weight layer only; family 0.225/0.391 at N_p=100",
    }, primes, gaps, s1_ref


def mandelbrot_escape(
    w: np.ndarray,
    primes: np.ndarray,
    *,
    width: int,
    height: int,
    max_iter: int,
    force_amp: float = 0.015,
    seed: int = SEED,
) -> dict:
    """MVP-style: z <- z^2 + c + arithmetic kick with weights w."""
    xs = np.linspace(-2.2, 0.8, width)
    ys = np.linspace(-1.2, 1.2, height)
    R2 = 16.0
    field = np.zeros((height, width), dtype=np.int32)
    logp = np.log(primes.astype(float))
    amp = force_amp * w / np.sqrt(primes)

    for iy, y in enumerate(ys):
        for ix, x in enumerate(xs):
            c = complex(x, y)
            z = 0.0 + 0.0j
            escaped = False
            for n in range(max_iter):
                # kick: sum amp * sin/cos phases
                phase = n * logp
                d = np.sum(
                    amp
                    * (
                        np.sin(phase) * np.cos(2 * np.pi * c.real / primes)
                        + 1j * np.cos(phase) * np.sin(2 * np.pi * c.imag / primes)
                    )
                )
                z = z * z + c + complex(d)
                if z.real * z.real + z.imag * z.imag > R2:
                    field[iy, ix] = n + 1
                    escaped = True
                    break
            if not escaped:
                field[iy, ix] = max_iter

    esc = field < max_iter
    return {
        "escape_frac": float(np.mean(esc)),
        "mean_escape": float(np.mean(field[esc])) if np.any(esc) else float(max_iter),
        "mean_field": float(np.mean(field)),
        "field": field,
    }


def toy_package(primes, gaps, s1_ref, *, quick: bool):
    """Toy escape metrics under same weights raw/S1 gap-uni-shuf."""
    if quick:
        width, height, max_iter, n_p_use = 80, 60, 50, min(16, primes.size)
    else:
        width, height, max_iter, n_p_use = 160, 120, 80, min(24, primes.size)

    primes = primes[:n_p_use]
    gaps = gaps[:n_p_use]
    logp = np.log(primes)

    def w_gap(k):
        return np.maximum(1.0 + k * (gaps / logp), FLOOR)

    def w_shuf(k, seed):
        rng = np.random.default_rng(seed)
        return np.maximum(1.0 + k * (rng.permutation(gaps) / logp), FLOOR)

    def S1(w):
        return float(np.sum(np.abs(w) * primes ** (-0.5)))

    def S1n(w, ref):
        # scale ref to this N_p: use local design S1
        return w * (ref / (S1(w) + 1e-30))

    # local S1_REF for reduced prime set
    s1_loc = S1(w_gap(K))
    rows = []
    fields = {}
    for use_s1, tag in ((False, "raw"), (True, "S1")):
        for scheme in ("gap", "uniform", "shuffle"):
            if scheme == "gap":
                w = w_gap(K)
            elif scheme == "uniform":
                w = np.ones(n_p_use)
            else:
                # mean over few shuffles for display
                outs = []
                for s in range(3):
                    ww = w_shuf(K, SEED + s)
                    if use_s1:
                        ww = S1n(ww, s1_loc)
                    outs.append(
                        mandelbrot_escape(
                            ww, primes, width=width, height=height, max_iter=max_iter
                        )
                    )
                row = {
                    "layer": "Mandelbrot_toy",
                    "norm": tag,
                    "scheme": scheme,
                    "escape_frac": float(np.mean([o["escape_frac"] for o in outs])),
                    "mean_escape": float(np.mean([o["mean_escape"] for o in outs])),
                    "mean_field": float(np.mean([o["mean_field"] for o in outs])),
                    "mean_w": float("nan"),
                    "N_p_toy": n_p_use,
                    "width": width,
                    "height": height,
                    "max_iter": max_iter,
                    "claim": "toy escape; NOT canonical R_delta scale",
                }
                rows.append(row)
                fields[f"{tag}_{scheme}"] = outs[0]["field"]
                continue

            if use_s1:
                w = S1n(w, s1_loc)
            m = mandelbrot_escape(
                w, primes, width=width, height=height, max_iter=max_iter
            )
            rows.append({
                "layer": "Mandelbrot_toy",
                "norm": tag,
                "scheme": scheme,
                "escape_frac": m["escape_frac"],
                "mean_escape": m["mean_escape"],
                "mean_field": m["mean_field"],
                "mean_w": float(np.mean(w)),
                "N_p_toy": n_p_use,
                "width": width,
                "height": height,
                "max_iter": max_iter,
                "claim": "toy escape; NOT canonical R_delta scale",
            })
            fields[f"{tag}_{scheme}"] = m["field"]
    return rows, fields, s1_loc


def make_figure(dir_row: dict, toy_rows: list[dict], fields: dict, path: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))

    # Left: Dirichlet dual bars (Rd, RE)
    ax = axes[0]
    labels = ["gap", "uni", "shuf"]
    Rd = [
        dir_row["Rd_S1_gap"],
        dir_row["Rd_S1_uni"],
        dir_row["Rd_S1_shuf_mean"],
    ]
    x = np.arange(3)
    ax.bar(x - 0.15, Rd, 0.3, label=r"$R_\delta^{S1}$ (canonical)", color="#1f77b4")
    # RE_S1: gap and uni only as point scale (shuf mean not same axis)
    re = [dir_row["RE_S1_gap"], 1.0, np.nan]
    ax2 = ax.twinx()
    ax2.bar(x + 0.15, [dir_row["RE_raw_gap"], 1.0, np.nan], 0.3,
            label=r"$R_E^{\mathrm{raw}}$", color="#ff7f0e", alpha=0.7)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel(r"$R_\delta^{S1}$ (log family)")
    ax2.set_ylabel(r"$R_E^{\mathrm{raw}}$")
    ax.set_title(
        rf"Weight layer (Dirichlet)  $N_p={dir_row['N_p']}$  "
        rf"$k={dir_row['k']}$"
    )
    ax.axhline(0.225, color="gray", ls=":", alpha=0.5)
    ax.legend(loc="upper left", fontsize=8)
    ax2.legend(loc="upper right", fontsize=8)
    ax.grid(True, axis="y", alpha=0.3)

    # Right: toy escape under S1
    ax = axes[1]
    s1_rows = [r for r in toy_rows if r["norm"] == "S1"]
    raw_rows = [r for r in toy_rows if r["norm"] == "raw"]
    schemes = ["gap", "uniform", "shuffle"]
    esc_s1 = [next(r["mean_escape"] for r in s1_rows if r["scheme"] == s) for s in schemes]
    esc_raw = [next(r["mean_escape"] for r in raw_rows if r["scheme"] == s) for s in schemes]
    x = np.arange(3)
    ax.bar(x - 0.15, esc_raw, 0.3, label="raw", color="#2ca02c", alpha=0.8)
    ax.bar(x + 0.15, esc_s1, 0.3, label="S1", color="#d62728", alpha=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(schemes)
    ax.set_ylabel("mean escape iteration")
    ax.set_title("Toy layer (Mandelbrot kick) — not $R_\\delta$ scale")
    ax.legend(fontsize=8)
    ax.grid(True, axis="y", alpha=0.3)

    fig.suptitle(
        "Dual panel: canonical weight audit vs Mandelbrot transfer\n"
        "Left = Paper A family; right = exploratory (collapse under S1 expected)",
        fontsize=10,
    )
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close()
    print(f"FIG -> {path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()

    ensure_report_dirs()
    print("=" * 64)
    print("Mandelbrot dual panel: weight pipeline + toy escape")
    print("=" * 64)

    dir_row, primes, gaps, s1_ref = dirichlet_package(100, 30)
    print(
        f"  Dirichlet: RE_raw={dir_row['RE_raw_gap']:.3f}  "
        f"Rd gap/uni/shuf={dir_row['Rd_S1_gap']:.3f}/"
        f"{dir_row['Rd_S1_uni']:.3f}/{dir_row['Rd_S1_shuf_mean']:.3f}  "
        f"gap<uni={dir_row['gap_lt_uni_Rd']}"
    )

    toy_rows, fields, s1_loc = toy_package(
        primes, gaps, s1_ref, quick=args.quick
    )
    print("  Toy (mean_escape):")
    for r in toy_rows:
        print(
            f"    {r['norm']:3s} {r['scheme']:8s}  "
            f"esc={r['mean_escape']:.3f}  frac={r['escape_frac']:.3f}"
        )

    # CSV
    path = REPORTS_DIR / "mandelbrot_dual_panel.csv"
    # flatten: dir one row + toy rows
    all_rows = [{**dir_row, "norm": "S1", "scheme": "gap_anchor"}] + toy_rows
    keys = []
    for r in all_rows:
        for k in r:
            if k not in keys and k != "field":
                keys.append(k)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(all_rows)
    print(f"CSV -> {path}")

    fig_path = FIGURES_DIR / "mandelbrot_dual_panel.png"
    make_figure(dir_row, toy_rows, fields, fig_path)

    note = REPORTS_DIR / "mandelbrot_dual_panel_note.txt"
    note.write_text(
        "Dual panel Mandelbrot\n"
        "Left: Dirichlet weight audit (canonical R_δ log family).\n"
        "Right: Mandelbrot escape under same weight schemes raw/S1.\n"
        "Key check: gap advantage in R_δ does NOT automatically give\n"
        "dynamical confinement; under S1 escape is near-degenerate.\n"
        "Do not identify toy metrics with 0.225/0.391.\n",
        encoding="utf-8",
    )
    print(f"Note -> {note}")
    print("Done.")


if __name__ == "__main__":
    main()
