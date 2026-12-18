#!/usr/bin/env python3
"""
Protocol A — Julia gap investigation (paper-aligned comparative defaults).

  zeros ON  ·  S1 by default  ·  spectral R_E / H_spec / R_delta
  dynamical: escape_frac + escape-time histogram
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
COMMON = HERE.parent / "common"
sys.path.insert(0, str(COMMON))

from gap_config import (  # noqa: E402
    DEFAULT_NORMS,
    DYN_JULIA_METRICS,
    JULIA_SCHEMES,
    K_DESIGN,
    K_GRID,
    N_PRIMES_TOY,
    N_ZEROS_PROBE,
    REGIME_LABEL,
    SPECTRAL_METRICS,
    seeds as make_seeds,
)
from local_common import first_primes, load_zeros  # noqa: E402
from weights_ops import bootstrap_ci, spectral_suite, weights_for_run  # noqa: E402

REPORTS = HERE / "reports"
FIGURES = REPORTS / "figures"
REPORTS.mkdir(exist_ok=True)
FIGURES.mkdir(exist_ok=True)


def _julia_one(payload: dict) -> dict:
    from julia_core import JuliaConfig, escape_field
    import julia_core as jc

    scheme = payload["scheme"]
    k = payload["k"]
    seed = payload["seed"]
    amp = payload["amp"]
    norm = payload["norm"]
    n_primes = payload["n_primes"]
    width = payload["width"]
    max_iter = payload["max_iter"]

    primes = first_primes(n_primes)
    n_zeros = int(payload["n_zeros"])
    zeros = load_zeros(n_zeros)
    use_zeros = bool(payload.get("use_zeros", True))
    w, w_ref, wr = weights_for_run(scheme, primes, k, seed, norm)
    dd = spectral_suite(primes, w, zeros, norm=norm, w_ref=w_ref)

    cfg = JuliaConfig(
        width=width,
        height=width,
        max_iter=max_iter,
        seed=seed,
        k=k,
        n_primes=n_primes,
        n_zeros=n_zeros,
        force_amp=0.02 * amp,
        use_primes=True,
        use_zeros=use_zeros,
        weight_mode="gap",
        w_floor=0.05,
        channel_label=f"JU[{scheme}|{norm}|Z{'on' if use_zeros else 'off'}]",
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
    esc_mask = field < max_iter
    times = field[esc_mask].astype(float)
    if times.size == 0:
        pcts = {f"esc_p{p}": float("nan") for p in (10, 25, 50, 75, 90, 95)}
        hist_counts = np.zeros(max_iter, dtype=float)
    else:
        pcts = {
            f"esc_p{p}": float(np.percentile(times, p)) for p in (10, 25, 50, 75, 90, 95)
        }
        hist_counts, _ = np.histogram(times, bins=np.arange(0.5, max_iter + 1.5), density=False)
        hist_counts = hist_counts.astype(float)

    exploded = int(m["escape_frac"] > 0.98 and m["mean_escape_iter"] < 0.2 * max_iter)
    row = {
        "toy": "julia",
        "scheme": scheme,
        "regime": REGIME_LABEL.get(scheme, scheme),
        "norm": norm,
        "k": float(k),
        "seed": int(seed),
        "amp_scale": float(amp),
        "escape_frac": m["escape_frac"],
        "mean_escape_iter": m["mean_escape_iter"],
        "median_escape_iter": m["median_escape_iter"],
        "image_entropy": m["image_entropy"],
        "exploded": exploded,
        "R_E": dd["R_E"],
        "H_spec": dd["H_spec"],
        "R_delta": dd["R_delta"],
        "use_zeros": int(use_zeros),
        "n_zeros_force": int(n_zeros if use_zeros else 0),
        **wr,
        **pcts,
        "hist_counts": hist_counts,
        "max_iter": max_iter,
    }
    return row


def write_csv(path: Path, rows: list[dict]):
    if not rows:
        return
    skip = {"hist_counts"}
    fields = []
    for r in rows:
        for k in r:
            if k not in skip and k not in fields:
                fields.append(k)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k) for k in fields})


def main():
    ap = argparse.ArgumentParser(description="Protocol A: Julia gap investigation")
    ap.add_argument("--n-seeds", type=int, default=5)
    ap.add_argument(
        "--norms",
        type=str,
        default=DEFAULT_NORMS,
        help="comma list; default S1 only (use none,S1 for raw+equalised)",
    )
    ap.add_argument("--n-primes", type=int, default=N_PRIMES_TOY)
    ap.add_argument("--width", type=int, default=64)
    ap.add_argument("--max-iter", type=int, default=40)
    ap.add_argument("--k-sweep", action="store_true", help="also sweep K_GRID for cold+turbulent")
    ap.add_argument("--amps", type=str, default="1,2")
    ap.add_argument("--workers", type=int, default=0)
    ap.add_argument("--tag", type=str, default="julia_gap")
    ap.add_argument(
        "--zeros",
        dest="use_zeros",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="include zeta-zero channel in the map kick (default: on)",
    )
    ap.add_argument("--n-zeros", type=int, default=N_ZEROS_PROBE)
    args = ap.parse_args()

    norms = [x.strip() for x in args.norms.split(",") if x.strip()]
    amps = [float(x) for x in args.amps.split(",") if x.strip()]
    seds = make_seeds(args.n_seeds)
    n_workers = args.workers if args.workers > 0 else max(1, __import__("os").cpu_count() or 2)

    jobs = []
    # design: all schemes × norms × amps × seeds
    for sch in JULIA_SCHEMES:
        for k in ([K_DESIGN] if not args.k_sweep else K_GRID):
            for amp in amps:
                # k-sweep only amp=1 to save time unless design
                if args.k_sweep and float(k) != K_DESIGN and amp != 1.0:
                    continue
                for norm in norms:
                    for seed in seds:
                        jobs.append(
                            {
                                "scheme": sch,
                                "k": float(k),
                                "seed": seed,
                                "amp": amp,
                                "norm": norm,
                                "n_primes": args.n_primes,
                                "n_zeros": args.n_zeros,
                                "use_zeros": bool(args.use_zeros),
                                "width": args.width,
                                "max_iter": args.max_iter,
                            }
                        )
    # unique
    seen = set()
    uniq = []
    for j in jobs:
        key = (j["scheme"], j["k"], j["seed"], j["amp"], j["norm"])
        if key in seen:
            continue
        seen.add(key)
        uniq.append(j)
    jobs = uniq

    print("=== Protocol A Julia gap ===", flush=True)
    print(f"schemes={JULIA_SCHEMES} norms={norms} jobs={len(jobs)} workers={n_workers}", flush=True)
    print(
        f"zeros_force={'ON' if args.use_zeros else 'OFF'} n_zeros={args.n_zeros} "
        f"| spectral: R_E, H_spec, R_delta | dynamical: escape_frac",
        flush=True,
    )
    print("regimes: cold/linear=gap_floor | turbulent/RMS=exp_gap_rms", flush=True)

    rows = []
    t0 = time.perf_counter()
    if n_workers == 1:
        for i, p in enumerate(jobs, 1):
            r = _julia_one(p)
            rows.append(r)
            print(
                f"  [{i}/{len(jobs)}] {r['scheme']:12s} {r['norm']:5s} k={r['k']:+.2f} "
                f"esc={r['escape_frac']:.4f} R_E={r['R_E']:.3f} Rδ={r['R_delta']:.3f}",
                flush=True,
            )
    else:
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            futs = {ex.submit(_julia_one, p): p for p in jobs}
            done = 0
            for fut in as_completed(futs):
                r = fut.result()
                rows.append(r)
                done += 1
                print(
                    f"  [{done}/{len(jobs)}] {r['scheme']:12s} {r['norm']:5s} k={r['k']:+.2f} "
                    f"esc={r['escape_frac']:.4f} R_E={r['R_E']:.3f} Rδ={r['R_delta']:.3f}",
                    flush=True,
                )

    tag = args.tag
    write_csv(REPORTS / f"raw_{tag}.csv", rows)

    # aggregate escape_frac + R_E
    summary = []
    groups = defaultdict(list)
    for r in rows:
        groups[(r["scheme"], r["norm"], r["k"], r["amp_scale"])].append(r)
    for key, rs in sorted(groups.items()):
        sch, norm, k, amp = key
        for met in (*DYN_JULIA_METRICS, *SPECTRAL_METRICS):
            vals = np.array([r.get(met, np.nan) for r in rs], float)
            m, lo, hi = bootstrap_ci(vals)
            summary.append(
                {
                    "scheme": sch,
                    "regime": REGIME_LABEL.get(sch, sch),
                    "norm": norm,
                    "k": k,
                    "amp_scale": amp,
                    "metric": met,
                    "n": int(np.sum(np.isfinite(vals))),
                    "mean": m,
                    "std": float(np.nanstd(vals, ddof=1)) if np.sum(np.isfinite(vals)) > 1 else 0.0,
                    "ci95_lo": lo,
                    "ci95_hi": hi,
                }
            )
    write_csv(REPORTS / f"summary_{tag}.csv", summary)

    # histograms at k_design amp1
    for norm in norms:
        fig, ax = plt.subplots(figsize=(8.5, 4.5))
        for sch in JULIA_SCHEMES:
            hists = [
                r["hist_counts"]
                for r in rows
                if r["scheme"] == sch
                and r["norm"] == norm
                and float(r["k"]) == K_DESIGN
                and float(r["amp_scale"]) == 1.0
                and r.get("hist_counts") is not None
            ]
            if not hists:
                continue
            stack = np.vstack(hists)
            mu = stack.mean(axis=0)
            # density over escaped counts
            s = mu.sum() + 1e-30
            x = np.arange(1, len(mu) + 1)
            ax.plot(x, mu / s, lw=2 if sch == "gap_floor" else 1.3, label=f"{sch} ({REGIME_LABEL.get(sch,'')})")
        ax.set_xlabel("escape iteration")
        ax.set_ylabel("mean hist density")
        ax.set_title(f"A Julia escape-time shape | k={K_DESIGN} amp×1 norm={norm}")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(FIGURES / f"hist_escape_{norm}_{tag}.png", dpi=150)
        plt.close(fig)

    # mean escape_frac bar at design
    for norm in norms:
        fig, ax = plt.subplots(figsize=(7, 4))
        xs, means, errs, labs = [], [], [], []
        for i, sch in enumerate(JULIA_SCHEMES):
            pts = [
                s
                for s in summary
                if s["scheme"] == sch
                and s["norm"] == norm
                and s["k"] == K_DESIGN
                and s["amp_scale"] == 1.0
                and s["metric"] == "escape_frac"
            ]
            if not pts:
                continue
            xs.append(i)
            means.append(pts[0]["mean"])
            errs.append(pts[0]["std"])
            labs.append(sch)
        ax.bar(xs, means, yerr=errs, capsize=4, color=["#2ca02c", "#d62728", "#1f77b4", "#ff7f0e"][: len(xs)])
        ax.set_xticks(xs)
        ax.set_xticklabels(labs, rotation=15)
        ax.set_ylabel("escape_frac")
        ax.set_title(f"A Julia escape_frac | k={K_DESIGN} norm={norm} (mean±std seeds)")
        ax.grid(True, axis="y", alpha=0.3)
        fig.tight_layout()
        fig.savefig(FIGURES / f"bar_escape_{norm}_{tag}.png", dpi=150)
        plt.close(fig)

    meta = {
        "tag": tag,
        "protocol": "A_julia_gap",
        "regimes": {"cold_linear": "gap_floor", "turbulent_rms": "exp_gap_rms"},
        "schemes": JULIA_SCHEMES,
        "use_zeros": bool(args.use_zeros),
        "n_zeros": args.n_zeros,
        "norms": norms,
        "spectral_metrics": list(SPECTRAL_METRICS),
        "dynamical_metrics": list(DYN_JULIA_METRICS),
        "n_seeds": args.n_seeds,
        "n_jobs": len(jobs),
        "seconds": time.perf_counter() - t0,
        "note": "Comparative default: zeros ON + S1; R_delta spectral vs escape_frac dynamical.",
    }
    (REPORTS / f"meta_{tag}.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"Done {meta['seconds']:.1f}s → reports/raw_{tag}.csv", flush=True)


if __name__ == "__main__":
    main()
