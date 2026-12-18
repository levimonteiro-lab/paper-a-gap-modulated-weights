#!/usr/bin/env python3
"""
T4 — Spacing-repulsion falsification for Thomson zero-drive suppression.

Claim under test (CANONICAL_CLAIMS_FROZEN.md T3–T4 / ZERO_USAGE_AUDIT):
  Under band-match + equal injected power, mapped Riemann zeros suppress
  late KE relative to random_band, with a dose-response in F.
  Proposed mechanism: level repulsion kills slow beats |ω_i−ω_j|.
  Prediction: synthetic GUE or equispaced grids in the SAME band must
  reproduce the suppression. If they do, the finding is about *repulsion*,
  not that zeta zeros are dynamically special (DO NOT cite as such).

Grids (all n_z modes, same band = {ln p}, equal sum a^2):
  riemann_zeros   — γ affinely mapped (as_band_grid)
  random_band     — iid uniform in band (no repulsion)
  gue_synthetic   — GUE eigenvalues mapped to band
  equispaced      — linspace(band) maximal repulsion

Usage:
  python run_thomson_repulsion_T4.py
  python run_thomson_repulsion_T4.py --T 160 --N 8 --seeds 8
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from datetime import datetime, timezone
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from drives_bandmatched import (  # noqa: E402
    ThomsonConfig,
    equalize_power,
    gap_weights,
    PRIMES_DEFAULT,
    K_DESIGN,
    simulate,
    baseline_ke,
    drive_stats,
)
from zeros_catalog import (  # noqa: E402
    as_band_grid,
    band_of,
    random_band_control,
    equispaced_band,
    gue_band_grid,
    spacing_stats,
    catalog_info,
)

OUT = HERE / "sweep_out"
OUT.mkdir(parents=True, exist_ok=True)
CSV = OUT / "thomson_repulsion_T4.csv"

F_GRID = [0.02, 0.05, 0.10, 0.20, 0.40, 0.80]
N_Z = 8
SEED0 = 5200
DRIVES = ("riemann_zeros", "random_band", "gue_synthetic", "equispaced")

FIELDS = [
    "F", "N", "T", "drive", "seed", "n_modes", "band_lo", "band_hi",
    "sum_a2", "max_abs_a", "min_sep", "mean_sep", "cv_sep",
    "status", "KE_late", "KE_max", "KE_final", "rmax_late", "pinned_late",
    "KE_baseline", "KE_ratio",
]


def build_T4_drives(n_z: int = N_Z, control_seed: int = 0) -> dict:
    primes = PRIMES_DEFAULT
    w = gap_weights(primes, K_DESIGN)
    om_p = np.log(primes)
    a_p = w / np.sqrt(primes)
    band = band_of(om_p)
    ref = float(np.sum(a_p ** 2))
    ones = np.ones(n_z)

    grids = {
        "riemann_zeros": as_band_grid(n_z, band),
        "random_band": random_band_control(n_z, band, seed=control_seed),
        "gue_synthetic": gue_band_grid(n_z, band, seed=control_seed + 17),
        "equispaced": equispaced_band(n_z, band),
    }
    out = {}
    for name, om in grids.items():
        a = equalize_power(ones, ref)
        out[name] = (om, a)
    return out


def _job(args):
    F, N, T, drive, seed = args
    cfg = ThomsonConfig(N=N, T_MAX=T, F_AMP=F)
    d = build_T4_drives(n_z=N_Z, control_seed=seed)
    om, a = d[drive]
    r = simulate(om, a, cfg, seed=SEED0 + seed)
    st = drive_stats(om, a)
    sp = spacing_stats(om)
    base = baseline_ke(cfg, seed=SEED0 + seed)
    return dict(
        F=F, N=N, T=T, drive=drive, seed=seed,
        **st, **sp, **r,
        KE_baseline=base,
        KE_ratio=(r["KE_late"] / base if base > 0 else float("nan")),
    )


def main() -> int:
    ap = argparse.ArgumentParser(description="T4 repulsion falsification (GUE / equispaced)")
    ap.add_argument("--T", type=float, default=160.0)
    ap.add_argument("--N", type=int, default=8)
    ap.add_argument("--seeds", type=int, default=8)
    ap.add_argument("--F", default=None, help="comma list of F")
    args = ap.parse_args()
    Fs = [float(x) for x in args.F.split(",")] if args.F else F_GRID

    jobs = []
    for F in Fs:
        for drive in DRIVES:
            for s in range(args.seeds):
                jobs.append((F, args.N, args.T, drive, s))

    print("=" * 60)
    print("T4 — Thomson spacing repulsion controls")
    print("=" * 60)
    print(f"{len(jobs)} runs | F={Fs} N={args.N} T={args.T} seeds={args.seeds}")
    print(f"drives: {DRIVES}")
    print("Prediction: GUE / equispaced ≈ zeros << random  → repulsion, not ζ-special")
    print("DO NOT: cite as evidence that zeros are dynamically special")

    t0 = datetime.now(timezone.utc)
    with Pool(processes=max(1, os.cpu_count() or 1)) as pool:
        rows = []
        for i, r in enumerate(pool.imap_unordered(_job, jobs, chunksize=4), 1):
            rows.append(r)
            if i % 20 == 0 or i == len(jobs):
                el = (datetime.now(timezone.utc) - t0).total_seconds()
                print(f"  {i}/{len(jobs)}  {el:.0f}s", flush=True)

    with open(CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)

    import pandas as pd

    df = pd.DataFrame(rows)
    # dose table: mean KE_ratio by drive, F
    piv = df.groupby(["drive", "F"])["KE_ratio"].mean().unstack("F")
    piv = piv.reindex(list(DRIVES))
    piv.to_csv(OUT / "thomson_repulsion_T4_mean_KE_ratio.csv")
    print("\n=== mean KE_ratio (KE_late / baseline) ===")
    print(piv.round(3).to_string())

    # ratio to random (suppression factor)
    if "random_band" in piv.index:
        print("\n=== mean KE_ratio / random_band  (<1 = cooler than random) ===")
        rel = piv.div(piv.loc["random_band"], axis=1)
        print(rel.round(3).to_string())
        rel.to_csv(OUT / "thomson_repulsion_T4_vs_random.csv")

    # spacing diagnostics (one seed snapshot)
    d0 = build_T4_drives(n_z=N_Z, control_seed=0)
    print("\n=== spacing stats (seed 0 grids) ===")
    for name, (om, _) in d0.items():
        sp = spacing_stats(om)
        print(f"  {name:<16} min_sep={sp['min_sep']:.4f}  cv={sp['cv_sep']:.3f}")

    # simple verdict
    # At high F: if gue and equispaced both < 0.85 * random mean, repulsion hypothesis holds
    verdict = {}
    for F in Fs:
        sub = df[df.F == F]
        means = sub.groupby("drive")["KE_ratio"].mean()
        rnd = float(means.get("random_band", np.nan))
        verdict[str(F)] = {
            d: float(means[d]) for d in DRIVES if d in means
        }
        if np.isfinite(rnd) and rnd > 0:
            for d in ("riemann_zeros", "gue_synthetic", "equispaced"):
                if d in means:
                    verdict[str(F)][f"{d}_over_random"] = float(means[d] / rnd)

    # Gate: at F>=0.2, gue and equispaced both cooler than random (ratio < 0.9)
    high = [F for F in Fs if F >= 0.2]
    ok_gue = all(
        verdict[str(F)].get("gue_synthetic_over_random", 2.0) < 0.9 for F in high
    ) if high else False
    ok_eq = all(
        verdict[str(F)].get("equispaced_over_random", 2.0) < 0.9 for F in high
    ) if high else False
    ok_z = all(
        verdict[str(F)].get("riemann_zeros_over_random", 2.0) < 0.9 for F in high
    ) if high else False

    print("\n=== T4 gate (F≥0.2: grid/random < 0.9) ===")
    print(f"  zeros cooler than random : {ok_z}")
    print(f"  GUE cooler than random   : {ok_gue}")
    print(f"  equispaced cooler        : {ok_eq}")
    if ok_z and ok_gue and ok_eq:
        print("  VERDICT: repulsion hypothesis SUPPORTED — finding is about spacing,")
        print("           NOT that zeta zeros are dynamically special (DO NOT cite as such).")
        print("  Paper role: methodological note / mechanism section under that DO NOT.")
    elif ok_z and not (ok_gue and ok_eq):
        print("  VERDICT: zeros suppress but synthetic repulsion does NOT reproduce —")
        print("           ζ-specific claim remains open (still need care; may be other structure).")
    else:
        print("  VERDICT: mixed / null — re-check protocol before any claim.")

    meta = dict(
        script="run_thomson_repulsion_T4.py",
        run_utc=t0.isoformat(),
        claim_ref="CANONICAL_CLAIMS_FROZEN.md T4; ZERO_USAGE_AUDIT_2026-08-08.md",
        do_not="Do not cite as evidence that zeta zeros are dynamically special",
        prediction="GUE / equispaced reproduce zero-vs-random suppression → spacing not ζ-arithmetic",
        grid=dict(F=Fs, N=args.N, T=args.T, n_seeds=args.seeds, n_z=N_Z),
        drives=list(DRIVES),
        gates=dict(
            zeros_cooler=ok_z, gue_cooler=ok_gue, equispaced_cooler=ok_eq,
            high_F=high,
        ),
        verdict_supported_repulsion=bool(ok_z and ok_gue and ok_eq),
        zeros=catalog_info(),
        numpy=np.__version__,
    )
    (OUT / "thomson_repulsion_T4_meta.json").write_text(
        json.dumps(meta, indent=2), encoding="utf-8"
    )
    print(f"\nWrote {CSV}")
    print(f"Meta  {OUT / 'thomson_repulsion_T4_meta.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
