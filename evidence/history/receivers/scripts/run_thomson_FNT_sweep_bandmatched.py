#!/usr/bin/env python3
"""
Thomson F x N x T sweep under the CORRECTED (band-matched) drive construction.

Replaces supplement/table_zeros_F_x_N_T160.*, which was built with the legacy
raw-gamma drive (ZERO_USAGE_AUDIT_2026-08-08.md, Achado 1).

Every cell carries a random band-matched control of equal cardinality (lock
rule Z3), so "the zero grid does X" is always measured against "an arbitrary
grid in the same band does X".

Usage (chunked, because the box has 2 cores):
    python3 run_thomson_FNT_sweep_bandmatched.py --T 40
    python3 run_thomson_FNT_sweep_bandmatched.py --T 160 --N 8,16
    python3 run_thomson_FNT_sweep_bandmatched.py --T 160 --N 30
Rows append to sweep_out/thomson_FNT_bandmatched.csv.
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
    ThomsonConfig, build_drives, drive_stats, simulate, baseline_ke,
    gap_weights, floor_fraction, PRIMES_DEFAULT, K_DESIGN,
)
from zeros_catalog import catalog_info  # noqa: E402

OUT = HERE / "sweep_out"
OUT.mkdir(parents=True, exist_ok=True)
CSV = OUT / "thomson_FNT_bandmatched.csv"

F_GRID = [0.02, 0.05, 0.10, 0.20, 0.40, 0.80]
N_GRID = [8, 16, 30]
T_GRID = [40.0, 160.0]
N_SEEDS = 6
N_Z = 8
SEED0 = 4200

FIELDS = ["F", "N", "T", "drive", "seed", "n_modes", "band_lo", "band_hi",
          "sum_a2", "max_abs_a", "status", "KE_late", "KE_max", "KE_final",
          "rmax_late", "pinned_late", "KE_baseline", "KE_ratio"]


def _job(args):
    F, N, T, drive, seed = args
    cfg = ThomsonConfig(N=N, T_MAX=T, F_AMP=F)
    # random_band: `seed` selects the grid; arithmetic drives: `seed` selects phases
    cseed = seed if drive == "random_band" else 0
    d = build_drives(PRIMES_DEFAULT, n_z=N_Z, k=K_DESIGN, control_seed=cseed)
    om, a = d[drive]
    r = simulate(om, a, cfg, seed=SEED0 + seed)
    st = drive_stats(om, a)
    base = baseline_ke(cfg, seed=SEED0 + seed)
    return dict(F=F, N=N, T=T, drive=drive, seed=seed, **st, **r,
                KE_baseline=base,
                KE_ratio=(r["KE_late"] / base if base > 0 else float("nan")))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--T", default=None, help="comma list, e.g. 40 or 160")
    ap.add_argument("--N", default=None, help="comma list, e.g. 8,16")
    ap.add_argument("--F", default=None, help="comma list")
    a = ap.parse_args()
    Ts = [float(x) for x in a.T.split(",")] if a.T else T_GRID
    Ns = [int(x) for x in a.N.split(",")] if a.N else N_GRID
    Fs = [float(x) for x in a.F.split(",")] if a.F else F_GRID

    jobs = []
    for T in Ts:
        for N in Ns:
            for F in Fs:
                for drive in ("dirichlet", "von_mangoldt", "riemann_zeros"):
                    for s in range(N_SEEDS):
                        jobs.append((F, N, T, drive, s))
                for s in range(N_SEEDS):
                    jobs.append((F, N, T, "random_band", s))

    print(f"{len(jobs)} runs | F={Fs} N={Ns} T={Ts} | seeds={N_SEEDS}")
    t0 = datetime.now(timezone.utc)
    with Pool(processes=max(1, os.cpu_count() or 1)) as pool:
        rows = []
        for i, r in enumerate(pool.imap_unordered(_job, jobs, chunksize=4), 1):
            rows.append(r)
            if i % 50 == 0 or i == len(jobs):
                el = (datetime.now(timezone.utc) - t0).total_seconds()
                print(f"  {i}/{len(jobs)}  {el:.0f}s", flush=True)

    new = not CSV.exists()
    with open(CSV, "a", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        if new:
            w.writeheader()
        w.writerows(rows)

    w_des = gap_weights(PRIMES_DEFAULT, K_DESIGN)
    meta = dict(script="run_thomson_FNT_sweep_bandmatched.py",
                run_utc=t0.isoformat(),
                supersedes="supplement/table_zeros_F_x_N_T160.* (legacy raw-gamma drive)",
                audit_ref="ZERO_USAGE_AUDIT_2026-08-08.md",
                construction=dict(
                    band="gamma affinely mapped into {ln p} (lock Z1)",
                    budget="equal injected power sum a^2 (lock Z2)",
                    control="random band-matched, equal cardinality (lock Z3)"),
                grid=dict(F=Fs, N=Ns, T=Ts, n_seeds=N_SEEDS, n_z=N_Z, seed0=SEED0),
                weights=dict(k=K_DESIGN, floor_pct=100 * floor_fraction(w_des),
                             primes=PRIMES_DEFAULT.tolist()),
                zeros=catalog_info(), numpy=np.__version__)
    (OUT / "thomson_FNT_bandmatched_meta.json").write_text(
        json.dumps(meta, indent=2), encoding="utf-8")
    print(f"appended {len(rows)} rows -> {CSV}")


if __name__ == "__main__":
    main()
