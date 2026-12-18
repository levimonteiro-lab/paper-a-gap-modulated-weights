"""
EXP-2D-0 — pre-flight go/no-go for CAMPAIGN-2D plants.

Assertions (PREREGISTRATION_2D_GAP_FORCING.md §2 / §2b):
  1. n_cells_hit > 0
  2. ||F_gap|| > 0
  3. not allclose(F_gap, F_shuffle)  (non-invariance under gap shuffle)
  4. band_lo >= K.min() and band_hi <= K.max()  (P2 grid)

Fail any ⇒ plant BLOCKED. No parameter tuning to pass.
"""
from __future__ import annotations

import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from common_weights import SEED_BASE, primes_hash, first_primes
from nova_prime_spectral_p2 import NovaPrimeSpectralP2
from plasma_onsager_p1 import force_vector_for_assert, band_of_primes, M_PRIMES_P1

OUT = Path(__file__).resolve().parent / "out"
OUT.mkdir(exist_ok=True)


def check_p2(n_shuffle_seeds: int = 20) -> dict:
    print("=" * 60)
    print("EXP-2D-0  plant P2  (NovaPrimeSpectral live)")
    print("=" * 60)

    F_gap, info_gap = NovaPrimeSpectralP2.build_force_static(arm="gap", seed=SEED_BASE)
    n_cells = info_gap["n_cells_hit"]
    norm_g = info_gap["norm_F"]
    band_lo = info_gap["band_lo"]
    band_hi = info_gap["band_hi"]
    K_min = info_gap["K_min"]
    K_max = info_gap["K_max"]

    print(f"  K ∈ [{K_min:.6g}, {K_max:.6g}]")
    print(f"  band [{band_lo:.4f}, {band_hi:.4f}]  (frac hi={info_gap['band_hi_frac_effective']})")
    print(f"  k_targets ∈ [{info_gap['k_targets_min']:.4f}, {info_gap['k_targets_max']:.4f}]")
    print(f"  n_cells_hit = {n_cells}")
    print(f"  ||F_gap||   = {norm_g:.6g}")
    print(f"  σ0          = {info_gap['sigma0']:.4f}")
    print(f"  S1          = {info_gap['S1']:.6f}  m_eff={info_gap['m_eff']:.3f}")

    asserts = {}
    asserts["support_cells"] = n_cells > 0
    asserts["support_norm"] = norm_g > 0
    asserts["band_in_grid"] = (band_lo >= K_min - 1e-12) and (band_hi <= K_max + 1e-12)

    rel_diffs = []
    any_close = False
    for s in range(n_shuffle_seeds):
        seed = SEED_BASE + s
        F_s, info_s = NovaPrimeSpectralP2.build_force_static(
            arm="shuffle-gaps", seed=seed
        )
        if np.allclose(F_gap, F_s):
            any_close = True
        denom = norm_g if norm_g > 0 else 1.0
        rel = float(np.max(np.abs(F_gap - F_s)) / denom)
        rel_diffs.append(rel)

    asserts["non_invariance"] = (not any_close) and (min(rel_diffs) > 0)
    rel_arr = np.asarray(rel_diffs)

    print(f"  max|ΔF|/||F|| over {n_shuffle_seeds} shuffles:")
    print(f"    min={rel_arr.min():.6g}  median={np.median(rel_arr):.6g}  max={rel_arr.max():.6g}")

    # legacy bug probe: unit-cycle grid would give |K|≤0.707 and n_cells=0
    asserts["fftfreq_fixed"] = K_max > 1.0

    all_pass = all(asserts.values())
    for name, ok in asserts.items():
        print(f"  ASSERT {name:20s}  {'PASS' if ok else 'FAIL'}")

    print(f"  → P2 EXP-2D-0: {'GREEN' if all_pass else 'BLOCKED'}")

    return {
        "plant": "P2",
        "status": "GREEN" if all_pass else "BLOCKED",
        "asserts": asserts,
        "info_gap": {k: v for k, v in info_gap.items() if not isinstance(v, np.ndarray)},
        "rel_diff_shuffle": {
            "n_seeds": n_shuffle_seeds,
            "min": float(rel_arr.min()),
            "median": float(np.median(rel_arr)),
            "max": float(rel_arr.max()),
            "all": [float(x) for x in rel_arr],
        },
        "timestamp": datetime.now(timezone.utc).isoformat(),
    }


def check_p1(n_shuffle_seeds: int = 20) -> dict:
    print("=" * 60)
    print("EXP-2D-0  plant P1  (Plasma Onsager live)")
    print("=" * 60)

    a_gap, info_gap = force_vector_for_assert("gap", seed=SEED_BASE)
    primes = first_primes(M_PRIMES_P1)
    blo, bhi = band_of_primes(primes)
    n_cells = info_gap["n_cells_hit"]
    norm_g = float(np.linalg.norm(a_gap))

    print(f"  primes = {primes.tolist()}")
    print(f"  freq band p·ln p ∈ [{blo:.4f}, {bhi:.4f}]")
    print(f"  n_modes     = {n_cells}")
    print(f"  ||a_gap||   = {norm_g:.6g}")
    print(f"  S1          = {info_gap['S1']:.6f}  m_eff={info_gap['m_eff']:.3f}")

    asserts = {}
    asserts["support_cells"] = n_cells > 0
    asserts["support_norm"] = norm_g > 0
    asserts["band_declared"] = bhi > blo > 0

    rel_diffs = []
    any_close = False
    for s in range(n_shuffle_seeds):
        seed = SEED_BASE + s
        a_s, _ = force_vector_for_assert("shuffle-gaps", seed=seed)
        if np.allclose(a_gap, a_s):
            any_close = True
        denom = norm_g if norm_g > 0 else 1.0
        rel = float(np.max(np.abs(a_gap - a_s)) / denom)
        rel_diffs.append(rel)

    asserts["non_invariance"] = (not any_close) and (min(rel_diffs) > 0)
    rel_arr = np.asarray(rel_diffs)
    print(f"  max|Δa|/||a|| over {n_shuffle_seeds} shuffles:")
    print(f"    min={rel_arr.min():.6g}  median={np.median(rel_arr):.6g}  max={rel_arr.max():.6g}")

    all_pass = all(asserts.values())
    for name, ok in asserts.items():
        print(f"  ASSERT {name:20s}  {'PASS' if ok else 'FAIL'}")
    print(f"  → P1 EXP-2D-0: {'GREEN' if all_pass else 'BLOCKED'}")

    return {
        "plant": "P1",
        "status": "GREEN" if all_pass else "BLOCKED",
        "asserts": asserts,
        "info_gap": {
            k: (float(v) if isinstance(v, (float, np.floating)) else v)
            for k, v in info_gap.items()
            if k not in ("amps", "omegas", "gaps_used")
        },
        "band_p_ln_p": [blo, bhi],
        "primes": primes.tolist(),
        "primes_hash": primes_hash(primes),
        "rel_diff_shuffle": {
            "n_seeds": n_shuffle_seeds,
            "min": float(rel_arr.min()),
            "median": float(np.median(rel_arr)),
            "max": float(rel_arr.max()),
            "all": [float(x) for x in rel_arr],
        },
        "timestamp": datetime.now(timezone.utc).isoformat(),
    }


def main():
    p1 = check_p1()
    print()
    p2 = check_p2()

    report = {
        "experiment": "EXP-2D-0",
        "claim_id": "CAMPAIGN-2D-preflight",
        "status": "GREEN" if (p1["status"] == "GREEN" and p2["status"] == "GREEN") else "PARTIAL",
        "P1": p1,
        "P2": p2,
        "gate": {
            "P2_counts_as_replica": p2["status"] == "GREEN",
            "full_P1_P2_campaign_allowed": p2["status"] == "GREEN",
            "P1_partial_allowed": p1["status"] == "GREEN",
        },
        "protocol": "PREREGISTRATION_2D_GAP_FORCING.md §2",
        "feeds_frozen_text": False,
    }
    # overall green only if both pass; but report status more precisely
    if p1["status"] == "GREEN" and p2["status"] == "GREEN":
        report["status"] = "GREEN"
    elif p1["status"] == "GREEN" or p2["status"] == "GREEN":
        report["status"] = "PARTIAL"
    else:
        report["status"] = "BLOCKED"

    out_path = OUT / "EXP_2D_0_meta.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)

    md = OUT / "EXP_2D_0_RESULT.md"
    with open(md, "w", encoding="utf-8") as f:
        f.write("# EXP-2D-0 — pre-flight\n\n")
        f.write(f"**Overall:** `{report['status']}`\n\n")
        f.write(f"| plant | status | support cells | support norm | non-invariance |\n")
        f.write(f"|---|---|---|---|---|\n")
        for tag, r in [("P1", p1), ("P2", p2)]:
            a = r["asserts"]
            f.write(
                f"| {tag} | **{r['status']}** | "
                f"{'PASS' if a.get('support_cells') else 'FAIL'} | "
                f"{'PASS' if a.get('support_norm') else 'FAIL'} | "
                f"{'PASS' if a.get('non_invariance') else 'FAIL'} |\n"
            )
        f.write("\n## Gate\n\n")
        f.write(f"- P1 partial campaign allowed: **{report['gate']['P1_partial_allowed']}**\n")
        f.write(f"- P2 counts as replica: **{report['gate']['P2_counts_as_replica']}**\n")
        f.write(f"- Full P1+P2 campaign allowed: **{report['gate']['full_P1_P2_campaign_allowed']}**\n")
        f.write("\n## P2 detail\n\n")
        ig = p2["info_gap"]
        f.write(f"- K_max = {ig.get('K_max')}\n")
        f.write(f"- band = [{ig.get('band_lo')}, {ig.get('band_hi')}]\n")
        f.write(f"- n_cells_hit = {ig.get('n_cells_hit')}\n")
        f.write(f"- ||F|| = {ig.get('norm_F')}\n")
        rd = p2["rel_diff_shuffle"]
        f.write(
            f"- max|ΔF|/||F|| shuffle: min={rd['min']:.6g}, "
            f"median={rd['median']:.6g}, max={rd['max']:.6g}\n"
        )
        f.write("\nFull JSON: `out/EXP_2D_0_meta.json`\n")

    print()
    print(f"Wrote {out_path}")
    print(f"Wrote {md}")
    print(f"OVERALL: {report['status']}")

    # exit 0 only if P2 green (the unlock criterion); P1 green is also required for partial
    if p2["status"] != "GREEN":
        sys.exit(2)
    if p1["status"] != "GREEN":
        sys.exit(3)
    sys.exit(0)


if __name__ == "__main__":
    main()
