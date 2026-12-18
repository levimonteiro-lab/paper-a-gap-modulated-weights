#!/usr/bin/env python3
"""
Step A — A/B definition of R_δ at fixed N_p (cheap).

Compare, under the same S1 protocol and weights:
  * mode='log'    : ω = ln p,  |Δω| ≤ δ  (absolute, log-frequency units)
  * mode='linear' : ω = p,     |Δω| ≤ δ|target|  (relative, additive primes)

Schemes: gap_floor, uniform, shuffle (N_SHUFFLE seeds)
k-neighbourhood: design-valid region around k≈-0.5

Does NOT scale N_p or dynamical t — definition first.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

# Reuse skeleton helpers (import without running main)
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import spectral_audit_skeleton as sk  # noqa: E402

OUT = HERE / "audit_out"
OUT.mkdir(exist_ok=True)

# ---- Step A config (small, focused) ----
K_LIST = [-0.50, -0.25, 0.00]
DELTA = sk.DELTA_TRIAD  # 0.1 — same numeric value, different interpretation
N_SHUFFLE = 10
SHUFFLE_SEEDS = list(range(N_SHUFFLE))
MODES = ("log", "linear")
SCHEMES = ("gap", "uniform", "shuffle")


def eval_scheme(mode: str, k: float, scheme: str) -> dict:
    if scheme == "gap":
        w_raw = sk.weights_gap(k, floor=sk.FLOOR)
        w = sk.S1_normalize(w_raw, sk.S1_REF)
        rd = sk.R_delta_triad(w, delta=DELTA, mode=mode)
        fl = 100.0 * sk.floor_fraction(w_raw)
        return {
            "mode": mode,
            "k": k,
            "scheme": scheme,
            "Rd_S1": rd,
            "Rd_S1_mean": rd,
            "Rd_S1_std": 0.0,
            "floor_pct": fl,
            "n": 1,
        }
    if scheme == "uniform":
        w_raw = sk.weights_uniform()
        w = sk.S1_normalize(w_raw, sk.S1_REF)
        rd = sk.R_delta_triad(w, delta=DELTA, mode=mode)
        return {
            "mode": mode,
            "k": k,
            "scheme": scheme,
            "Rd_S1": rd,
            "Rd_S1_mean": rd,
            "Rd_S1_std": 0.0,
            "floor_pct": 0.0,
            "n": 1,
        }
    # shuffle ensemble
    rds = []
    for s in SHUFFLE_SEEDS:
        w_raw = sk.weights_shuffle(k, seed=s, floor=sk.FLOOR)
        w = sk.S1_normalize(w_raw, sk.S1_REF)
        rds.append(sk.R_delta_triad(w, delta=DELTA, mode=mode))
    rds = np.asarray(rds, float)
    return {
        "mode": mode,
        "k": k,
        "scheme": scheme,
        "Rd_S1": float(np.mean(rds)),
        "Rd_S1_mean": float(np.mean(rds)),
        "Rd_S1_std": float(np.std(rds, ddof=1)) if rds.size > 1 else 0.0,
        "floor_pct": float("nan"),
        "n": int(rds.size),
    }


def main() -> None:
    print("=== Step A: R_δ A/B  log(abs δ) vs linear(rel δ) ===")
    print(
        f"N_P={sk.N_P}  S1_REF={sk.S1_REF:.4f}  FLOOR={sk.FLOOR}  "
        f"DELTA={DELTA}  N_SHUFFLE={N_SHUFFLE}"
    )
    print(f"k list={K_LIST}")
    print(
        "log:    |ln p_i + ln p_j - ln p_k| ≤ δ  (δ absolute in log units)\n"
        "linear: |p_i+p_j-p_k| ≤ δ|p_i+p_j|     (δ relative)\n"
    )

    rows = []
    for mode in MODES:
        for k in K_LIST:
            for sch in SCHEMES:
                r = eval_scheme(mode, k, sch)
                r.update(
                    {
                        "S1_REF": float(sk.S1_REF),
                        "SEED": int(sk.SEED),
                        "N_P": int(sk.N_P),
                        "N_Z": int(sk.N_Z),
                        "DELTA": float(DELTA),
                        "N_SHUFFLE": int(N_SHUFFLE),
                        "FLOOR": float(sk.FLOOR),
                        "delta_interpretation": (
                            "absolute_log_frequency"
                            if mode == "log"
                            else "relative_linear"
                        ),
                    }
                )
                rows.append(r)
                if sch == "shuffle":
                    print(
                        f"  mode={mode:6s} k={k:+.2f} {sch:8s}  "
                        f"Rd={r['Rd_S1_mean']:.4f}±{r['Rd_S1_std']:.4f}  n={r['n']}"
                    )
                else:
                    print(
                        f"  mode={mode:6s} k={k:+.2f} {sch:8s}  "
                        f"Rd={r['Rd_S1']:.4f}  floor={r['floor_pct']:.1f}%"
                    )

    # Decision table: gap vs uni vs shuf at each (mode, k)
    print("\n=== ORDERING (lower R_δ = less triad leakage) ===")
    print(f"{'mode':>6} {'k':>6} {'gap':>8} {'uni':>8} {'shuf':>8}  "
          f"{'gap<uni':>8} {'gap<shuf':>9} {'valid':>6}")
    decisions = []
    for mode in MODES:
        for k in K_LIST:
            by = {
                r["scheme"]: r
                for r in rows
                if r["mode"] == mode and abs(r["k"] - k) < 1e-12
            }
            g, u, s = by["gap"], by["uniform"], by["shuffle"]
            fl = g["floor_pct"]
            valid = fl <= 20.0
            g_u = g["Rd_S1_mean"] < u["Rd_S1_mean"]
            g_s = g["Rd_S1_mean"] < s["Rd_S1_mean"]
            print(
                f"{mode:>6} {k:+6.2f} {g['Rd_S1_mean']:8.4f} {u['Rd_S1_mean']:8.4f} "
                f"{s['Rd_S1_mean']:8.4f}  {str(g_u):>8} {str(g_s):>9} "
                f"{'OK' if valid else 'NO':>6}"
            )
            decisions.append(
                {
                    "mode": mode,
                    "k": k,
                    "Rd_gap": g["Rd_S1_mean"],
                    "Rd_uni": u["Rd_S1_mean"],
                    "Rd_shuf_mean": s["Rd_S1_mean"],
                    "Rd_shuf_std": s["Rd_S1_std"],
                    "gap_lt_uni": g_u,
                    "gap_lt_shuf": g_s,
                    "floor_pct": fl,
                    "design_valid": valid,
                }
            )

    # Design-only headline
    print("\n=== HEADLINE at k=-0.5 (design-valid if floor≤20%) ===")
    for mode in MODES:
        d = next(x for x in decisions if x["mode"] == mode and abs(x["k"] + 0.5) < 1e-12)
        print(
            f"  [{mode}] gap={d['Rd_gap']:.4f}  uni={d['Rd_uni']:.4f}  "
            f"shuf={d['Rd_shuf_mean']:.4f}±{d['Rd_shuf_std']:.4f}  "
            f"gap<uni={d['gap_lt_uni']}  gap<shuf={d['gap_lt_shuf']}  "
            f"floor={d['floor_pct']:.1f}%"
        )

    out_csv = OUT / "stepA_Rdelta_AB_log_vs_linear.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    out_dec = OUT / "stepA_Rdelta_AB_decisions.csv"
    with out_dec.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(decisions[0].keys()))
        w.writeheader()
        w.writerows(decisions)

    meta = {
        "step": "A",
        "purpose": "A/B R_delta definition: log abs-δ vs linear rel-δ",
        "N_P": sk.N_P,
        "S1_REF": float(sk.S1_REF),
        "DELTA": DELTA,
        "K_LIST": K_LIST,
        "N_SHUFFLE": N_SHUFFLE,
        "decisions": decisions,
    }
    (OUT / "stepA_Rdelta_AB_meta.json").write_text(
        json.dumps(meta, indent=2), encoding="utf-8"
    )
    print(f"\nSaved:\n  {out_csv}\n  {out_dec}\n  {OUT / 'stepA_Rdelta_AB_meta.json'}")


if __name__ == "__main__":
    main()
