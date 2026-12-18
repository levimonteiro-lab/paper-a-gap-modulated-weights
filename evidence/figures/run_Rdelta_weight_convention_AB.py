#!/usr/bin/env python3
"""
Step C — A/B gap-weight convention under fixed S1 + mode=log.

  * density:  w = max(1 + k * g/log p, floor)     [paper canonical / skeleton]
  * mean_norm: w = max(1 + k * g/<g>, floor)      [g_tilde used in some audits]

Same N_P, S1_REF calibrated *per convention* at k=-0.5 floored design
(so each arm equalises to its own design budget — fair within convention).

Also report a cross-check: mean_norm weights rescaled to density S1_REF
(optional fairness across conventions).
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import spectral_audit_skeleton as sk  # noqa: E402

OUT = HERE / "audit_out"
OUT.mkdir(exist_ok=True)

MODE = "log"
DELTA = sk.DELTA_TRIAD
K_LIST = [-0.50, -0.25, 0.00]
N_SHUFFLE = 10
SEEDS = list(range(N_SHUFFLE))
FLOOR = sk.FLOOR
K_DESIGN = sk.K_DESIGN

primes = sk.primes
gaps = sk.gaps
logp = sk.logp
g_mean = float(np.mean(gaps))
g_tilde = gaps / (g_mean + 1e-30)


def w_density(k: float, g_arr: np.ndarray | None = None) -> np.ndarray:
    """Canonical: 1 + k g/log p, floored."""
    g = gaps if g_arr is None else g_arr
    return np.maximum(1.0 + k * (g / logp), FLOOR)


def w_mean_norm(k: float, g_arr: np.ndarray | None = None) -> np.ndarray:
    """Alternate: 1 + k g/<g>, floored (g_tilde convention)."""
    g = gaps if g_arr is None else g_arr
    gt = g / (float(np.mean(g)) + 1e-30)
    return np.maximum(1.0 + k * gt, FLOOR)


def s1_ref_for(w_fn) -> float:
    w = w_fn(K_DESIGN)
    ref = sk.S1_budget(w)
    if ref <= sk.S1_REF_MIN:
        raise ValueError(f"bad S1_REF {ref}")
    return ref


def rd(w: np.ndarray, delta: float = DELTA) -> float:
    return sk.R_delta_triad(w, delta=delta, mode=MODE)


def eval_block(convention: str, w_fn, s1_ref: float, k: float) -> list[dict]:
    rows = []
    # gap
    w_raw = w_fn(k)
    w = sk.S1_normalize(w_raw, s1_ref)
    fl = 100.0 * sk.floor_fraction(w_raw, floor=FLOOR)
    rows.append(
        {
            "convention": convention,
            "s1_ref_source": "own_design",
            "k": k,
            "scheme": "gap",
            "Rd_S1": rd(w),
            "Rd_S1_std": 0.0,
            "floor_pct": fl,
            "S1_REF_used": s1_ref,
            "n": 1,
        }
    )
    # uniform
    w_u = sk.S1_normalize(np.ones_like(primes), s1_ref)
    rows.append(
        {
            "convention": convention,
            "s1_ref_source": "own_design",
            "k": k,
            "scheme": "uniform",
            "Rd_S1": rd(w_u),
            "Rd_S1_std": 0.0,
            "floor_pct": 0.0,
            "S1_REF_used": s1_ref,
            "n": 1,
        }
    )
    # shuffle: permute gaps then same convention
    rds = []
    for s in SEEDS:
        rng = np.random.default_rng(s)
        g_sh = rng.permutation(gaps)
        if convention == "density":
            wr = w_density(k, g_arr=g_sh)
        else:
            wr = w_mean_norm(k, g_arr=g_sh)
        rds.append(rd(sk.S1_normalize(wr, s1_ref)))
    rds = np.asarray(rds, float)
    rows.append(
        {
            "convention": convention,
            "s1_ref_source": "own_design",
            "k": k,
            "scheme": "shuffle",
            "Rd_S1": float(np.mean(rds)),
            "Rd_S1_std": float(np.std(rds, ddof=1)) if rds.size > 1 else 0.0,
            "floor_pct": float("nan"),
            "S1_REF_used": s1_ref,
            "n": int(rds.size),
        }
    )
    return rows


def main() -> None:
    print("=== Step C: weight convention A/B  density (g/log p) vs mean_norm (g/<g>) ===")
    print(f"N_P={sk.N_P}  mode={MODE}  DELTA={DELTA}  FLOOR={FLOOR}  N_SHUFFLE={N_SHUFFLE}")
    print(f"k={K_LIST}  <g>={g_mean:.4f}\n")

    s1_den = s1_ref_for(w_density)
    s1_mn = s1_ref_for(w_mean_norm)
    print(f"S1_REF density design  = {s1_den:.6f}")
    print(f"S1_REF mean_norm design= {s1_mn:.6f}")
    print(f"S1_REF skeleton (density) = {sk.S1_REF:.6f}\n")

    rows: list[dict] = []
    for conv, fn, s1r in (
        ("density", w_density, s1_den),
        ("mean_norm", w_mean_norm, s1_mn),
    ):
        for k in K_LIST:
            block = eval_block(conv, fn, s1r, k)
            rows.extend(block)
            by = {r["scheme"]: r for r in block}
            print(
                f"  [{conv:9s}] k={k:+.2f}  "
                f"gap={by['gap']['Rd_S1']:.4f}  "
                f"uni={by['uniform']['Rd_S1']:.4f}  "
                f"shuf={by['shuffle']['Rd_S1']:.4f}±{by['shuffle']['Rd_S1_std']:.4f}  "
                f"floor={by['gap']['floor_pct']:.1f}%"
            )

    # Decision table
    print("\n=== ORDERING (own S1_REF per convention) ===")
    print(
        f"{'conv':>10} {'k':>6} {'gap':>8} {'uni':>8} {'shuf':>8}  "
        f"{'g<u':>5} {'g<s':>5} {'valid':>6}"
    )
    decisions = []
    for conv in ("density", "mean_norm"):
        for k in K_LIST:
            by = {
                r["scheme"]: r
                for r in rows
                if r["convention"] == conv and abs(r["k"] - k) < 1e-12
            }
            g, u, s = by["gap"], by["uniform"], by["shuffle"]
            valid = g["floor_pct"] <= 20.0
            gu = g["Rd_S1"] < u["Rd_S1"]
            gs = g["Rd_S1"] < s["Rd_S1"]
            print(
                f"{conv:>10} {k:+6.2f} {g['Rd_S1']:8.4f} {u['Rd_S1']:8.4f} "
                f"{s['Rd_S1']:8.4f}  {str(gu):>5} {str(gs):>5} "
                f"{'OK' if valid else 'NO':>6}"
            )
            decisions.append(
                {
                    "convention": conv,
                    "k": k,
                    "Rd_gap": g["Rd_S1"],
                    "Rd_uni": u["Rd_S1"],
                    "Rd_shuf": s["Rd_S1"],
                    "Rd_shuf_std": s["Rd_S1_std"],
                    "gap_lt_uni": gu,
                    "gap_lt_shuf": gs,
                    "floor_pct": g["floor_pct"],
                    "design_valid": valid,
                    "S1_REF_used": g["S1_REF_used"],
                }
            )

    print("\n=== HEADLINE k=-0.5 ===")
    for conv in ("density", "mean_norm"):
        d = next(x for x in decisions if x["convention"] == conv and abs(x["k"] + 0.5) < 1e-12)
        print(
            f"  [{conv}] gap={d['Rd_gap']:.4f}  uni={d['Rd_uni']:.4f}  "
            f"shuf={d['Rd_shuf']:.4f}±{d['Rd_shuf_std']:.4f}  "
            f"g<u={d['gap_lt_uni']}  g<s={d['gap_lt_shuf']}  "
            f"floor={d['floor_pct']:.1f}%  S1_REF={d['S1_REF_used']:.4f}"
        )

    # Cross-check: mean_norm weights forced to density S1_REF
    print("\n=== CROSS-CHECK: mean_norm weights → density S1_REF ===")
    for k in K_LIST:
        w_raw = w_mean_norm(k)
        w = sk.S1_normalize(w_raw, s1_den)
        g = sk.R_delta_triad(w, delta=DELTA, mode=MODE)
        u = sk.R_delta_triad(
            sk.S1_normalize(np.ones_like(primes), s1_den), delta=DELTA, mode=MODE
        )
        rds = []
        for s in SEEDS:
            rng = np.random.default_rng(s)
            wr = w_mean_norm(k, g_arr=rng.permutation(gaps))
            rds.append(sk.R_delta_triad(sk.S1_normalize(wr, s1_den), delta=DELTA, mode=MODE))
        sm, ss = float(np.mean(rds)), float(np.std(rds, ddof=1))
        fl = 100.0 * sk.floor_fraction(w_raw, floor=FLOOR)
        print(
            f"  mean_norm@S1_den k={k:+.2f}  gap={g:.4f}  uni={u:.4f}  "
            f"shuf={sm:.4f}±{ss:.4f}  g<u={g<u}  g<s={g<sm}  floor={fl:.1f}%"
        )
        rows.append(
            {
                "convention": "mean_norm",
                "s1_ref_source": "density_design",
                "k": k,
                "scheme": "gap",
                "Rd_S1": g,
                "Rd_S1_std": 0.0,
                "floor_pct": fl,
                "S1_REF_used": s1_den,
                "n": 1,
            }
        )
        rows.append(
            {
                "convention": "mean_norm",
                "s1_ref_source": "density_design",
                "k": k,
                "scheme": "uniform",
                "Rd_S1": u,
                "Rd_S1_std": 0.0,
                "floor_pct": 0.0,
                "S1_REF_used": s1_den,
                "n": 1,
            }
        )
        rows.append(
            {
                "convention": "mean_norm",
                "s1_ref_source": "density_design",
                "k": k,
                "scheme": "shuffle",
                "Rd_S1": sm,
                "Rd_S1_std": ss,
                "floor_pct": float("nan"),
                "S1_REF_used": s1_den,
                "n": N_SHUFFLE,
            }
        )

    out_csv = OUT / "stepC_Rdelta_weight_convention_AB.csv"
    # flatten extra keys consistently
    keys = [
        "convention", "s1_ref_source", "k", "scheme", "Rd_S1", "Rd_S1_std",
        "floor_pct", "S1_REF_used", "n",
    ]
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({kk: r.get(kk) for kk in keys})

    out_dec = OUT / "stepC_Rdelta_weight_convention_decisions.csv"
    with out_dec.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(decisions[0].keys()))
        w.writeheader()
        w.writerows(decisions)

    meta = {
        "step": "C",
        "purpose": "A/B gap weight convention density g/logp vs mean_norm g/<g>",
        "MODE": MODE,
        "DELTA": DELTA,
        "N_P": sk.N_P,
        "S1_REF_density": s1_den,
        "S1_REF_mean_norm": s1_mn,
        "K_LIST": K_LIST,
        "decisions": decisions,
    }
    (OUT / "stepC_Rdelta_weight_convention_meta.json").write_text(
        json.dumps(meta, indent=2), encoding="utf-8"
    )
    print(f"\nSaved:\n  {out_csv}\n  {out_dec}\n  {OUT / 'stepC_Rdelta_weight_convention_meta.json'}")


if __name__ == "__main__":
    main()
