#!/usr/bin/env python3
"""
Step B — Sweep of δ in mode='log' (absolute log-frequency units)
around the design anchor k≈-0.5.

Question: is there a δ window where gap R_δ < shuffle R_δ under S1,
or is the Step-A inversion (shuffle lower) stable across δ?

Does not scale N_p / dynamical t.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import spectral_audit_skeleton as sk  # noqa: E402

OUT = HERE / "audit_out"
OUT.mkdir(exist_ok=True)

MODE = "log"
K_LIST = [-0.50, -0.25, 0.00]
# absolute δ in log-frequency units (ln p)
DELTA_LIST = [0.02, 0.05, 0.08, 0.10, 0.15, 0.20, 0.30, 0.50]
N_SHUFFLE = 10
SHUFFLE_SEEDS = list(range(N_SHUFFLE))


def rd_gap(k: float, delta: float) -> tuple[float, float]:
    w_raw = sk.weights_gap(k, floor=sk.FLOOR)
    w = sk.S1_normalize(w_raw, sk.S1_REF)
    return sk.R_delta_triad(w, delta=delta, mode=MODE), 100.0 * sk.floor_fraction(w_raw)


def rd_uni(delta: float) -> float:
    w = sk.S1_normalize(sk.weights_uniform(), sk.S1_REF)
    return sk.R_delta_triad(w, delta=delta, mode=MODE)


def rd_shuf(k: float, delta: float) -> tuple[float, float]:
    rds = []
    for s in SHUFFLE_SEEDS:
        w = sk.S1_normalize(sk.weights_shuffle(k, seed=s, floor=sk.FLOOR), sk.S1_REF)
        rds.append(sk.R_delta_triad(w, delta=delta, mode=MODE))
    rds = np.asarray(rds, float)
    return float(np.mean(rds)), float(np.std(rds, ddof=1) if rds.size > 1 else 0.0)


def main() -> None:
    print("=== Step B: δ-sweep in mode=log (absolute log-frequency) ===")
    print(
        f"N_P={sk.N_P}  S1_REF={sk.S1_REF:.4f}  FLOOR={sk.FLOOR}  "
        f"N_SHUFFLE={N_SHUFFLE}  mode={MODE}"
    )
    print(f"k={K_LIST}")
    print(f"delta={DELTA_LIST}  (absolute |Δω| ≤ δ, ω=ln p)\n")

    rows = []
    for k in K_LIST:
        for delta in DELTA_LIST:
            g, fl = rd_gap(k, delta)
            u = rd_uni(delta)
            sm, ss = rd_shuf(k, delta)
            g_u = g < u
            g_s = g < sm
            # shuffle CI rough: mean ± std (not bootstrap; ensemble size 10)
            # gap < shuf if g < sm - ss (strict) optional
            row = {
                "mode": MODE,
                "k": float(k),
                "delta": float(delta),
                "Rd_gap": g,
                "Rd_uni": u,
                "Rd_shuf_mean": sm,
                "Rd_shuf_std": ss,
                "gap_lt_uni": g_u,
                "gap_lt_shuf": g_s,
                "gap_lt_shuf_mean_minus_std": g < (sm - ss),
                "floor_pct": fl,
                "design_valid": fl <= 20.0,
                "S1_REF": float(sk.S1_REF),
                "SEED": int(sk.SEED),
                "N_P": int(sk.N_P),
                "N_SHUFFLE": int(N_SHUFFLE),
                "FLOOR": float(sk.FLOOR),
                "delta_interpretation": "absolute_log_frequency",
            }
            rows.append(row)
            print(
                f"  k={k:+.2f} δ={delta:.2f}  "
                f"gap={g:.4f}  uni={u:.4f}  shuf={sm:.4f}±{ss:.4f}  "
                f"g<u={g_u}  g<s={g_s}  floor={fl:.1f}%"
            )

    # Headline design k=-0.5
    print("\n=== HEADLINE k=-0.5: does any δ give gap < shuffle? ===")
    des = [r for r in rows if abs(r["k"] + 0.5) < 1e-12]
    any_gs = any(r["gap_lt_shuf"] for r in des)
    print(f"  any δ with gap < shuf mean: {any_gs}")
    print(f"{'δ':>6} {'gap':>8} {'uni':>8} {'shuf':>12}  g<u  g<s  valid")
    for r in des:
        print(
            f"{r['delta']:6.2f} {r['Rd_gap']:8.4f} {r['Rd_uni']:8.4f} "
            f"{r['Rd_shuf_mean']:6.4f}±{r['Rd_shuf_std']:.4f}  "
            f"{str(r['gap_lt_uni']):>4} {str(r['gap_lt_shuf']):>4}  "
            f"{'OK' if r['design_valid'] else 'NO'}"
        )

    # Count stability
    n_ok = sum(1 for r in des if r["design_valid"])
    n_gu = sum(1 for r in des if r["gap_lt_uni"] and r["design_valid"])
    n_gs = sum(1 for r in des if r["gap_lt_shuf"] and r["design_valid"])
    print(f"\n  Among design-valid rows at k=-0.5: n={n_ok}")
    print(f"    gap < uni:   {n_gu}/{n_ok}")
    print(f"    gap < shuf:  {n_gs}/{n_ok}")

    out_csv = OUT / "stepB_Rdelta_delta_sweep_log.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    meta = {
        "step": "B",
        "purpose": "δ-sweep mode=log absolute; gap vs uni vs shuffle under S1",
        "N_P": sk.N_P,
        "S1_REF": float(sk.S1_REF),
        "K_LIST": K_LIST,
        "DELTA_LIST": DELTA_LIST,
        "N_SHUFFLE": N_SHUFFLE,
        "headline_k": -0.5,
        "any_gap_lt_shuf_at_design": any_gs,
        "n_gap_lt_uni_valid": n_gu,
        "n_gap_lt_shuf_valid": n_gs,
        "n_valid_design_rows": n_ok,
    }
    (OUT / "stepB_Rdelta_delta_sweep_meta.json").write_text(
        json.dumps(meta, indent=2), encoding="utf-8"
    )

    # Figure: Rd vs δ at k=-0.5
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    dd = np.array([r["delta"] for r in des])
    ax.plot(dd, [r["Rd_gap"] for r in des], "g-o", lw=2, label=r"gap $R_\delta^{S1}$")
    ax.plot(dd, [r["Rd_uni"] for r in des], "b-s", lw=2, label=r"uniform $R_\delta^{S1}$")
    sm = np.array([r["Rd_shuf_mean"] for r in des])
    ss = np.array([r["Rd_shuf_std"] for r in des])
    ax.plot(dd, sm, "k--^", lw=1.8, label=r"shuffle mean $R_\delta^{S1}$")
    ax.fill_between(dd, sm - ss, sm + ss, color="k", alpha=0.12, label=r"shuffle $\pm$std")
    ax.axvline(0.1, color="crimson", ls=":", label=r"$\delta=0.1$ (audit default)")
    ax.set_xlabel(r"$\delta$ (absolute log-frequency units, mode=log)")
    ax.set_ylabel(r"$R_\delta^{S1}$")
    ax.set_title(r"Step B: $R_\delta^{S1}$ vs $\delta$ at $k=-0.5$ (S1, $N_p=100$)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig_path = OUT / "stepB_Rdelta_vs_delta_k-0.5.png"
    fig.savefig(fig_path, dpi=160)
    plt.close(fig)

    print(f"\nSaved:\n  {out_csv}\n  {OUT / 'stepB_Rdelta_delta_sweep_meta.json'}\n  {fig_path}")


if __name__ == "__main__":
    main()
