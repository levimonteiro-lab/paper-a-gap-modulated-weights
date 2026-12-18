#!/usr/bin/env python3
"""
Step D — Scale N_p (and N_z) in the design-valid k neighbourhood.

Canonical protocol only:
  * weights: density  w = max(1 + k g/log p, floor)
  * R_δ: mode='log', δ absolute in ln p
  * S1: ref = floored gap at k=-0.5 for that N_p

k ∈ {-0.5, -0.25, 0}  (valid floor region from A–C)
N_p ∈ {100, 200, 500, 1000}
N_z ∈ {30, 50} at design k only for a light zero-count check

Does not re-argue shuffle; reports gap vs uni (primary) and shuf (secondary).
"""
from __future__ import annotations

import csv
import json
import sys
import time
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
DELTA = sk.DELTA_TRIAD
FLOOR = sk.FLOOR
K_DESIGN = -0.5
K_LIST = [-0.50, -0.25, 0.00]
NP_LIST = [100, 200, 500, 1000]
NZ_MAIN = 30
NZ_CHECK = [30, 50]  # design k only
N_SHUFFLE = 10
SEEDS = list(range(N_SHUFFLE))


def make_gaps(primes: np.ndarray) -> np.ndarray:
    g = np.empty_like(primes)
    g[0] = 1.0
    g[1:] = primes[1:] - primes[:-1]
    return g


def w_gap(k: float, primes: np.ndarray, gaps: np.ndarray) -> np.ndarray:
    logp = np.log(primes)
    return np.maximum(1.0 + k * (gaps / logp), FLOOR)


def w_shuf(k: float, primes: np.ndarray, gaps: np.ndarray, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    g_sh = rng.permutation(gaps)
    logp = np.log(primes)
    return np.maximum(1.0 + k * (g_sh / logp), FLOOR)


def s1(w: np.ndarray, primes: np.ndarray) -> float:
    return float(np.sum(np.abs(w) * primes ** (-0.5)))


def s1_norm(w: np.ndarray, primes: np.ndarray, ref: float) -> np.ndarray:
    return sk.S1_normalize(w, ref, primes_arr=primes)


def energy(w: np.ndarray, primes: np.ndarray, gamma: np.ndarray) -> float:
    logp = np.log(primes)
    amp = w * np.exp(-0.5 * logp)
    phases = np.exp(-1j * np.outer(gamma, logp))
    T = phases @ amp
    return float(np.mean(T.real ** 2 + T.imag ** 2))


def eval_at(n_p: int, n_z: int, k: float, gamma: np.ndarray) -> dict:
    primes = sk.first_primes(n_p)
    gaps = make_gaps(primes)
    w_ref = w_gap(K_DESIGN, primes, gaps)
    s1_ref = s1(w_ref, primes)
    if s1_ref <= sk.S1_REF_MIN:
        raise ValueError(f"bad S1_REF {s1_ref} at N_p={n_p}")

    # gap
    wg_raw = w_gap(k, primes, gaps)
    fl = 100.0 * float(np.mean(wg_raw <= FLOOR + 100 * sk.EPS))
    wg = s1_norm(wg_raw, primes, s1_ref)
    wu = s1_norm(np.ones(n_p), primes, s1_ref)

    rd_g = sk.R_delta_triad(wg, delta=DELTA, primes_arr=primes, mode=MODE)
    rd_u = sk.R_delta_triad(wu, delta=DELTA, primes_arr=primes, mode=MODE)
    rds = []
    for s in SEEDS:
        ws = s1_norm(w_shuf(k, primes, gaps, s), primes, s1_ref)
        rds.append(sk.R_delta_triad(ws, delta=DELTA, primes_arr=primes, mode=MODE))
    rds = np.asarray(rds, float)

    # raw energy ratio (unconstrained gap vs uniform ones)
    e_g = energy(wg_raw, primes, gamma)
    e_u = energy(np.ones(n_p), primes, gamma)
    re_raw = e_u / (e_g + sk.EPS)
    # S1 energy ratio
    e_g_s1 = energy(wg, primes, gamma)
    e_u_s1 = energy(wu, primes, gamma)
    re_s1 = e_u_s1 / (e_g_s1 + sk.EPS)

    return {
        "N_p": n_p,
        "N_z": n_z,
        "k": k,
        "S1_REF": s1_ref,
        "floor_pct": fl,
        "design_valid": fl <= 20.0,
        "RE_raw": re_raw,
        "RE_S1": re_s1,
        "Rd_gap": rd_g,
        "Rd_uni": rd_u,
        "Rd_shuf_mean": float(np.mean(rds)),
        "Rd_shuf_std": float(np.std(rds, ddof=1)) if rds.size > 1 else 0.0,
        "gap_lt_uni": rd_g < rd_u,
        "gap_lt_shuf": rd_g < float(np.mean(rds)),
        "MODE": MODE,
        "DELTA": DELTA,
        "FLOOR": FLOOR,
        "N_SHUFFLE": N_SHUFFLE,
        "weight_convention": "density_g_over_logp",
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Step D: scale N_p (density + log + S1) ===")
    print(f"K_LIST={K_LIST}  NP_LIST={NP_LIST}  NZ_MAIN={NZ_MAIN}")
    print(f"MODE={MODE} DELTA={DELTA} FLOOR={FLOOR} N_SHUFFLE={N_SHUFFLE}\n")

    # zeros: load max needed
    n_z_max = max(NZ_CHECK)
    gamma_full = sk.load_zeta_zeros(n_z_max)
    gamma_main = gamma_full[:NZ_MAIN]

    rows = []
    # Main grid: all k × N_p at N_z=30
    for n_p in NP_LIST:
        for k in K_LIST:
            print(f"... N_p={n_p} k={k:+.2f} N_z={NZ_MAIN}", flush=True)
            r = eval_at(n_p, NZ_MAIN, k, gamma_main)
            rows.append(r)
            print(
                f"    RE_raw={r['RE_raw']:.3f}  RE_S1={r['RE_S1']:.3f}  "
                f"Rd g/u/s={r['Rd_gap']:.4f}/{r['Rd_uni']:.4f}/"
                f"{r['Rd_shuf_mean']:.4f}±{r['Rd_shuf_std']:.4f}  "
                f"floor={r['floor_pct']:.1f}%  "
                f"g<u={r['gap_lt_uni']} g<s={r['gap_lt_shuf']}"
            )

    # Zero-count check at design k only
    print("\n=== N_z check at k=-0.5 ===")
    for n_p in NP_LIST:
        for n_z in NZ_CHECK:
            if n_z == NZ_MAIN:
                # already have
                continue
            print(f"... N_p={n_p} k=-0.5 N_z={n_z}", flush=True)
            r = eval_at(n_p, n_z, K_DESIGN, gamma_full[:n_z])
            r["note"] = "Nz_check"
            rows.append(r)
            print(
                f"    Rd g/u={r['Rd_gap']:.4f}/{r['Rd_uni']:.4f}  "
                f"RE_raw={r['RE_raw']:.3f}  g<u={r['gap_lt_uni']}"
            )

    # Summary tables
    print("\n=== SUMMARY design k=-0.5, N_z=30 (canonical) ===")
    print(
        f"{'N_p':>6} {'RE_raw':>8} {'RE_S1':>8} {'Rd_gap':>8} {'Rd_uni':>8} "
        f"{'Rd_shuf':>8} {'floor':>6} {'g<u':>5} {'g<s':>5}"
    )
    for r in rows:
        if abs(r["k"] + 0.5) < 1e-12 and r["N_z"] == NZ_MAIN:
            print(
                f"{r['N_p']:6d} {r['RE_raw']:8.3f} {r['RE_S1']:8.3f} "
                f"{r['Rd_gap']:8.4f} {r['Rd_uni']:8.4f} {r['Rd_shuf_mean']:8.4f} "
                f"{r['floor_pct']:5.1f}% {str(r['gap_lt_uni']):>5} {str(r['gap_lt_shuf']):>5}"
            )

    # Stability of gap<uni across N_p at design
    des = [r for r in rows if abs(r["k"] + 0.5) < 1e-12 and r["N_z"] == NZ_MAIN]
    n_gu = sum(1 for r in des if r["gap_lt_uni"])
    n_gs = sum(1 for r in des if r["gap_lt_shuf"])
    print(f"\n  gap<uni across N_p at k=-0.5: {n_gu}/{len(des)}")
    print(f"  gap<shuf across N_p at k=-0.5: {n_gs}/{len(des)}")

    out_csv = OUT / "stepD_scale_Np.csv"
    # union of keys (Nz-check rows may add optional "note")
    keys: list[str] = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({kk: r.get(kk, "") for kk in keys})

    meta = {
        "step": "D",
        "purpose": "Scale N_p under density+log+S1; confirm gap<uni",
        "NP_LIST": NP_LIST,
        "K_LIST": K_LIST,
        "NZ_MAIN": NZ_MAIN,
        "NZ_CHECK": NZ_CHECK,
        "MODE": MODE,
        "DELTA": DELTA,
        "n_gap_lt_uni_design": n_gu,
        "n_gap_lt_shuf_design": n_gs,
        "n_design_rows": len(des),
        "seconds": time.perf_counter() - t0,
    }
    (OUT / "stepD_scale_Np_meta.json").write_text(
        json.dumps(meta, indent=2), encoding="utf-8"
    )

    # Figure: RE_raw and Rd vs N_p at k=-0.5
    des_sorted = sorted(des, key=lambda r: r["N_p"])
    np_arr = np.array([r["N_p"] for r in des_sorted])
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))

    ax = axes[0]
    ax.plot(np_arr, [r["RE_raw"] for r in des_sorted], "o-", lw=2, label=r"$R_E^{\mathrm{raw}}$")
    ax.plot(np_arr, [r["RE_S1"] for r in des_sorted], "s--", lw=2, label=r"$R_E^{S1}$")
    ax.axhline(1.0, color="gray", ls=":", alpha=0.6)
    ax.set_xlabel(r"$N_p$")
    ax.set_ylabel(r"$R_E$")
    ax.set_title(r"Step D: $R_E$ vs $N_p$ at $k=-0.5$ (density)")
    ax.set_xscale("log")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    ax = axes[1]
    ax.plot(np_arr, [r["Rd_gap"] for r in des_sorted], "g-o", lw=2, label="gap")
    ax.plot(np_arr, [r["Rd_uni"] for r in des_sorted], "b-s", lw=2, label="uniform")
    sm = np.array([r["Rd_shuf_mean"] for r in des_sorted])
    ss = np.array([r["Rd_shuf_std"] for r in des_sorted])
    ax.plot(np_arr, sm, "k--^", lw=1.8, label="shuffle mean")
    ax.fill_between(np_arr, sm - ss, sm + ss, color="k", alpha=0.12)
    ax.set_xlabel(r"$N_p$")
    ax.set_ylabel(r"$R_\delta^{S1}$ (mode=log)")
    ax.set_title(r"Step D: $R_\delta^{S1}$ vs $N_p$ at $k=-0.5$")
    ax.set_xscale("log")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig_path = OUT / "stepD_scale_Np_k-0.5.png"
    fig.savefig(fig_path, dpi=160)
    plt.close(fig)

    print(f"\nSaved:\n  {out_csv}\n  {OUT / 'stepD_scale_Np_meta.json'}\n  {fig_path}")
    print(f"Elapsed {meta['seconds']:.1f}s")


if __name__ == "__main__":
    main()
