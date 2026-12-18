#!/usr/bin/env python3
"""
Protocol tests — same package as T(s) dual audit (canonical log R_δ).

For every toy transfer, attach this layer first (weights on primes), then
report dynamical metrics separately.  One R_δ implementation = one table family:
  spectral_audit_skeleton.R_delta_triad(mode='log')

Records always:
  1) gap vs uniform vs shuffle  ×  raw / S1
       R_E^raw, R_E^S1, H_spec^S1, R_δ^S1  (log-frequency, not additive)
  2) k-grid with floor ≤ 20% validity gate
       where gap < uni in R_δ; where gap loses to shuffle
  3) scale in N_p (stability of orderings like tab:scale-Np-canonical)

Claim on toys: protocol diagnostics live here; dynamical toys remain exploratory.

Usage:
  python run_protocol_Ts_style.py
  python run_protocol_Ts_style.py --quick
"""
from __future__ import annotations

import argparse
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

VALID_FLOOR_PCT = 20.0
K_DESIGN = sk.K_DESIGN
FLOOR = sk.FLOOR
# Coarse grid matching manuscript table spirit
K_GRID = [-2.5, -1.5, -1.0, -0.75, -0.65, -0.63, -0.5, -0.25, 0.0, 0.5]
N_SHUF = sk.N_SHUFFLE
SEEDS = list(range(N_SHUF))


def H_spec(w: np.ndarray, primes: np.ndarray, gamma: np.ndarray) -> float:
    """Shannon entropy of |T|^2 over probes (same idea as skeleton)."""
    logp = np.log(primes)
    amp = w * np.exp(-0.5 * logp)
    phases = np.exp(-1j * np.outer(gamma, logp))
    T = phases @ amp
    e = T.real**2 + T.imag**2
    p = e / (float(np.sum(e)) + sk.EPS)
    p = p[p > 0]
    return float(-np.sum(p * np.log(p + sk.EPS)))


def E_T(w: np.ndarray, primes: np.ndarray, gamma: np.ndarray) -> float:
    logp = np.log(primes)
    amp = w * np.exp(-0.5 * logp)
    phases = np.exp(-1j * np.outer(gamma, logp))
    T = phases @ amp
    return float(np.mean(T.real**2 + T.imag**2))


def S1_budget(w: np.ndarray, primes: np.ndarray) -> float:
    return float(np.sum(np.abs(w) * primes ** (-0.5)))


def S1_norm(w: np.ndarray, s1_ref: float, primes: np.ndarray) -> np.ndarray:
    b = S1_budget(w, primes)
    return np.asarray(w, dtype=float) * (s1_ref / (b + sk.EPS))


def weights_gap(primes: np.ndarray, gaps: np.ndarray, k: float) -> np.ndarray:
    logp = np.log(primes)
    return np.maximum(1.0 + k * (gaps / logp), FLOOR)


def weights_shuffle(
    primes: np.ndarray, gaps: np.ndarray, k: float, seed: int
) -> np.ndarray:
    rng = np.random.default_rng(seed)
    g = rng.permutation(gaps)
    logp = np.log(primes)
    return np.maximum(1.0 + k * (g / logp), FLOOR)


def floor_pct(w: np.ndarray) -> float:
    return 100.0 * float(np.mean(w <= FLOOR + 100 * sk.EPS))


def eval_scheme_pair(
    primes: np.ndarray,
    gaps: np.ndarray,
    gamma: np.ndarray,
    k: float,
    *,
    s1_ref: float,
) -> dict:
    """
    Full dual package at fixed k for gap / uni / shuf.
    R_δ always mode=log via skeleton.R_delta_triad.
    """
    w_g = weights_gap(primes, gaps, k)
    w_u = np.ones_like(primes)
    fl = floor_pct(w_g)
    valid = fl <= VALID_FLOOR_PCT

    # raw energies (unconstrained amplitude)
    # RE_raw(scheme) := E_uni / E_scheme  →  uniform has RE_raw ≡ 1 by definition
    Eg_raw = E_T(w_g, primes, gamma)
    Eu_raw = E_T(w_u, primes, gamma)
    RE_raw_gap = Eu_raw / (Eg_raw + sk.EPS)
    RE_raw_uni = 1.0

    # S1 arm
    wg_s = S1_norm(w_g, s1_ref, primes)
    wu_s = S1_norm(w_u, s1_ref, primes)
    Eg_s = E_T(wg_s, primes, gamma)
    Eu_s = E_T(wu_s, primes, gamma)
    RE_S1_gap = Eu_s / (Eg_s + sk.EPS)
    RE_S1_uni = 1.0  # same budget; ratio of uni/uni
    H_S1 = H_spec(wg_s, primes, gamma)
    H_uni_S1 = H_spec(wu_s, primes, gamma)
    Rd_gap = sk.R_delta_triad(wg_s, mode="log", primes_arr=primes)
    Rd_uni = sk.R_delta_triad(wu_s, mode="log", primes_arr=primes)

    rd_sh = []
    h_sh = []
    re_raw_sh = []
    re_s1_sh = []
    for s in SEEDS:
        wsh_raw = weights_shuffle(primes, gaps, k, s)
        Esh_raw = E_T(wsh_raw, primes, gamma)
        re_raw_sh.append(Eu_raw / (Esh_raw + sk.EPS))
        ws = S1_norm(wsh_raw, s1_ref, primes)
        Esh_s = E_T(ws, primes, gamma)
        re_s1_sh.append(Eu_s / (Esh_s + sk.EPS))
        rd_sh.append(sk.R_delta_triad(ws, mode="log", primes_arr=primes))
        h_sh.append(H_spec(ws, primes, gamma))
    rd_sh = np.asarray(rd_sh, dtype=float)
    h_sh = np.asarray(h_sh, dtype=float)
    re_raw_sh = np.asarray(re_raw_sh, dtype=float)
    re_s1_sh = np.asarray(re_s1_sh, dtype=float)

    # Bootstrap CI on shuffle means (anchor diagnostics; not a new R_δ def)
    rng = np.random.default_rng(sk.SEED + 7)
    Rd_lo, Rd_hi = _boot_ci_mean(rd_sh, rng)
    RE_raw_sh_lo, RE_raw_sh_hi = _boot_ci_mean(re_raw_sh, rng)
    RE_S1_sh_lo, RE_S1_sh_hi = _boot_ci_mean(re_s1_sh, rng)

    return {
        "k": float(k),
        "N_p": int(primes.size),
        "N_z": int(gamma.size),
        "floor_pct": fl,
        "valid": bool(valid),
        "S1_REF": float(s1_ref),
        # wide (gap-centred) columns — RE_raw = RE_raw_gap for back-compat
        "RE_raw": float(RE_raw_gap),
        "RE_S1": float(RE_S1_gap),
        "RE_raw_gap": float(RE_raw_gap),
        "RE_raw_uni": float(RE_raw_uni),
        "RE_raw_shuf_mean": float(np.mean(re_raw_sh)),
        "RE_raw_shuf_std": float(np.std(re_raw_sh)),
        "RE_raw_shuf_lo": float(RE_raw_sh_lo),
        "RE_raw_shuf_hi": float(RE_raw_sh_hi),
        "RE_S1_gap": float(RE_S1_gap),
        "RE_S1_uni": float(RE_S1_uni),
        "RE_S1_shuf_mean": float(np.mean(re_s1_sh)),
        "RE_S1_shuf_std": float(np.std(re_s1_sh)),
        "RE_S1_shuf_lo": float(RE_S1_sh_lo),
        "RE_S1_shuf_hi": float(RE_S1_sh_hi),
        "H_S1_gap": float(H_S1),
        "H_S1_uni": float(H_uni_S1),
        "H_S1_shuf_mean": float(np.mean(h_sh)),
        "H_S1_shuf_std": float(np.std(h_sh)),
        "Rd_S1_gap": float(Rd_gap),
        "Rd_S1_uni": float(Rd_uni),
        "Rd_S1_shuf_mean": float(np.mean(rd_sh)),
        "Rd_S1_shuf_std": float(np.std(rd_sh)),
        "Rd_S1_shuf_lo": float(Rd_lo),
        "Rd_S1_shuf_hi": float(Rd_hi),
        "gap_lt_uni": bool(Rd_gap < Rd_uni),
        "gap_lt_shuf": bool(Rd_gap < float(np.mean(rd_sh))),
        "shuf_lt_gap": bool(float(np.mean(rd_sh)) < Rd_gap),
        "claim_gap_lt_uni": True,  # strong claim under density+log+S1
        "claim_gap_lt_shuf": False,  # NOT claimed under density+log
        "Rdelta_impl": "spectral_audit_skeleton.R_delta_triad mode=log",
        "triad_mode": "log",
    }


def _boot_ci_mean(
    samples: np.ndarray,
    rng: np.random.Generator,
    n_boot: int = 1000,
    alpha: float = 0.05,
) -> tuple[float, float]:
    samples = np.asarray(samples, dtype=float)
    if samples.size == 0:
        return float("nan"), float("nan")
    means = np.empty(n_boot, dtype=float)
    n = samples.size
    for i in range(n_boot):
        means[i] = float(np.mean(rng.choice(samples, size=n, replace=True)))
    lo = float(np.percentile(means, 100.0 * (alpha / 2.0)))
    hi = float(np.percentile(means, 100.0 * (1.0 - alpha / 2.0)))
    return lo, hi


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    keys: list[str] = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print(f"CSV -> {path}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()

    # Default: skeleton N_P=100, N_Z=30 (canonical table family)
    primes0 = sk.primes
    gaps0 = sk.gaps
    gamma0 = sk.gamma
    s1_ref0 = float(sk.S1_REF)

    print("=" * 72)
    print("PROTOCOL T(s)-style  |  one R_δ = skeleton log triad")
    print(f"  S1_REF(design)={s1_ref0:.6f}  N_p={sk.N_P}  N_z={sk.N_Z}")
    print(f"  floor gate ≤ {VALID_FLOOR_PCT}%  |  mode=log  δ={sk.DELTA_TRIAD}")
    print("=" * 72)

    # ------------------------------------------------------------------
    # (1) Design point: full dual package
    # ------------------------------------------------------------------
    print("\n=== (1) Design k=-0.5  gap / uni / shuf  raw+S1 package ===")
    d = eval_scheme_pair(primes0, gaps0, gamma0, K_DESIGN, s1_ref=s1_ref0)
    print(
        f"  floor={d['floor_pct']:.1f}%  valid={d['valid']}\n"
        f"  RE_raw gap/uni/shuf = {d['RE_raw_gap']:.4f} / "
        f"{d['RE_raw_uni']:.4f} / "
        f"{d['RE_raw_shuf_mean']:.4f}±{d['RE_raw_shuf_std']:.4f}  "
        f"[shuf CI {d['RE_raw_shuf_lo']:.3f},{d['RE_raw_shuf_hi']:.3f}]\n"
        f"  RE_S1  gap/uni/shuf = {d['RE_S1_gap']:.4f} / "
        f"{d['RE_S1_uni']:.4f} / "
        f"{d['RE_S1_shuf_mean']:.4f}±{d['RE_S1_shuf_std']:.4f}\n"
        f"  H_S1 gap/uni/shuf = {d['H_S1_gap']:.4f} / "
        f"{d['H_S1_uni']:.4f} / {d['H_S1_shuf_mean']:.4f}\n"
        f"  Rd_S1 gap/uni/shuf = {d['Rd_S1_gap']:.4f} / "
        f"{d['Rd_S1_uni']:.4f} / "
        f"{d['Rd_S1_shuf_mean']:.4f}±{d['Rd_S1_shuf_std']:.4f}  "
        f"[shuf CI {d['Rd_S1_shuf_lo']:.4f},{d['Rd_S1_shuf_hi']:.4f}]\n"
        f"  CLAIM gap<uni? {d['gap_lt_uni']} (YES under density+log)\n"
        f"  fact  shuf<gap? {d['shuf_lt_gap']} "
        f"(numerical only — NOT claim gap beats shuffle)"
    )
    write_csv(OUT / "protocol_design_dual.csv", [d])

    # Long form for manuscript: one row per scheme
    long_rows = [
        {
            "scheme": "gap",
            "k": K_DESIGN,
            "RE_raw": d["RE_raw_gap"],
            "RE_S1": d["RE_S1_gap"],
            "H_S1": d["H_S1_gap"],
            "Rd_S1": d["Rd_S1_gap"],
            "Rd_S1_lo": "",
            "Rd_S1_hi": "",
            "floor_pct": d["floor_pct"],
            "note": "anchor; strong claim gap<uni on Rd_S1",
        },
        {
            "scheme": "uniform",
            "k": K_DESIGN,
            "RE_raw": d["RE_raw_uni"],
            "RE_S1": d["RE_S1_uni"],
            "H_S1": d["H_S1_uni"],
            "Rd_S1": d["Rd_S1_uni"],
            "Rd_S1_lo": "",
            "Rd_S1_hi": "",
            "floor_pct": 0.0,
            "note": "RE_raw ≡ 1 by definition",
        },
        {
            "scheme": "shuffle",
            "k": K_DESIGN,
            "RE_raw": d["RE_raw_shuf_mean"],
            "RE_S1": d["RE_S1_shuf_mean"],
            "H_S1": d["H_S1_shuf_mean"],
            "Rd_S1": d["Rd_S1_shuf_mean"],
            "Rd_S1_lo": d["Rd_S1_shuf_lo"],
            "Rd_S1_hi": d["Rd_S1_shuf_hi"],
            "floor_pct": "",
            "note": (
                f"mean±std Rd={d['Rd_S1_shuf_mean']:.4f}±{d['Rd_S1_shuf_std']:.4f}; "
                "order control only — do not claim gap<shuf under density+log"
            ),
        },
    ]
    write_csv(OUT / "protocol_design_schemes_long.csv", long_rows)

    # ------------------------------------------------------------------
    # (2) k-grid
    # ------------------------------------------------------------------
    print("\n=== (2) k-grid (floor gate, Rd ordering) ===")
    print(
        f"{'k':>7} {'floor':>6} {'ok':>3} {'RE_raw':>8} {'RE_S1':>7} "
        f"{'Rd_g':>7} {'Rd_u':>7} {'Rd_s':>7} {'g<u':>4} {'g<s':>4} {'s<g':>4}"
    )
    print("-" * 78)
    k_rows = []
    for k in K_GRID:
        r = eval_scheme_pair(primes0, gaps0, gamma0, k, s1_ref=s1_ref0)
        k_rows.append(r)
        print(
            f"{k:7.2f} {r['floor_pct']:5.1f}% {'Y' if r['valid'] else 'N':>3} "
            f"{r['RE_raw']:8.3f} {r['RE_S1']:7.3f} "
            f"{r['Rd_S1_gap']:7.4f} {r['Rd_S1_uni']:7.4f} "
            f"{r['Rd_S1_shuf_mean']:7.4f} "
            f"{'Y' if r['gap_lt_uni'] else 'N':>4} "
            f"{'Y' if r['gap_lt_shuf'] else 'N':>4} "
            f"{'Y' if r['shuf_lt_gap'] else 'N':>4}"
        )
    write_csv(OUT / "protocol_k_grid.csv", k_rows)

    valid = [r for r in k_rows if r["valid"]]
    invalid = [r for r in k_rows if not r["valid"]]
    if valid:
        k_min = min(r["k"] for r in valid)
        k_max = max(r["k"] for r in valid)
        # among valid: where gap has Rd advantage vs uni
        adv_uni = [r for r in valid if r["gap_lt_uni"]]
        lose_shuf = [r for r in valid if r["shuf_lt_gap"]]  # shuffle beats gap
        print(
            f"\n  Valid k window (floor≤{VALID_FLOOR_PCT}%): "
            f"[{k_min:.3g}, {k_max:.3g}]  (n={len(valid)})"
        )
        print(
            f"  Within valid: gap<uni on Rd_S1 at "
            f"{sum(1 for r in valid if r['gap_lt_uni'])}/{len(valid)} points"
        )
        print(
            f"  Within valid: shuf<gap on Rd_S1 at "
            f"{len(lose_shuf)}/{len(valid)} points "
            f"(shuffle lower leakage — density+log protocol)"
        )
        if adv_uni:
            best = min(adv_uni, key=lambda r: r["Rd_S1_gap"])
            print(
                f"  Min Rd_S1 gap among valid: "
                f"k={best['k']:+.3g}  Rd={best['Rd_S1_gap']:.4f}"
            )
    if invalid:
        print(
            f"  Invalid (floor>{VALID_FLOOR_PCT}%): "
            f"k in {{{', '.join(f'{r['k']:+.2g}' for r in invalid)}}}"
        )

    # ------------------------------------------------------------------
    # (3) Scale N_p
    # ------------------------------------------------------------------
    print("\n=== (3) Scale N_p at design k (canonical-style) ===")
    if args.quick:
        n_list = [50, 100]
        n_z = min(20, int(gamma0.size))
    else:
        n_list = [50, 100, 200, 500]
        n_z = min(30, int(gamma0.size))

    # need enough zeros
    gamma_sc = gamma0[:n_z]
    scale_rows = []
    print(
        f"{'N_p':>6} {'RE_raw':>8} {'RE_S1':>7} {'Rd_g':>7} {'Rd_u':>7} "
        f"{'Rd_s':>7} {'floor':>6} {'g<u':>4} {'s<g':>4}"
    )
    print("-" * 70)
    for n in n_list:
        primes = sk.first_primes(n)
        gaps = sk.preceding_gaps(primes)
        w_ref = weights_gap(primes, gaps, K_DESIGN)
        s1_ref = S1_budget(w_ref, primes)
        r = eval_scheme_pair(
            primes, gaps, gamma_sc, K_DESIGN, s1_ref=s1_ref
        )
        scale_rows.append(r)
        print(
            f"{n:6d} {r['RE_raw']:8.3f} {r['RE_S1']:7.3f} "
            f"{r['Rd_S1_gap']:7.4f} {r['Rd_S1_uni']:7.4f} "
            f"{r['Rd_S1_shuf_mean']:7.4f} {r['floor_pct']:5.1f}% "
            f"{'Y' if r['gap_lt_uni'] else 'N':>4} "
            f"{'Y' if r['shuf_lt_gap'] else 'N':>4}"
        )
    write_csv(OUT / "protocol_scale_Np.csv", scale_rows)
    n_gu = sum(1 for r in scale_rows if r["gap_lt_uni"])
    n_sg = sum(1 for r in scale_rows if r["shuf_lt_gap"])
    print(
        f"\n  Scale stability: gap<uni in {n_gu}/{len(scale_rows)}; "
        f"shuf<gap in {n_sg}/{len(scale_rows)} "
        f"(density+log: shuffle often below gap)"
    )

    # ------------------------------------------------------------------
    # Meta + note for toys
    # ------------------------------------------------------------------
    meta = {
        "Rdelta_impl": "spectral_audit_skeleton.R_delta_triad",
        "triad_mode": "log",
        "DELTA": float(sk.DELTA_TRIAD),
        "FLOOR": float(FLOOR),
        "VALID_FLOOR_PCT": VALID_FLOOR_PCT,
        "K_DESIGN": float(K_DESIGN),
        "S1_REF_Np100": s1_ref0,
        "N_SHUFFLE": N_SHUF,
        "design": d,
        "valid_k_min": float(min(r["k"] for r in valid)) if valid else None,
        "valid_k_max": float(max(r["k"] for r in valid)) if valid else None,
        "rule": (
            "One R_δ implementation = one table family. "
            "Toys attach this protocol on weights; dynamical metrics separate. "
            "Do not call solution proxies canonical R_δ."
        ),
    }
    meta_path = OUT / "protocol_Ts_style_meta.json"
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"Meta -> {meta_path}")

    note = OUT / "protocol_Ts_style_NOTE.txt"
    note.write_text(
        "PROTOCOL FOR EVERY TOY (mirrors T(s) dual audit)\n"
        "================================================\n"
        "1) Always report gap / uniform / shuffle × raw / S1:\n"
        "     R_E^raw, R_E^S1, H_spec^S1, R_δ^S1 (log-frequency only).\n"
        "2) k-grid: floor ≤ 20% = design-valid; record gap vs uni vs shuf on R_δ.\n"
        "3) Scale N_p: check ordering stability (cf. tab:scale-Np-canonical).\n"
        "\n"
        "R_δ implementation: spectral_audit_skeleton.R_delta_triad mode=log.\n"
        "Never mix additive/linear triad absolutes with this family.\n"
        "Dynamical toy metrics (escape, KE, solution H_spec) are separate\n"
        "and collapse under S1 is expected — not a spectral contradiction.\n"
        "Core claims: Dirichlet audit + controls. Toys: exploratory transfer.\n",
        encoding="utf-8",
    )
    print(f"Note -> {note}")
    print("Done.")


if __name__ == "__main__":
    main()
