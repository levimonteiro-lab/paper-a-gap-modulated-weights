#!/usr/bin/env python3
"""
Canonical validation pipeline — recompute to match locked Paper A numbers.

Uses ONLY spectral_audit_skeleton.R_delta_triad (mode=log canonical).
No redefinition of R_δ.

Blocks:
  A) Design anchor S1 audit: floored vs unfloored S1_REF; metrics;
     shuffle ensemble N_SHUF≥50; bootstrap CI n≥1000; empirical p-values
  B) Fine k around −0.5 for N_p in {100,500,1000} (+ optional 10k RE-only)
     floor gate ≤20%; Rd(k) with shuffle CI bands
  C) Triad sanity: log (canonical) vs linear (legacy) ordering table
  D) Metadata + CSV + figures

Usage:
  python run_canonical_validation.py --quick
  python run_canonical_validation.py
  python run_canonical_validation.py --full   # includes N_p=1000 fine-ish
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import spectral_audit_skeleton as sk  # noqa: E402

try:
    from scipy import stats as scipy_stats
except ImportError:  # pragma: no cover
    scipy_stats = None

OUT = HERE / "audit_out"
OUT.mkdir(exist_ok=True)
FIG = OUT / "figures"
FIG.mkdir(exist_ok=True)

FLOOR = sk.FLOOR
K_DESIGN = sk.K_DESIGN
DELTA = sk.DELTA_TRIAD
EPS = sk.EPS
VALID_FLOOR = 20.0
SEED = sk.SEED

# Locked targets (Paper A) for "bater"
TARGET = {
    "RE_raw_gap": 4.358,
    "RE_S1_gap": 0.914,
    "Rd_S1_gap": 0.225,
    "Rd_S1_uni": 0.391,
    "Rd_S1_shuf": 0.116,
    "H_S1_gap": 3.231,
    "floor_pct": 10.0,
    "S1_REF": 4.6545,
}


def first_primes(n: int) -> np.ndarray:
    return sk.first_primes(n)


def preceding_gaps(primes: np.ndarray) -> np.ndarray:
    return sk.preceding_gaps(primes)


def S1_budget(w: np.ndarray, primes: np.ndarray) -> float:
    return float(np.sum(np.abs(w) * primes ** (-0.5)))


def S1_norm(w: np.ndarray, s1_ref: float, primes: np.ndarray) -> np.ndarray:
    b = S1_budget(w, primes)
    return np.asarray(w, dtype=float) * (s1_ref / (b + EPS))


def w_gap(primes, gaps, k, floor=FLOOR):
    logp = np.log(primes)
    w = 1.0 + float(k) * (gaps / logp)
    if floor is None:
        return w
    return np.maximum(w, float(floor))


def w_shuf(primes, gaps, k, seed, floor=FLOOR):
    rng = np.random.default_rng(seed)
    g = rng.permutation(gaps)
    logp = np.log(primes)
    return np.maximum(1.0 + float(k) * (g / logp), float(floor))


def floor_pct(w, floor=FLOOR):
    return 100.0 * float(np.mean(w <= floor + 100 * EPS))


def E_T(w, primes, gamma):
    logp = np.log(primes)
    amp = w * np.exp(-0.5 * logp)
    phases = np.exp(-1j * np.outer(gamma, logp))
    T = phases @ amp
    return float(np.mean(T.real**2 + T.imag**2))


def H_spec(w, primes, gamma):
    logp = np.log(primes)
    amp = w * np.exp(-0.5 * logp)
    phases = np.exp(-1j * np.outer(gamma, logp))
    T = phases @ amp
    e = T.real**2 + T.imag**2
    p = e / (float(np.sum(e)) + EPS)
    p = p[p > 0]
    return float(-np.sum(p * np.log(p + EPS)))


def Rd(w, primes, mode="log"):
    return float(sk.R_delta_triad(w, mode=mode, primes_arr=primes, delta=DELTA))


def boot_ci(samples, n_boot, rng, alpha=0.05):
    samples = np.asarray(samples, dtype=float)
    if samples.size == 0:
        return np.nan, np.nan, np.nan
    means = np.empty(n_boot)
    n = samples.size
    for i in range(n_boot):
        means[i] = float(np.mean(rng.choice(samples, size=n, replace=True)))
    lo = float(np.percentile(means, 100 * alpha / 2))
    hi = float(np.percentile(means, 100 * (1 - alpha / 2)))
    return float(np.median(means)), lo, hi


def write_csv(path: Path, rows: list[dict]):
    if not rows:
        return
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print(f"  CSV -> {path}")


# =====================================================================
# A) Design anchor
# =====================================================================
def block_A_design(
    primes, gaps, gamma, *, n_shuf, n_boot, seed=SEED
) -> tuple[dict, list[dict]]:
    print("\n" + "=" * 72)
    print("A) Design anchor S1 audit (k=-0.5)")
    print("=" * 72)
    k = K_DESIGN
    w_g_fl = w_gap(primes, gaps, k, floor=FLOOR)
    w_g_nf = w_gap(primes, gaps, k, floor=None)
    w_u = np.ones_like(primes)

    s1_floored = S1_budget(w_g_fl, primes)
    s1_unfloored = S1_budget(np.maximum(w_g_nf, 0.0) if np.any(w_g_nf < 0) else w_g_nf, primes)
    # unfloored may go negative: use abs for budget or clip at tiny eps for fair compare
    s1_unfloored_abs = S1_budget(np.abs(w_g_nf), primes)

    fl = floor_pct(w_g_fl)
    print(f"  N_p={primes.size}  N_z={gamma.size}  floor%={fl:.1f}")
    print(f"  S1_REF floored   = {s1_floored:.6f}  (canonical)")
    print(f"  S1_REF unfloored = {s1_unfloored:.6f}  (no max floor; may be < floored)")
    print(f"  S1_REF |w| raw   = {s1_unfloored_abs:.6f}")

    # Canonical arm: floored S1_REF
    s1_ref = s1_floored
    wg = S1_norm(w_g_fl, s1_ref, primes)
    wu = S1_norm(w_u, s1_ref, primes)

    Eu_raw = E_T(w_u, primes, gamma)
    Eg_raw = E_T(w_g_fl, primes, gamma)
    RE_raw = Eu_raw / (Eg_raw + EPS)
    Eu_s = E_T(wu, primes, gamma)
    Eg_s = E_T(wg, primes, gamma)
    RE_S1 = Eu_s / (Eg_s + EPS)
    H_g = H_spec(wg, primes, gamma)
    H_u = H_spec(wu, primes, gamma)
    Rd_g = Rd(wg, primes, "log")
    Rd_u = Rd(wu, primes, "log")

    # Shuffle ensemble
    rd_sh, h_sh, re_s1_sh, re_raw_sh = [], [], [], []
    for s in range(n_shuf):
        wsr = w_shuf(primes, gaps, k, seed + s)
        re_raw_sh.append(Eu_raw / (E_T(wsr, primes, gamma) + EPS))
        ws = S1_norm(wsr, s1_ref, primes)
        rd_sh.append(Rd(ws, primes, "log"))
        h_sh.append(H_spec(ws, primes, gamma))
        re_s1_sh.append(Eu_s / (E_T(ws, primes, gamma) + EPS))
    rd_sh = np.asarray(rd_sh)
    h_sh = np.asarray(h_sh)
    re_s1_sh = np.asarray(re_s1_sh)
    re_raw_sh = np.asarray(re_raw_sh)

    rng = np.random.default_rng(seed + 7)
    _, rd_lo, rd_hi = boot_ci(rd_sh, n_boot, rng)
    _, h_lo, h_hi = boot_ci(h_sh, n_boot, rng)
    _, re_lo, re_hi = boot_ci(re_s1_sh, n_boot, rng)

    # Empirical p: fraction of shuffles with Rd_sh >= Rd_gap  (gap lower leakage)
    # Under density+log we expect shuf < gap so P(Rd_sh > Rd_gap) small for "gap beats shuf"
    # Report both directions for transparency
    p_shuf_ge_gap = float(np.mean(rd_sh >= Rd_g))  # H0-ish: shuf as large as gap
    p_shuf_le_gap = float(np.mean(rd_sh <= Rd_g))

    # Mann–Whitney: shuffle sample vs synthetic "uniform" singleton expanded?
    # Better: MW on Rd_sh vs constant not defined. Use:
    #  - one-sample Wilcoxon signed-rank of (rd_sh - Rd_g)
    #  - MW between rd_sh and a bootstrap of gap if we bootstrap zeros for Rd_gap
    # Bootstrap Rd_gap, Rd_uni over resampled zero probes
    n_z = gamma.size
    rd_g_boot, rd_u_boot, re_s1_boot, h_g_boot = [], [], [], []
    for b in range(min(n_boot, 500)):  # probe bootstrap (cheaper cap)
        idx = rng.integers(0, n_z, size=n_z)
        g_b = gamma[idx]
        # recompute energies/H with bootstrap probes; Rd independent of zeros!
        # Rd does NOT depend on gamma — only on w. So probe bootstrap affects RE, H only.
        re_s1_boot.append(
            E_T(wu, primes, g_b) / (E_T(wg, primes, g_b) + EPS)
        )
        h_g_boot.append(H_spec(wg, primes, g_b))
    re_s1_boot = np.asarray(re_s1_boot)
    h_g_boot = np.asarray(h_g_boot)
    re_med, re_blo, re_bhi = boot_ci(re_s1_boot, min(n_boot, 500), rng)
    h_med, h_blo, h_bhi = boot_ci(h_g_boot, min(n_boot, 500), rng)

    mw = {}
    if scipy_stats is not None and rd_sh.size >= 3:
        # Compare shuffle Rd distribution to uniform point via one-sample vs constant:
        # Wilcoxon signed-rank: rd_sh - Rd_u
        try:
            stat_u, p_u = scipy_stats.wilcoxon(rd_sh - Rd_u, alternative="less")
            mw["wilcoxon_shuf_lt_uni_stat"] = float(stat_u)
            mw["wilcoxon_shuf_lt_uni_p"] = float(p_u)
        except Exception as e:
            mw["wilcoxon_shuf_lt_uni_err"] = str(e)
        try:
            # gap lower than uni: deterministic; use shuf vs gap
            stat_g, p_g = scipy_stats.wilcoxon(rd_sh - Rd_g, alternative="two-sided")
            mw["wilcoxon_shuf_vs_gap_stat"] = float(stat_g)
            mw["wilcoxon_shuf_vs_gap_p"] = float(p_g)
        except Exception as e:
            mw["wilcoxon_shuf_vs_gap_err"] = str(e)
        # Mann-Whitney needs two samples — bootstrap gap/uni not for Rd.
        # Use MW of (rd_sh) vs repeated Rd_u is degenerate. Skip.
        # Instead: two-sample MW on RE_S1 if we have probe boots... skip.
        mw["note"] = (
            "Rd_gap, Rd_uni deterministic given primes; "
            "Wilcoxon on shuffle ensemble vs gap/uni constants"
        )

    # Match targets
    def close(a, t, rel=0.03, abs_tol=0.01):
        return abs(a - t) <= max(abs_tol, rel * abs(t))

    match = {
        "RE_raw": close(RE_raw, TARGET["RE_raw_gap"]),
        "RE_S1": close(RE_S1, TARGET["RE_S1_gap"]),
        "Rd_gap": close(Rd_g, TARGET["Rd_S1_gap"]),
        "Rd_uni": close(Rd_u, TARGET["Rd_S1_uni"]),
        "Rd_shuf": close(float(np.mean(rd_sh)), TARGET["Rd_S1_shuf"]),
        "H_gap": close(H_g, TARGET["H_S1_gap"]),
        "S1_REF": close(s1_ref, TARGET["S1_REF"]),
        "floor": close(fl, TARGET["floor_pct"], rel=0.05, abs_tol=0.5),
    }

    row = {
        "block": "A_design",
        "k": k,
        "N_p": int(primes.size),
        "N_z": int(gamma.size),
        "floor_pct": fl,
        "S1_REF_floored": s1_floored,
        "S1_REF_unfloored": s1_unfloored,
        "S1_REF_abs_unfloored": s1_unfloored_abs,
        "S1_REF_delta_floor": s1_floored - s1_unfloored,
        "RE_raw_gap": RE_raw,
        "RE_raw_uni": 1.0,
        "RE_raw_shuf_mean": float(np.mean(re_raw_sh)),
        "RE_raw_shuf_std": float(np.std(re_raw_sh)),
        "RE_S1_gap": RE_S1,
        "RE_S1_uni": 1.0,
        "RE_S1_shuf_mean": float(np.mean(re_s1_sh)),
        "RE_S1_shuf_std": float(np.std(re_s1_sh)),
        "RE_S1_shuf_lo": re_lo,
        "RE_S1_shuf_hi": re_hi,
        "RE_S1_gap_probe_boot_lo": re_blo,
        "RE_S1_gap_probe_boot_hi": re_bhi,
        "H_S1_gap": H_g,
        "H_S1_uni": H_u,
        "H_S1_shuf_mean": float(np.mean(h_sh)),
        "H_S1_shuf_std": float(np.std(h_sh)),
        "H_S1_shuf_lo": h_lo,
        "H_S1_shuf_hi": h_hi,
        "H_S1_gap_probe_boot_lo": h_blo,
        "H_S1_gap_probe_boot_hi": h_bhi,
        "Rd_S1_gap": Rd_g,
        "Rd_S1_uni": Rd_u,
        "Rd_S1_shuf_mean": float(np.mean(rd_sh)),
        "Rd_S1_shuf_std": float(np.std(rd_sh)),
        "Rd_S1_shuf_lo": rd_lo,
        "Rd_S1_shuf_hi": rd_hi,
        "gap_lt_uni": Rd_g < Rd_u,
        "shuf_lt_gap": float(np.mean(rd_sh)) < Rd_g,
        "p_emp_shuf_ge_gap": p_shuf_ge_gap,
        "p_emp_shuf_le_gap": p_shuf_le_gap,
        "N_SHUFFLE": n_shuf,
        "N_BOOT": n_boot,
        "claim_gap_lt_uni": True,
        "claim_gap_lt_shuf": False,
        "Rdelta_impl": "spectral_audit_skeleton.R_delta_triad mode=log",
        **{f"match_{k}": v for k, v in match.items()},
        **mw,
    }

    print(f"  RE_raw gap/uni/shuf = {RE_raw:.4f} / 1.000 / "
          f"{np.mean(re_raw_sh):.4f}±{np.std(re_raw_sh):.4f}")
    print(f"  RE_S1  gap/uni/shuf = {RE_S1:.4f} / 1.000 / "
          f"{np.mean(re_s1_sh):.4f}±{np.std(re_s1_sh):.4f}")
    print(f"  H_S1   gap/uni/shuf = {H_g:.4f} / {H_u:.4f} / "
          f"{np.mean(h_sh):.4f}±{np.std(h_sh):.4f}")
    print(f"  Rd_S1  gap/uni/shuf = {Rd_g:.4f} / {Rd_u:.4f} / "
          f"{np.mean(rd_sh):.4f}±{np.std(rd_sh):.4f}  "
          f"CI[{rd_lo:.4f},{rd_hi:.4f}]")
    print(f"  CLAIM gap<uni: {Rd_g < Rd_u} | fact shuf<gap: {np.mean(rd_sh) < Rd_g}")
    print(f"  p_emp(Rd_shuf >= Rd_gap) = {p_shuf_ge_gap:.3f}  "
          f"(expect low if shuf below gap)")
    print(f"  MATCH targets: {match}")
    if mw:
        print(f"  Wilcoxon/MW: { {k:v for k,v in mw.items() if 'p' in k or k=='note'} }")

    # Per-shuffle long table
    long = []
    for i, s in enumerate(range(n_shuf)):
        long.append({
            "seed": seed + s,
            "Rd_S1": float(rd_sh[i]),
            "H_S1": float(h_sh[i]),
            "RE_S1": float(re_s1_sh[i]),
            "RE_raw": float(re_raw_sh[i]),
        })
    return row, long


# =====================================================================
# B) Fine k-sweep
# =====================================================================
def block_B_ksweep(
    n_p_list, gamma, *, n_shuf, fine: bool, seed=SEED
) -> list[dict]:
    print("\n" + "=" * 72)
    print("B) Fine k around −0.5 + floor gate")
    print("=" * 72)
    if fine:
        k_list = np.round(np.arange(-0.80, -0.15 + 1e-12, 0.025), 4).tolist()
        k_list = sorted(set(k_list + [-0.63, -0.5, 0.0]))
    else:
        k_list = [-0.75, -0.65, -0.63, -0.5, -0.35, -0.25, 0.0]

    rows = []
    for n_p in n_p_list:
        primes = first_primes(n_p)
        gaps = preceding_gaps(primes)
        # S1_REF at design floored for this N_p
        s1_ref = S1_budget(w_gap(primes, gaps, K_DESIGN, FLOOR), primes)
        print(f"\n  N_p={n_p}  S1_REF={s1_ref:.4f}  n_k={len(k_list)}")
        for k in k_list:
            t0 = time.time()
            wgr = w_gap(primes, gaps, k, FLOOR)
            fl = floor_pct(wgr)
            valid = fl <= VALID_FLOOR
            wu = np.ones_like(primes)
            Eu = E_T(wu, primes, gamma)
            RE_raw = Eu / (E_T(wgr, primes, gamma) + EPS)
            wg = S1_norm(wgr, s1_ref, primes)
            wus = S1_norm(wu, s1_ref, primes)
            RE_S1 = E_T(wus, primes, gamma) / (E_T(wg, primes, gamma) + EPS)
            Rd_g = Rd(wg, primes, "log")
            Rd_u = Rd(wus, primes, "log")
            H_g = H_spec(wg, primes, gamma)
            rd_sh = []
            n_s = n_shuf if n_p <= 200 else max(10, n_shuf // 5)
            for s in range(n_s):
                ws = S1_norm(w_shuf(primes, gaps, k, seed + s), s1_ref, primes)
                rd_sh.append(Rd(ws, primes, "log"))
            rd_sh = np.asarray(rd_sh)
            row = {
                "block": "B_ksweep",
                "N_p": n_p,
                "k": float(k),
                "floor_pct": fl,
                "valid": valid,
                "S1_REF": s1_ref,
                "RE_raw": RE_raw,
                "RE_S1": RE_S1,
                "H_S1_gap": H_g,
                "Rd_S1_gap": Rd_g,
                "Rd_S1_uni": Rd_u,
                "Rd_S1_shuf_mean": float(np.mean(rd_sh)),
                "Rd_S1_shuf_std": float(np.std(rd_sh)),
                "gap_lt_uni": Rd_g < Rd_u,
                "shuf_lt_gap": float(np.mean(rd_sh)) < Rd_g,
                "N_SHUFFLE": n_s,
                "sec": time.time() - t0,
            }
            rows.append(row)
            tag = "OK" if valid else "NO"
            print(
                f"    k={k:+.3f} fl={fl:5.1f}% {tag}  "
                f"RE_raw={RE_raw:7.3f} Rd_g={Rd_g:.4f} Rd_u={Rd_u:.4f} "
                f"Rd_s={np.mean(rd_sh):.4f}  ({row['sec']:.1f}s)"
            )
        # summary for this N_p
        valid_rows = [r for r in rows if r["N_p"] == n_p and r["valid"]]
        if valid_rows:
            best = min(valid_rows, key=lambda r: r["Rd_S1_gap"])
            print(
                f"  → valid k: [{min(r['k'] for r in valid_rows):+.3f}, "
                f"{max(r['k'] for r in valid_rows):+.3f}]  "
                f"min Rd_gap at k={best['k']:+.3f} Rd={best['Rd_S1_gap']:.4f}"
            )
    return rows


# =====================================================================
# C) Log vs linear triad
# =====================================================================
def block_C_triad(primes, gaps, gamma, *, n_shuf, seed=SEED) -> list[dict]:
    print("\n" + "=" * 72)
    print("C) Triad log (canonical) vs linear (legacy)")
    print("=" * 72)
    k = K_DESIGN
    s1_ref = S1_budget(w_gap(primes, gaps, k, FLOOR), primes)
    wgr = w_gap(primes, gaps, k, FLOOR)
    wu = np.ones_like(primes)
    wg = S1_norm(wgr, s1_ref, primes)
    wus = S1_norm(wu, s1_ref, primes)

    rows = []
    for mode in ("log", "linear"):
        Rd_g = Rd(wg, primes, mode)
        Rd_u = Rd(wus, primes, mode)
        rd_sh = []
        for s in range(n_shuf):
            ws = S1_norm(w_shuf(primes, gaps, k, seed + s), s1_ref, primes)
            rd_sh.append(Rd(ws, primes, mode))
        rd_sh = np.asarray(rd_sh)
        row = {
            "block": "C_triad",
            "mode": mode,
            "canonical": mode == "log",
            "Rd_gap": Rd_g,
            "Rd_uni": Rd_u,
            "Rd_shuf_mean": float(np.mean(rd_sh)),
            "Rd_shuf_std": float(np.std(rd_sh)),
            "gap_lt_uni": Rd_g < Rd_u,
            "gap_lt_shuf": Rd_g < float(np.mean(rd_sh)),
            "shuf_lt_gap": float(np.mean(rd_sh)) < Rd_g,
            "ordering_note": (
                "gap<uni; shuf may sit below gap"
                if mode == "log"
                else "legacy additive; often gap<uni<shuf"
            ),
            "N_p": int(primes.size),
            "S1_REF": s1_ref,
        }
        rows.append(row)
        print(
            f"  {mode:7s}: Rd gap/uni/shuf = {Rd_g:.4f} / {Rd_u:.4f} / "
            f"{np.mean(rd_sh):.4f}±{np.std(rd_sh):.4f}  "
            f"g<u={Rd_g < Rd_u}  s<g={np.mean(rd_sh) < Rd_g}"
        )
    return rows


# =====================================================================
# Plot Rd vs k
# =====================================================================
def plot_Rd_k(k_rows: list[dict], path: Path):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("  (matplotlib missing — skip figure)")
        return
    nps = sorted(set(r["N_p"] for r in k_rows))
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for n_p in nps:
        sub = sorted([r for r in k_rows if r["N_p"] == n_p], key=lambda r: r["k"])
        ks = [r["k"] for r in sub]
        rd = [r["Rd_S1_gap"] for r in sub]
        rds = [r["Rd_S1_shuf_mean"] for r in sub]
        rdu = [r["Rd_S1_uni"] for r in sub]
        valid = [r["valid"] for r in sub]
        ax.plot(ks, rd, "o-", label=rf"$R_\delta$ gap $N_p={n_p}$")
        ax.plot(ks, rdu, "--", alpha=0.7, label=rf"uni $N_p={n_p}$")
        # shade invalid
        for k, v in zip(ks, valid):
            if not v:
                ax.axvline(k, color="gray", alpha=0.08)
    ax.axvline(K_DESIGN, color="crimson", ls=":", label=r"$k=-0.5$")
    ax.axhline(0.225, color="gray", ls=":", alpha=0.5)
    ax.set_xlabel(r"$k$")
    ax.set_ylabel(r"$R_\delta^{S1}$ (log)")
    ax.set_title(r"Canonical $R_\delta$ vs $k$ (floor$>20\%$ shaded)")
    ax.legend(fontsize=7, ncol=2)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close()
    print(f"  FIG -> {path}")


# =====================================================================
# main
# =====================================================================
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--full", action="store_true")
    args = ap.parse_args()

    if args.quick:
        n_shuf, n_boot = 20, 200
        n_p_list = [100]
        fine = False
        n_z = 30
    elif args.full:
        n_shuf, n_boot = 50, 1000
        n_p_list = [100, 500, 1000]
        fine = True
        n_z = 30
    else:
        n_shuf, n_boot = 50, 1000
        n_p_list = [100, 500]
        fine = True
        n_z = 30

    # Use skeleton zeros (real)
    gamma = sk.gamma[:n_z] if sk.gamma.size >= n_z else sk.gamma
    primes100 = first_primes(100)
    gaps100 = preceding_gaps(primes100)

    print("=" * 72)
    print("CANONICAL VALIDATION — match locked Paper A family")
    print(f"  R_δ = skeleton.R_delta_triad mode=log  δ={DELTA}")
    print(f"  N_SHUF={n_shuf}  N_BOOT={n_boot}  N_p list={n_p_list}")
    print("=" * 72)

    t0 = time.time()
    design_row, shuf_long = block_A_design(
        primes100, gaps100, gamma, n_shuf=n_shuf, n_boot=n_boot
    )
    write_csv(OUT / "validation_A_design_anchor.csv", [design_row])
    write_csv(OUT / "validation_A_shuffle_ensemble.csv", shuf_long)

    k_rows = block_B_ksweep(
        n_p_list, gamma, n_shuf=n_shuf, fine=fine
    )
    write_csv(OUT / "validation_B_k_sweep.csv", k_rows)
    plot_Rd_k(k_rows, FIG / "validation_Rd_vs_k.png")

    triad_rows = block_C_triad(
        primes100, gaps100, gamma, n_shuf=n_shuf
    )
    write_csv(OUT / "validation_C_triad_log_vs_linear.csv", triad_rows)

    # Summary match report
    print("\n" + "=" * 72)
    print("MATCH vs locked targets (N_p=100 design)")
    print("=" * 72)
    pairs = [
        ("RE_raw", design_row["RE_raw_gap"], TARGET["RE_raw_gap"]),
        ("RE_S1", design_row["RE_S1_gap"], TARGET["RE_S1_gap"]),
        ("Rd_gap", design_row["Rd_S1_gap"], TARGET["Rd_S1_gap"]),
        ("Rd_uni", design_row["Rd_S1_uni"], TARGET["Rd_S1_uni"]),
        ("Rd_shuf", design_row["Rd_S1_shuf_mean"], TARGET["Rd_S1_shuf"]),
        ("H_gap", design_row["H_S1_gap"], TARGET["H_S1_gap"]),
        ("S1_REF", design_row["S1_REF_floored"], TARGET["S1_REF"]),
        ("floor%", design_row["floor_pct"], TARGET["floor_pct"]),
    ]
    all_ok = True
    for name, got, tgt in pairs:
        ok = design_row.get(f"match_{name.replace('%','')}", None)
        if name == "floor%":
            ok = design_row.get("match_floor")
        elif name == "RE_raw":
            ok = design_row.get("match_RE_raw")
        elif name == "RE_S1":
            ok = design_row.get("match_RE_S1")
        elif name == "Rd_gap":
            ok = design_row.get("match_Rd_gap")
        elif name == "Rd_uni":
            ok = design_row.get("match_Rd_uni")
        elif name == "Rd_shuf":
            ok = design_row.get("match_Rd_shuf")
        elif name == "H_gap":
            ok = design_row.get("match_H_gap")
        elif name == "S1_REF":
            ok = design_row.get("match_S1_REF")
        flag = "OK" if ok else "DIFF"
        if not ok:
            all_ok = False
        print(f"  {name:10s}  got={got:.6g}  target≈{tgt}  [{flag}]")

    meta = {
        "seconds": time.time() - t0,
        "N_SHUFFLE": n_shuf,
        "N_BOOT": n_boot,
        "N_p_list": n_p_list,
        "N_z": int(gamma.size),
        "Rdelta_impl": "spectral_audit_skeleton.R_delta_triad mode=log",
        "TARGET": TARGET,
        "design_match_all": all_ok,
        "claims": {
            "gap_lt_uni_Rd_S1": True,
            "gap_lt_shuf_Rd_S1": False,
        },
        "S1_REF_floored": design_row["S1_REF_floored"],
        "S1_REF_unfloored": design_row["S1_REF_unfloored"],
    }
    (OUT / "validation_meta.json").write_text(
        json.dumps(meta, indent=2), encoding="utf-8"
    )
    print(f"\nMeta -> {OUT / 'validation_meta.json'}")
    print(f"Total time: {meta['seconds']:.1f}s")
    print("Done." if all_ok else "Done (some DIFF vs rounded targets — check abs values).")


if __name__ == "__main__":
    main()
