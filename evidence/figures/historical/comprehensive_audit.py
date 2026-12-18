#!/usr/bin/env python3
"""
Comprehensive spectral audit under two normalisation modes.

  R_E (unconstrained / raw)  — property of the Dirichlet operator T(s)
                               with weights as defined (shape + amplitude)

  R_E (S1)                   — property of weight *shape* only:
                               all schemes equalised to S1_REF = S1(gap, k=-0.5)

Also reports: H_spec, R_delta, floor saturation vs k, shuffle R_delta mean±std (N seeds).
Probe heights: real nontrivial zeta zeros (not linspace).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
OUT = HERE

np.random.seed(42)

print("=== COMPREHENSIVE SPECTRAL AUDIT (raw vs S1) ===")

# ---- 1. Setup ----
def first_primes(n: int) -> np.ndarray:
    out = []
    x = 2
    while len(out) < n:
        if all(x % p for p in out):
            out.append(x)
        x += 1
    return np.array(out, dtype=float)


def load_zeta_zeros(n: int, path=None) -> np.ndarray:
    candidates = [
        path,
        HERE / "zeta_zeros_500.txt",
        HERE.parent / "_common" / "data" / "zeta_zeros_500.txt",
        HERE.parent / "zeta_zeros_500.txt",
    ]
    for p in candidates:
        if p is None:
            continue
        p = Path(p)
        if p.is_file():
            z = np.loadtxt(p, dtype=float).ravel()
            z = np.sort(z[np.isfinite(z) & (z > 0)])
            if z.size < n:
                raise ValueError(f"only {z.size} zeros in {p}, need {n}")
            print(f"Loaded {n} real zeta zeros from {p}  (range [{z[0]:.4f}, {z[n-1]:.4f}])")
            return z[:n]
    raise FileNotFoundError("zeta_zeros_500.txt not found")


N_P = 100
N_ZEROS = 30
N_SHUFFLE = 10
FLOOR = 0.05
DELTA = 0.1

primes = first_primes(N_P)
gaps = np.empty_like(primes)
gaps[0] = 1.0
gaps[1:] = primes[1:] - primes[:-1]
g_tilde = gaps / (gaps.mean() + 1e-15)
t_probes = load_zeta_zeros(N_ZEROS)


def make_weights_gap(k: float, floor: float = FLOOR):
    w_raw = 1.0 + k * g_tilde
    w = np.maximum(w_raw, floor)
    frac_floor = float(np.mean(np.isclose(w, floor)))
    frac_neg_raw = float(np.mean(w_raw < 0))
    return w, frac_neg_raw, frac_floor


def make_weights_uniform():
    return np.ones(N_P, dtype=float)


def make_weights_shuffle(k: float, seed: int, floor: float = FLOOR):
    rng = np.random.default_rng(seed)
    g_sh = rng.permutation(gaps)
    gt = g_sh / (g_sh.mean() + 1e-15)
    w = np.maximum(1.0 + k * gt, floor)
    return w


def S1_budget(w: np.ndarray) -> float:
    return float(np.sum(np.abs(w) * primes ** (-0.5)))


def S1_normalize(w: np.ndarray, S1_ref: float) -> np.ndarray:
    b = S1_budget(w)
    if b < 1e-15:
        return w.copy()
    return w * (S1_ref / b)


# S1_REF from gap at design k=-0.5 (floored)
w_ref, _, _ = make_weights_gap(-0.5)
S1_REF = S1_budget(w_ref)
print(f"N_p={N_P}  N_zeros={N_ZEROS}  N_shuffle={N_SHUFFLE}  floor={FLOOR}")
print(f"S1_REF (gap k=-0.5) = {S1_REF:.6f}")
print("R_E_raw  = E_uniform_raw / E_scheme_raw   (operator + amplitude)")
print("R_E_S1   = E_uniform_S1  / E_scheme_S1    (weight shape only)\n")


def compute_metrics(w: np.ndarray) -> tuple[float, float, float]:
    """E_half, H_spec, R_delta for weights w on critical-line probes."""
    logp = np.log(primes)
    phases = np.exp(-1j * np.outer(t_probes, logp))
    amplitudes = w * np.exp(-0.5 * logp)
    T = phases @ amplitudes
    E = np.abs(T) ** 2
    E_half = float(np.mean(E))
    p_dist = E / (np.sum(E) + 1e-30)
    H_spec = float(-np.sum(p_dist * np.log(p_dist + 1e-15)))

    # triad leakage O(N^2 log N)
    a = w / (np.sqrt(primes) + 1.0)
    total = float(np.sum(a * a) + 1e-30)
    triad_sum = 0.0
    n = primes.size
    for i in range(n):
        pi = primes[i]
        ai = a[i]
        for j in range(i, n):
            target = pi + primes[j]
            tol = DELTA * target
            idx = int(np.searchsorted(primes, target))
            best, best_d = -1, np.inf
            for cand in (idx - 1, idx):
                if 0 <= cand < n:
                    d = abs(primes[cand] - target)
                    if d < best_d:
                        best_d, best = d, cand
            if best < 0 or best_d > tol:
                continue
            w_d = float(np.exp(-((best_d / (tol + 1e-9)) ** 2)))
            triad_sum += w_d * abs(ai * a[j] * a[best])
    R_delta = float(triad_sum / (total ** 1.5))
    return E_half, H_spec, R_delta


# Baselines
w_uni_raw = make_weights_uniform()
w_uni_S1 = S1_normalize(w_uni_raw, S1_REF)
E_uni_raw, H_uni_raw, Rd_uni_raw = compute_metrics(w_uni_raw)
E_uni_S1, H_uni_S1, Rd_uni_S1 = compute_metrics(w_uni_S1)
print(f"Uniform raw:  E={E_uni_raw:.4f}  H={H_uni_raw:.4f}  Rδ={Rd_uni_raw:.4f}")
print(f"Uniform S1:   E={E_uni_S1:.4f}  H={H_uni_S1:.4f}  Rδ={Rd_uni_S1:.4f}\n")

k_grid = np.round(np.linspace(-2.5, 0.5, 31), 2)
rows = []

hdr = (
    f"{'k':>6}  {'R_E_raw':>8}  {'R_E_S1':>8}  {'H_S1':>8}  {'Rd_S1':>8}  "
    f"{'Floor%':>7}  {'ShRd_m':>8}  {'ShRd_s':>8}  {'Nsh':>4}"
)
print(hdr)
print("-" * len(hdr))

for k in k_grid:
    w_raw, frac_neg, frac_floor = make_weights_gap(k)
    w_S1 = S1_normalize(w_raw, S1_REF)

    E_raw, H_raw, Rd_raw = compute_metrics(w_raw)
    E_S1, H_S1, Rd_S1 = compute_metrics(w_S1)

    R_E_raw = E_uni_raw / (E_raw + 1e-30)
    R_E_S1 = E_uni_S1 / (E_S1 + 1e-30)

    # shuffle under S1: full metrics, report R_delta mean±std
    sh_rd, sh_RE, sh_H = [], [], []
    for s in range(N_SHUFFLE):
        w_s = S1_normalize(make_weights_shuffle(k, seed=s), S1_REF)
        Es, Hs, Rds = compute_metrics(w_s)
        sh_rd.append(Rds)
        sh_RE.append(E_uni_S1 / (Es + 1e-30))
        sh_H.append(Hs)
    sh_rd = np.asarray(sh_rd)
    sh_RE = np.asarray(sh_RE)
    sh_H = np.asarray(sh_H)

    row = {
        "k": float(k),
        "E_raw": E_raw,
        "E_S1": E_S1,
        "R_E_raw": R_E_raw,
        "R_E_S1": R_E_S1,
        "H_raw": H_raw,
        "H_S1": H_S1,
        "R_delta_raw": Rd_raw,
        "R_delta_S1": Rd_S1,
        "frac_floor": frac_floor,
        "frac_neg_raw": frac_neg,
        "shuf_R_delta_mean": float(sh_rd.mean()),
        "shuf_R_delta_std": float(sh_rd.std(ddof=1)) if N_SHUFFLE > 1 else 0.0,
        "shuf_R_E_mean": float(sh_RE.mean()),
        "shuf_R_E_std": float(sh_RE.std(ddof=1)) if N_SHUFFLE > 1 else 0.0,
        "shuf_H_mean": float(sh_H.mean()),
        "shuf_H_std": float(sh_H.std(ddof=1)) if N_SHUFFLE > 1 else 0.0,
        "N_shuffle": N_SHUFFLE,
        "S1_REF": S1_REF,
    }
    rows.append(row)
    print(
        f"{k:6.2f}  {R_E_raw:8.4f}  {R_E_S1:8.4f}  {H_S1:8.4f}  {Rd_S1:8.4f}  "
        f"{100*frac_floor:6.1f}%  {row['shuf_R_delta_mean']:8.4f}  "
        f"{row['shuf_R_delta_std']:8.4f}  {N_SHUFFLE:4d}"
    )

# ---- save CSV ----
fields = list(rows[0].keys())
csv_path = OUT / "comprehensive_audit_results.csv"
with csv_path.open("w", encoding="utf-8") as f:
    f.write(",".join(fields) + "\n")
    for r in rows:
        f.write(",".join(str(r[k]) for k in fields) + "\n")

# design-point snapshot
des = next(r for r in rows if abs(r["k"] + 0.5) < 1e-9)
print("\n=== Design k=-0.5 snapshot ===")
print(f"  R_E_raw (operator)     = {des['R_E_raw']:.4f}   ← unconstrained")
print(f"  R_E_S1  (shape only)   = {des['R_E_S1']:.4f}   ← equalised budget")
print(f"  H_S1                   = {des['H_S1']:.4f}   (uniform H_S1={H_uni_S1:.4f})")
print(f"  R_delta_S1 gap         = {des['R_delta_S1']:.4f}   (uniform={Rd_uni_S1:.4f})")
print(
    f"  R_delta_S1 shuffle     = {des['shuf_R_delta_mean']:.4f} "
    f"± {des['shuf_R_delta_std']:.4f}  (N={N_SHUFFLE})"
)
print(f"  floor saturation       = {100*des['frac_floor']:.1f}%")

# ---- plots ----
k_arr = np.array([r["k"] for r in rows])
fig, axes = plt.subplots(2, 2, figsize=(12, 9))

# Panel 1: R_E raw vs S1
ax = axes[0, 0]
ax.plot(k_arr, [r["R_E_raw"] for r in rows], "b-o", ms=4, label=r"$R_E$ unconstrained (operator)")
ax.plot(k_arr, [r["R_E_S1"] for r in rows], "c-s", ms=4, label=r"$R_E$ under $S1$ (shape)")
ax.axhline(1.0, color="k", ls=":", alpha=0.4)
ax.axvline(-0.5, color="crimson", ls="--", label=r"design $k=-0.5$")
ax.set_ylabel(r"$R_E = E_{\mathrm{uni}}/E_w$")
ax.set_title(r"$R_E$: unconstrained vs $S1$")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)

# Panel 2: R_delta gap vs shuffle vs uniform (S1)
ax = axes[0, 1]
ax.plot(k_arr, [r["R_delta_S1"] for r in rows], "g-o", ms=4, lw=2, label=r"Gap $R_\delta$ ($S1$)")
sh_m = np.array([r["shuf_R_delta_mean"] for r in rows])
sh_s = np.array([r["shuf_R_delta_std"] for r in rows])
ax.plot(k_arr, sh_m, "k--", label=rf"Shuffle $R_\delta$ mean ($N={N_SHUFFLE}$)")
ax.fill_between(k_arr, sh_m - sh_s, sh_m + sh_s, color="k", alpha=0.12, label=r"Shuffle $\pm$std")
ax.axhline(Rd_uni_S1, color="orange", ls=":", label=r"Uniform $R_\delta$ ($S1$)")
ax.axvline(-0.5, color="crimson", ls="--")
ax.set_ylabel(r"$R_\delta$")
ax.set_title(r"Triad leakage under $S1$")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=7)

# Panel 3: H_spec under S1
ax = axes[1, 0]
ax.plot(k_arr, [r["H_S1"] for r in rows], "m-s", ms=4, label=r"$H_{\mathrm{spec}}$ gap ($S1$)")
ax.plot(k_arr, [r["shuf_H_mean"] for r in rows], "k--", alpha=0.7, label=r"$H_{\mathrm{spec}}$ shuffle mean")
ax.axhline(H_uni_S1, color="orange", ls=":", label=r"$H_{\mathrm{spec}}$ uniform ($S1$)")
ax.axvline(-0.5, color="crimson", ls="--")
ax.set_xlabel(r"$k$")
ax.set_ylabel(r"$H_{\mathrm{spec}}$")
ax.set_title(r"Spectral entropy under $S1$")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)

# Panel 4: floor saturation
ax = axes[1, 1]
ax.plot(k_arr, [100 * r["frac_floor"] for r in rows], "r-^", ms=4, label="Floor hit %")
ax.axvline(-0.5, color="crimson", ls="--")
ax.axhline(50, color="gray", ls=":", alpha=0.5)
ax.set_xlabel(r"$k$")
ax.set_ylabel("Floor saturation (%)")
ax.set_title(rf"Weight health (floor={FLOOR})")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)

fig.suptitle(
    rf"Audit $N_p={N_P}$, $N_z={N_ZEROS}$, $S1_{{\mathrm{{REF}}}}={S1_REF:.3f}$  |  "
    r"$R_E$ raw = operator; $R_E$ $S1$ = shape",
    fontsize=11,
)
fig.tight_layout()
panel_path = OUT / "comprehensive_audit_panel.png"
fig.savefig(panel_path, dpi=160)
plt.close(fig)

# short design table for paper
tbl = OUT / "comprehensive_audit_design_table.txt"
with tbl.open("w", encoding="utf-8") as f:
    f.write("Design-point and key-k table under S1 (plus R_E unconstrained)\n")
    f.write(f"N_p={N_P} N_z={N_ZEROS} S1_REF={S1_REF:.6f} N_shuffle={N_SHUFFLE} floor={FLOOR}\n\n")
    f.write(
        f"{'k':>8} {'R_E_raw':>9} {'R_E_S1':>9} {'H_S1':>8} {'Rd_S1':>8} "
        f"{'Floor%':>8} {'ShRd_mean':>10} {'ShRd_std':>9} {'N':>4}\n"
    )
    for kk in (-2.5, -0.5, 0.0, 0.5):
        r = next(x for x in rows if abs(x["k"] - kk) < 1e-9)
        f.write(
            f"{r['k']:8.2f} {r['R_E_raw']:9.4f} {r['R_E_S1']:9.4f} {r['H_S1']:8.4f} "
            f"{r['R_delta_S1']:8.4f} {100*r['frac_floor']:7.1f}% "
            f"{r['shuf_R_delta_mean']:10.4f} {r['shuf_R_delta_std']:9.4f} {N_SHUFFLE:4d}\n"
        )
    f.write("\nLegend:\n")
    f.write("  R_E_raw = unconstrained operator energy ratio (shape + amplitude)\n")
    f.write("  R_E_S1  = equalised-budget ratio (shape only)\n")
    f.write("  H_S1, Rd_S1 = entropy and triad leakage under S1\n")
    f.write("  ShRd_*  = shuffle R_delta under same S1 protocol\n")

print(f"\nSaved:\n  {csv_path}\n  {panel_path}\n  {tbl}")
print("Audit completed successfully.")
