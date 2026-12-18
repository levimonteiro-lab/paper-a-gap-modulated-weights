#!/usr/bin/env python3
"""
Minimal continuum / 1D spectral-control toy (logistic map + log-frequency forcing).

Protocol (minimum — no fine k-grid):
  - Fixed map: logistic  x <- r x (1-x) + ε F_n
  - Fixed k = -0.5
  - Schemes: gap / uniform / shuffle
  - Dual: raw vs S1-like (equalise Σ|w| p^{-1/2})  [also log L2 of w]
  - Forcing spectrum: ω_p = ln p,  F_n = Σ w_p sin(ω_p n + φ_p)
  - Solution metric: H_spec of late-time Fourier energy (NOT canonical R_δ)
  - Optional: solution-space triad proxy Rd_sol (NOT skeleton ln-p R_δ)

Claim: none beyond exploratory toy.  Do not mix with Paper A Steps A–D.

Usage:
  python test_logistic_forcing_min.py
  python test_logistic_forcing_min.py --quick
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from _common import (  # noqa: E402
    K_DESIGN,
    first_primes,
    gap_weights,
    random_gap_weights,
    uniform_weights,
)
from _common.io_report import REPORTS_DIR, ensure_report_dirs  # noqa: E402

FLOOR = 0.05
SEED = 137
N_SHUFFLE = 5
EPS_FORCE = 0.02  # small drive so map stays in [0,1] mostly
R_LOGISTIC = 3.7  # chaotic baseline
K_FIXED = K_DESIGN  # -0.5 only


def S1_budget(w: np.ndarray, primes: np.ndarray) -> float:
    return float(np.sum(np.abs(w) * primes ** (-0.5)))


def S1_normalize(w: np.ndarray, s1_ref: float, primes: np.ndarray) -> np.ndarray:
    b = S1_budget(w, primes)
    if b <= 1e-15:
        return np.asarray(w, dtype=float)
    return np.asarray(w, dtype=float) * (s1_ref / b)


def L2_normalize(w: np.ndarray, l2_ref: float) -> np.ndarray:
    n = float(np.linalg.norm(w))
    if n <= 1e-15:
        return np.asarray(w, dtype=float)
    return np.asarray(w, dtype=float) * (l2_ref / n)


def make_weights(
    scheme: str,
    primes: np.ndarray,
    k: float,
    *,
    seed: int,
    s1_ref: float | None,
    l2_ref: float | None = None,
) -> np.ndarray:
    if scheme == "gap":
        w = gap_weights(primes, k, w_floor=FLOOR)
    elif scheme == "uniform":
        w = uniform_weights(primes)
    elif scheme == "shuffle":
        w = random_gap_weights(
            primes, k, seed=seed, w_floor=FLOOR, mode="shuffle"
        )
    else:
        raise ValueError(scheme)
    if s1_ref is not None:
        w = S1_normalize(w, s1_ref, primes)
    elif l2_ref is not None:
        w = L2_normalize(w, l2_ref)
    return w


def forcing_series(
    w: np.ndarray,
    primes: np.ndarray,
    n_steps: int,
    *,
    seed: int,
) -> np.ndarray:
    """F_n = Σ w_p sin(ω_p n + φ_p),  ω_p = ln p."""
    rng = np.random.default_rng(seed)
    omega = np.log(primes.astype(float))
    phase = rng.uniform(0.0, 2.0 * np.pi, size=omega.size)
    n = np.arange(n_steps, dtype=float)
    # (n_steps, n_p)
    F = np.sin(n[:, None] * omega[None, :] + phase[None, :]) @ w
    return F.astype(float)


def run_logistic(
    w: np.ndarray,
    primes: np.ndarray,
    *,
    n_transient: int,
    n_record: int,
    seed: int,
    r: float = R_LOGISTIC,
    eps: float = EPS_FORCE,
) -> dict:
    n_tot = n_transient + n_record
    F = forcing_series(w, primes, n_tot, seed=seed)
    rng = np.random.default_rng(seed + 1)
    x = float(rng.uniform(0.1, 0.9))
    traj = np.empty(n_record, dtype=float)
    for t in range(n_tot):
        x = r * x * (1.0 - x) + eps * F[t]
        # soft clip to keep orbit finite
        if x < 0.0 or x > 1.0:
            x = 0.5 + 0.1 * np.tanh(x - 0.5)
        if t >= n_transient:
            traj[t - n_transient] = x

    # Fourier energy of late trajectory (solution spectrum)
    y = traj - np.mean(traj)
    Y = np.fft.rfft(y)
    power = (Y.real**2 + Y.imag**2).astype(float)
    power[0] = 0.0  # drop DC
    total = float(np.sum(power) + 1e-30)
    p = power / total
    p = p[p > 0]
    H_spec = float(-np.sum(p * np.log(p + 1e-30)))

    # Solution triad proxy on top Fourier bins (NOT canonical R_δ)
    # Use log-frequency of mode indices as ω; amplitudes from power.
    Rd_sol = _fourier_triad_proxy(power, n_modes=20, delta=0.1)

    return {
        "H_spec_sol": H_spec,
        "Rd_sol_proxy": Rd_sol,
        "var_x": float(np.var(traj)),
        "mean_x": float(np.mean(traj)),
        "power_l2": float(np.sqrt(total)),
        "mean_w": float(np.mean(w)),
        "S1_w": S1_budget(w, primes),
        "L2_w": float(np.linalg.norm(w)),
    }


def _fourier_triad_proxy(
    power: np.ndarray, *, n_modes: int = 20, delta: float = 0.1
) -> float:
    """
    Near-resonant triad proxy on solution Fourier modes.
    NOT spectral_audit_skeleton.R_delta_triad; not Steps A–D scale.
    """
    flat = np.asarray(power, dtype=float).ravel()
    if flat.size < n_modes + 2:
        return float("nan")
    # skip DC index 0
    idx_all = np.arange(1, flat.size)
    vals = flat[1:]
    if vals.size < n_modes:
        n_modes = int(vals.size)
    top_local = np.argpartition(vals, -n_modes)[-n_modes:]
    top = idx_all[top_local]
    top = top[np.argsort(flat[top])[::-1]]
    omega = np.log(top.astype(float))  # log mode index
    a = flat[top].astype(float)
    a = a / (np.sum(a) + 1e-30)
    order = np.argsort(omega)
    omega = omega[order]
    a = a[order]
    E = float(np.sum(a * a) + 1e-30)
    n = omega.size
    ii, jj = np.triu_indices(n)
    targets = omega[ii] + omega[jj]
    amp_ij = np.abs(a[ii] * a[jj])
    pos = np.searchsorted(omega, targets)
    i0 = np.clip(pos - 1, 0, n - 1)
    i1 = np.clip(pos, 0, n - 1)
    d0 = np.abs(omega[i0] - targets)
    d1 = np.abs(omega[i1] - targets)
    use1 = d1 < d0
    best = np.where(use1, i1, i0)
    best_d = np.where(use1, d1, d0)
    tol = float(delta) + 1e-15
    hit = best_d <= tol
    if not np.any(hit):
        return 0.0
    Wd = np.exp(-((best_d[hit] / tol) ** 2))
    triad = float(np.sum(Wd * amp_ij[hit] * np.abs(a[best[hit]])))
    return float(triad / (E**1.5))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()

    if args.quick:
        n_primes, n_trans, n_rec, n_shuf = 16, 400, 800, 3
    else:
        n_primes, n_trans, n_rec, n_shuf = 30, 1500, 3000, N_SHUFFLE

    primes = first_primes(n_primes)
    w_ref = gap_weights(primes, K_FIXED, w_floor=FLOOR)
    s1_ref = S1_budget(w_ref, primes)
    l2_ref = float(np.linalg.norm(w_ref))

    ensure_report_dirs()
    rows: list[dict] = []

    print("=" * 72)
    print("Logistic + log-frequency forcing (MINIMUM protocol)")
    print(f"  k={K_FIXED} only | gap/uni/shuf | raw vs S1")
    print(f"  N_p={n_primes}  transient={n_trans}  record={n_rec}")
    print(f"  S1_REF={s1_ref:.4f}  L2_ref={l2_ref:.4f}  r={R_LOGISTIC}  ε={EPS_FORCE}")
    print(f"  ω_p = ln p | metric = H_spec of solution Fourier (NOT canonical R_δ)")
    print("  claim: none beyond exploratory toy")
    print("=" * 72)
    print(
        f"{'norm':>5} {'sch':>7} {'H_spec':>8} {'Rd_sol':>8} "
        f"{'var_x':>8} {'mean_w':>7} {'S1(w)':>7} {'L2(w)':>7}"
    )
    print("-" * 72)

    for use_s1 in (False, True):
        tag = "S1" if use_s1 else "raw"
        s1 = s1_ref if use_s1 else None
        # raw: no equalisation (scale free); S1: equalise budget
        for scheme in ("gap", "uniform", "shuffle"):
            if scheme == "shuffle":
                Hs, Rds, vars_, mws, s1s, l2s = [], [], [], [], [], []
                for s in range(n_shuf):
                    w = make_weights(
                        "shuffle", primes, K_FIXED, seed=SEED + 19 * s, s1_ref=s1
                    )
                    m = run_logistic(
                        w, primes, n_transient=n_trans, n_record=n_rec, seed=SEED + s
                    )
                    Hs.append(m["H_spec_sol"])
                    Rds.append(m["Rd_sol_proxy"])
                    vars_.append(m["var_x"])
                    mws.append(m["mean_w"])
                    s1s.append(m["S1_w"])
                    l2s.append(m["L2_w"])
                H = float(np.mean(Hs))
                Rd = float(np.mean(Rds))
                H_std = float(np.std(Hs))
                Rd_std = float(np.std(Rds))
                vx = float(np.mean(vars_))
                mw = float(np.mean(mws))
                s1w = float(np.mean(s1s))
                l2w = float(np.mean(l2s))
            else:
                w = make_weights(
                    scheme, primes, K_FIXED, seed=SEED, s1_ref=s1
                )
                m = run_logistic(
                    w, primes, n_transient=n_trans, n_record=n_rec, seed=SEED
                )
                H = m["H_spec_sol"]
                Rd = m["Rd_sol_proxy"]
                H_std = 0.0
                Rd_std = 0.0
                vx = m["var_x"]
                mw = m["mean_w"]
                s1w = m["S1_w"]
                l2w = m["L2_w"]

            row = {
                "map": "logistic",
                "k": float(K_FIXED),
                "norm": tag,
                "scheme": scheme,
                "H_spec_sol": H,
                "H_spec_sol_std": H_std,
                "Rd_sol_proxy": Rd,
                "Rd_sol_proxy_std": Rd_std,
                "var_x": vx,
                "mean_w": mw,
                "S1_w": s1w,
                "L2_w": l2w,
                "S1_REF": s1_ref,
                "omega": "ln p",
                "forcing": "sum w_p sin(ln(p)*n + phase)",
                "equalisation": "S1 sum|w|p^{-1/2}" if use_s1 else "none (raw)",
                "N_p": n_primes,
                "n_transient": n_trans,
                "n_record": n_rec,
                "r": R_LOGISTIC,
                "eps": EPS_FORCE,
                "claim": "none beyond exploratory toy",
                "note": (
                    "Rd_sol_proxy is solution Fourier triad — "
                    "NOT canonical R_delta_triad / Steps A-D"
                ),
            }
            rows.append(row)
            print(
                f"{tag:>5} {scheme:>7} {H:8.4f} {Rd:8.4f} "
                f"{vx:8.4f} {mw:7.3f} {s1w:7.3f} {l2w:7.3f}"
            )

    # Ordering under S1 (solution H_spec only)
    s1_rows = {r["scheme"]: r for r in rows if r["norm"] == "S1"}
    raw_rows = {r["scheme"]: r for r in rows if r["norm"] == "raw"}
    print("\n=== Design k=-0.5 — solution H_spec ===")
    for tag, by in (("raw", raw_rows), ("S1", s1_rows)):
        g, u, s = by["gap"], by["uniform"], by["shuffle"]
        print(
            f"  {tag}: H_gap={g['H_spec_sol']:.4f}  "
            f"H_uni={u['H_spec_sol']:.4f}  "
            f"H_shuf={s['H_spec_sol']:.4f}  "
            f"| gap<uni? {g['H_spec_sol'] < u['H_spec_sol']}"
        )
        print(
            f"       Rd_sol_proxy gap/uni/shuf = "
            f"{g['Rd_sol_proxy']:.4f} / {u['Rd_sol_proxy']:.4f} / {s['Rd_sol_proxy']:.4f} "
            f"(NOT canonical R_δ)"
        )

    csv_path = REPORTS_DIR / "continuum_logistic_forcing_min.csv"
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nCSV -> {csv_path}")

    note = REPORTS_DIR / "continuum_logistic_forcing_min_note.txt"
    note.write_text(
        "Minimal continuum toy: logistic map + log-frequency prime forcing.\n"
        "Protocol: k=-0.5 only; gap/uni/shuf; raw vs S1 (Σ|w|p^{-1/2}).\n"
        "No fine k-grid. Metric: H_spec of solution Fourier.\n"
        "Rd_sol_proxy is a solution-space triad — NOT canonical R_δ.\n"
        "Claim: none beyond exploratory toy.\n",
        encoding="utf-8",
    )
    print(f"Note -> {note}")
    print("Done.")


if __name__ == "__main__":
    main()
