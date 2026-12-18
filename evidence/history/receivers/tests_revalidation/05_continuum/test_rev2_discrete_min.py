#!/usr/bin/env python3
"""
Discrete REV2-style toy (Mandrebolt / simplified two-mode map).

  u_{n+1} = f(u_n, v_n) + ε Σ_p w_p exp(-i t_n log p)
  v_{n+1} = g(u_n, v_n) + ε Σ_p w_p exp(-i t_n log p)

  t_n = γ_{n mod N_z}   (Riemann zeros as discrete clock)
  w_p = max(1 + k g_p/log p, floor), optional S1 equalisation

Metrics (exploratory only):
  - late |u|,|v| energy  H_eff = mean(|u|^2 + |v|^2)
  - spectral entropy of late trajectory Fourier (solution H_spec)
  - numerical second variation of H_eff under weight ray perturbation
    (Weil-like positivity probe — NOT a proof of Weil positivity)

Protocol:
  - coarse k in {-1, -0.5, 0, 0.5}  (no fine grid claimed)
  - gap / uni / shuf at design k=-0.5, raw + S1
  - second-variation scan on gap scheme (raw and S1)

Claim: none beyond exploratory toy.  Not canonical Dirichlet R_δ / T(s).

Usage:
  python test_rev2_discrete_min.py --quick
  python test_rev2_discrete_min.py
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
    load_zeros,
    random_gap_weights,
    uniform_weights,
)
from _common.io_report import REPORTS_DIR, ensure_report_dirs  # noqa: E402

FLOOR = 0.05
SEED = 137
EPS_FORCE = 0.015
# Simple damped quadratic coupling (stable ball when ε=0, mild)
ALPHA = 0.85
BETA = 0.12


def S1_budget(w: np.ndarray, primes: np.ndarray) -> float:
    return float(np.sum(np.abs(w) * primes ** (-0.5)))


def S1_normalize(w: np.ndarray, s1_ref: float, primes: np.ndarray) -> np.ndarray:
    b = S1_budget(w, primes)
    if b <= 1e-15:
        return np.asarray(w, dtype=float)
    return np.asarray(w, dtype=float) * (s1_ref / b)


def make_weights(
    scheme: str,
    primes: np.ndarray,
    k: float,
    *,
    seed: int,
    s1_ref: float | None,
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
    return w


def f_map(u: complex, v: complex) -> complex:
    """u-branch: contraction + weak coupling."""
    return ALPHA * u + BETA * (u * v) * 0.05 - 0.02 * u * abs(u) ** 2


def g_map(u: complex, v: complex) -> complex:
    """v-branch: conjugate-like coupling."""
    return ALPHA * v + BETA * (np.conj(u) * v) * 0.05 - 0.02 * v * abs(v) ** 2


def run_trajectory(
    w: np.ndarray,
    primes: np.ndarray,
    gammas: np.ndarray,
    *,
    n_transient: int,
    n_record: int,
    seed: int,
    eps: float = EPS_FORCE,
) -> dict:
    """
    Iterate (u,v) with arithmetic forcing at t_n = γ_{n mod}.
    Force is real-imag parts of Σ w_p exp(-i t log p).
    """
    w = np.asarray(w, dtype=float)
    logp = np.log(primes.astype(float))
    Nz = int(gammas.size)
    n_tot = n_transient + n_record
    rng = np.random.default_rng(seed)
    u = complex(rng.normal(0, 0.1), rng.normal(0, 0.1))
    v = complex(rng.normal(0, 0.1), rng.normal(0, 0.1))

    u_rec = np.empty(n_record, dtype=np.complex128)
    v_rec = np.empty(n_record, dtype=np.complex128)

    for n in range(n_tot):
        t = float(gammas[n % Nz])
        # Σ w_p e^{-i t log p}
        phases = np.exp(-1j * t * logp)
        force = complex(np.dot(w, phases))  # complex scalar
        # mild 1/sqrt scale already optional; keep raw sum * eps
        F = eps * force
        u_new = f_map(u, v) + F
        v_new = g_map(u, v) + 0.5 * (F + np.conj(F))
        u, v = u_new, v_new
        # soft clip blow-up
        if abs(u) > 5.0:
            u *= 5.0 / abs(u)
        if abs(v) > 5.0:
            v *= 5.0 / abs(v)
        if n >= n_transient:
            j = n - n_transient
            u_rec[j] = u
            v_rec[j] = v

    Eu = np.abs(u_rec) ** 2
    Ev = np.abs(v_rec) ** 2
    H_eff = float(np.mean(Eu + Ev))
    # stability proxy: late growth of energy
    mid = n_record // 2
    H_early = float(np.mean(Eu[:mid] + Ev[:mid]))
    H_late = float(np.mean(Eu[mid:] + Ev[mid:]))
    growth = H_late / (H_early + 1e-30)

    # solution Fourier H_spec on Re(u)
    y = np.real(u_rec) - np.mean(np.real(u_rec))
    Y = np.fft.rfft(y)
    power = (Y.real**2 + Y.imag**2).astype(float)
    power[0] = 0.0
    tot = float(np.sum(power) + 1e-30)
    p = power / tot
    p = p[p > 0]
    H_spec = float(-np.sum(p * np.log(p + 1e-30)))

    return {
        "H_eff": H_eff,
        "H_early": H_early,
        "H_late": H_late,
        "growth": growth,
        "H_spec_sol": H_spec,
        "mean_abs_u": float(np.mean(np.abs(u_rec))),
        "mean_abs_v": float(np.mean(np.abs(v_rec))),
        "mean_w": float(np.mean(w)),
        "S1_w": S1_budget(w, primes),
    }


def second_variation_H_eff(
    w0: np.ndarray,
    primes: np.ndarray,
    gammas: np.ndarray,
    *,
    n_transient: int,
    n_record: int,
    seed: int,
    eps_w: float = 0.05,
    n_dirs: int = 4,
) -> dict:
    """
    Numerical second variation of H_eff along random weight directions:
      δ²H ≈ [H(w+εh) - 2H(w) + H(w-εh)] / ε²
    with ||h||_2 = 1, mean-zero (shape perturbation).
    Report fraction of directions with δ²H > 0 (positivity window proxy).
    """
    rng = np.random.default_rng(seed + 99)
    w0 = np.asarray(w0, dtype=float)
    base = run_trajectory(
        w0, primes, gammas,
        n_transient=n_transient, n_record=n_record, seed=seed,
    )["H_eff"]

    d2_list = []
    for d in range(n_dirs):
        h = rng.normal(size=w0.size)
        h = h - np.mean(h)
        nrm = float(np.linalg.norm(h))
        if nrm < 1e-15:
            continue
        h = h / nrm
        wp = np.maximum(w0 + eps_w * h, FLOOR * 0.5)
        wm = np.maximum(w0 - eps_w * h, FLOOR * 0.5)
        Hp = run_trajectory(
            wp, primes, gammas,
            n_transient=n_transient, n_record=n_record, seed=seed,
        )["H_eff"]
        Hm = run_trajectory(
            wm, primes, gammas,
            n_transient=n_transient, n_record=n_record, seed=seed,
        )["H_eff"]
        d2 = (Hp - 2.0 * base + Hm) / (eps_w**2)
        d2_list.append(float(d2))

    d2_arr = np.asarray(d2_list, dtype=float)
    return {
        "H_eff": base,
        "d2H_mean": float(np.mean(d2_arr)),
        "d2H_std": float(np.std(d2_arr)),
        "d2H_frac_pos": float(np.mean(d2_arr > 0)),
        "d2H_min": float(np.min(d2_arr)),
        "d2H_max": float(np.max(d2_arr)),
        "n_dirs": int(d2_arr.size),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()

    if args.quick:
        n_primes, n_zeros = 12, 20
        n_trans, n_rec = 200, 400
        n_shuf, n_dirs = 3, 3
        k_grid = [-1.0, -0.5, 0.0, 0.5]
    else:
        n_primes, n_zeros = 24, 40
        n_trans, n_rec = 800, 1200
        n_shuf, n_dirs = 5, 6
        k_grid = [-1.0, -0.5, 0.0, 0.5]

    primes = first_primes(n_primes)
    gammas = load_zeros(n_zeros)
    w_ref = gap_weights(primes, K_DESIGN, w_floor=FLOOR)
    s1_ref = S1_budget(w_ref, primes)

    ensure_report_dirs()
    rows_ksweep: list[dict] = []
    rows_design: list[dict] = []
    rows_d2: list[dict] = []

    print("=" * 72)
    print("Discrete REV2-style toy (u,v) + log-freq forcing, t_n = γ_n")
    print(f"  N_p={n_primes}  N_z={n_zeros}  S1_REF={s1_ref:.4f}  ε={EPS_FORCE}")
    print(f"  claim: exploratory only; not Dirichlet R_δ / Weil identity")
    print("=" * 72)

    # ---- Coarse k-sweep (gap, raw + S1) ----
    print("\n--- Coarse k-sweep (gap) ---")
    print(
        f"{'k':>7} {'norm':>5} {'H_eff':>9} {'growth':>8} "
        f"{'H_spec':>8} {'mean_w':>7} {'S1(w)':>7}"
    )
    print("-" * 60)
    for k in k_grid:
        for use_s1 in (False, True):
            tag = "S1" if use_s1 else "raw"
            s1 = s1_ref if use_s1 else None
            w = make_weights("gap", primes, k, seed=SEED, s1_ref=s1)
            m = run_trajectory(
                w, primes, gammas,
                n_transient=n_trans, n_record=n_rec, seed=SEED,
            )
            row = {
                "block": "ksweep_gap",
                "k": float(k),
                "norm": tag,
                "scheme": "gap",
                **{kk: m[kk] for kk in (
                    "H_eff", "growth", "H_spec_sol", "mean_w", "S1_w",
                    "mean_abs_u", "mean_abs_v",
                )},
                "claim": "none beyond exploratory toy",
            }
            rows_ksweep.append(row)
            print(
                f"{k:7.2f} {tag:>5} {m['H_eff']:9.4f} {m['growth']:8.3f} "
                f"{m['H_spec_sol']:8.3f} {m['mean_w']:7.3f} {m['S1_w']:7.3f}"
            )

    # ---- Design k=-0.5: gap / uni / shuf, raw + S1 ----
    print("\n--- Design k=-0.5 schemes ---")
    print(
        f"{'norm':>5} {'sch':>7} {'H_eff':>9} {'growth':>8} {'H_spec':>8} {'S1(w)':>7}"
    )
    print("-" * 55)
    for use_s1 in (False, True):
        tag = "S1" if use_s1 else "raw"
        s1 = s1_ref if use_s1 else None
        for scheme in ("gap", "uniform", "shuffle"):
            if scheme == "shuffle":
                He, gr, Hs = [], [], []
                for s in range(n_shuf):
                    w = make_weights(
                        "shuffle", primes, K_DESIGN, seed=SEED + 11 * s, s1_ref=s1
                    )
                    m = run_trajectory(
                        w, primes, gammas,
                        n_transient=n_trans, n_record=n_rec, seed=SEED + s,
                    )
                    He.append(m["H_eff"])
                    gr.append(m["growth"])
                    Hs.append(m["H_spec_sol"])
                H_eff = float(np.mean(He))
                growth = float(np.mean(gr))
                H_spec = float(np.mean(Hs))
                s1w = s1_ref if use_s1 else float("nan")
                mw = float("nan")
            else:
                w = make_weights(
                    scheme, primes, K_DESIGN, seed=SEED, s1_ref=s1
                )
                m = run_trajectory(
                    w, primes, gammas,
                    n_transient=n_trans, n_record=n_rec, seed=SEED,
                )
                H_eff, growth, H_spec = m["H_eff"], m["growth"], m["H_spec_sol"]
                s1w, mw = m["S1_w"], m["mean_w"]
            row = {
                "block": "design_schemes",
                "k": float(K_DESIGN),
                "norm": tag,
                "scheme": scheme,
                "H_eff": H_eff,
                "growth": growth,
                "H_spec_sol": H_spec,
                "mean_w": mw if scheme != "shuffle" else float("nan"),
                "S1_w": s1w if scheme != "shuffle" else (
                    s1_ref if use_s1 else float("nan")
                ),
                "claim": "none beyond exploratory toy",
            }
            rows_design.append(row)
            print(
                f"{tag:>5} {scheme:>7} {H_eff:9.4f} {growth:8.3f} "
                f"{H_spec:8.3f} {row['S1_w'] if np.isfinite(row['S1_w']) else float('nan'):7.3f}"
            )

    # ---- Second variation (Weil-like positivity probe) ----
    print("\n--- Second variation of H_eff (gap weights) ---")
    print(
        f"{'k':>7} {'norm':>5} {'H_eff':>9} {'d2H_mean':>10} "
        f"{'frac>0':>7} {'d2_min':>9} {'d2_max':>9}"
    )
    print("-" * 70)
    for k in k_grid:
        for use_s1 in (False, True):
            tag = "S1" if use_s1 else "raw"
            s1 = s1_ref if use_s1 else None
            w = make_weights("gap", primes, k, seed=SEED, s1_ref=s1)
            d2 = second_variation_H_eff(
                w, primes, gammas,
                n_transient=n_trans, n_record=n_rec, seed=SEED,
                n_dirs=n_dirs,
            )
            row = {
                "block": "second_var",
                "k": float(k),
                "norm": tag,
                "scheme": "gap",
                **d2,
                "claim": "numerical Hessian probe only; not Weil positivity theorem",
            }
            rows_d2.append(row)
            print(
                f"{k:7.2f} {tag:>5} {d2['H_eff']:9.4f} {d2['d2H_mean']:10.3f} "
                f"{d2['d2H_frac_pos']:7.2f} {d2['d2H_min']:9.3f} {d2['d2H_max']:9.3f}"
            )

    # Write CSVs
    all_rows = rows_ksweep + rows_design + [
        {**r, "growth": float("nan"), "H_spec_sol": float("nan"),
         "mean_w": float("nan"), "S1_w": float("nan"),
         "mean_abs_u": float("nan"), "mean_abs_v": float("nan")}
        for r in rows_d2
    ]
    # cleaner: separate files
    def write_csv(path: Path, data: list[dict]) -> None:
        if not data:
            return
        # union keys
        keys: list[str] = []
        for r in data:
            for k in r:
                if k not in keys:
                    keys.append(k)
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
            w.writeheader()
            w.writerows(data)
        print(f"CSV -> {path}")

    write_csv(REPORTS_DIR / "rev2_discrete_ksweep.csv", rows_ksweep)
    write_csv(REPORTS_DIR / "rev2_discrete_design.csv", rows_design)
    write_csv(REPORTS_DIR / "rev2_discrete_second_var.csv", rows_d2)

    # Summary reading
    print("\n=== Closed reading (toy) ===")
    s1_des = {r["scheme"]: r for r in rows_design if r["norm"] == "S1"}
    raw_des = {r["scheme"]: r for r in rows_design if r["norm"] == "raw"}
    for tag, by in (("raw", raw_des), ("S1", s1_des)):
        print(
            f"  design {tag}: H_eff gap/uni/shuf = "
            f"{by['gap']['H_eff']:.4f} / {by['uniform']['H_eff']:.4f} / "
            f"{by['shuffle']['H_eff']:.4f}"
        )
    # positivity windows: frac_pos under S1
    s1_d2 = [r for r in rows_d2 if r["norm"] == "S1"]
    if s1_d2:
        best = max(s1_d2, key=lambda r: r["d2H_frac_pos"])
        print(
            f"  S1 second-var: best frac_pos={best['d2H_frac_pos']:.2f} "
            f"at k={best['k']:+.2f} (mean d2H={best['d2H_mean']:.3f})"
        )
        print(
            "  → numerical Hessian probe only; not a Weil positivity theorem."
        )

    note = REPORTS_DIR / "rev2_discrete_min_note.txt"
    note.write_text(
        "Discrete REV2-style toy: (u,v) map + Σ w_p exp(-i γ_n log p).\n"
        "t_n = successive Riemann zeros. Coarse k only; design schemes;\n"
        "second variation of H_eff = numerical positivity probe.\n"
        "NOT canonical Dirichlet R_δ / T(s) / Weil identity.\n"
        "Claim: exploratory toy; core remains Dirichlet audit + controls.\n",
        encoding="utf-8",
    )
    print(f"Note -> {note}")
    print("Done.")


if __name__ == "__main__":
    main()
