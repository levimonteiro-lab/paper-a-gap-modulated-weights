#!/usr/bin/env python3
"""
Thomson drives — LEGACY vs BAND-MATCHED, side by side.

Purpose (ZERO_USAGE_AUDIT_2026-08-08, Achado 1): decide whether the locked
Thomson claim "Zeros = HOT" is arithmetic or a normalisation artifact.

LEGACY arm  (reproduces run_thomson_three_drives.py exactly):
    omega_z = raw gamma in [14.1, 43.3]   vs   omega_p = ln p in [0.69, 3.37]
    budget  = sum |amp| / exp(clip(omega, 0, 25)/2)
  -> 13.6x band mismatch; clip saturates 6/8 zeros and never a prime.

CORRECTED arm (master notes, sec:three-ops + sec:limits):
    omega_z = gamma AFFINELY MAPPED into the {ln p} band
    budget  = C2 of the paper:  S1 = sum |a_j| * exp(omega_j / 2)  ... see note
    plus a MANDATORY band-matched random control of equal cardinality.

Budget note: on the prime channel a_j = w_p p^{-1/2} and omega_j = ln p, so
sum |a_j| e^{omega_j/2} = sum |w_p| p^{-1/2} p^{... }  -- we instead equalise the
physically meaningful quantity for a sinusoidal drive, total injected power
sum a_j^2, and report sum |a_j| as well. Both are band-independent, which is the
property the legacy exp(omega/2) budget lacked.

Dynamics are copied verbatim from run_thomson_three_drives.py so that any
difference in outcome comes from the drive construction alone.
"""
from __future__ import annotations

import csv
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from zeros_catalog import (  # noqa: E402
    as_ordinates, as_band_grid, band_of, random_band_control, catalog_info,
)

OUT = HERE / "thomson_bandmatched_out"
OUT.mkdir(parents=True, exist_ok=True)

# ---- parameters: identical to run_thomson_three_drives.py -------------------
N = 8
T_MAX = 40.0
DT = 0.025
WALL = 6.0
COULOMB = 0.25
SOFT = 1e-3
B_FIELD = 1.0
DRAG = 0.10
F_AMP = 0.10
K_GAP = -0.5
FLOOR = 0.05
SEED = 42
N_CONTROL_SEEDS = 10

PRIMES = np.array([2.0, 3, 5, 7, 11, 13, 17, 19, 23, 29], dtype=float)
N_Z = 8


# ---- weights (C1) -----------------------------------------------------------
def gaps_preceding(primes):
    g = np.empty_like(primes)
    g[0] = 1.0
    g[1:] = primes[1:] - primes[:-1]
    return g


def gap_weights(primes, k=K_GAP, floor=FLOOR):
    return np.maximum(1.0 + k * (gaps_preceding(primes) / np.log(primes)), floor)


def von_mangoldt_terms(n_max=30.0):
    pr = PRIMES[PRIMES <= n_max]
    wmap = {int(p): float(w) for p, w in zip(pr, gap_weights(pr))}
    ns, lams, ws = [], [], []
    for p in pr:
        pk = float(p)
        while pk <= n_max:
            ns.append(pk); lams.append(np.log(p)); ws.append(wmap[int(p)])
            pk *= p
    return np.array(ns), np.array(lams), np.array(ws)


# ---- drive construction: the two arms ---------------------------------------
def s1_equalize_legacy(amp, omega, ref):
    scale = np.exp(np.clip(omega, 0.0, 25.0) / 2.0)
    b = float(np.sum(np.abs(amp) / scale))
    return amp if b < 1e-15 else amp * (ref / b)


def build_drives_legacy():
    w_d = gap_weights(PRIMES); om_d = np.log(PRIMES); a_d = w_d / np.sqrt(PRIMES)
    n_vm, lam, w_vm = von_mangoldt_terms(); om_vm = np.log(n_vm)
    a_vm = (w_vm * lam) / np.sqrt(n_vm)
    om_z = as_ordinates(N_Z)                       # RAW gamma  <-- the defect
    a_z = 1.0 / (1.0 + 0.05 * om_z)
    ref = float(np.sum(np.abs(a_d) / np.exp(om_d / 2.0)))
    return {
        "dirichlet":     (om_d,  s1_equalize_legacy(a_d,  om_d,  ref)),
        "von_mangoldt":  (om_vm, s1_equalize_legacy(a_vm, om_vm, ref)),
        "riemann_zeros": (om_z,  s1_equalize_legacy(a_z,  om_z,  ref)),
    }


def equalize_power(amp, ref_power):
    """Band-independent budget: equal total injected power sum a^2."""
    p = float(np.sum(np.asarray(amp, dtype=float) ** 2))
    return np.asarray(amp, float) * (np.sqrt(ref_power / p) if p > 1e-300 else 1.0)


def build_drives_corrected(control_seed=0):
    w_d = gap_weights(PRIMES); om_d = np.log(PRIMES); a_d = w_d / np.sqrt(PRIMES)
    band = band_of(om_d)
    ref_power = float(np.sum(a_d ** 2))

    n_vm, lam, w_vm = von_mangoldt_terms(); om_vm = np.log(n_vm)
    a_vm = (w_vm * lam) / np.sqrt(n_vm)

    om_z = as_band_grid(N_Z, band)                 # gamma MAPPED into {ln p}
    a_z = np.ones(N_Z)                             # flat: no ad-hoc 1/(1+0.05g)
    om_r = random_band_control(N_Z, band, seed=control_seed)
    a_r = np.ones(N_Z)

    return {
        "dirichlet":     (om_d,  equalize_power(a_d,  ref_power)),
        "von_mangoldt":  (om_vm, equalize_power(a_vm, ref_power)),
        "riemann_zeros": (om_z,  equalize_power(a_z,  ref_power)),
        "random_band":   (om_r,  equalize_power(a_r,  ref_power)),
    }


# ---- dynamics: verbatim from run_thomson_three_drives.py --------------------
def coulomb_acc(pos):
    n = pos.shape[0]; acc = np.zeros_like(pos)
    for i in range(n):
        for j in range(i + 1, n):
            d = pos[i] - pos[j]; r2 = np.dot(d, d) + SOFT
            inv = COULOMB / (r2 * np.sqrt(r2))
            acc[i] += inv * d; acc[j] -= inv * d
    return acc


def lorentz_acc(vel):
    return np.stack([vel[:, 1] * B_FIELD, -vel[:, 0] * B_FIELD], axis=1)


def arith_force(t, pos, omega, amp, phases):
    com = pos.mean(axis=0); rel = pos - com
    r = np.linalg.norm(rel, axis=1, keepdims=True) + 1e-8
    radial = rel / r
    tang = np.stack([-rel[:, 1], rel[:, 0]], axis=1)
    tang /= np.linalg.norm(tang, axis=1, keepdims=True) + 1e-8
    s = sum(a * np.sin(w * t + ph) for w, a, ph in zip(omega, amp, phases))
    mod = 1.0 + 0.12 * np.tanh((r[:, 0] - r.mean()) / (r.std() + 1e-6))
    return F_AMP * s * (0.65 * radial + 0.35 * tang) * mod[:, None]


def simulate(omega, amp, seed=SEED):
    rng = np.random.default_rng(seed)
    phases = rng.uniform(0.0, 2.0 * np.pi, size=len(omega))
    ang = np.linspace(0.0, 2.0 * np.pi, N, endpoint=False)
    pos = np.stack([np.cos(ang), np.sin(ang)], axis=1) * 1.5
    vel = np.zeros_like(pos)
    n_steps = int(T_MAX / DT)
    ke = np.zeros(n_steps); rmax = np.zeros(n_steps)
    status = "STABLE"
    for step in range(n_steps):
        t = step * DT
        acc = coulomb_acc(pos) + lorentz_acc(vel) + arith_force(t, pos, omega, amp, phases) - DRAG * vel
        vel += acc * DT; pos += vel * DT
        r = np.linalg.norm(pos, axis=1)
        out = r > WALL
        if out.any():
            pos[out] *= (WALL / r[out])[:, None]
            vel[out] *= -0.5
        ke[step] = 0.5 * np.sum(vel ** 2)
        rmax[step] = r.max()
        if not np.isfinite(ke[step]) or ke[step] > 1e6:
            status = "BLOW_KE"
            ke[step:] = ke[step]; rmax[step:] = rmax[step]
            break
    late = slice(int(0.75 * n_steps), None)
    return dict(status=status, KE_late=float(np.mean(ke[late])),
                KE_max=float(np.max(ke)), KE_final=float(ke[-1]),
                rmax_late=float(np.mean(rmax[late])))


def drive_stats(omega, amp):
    return dict(n_modes=len(omega),
                band_lo=float(np.min(omega)), band_hi=float(np.max(omega)),
                sum_a2=float(np.sum(amp ** 2)), max_abs_a=float(np.max(np.abs(amp))),
                sum_a_omega2=float(np.sum((amp * omega) ** 2)))


def main():
    rows = []
    print("=" * 78)
    print("LEGACY ARM — raw gamma + exp(clip(omega,0,25)/2) budget")
    print("=" * 78)
    print(f"{'drive':16s} {'band':>18s} {'sum a^2':>12s} {'max|a|':>10s} {'KE_late':>12s}  status")
    for name, (om, a) in build_drives_legacy().items():
        st = drive_stats(om, a); r = simulate(om, a)
        print(f"{name:16s} [{st['band_lo']:6.3f},{st['band_hi']:7.3f}] "
              f"{st['sum_a2']:12.4e} {st['max_abs_a']:10.3e} {r['KE_late']:12.4e}  {r['status']}")
        rows.append(dict(arm="legacy", drive=name, seed=SEED, **st, **r))

    print()
    print("=" * 78)
    print("CORRECTED ARM — gamma mapped into {ln p} band + equal injected power")
    print("=" * 78)
    print(f"{'drive':16s} {'band':>18s} {'sum a^2':>12s} {'max|a|':>10s} {'KE_late':>12s}  status")
    d0 = build_drives_corrected(control_seed=0)
    for name, (om, a) in d0.items():
        if name == "random_band":
            continue
        st = drive_stats(om, a); r = simulate(om, a)
        print(f"{name:16s} [{st['band_lo']:6.3f},{st['band_hi']:7.3f}] "
              f"{st['sum_a2']:12.4e} {st['max_abs_a']:10.3e} {r['KE_late']:12.4e}  {r['status']}")
        rows.append(dict(arm="corrected", drive=name, seed=SEED, **st, **r))

    print()
    print(f"random band-matched control, {N_CONTROL_SEEDS} seeds (mandatory per notes sec:limits):")
    ctl = []
    for s in range(N_CONTROL_SEEDS):
        om, a = build_drives_corrected(control_seed=s)["random_band"]
        st = drive_stats(om, a); r = simulate(om, a)
        ctl.append(r["KE_late"])
        rows.append(dict(arm="corrected", drive="random_band", seed=s, **st, **r))
    ctl = np.array(ctl)
    z_ke = [r for r in rows if r["arm"] == "corrected" and r["drive"] == "riemann_zeros"][0]["KE_late"]
    p_ke = [r for r in rows if r["arm"] == "corrected" and r["drive"] == "dirichlet"][0]["KE_late"]
    print(f"  KE_late random : median {np.median(ctl):.4e}  "
          f"[{ctl.min():.4e}, {ctl.max():.4e}]")
    print(f"  KE_late zeros  : {z_ke:.4e}   -> percentile vs control: "
          f"{100*np.mean(ctl < z_ke):.0f}%")
    print(f"  KE_late primes : {p_ke:.4e}   -> percentile vs control: "
          f"{100*np.mean(ctl < p_ke):.0f}%")

    with open(OUT / "thomson_bandmatched.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    meta = dict(script="run_thomson_drives_bandmatched.py",
                run_utc=datetime.now(timezone.utc).isoformat(),
                audit_ref="ZERO_USAGE_AUDIT_2026-08-08.md (Achado 1)",
                params=dict(N=N, T_MAX=T_MAX, DT=DT, F_AMP=F_AMP, K_GAP=K_GAP,
                            FLOOR=FLOOR, SEED=SEED, N_Z=N_Z,
                            n_control_seeds=N_CONTROL_SEEDS),
                zeros=catalog_info(), numpy=np.__version__)
    (OUT / "thomson_bandmatched_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
