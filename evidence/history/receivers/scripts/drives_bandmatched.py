#!/usr/bin/env python3
"""
Band-matched arithmetic drives + vectorised Thomson dynamics. SHARED MODULE.

Replaces the per-script `s1_equalize` / hardcoded ZEROS pattern that produced
the Achado-1 artifact (ZERO_USAGE_AUDIT_2026-08-08.md).

What was wrong
--------------
    omega_z = raw gamma in [14.1, 43.3]  vs  omega_p = ln p in [0.69, 3.37]
    budget  = sum |a| / exp(clip(omega, 0, 25) / 2)

`exp(omega/2)` is not a budget: it grows with the band, so a higher-frequency
channel is rewarded with a larger amplitude. The clip at 25 saturated 6 of 8
zeros and no prime. Net effect: the zero channel injected 7e6x more power under
the same nominal F.

What this module enforces (lock rules Z1-Z3)
--------------------------------------------
    Z1  gamma's role is named: as_band_grid() for frequency, never raw here.
    Z2  band-matched + band-independent budget (equal injected power sum a^2).
    Z3  a random band-matched control of equal cardinality is always available.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from zeros_catalog import as_band_grid, band_of, random_band_control  # noqa: E402

# ---- canonical constants (C1) ----------------------------------------------
FLOOR = 0.05
K_DESIGN = -0.5
PRIMES_DEFAULT = np.array([2.0, 3, 5, 7, 11, 13, 17, 19, 23, 29])


def gaps_preceding(primes: np.ndarray) -> np.ndarray:
    """C1: g_2 = 1, g_{p_n} = p_n - p_{n-1}."""
    g = np.empty_like(primes)
    g[0] = 1.0
    g[1:] = primes[1:] - primes[:-1]
    return g


def gap_weights(primes: np.ndarray, k: float = K_DESIGN, floor: float = FLOOR) -> np.ndarray:
    return np.maximum(1.0 + k * (gaps_preceding(primes) / np.log(primes)), floor)


def floor_fraction(w: np.ndarray, floor: float = FLOOR) -> float:
    return float(np.mean(w <= floor + 1e-13))


def von_mangoldt_terms(primes: np.ndarray, n_max: float, k: float = K_DESIGN):
    pr = primes[primes <= n_max]
    wmap = {int(p): float(w) for p, w in zip(pr, gap_weights(pr, k))}
    ns, lams, ws = [], [], []
    for p in pr:
        pk = float(p)
        while pk <= n_max:
            ns.append(pk); lams.append(np.log(p)); ws.append(wmap[int(p)])
            pk *= p
    return np.array(ns), np.array(lams), np.array(ws)


# ---- budget (Z2) ------------------------------------------------------------
def equalize_power(amp: np.ndarray, ref_power: float) -> np.ndarray:
    """Band-independent budget: equal total injected power sum a^2.

    For a sinusoidal drive sum a_j sin(omega_j t + phi_j) the mean square is
    (1/2) sum a_j^2 regardless of the omega_j, so this is the natural
    band-independent normalisation. Unlike exp(omega/2) it cannot be gamed by
    moving a channel to a higher band.
    """
    a = np.asarray(amp, dtype=float)
    p = float(np.sum(a ** 2))
    return a * (np.sqrt(ref_power / p) if p > 1e-300 else 1.0)


def build_drives(primes: np.ndarray = PRIMES_DEFAULT, n_z: int = 8,
                 k: float = K_DESIGN, control_seed: int = 0,
                 include_control: bool = True) -> dict:
    """The four channels, all on the {ln p} band under equal injected power."""
    w_d = gap_weights(primes, k)
    om_d = np.log(primes)
    a_d = w_d / np.sqrt(primes)
    band = band_of(om_d)
    ref_power = float(np.sum(a_d ** 2))

    n_vm, lam, w_vm = von_mangoldt_terms(primes, float(primes.max()), k)
    om_vm = np.log(n_vm)
    a_vm = (w_vm * lam) / np.sqrt(n_vm)

    om_z = as_band_grid(n_z, band)          # Z1: mapped, never raw
    a_z = np.ones(n_z)

    out = {
        "dirichlet":     (om_d,  equalize_power(a_d,  ref_power)),
        "von_mangoldt":  (om_vm, equalize_power(a_vm, ref_power)),
        "riemann_zeros": (om_z,  equalize_power(a_z,  ref_power)),
    }
    if include_control:                      # Z3
        om_r = random_band_control(n_z, band, seed=control_seed)
        out["random_band"] = (om_r, equalize_power(np.ones(n_z), ref_power))
    return out


def drive_stats(omega: np.ndarray, amp: np.ndarray) -> dict:
    return dict(n_modes=int(len(omega)),
                band_lo=float(np.min(omega)), band_hi=float(np.max(omega)),
                sum_a2=float(np.sum(amp ** 2)), max_abs_a=float(np.max(np.abs(amp))))


# ---- vectorised Thomson dynamics -------------------------------------------
class ThomsonConfig:
    def __init__(self, N=8, T_MAX=40.0, DT=0.025, WALL=6.0, COULOMB=0.25,
                 SOFT=1e-3, B_FIELD=1.0, DRAG=0.10, F_AMP=0.10,
                 KE_BLOW=1e6, WALL_FRAC=0.25):   # 0.25 = criterio estabelecido
                 # (run_thomson_stability_scan.FRAC_LEAK_BLOW). O default 0.95
                 # usado em 2026-08-08 era ~4x estrito e escondeu BLOW_WALL.
        self.__dict__.update(locals()); del self.self


def _coulomb_acc(pos, coulomb, soft):
    """Vectorised pairwise repulsion (was an O(N^2) python double loop)."""
    d = pos[:, None, :] - pos[None, :, :]
    r2 = np.einsum("ijk,ijk->ij", d, d) + soft
    inv = coulomb / (r2 * np.sqrt(r2))
    np.fill_diagonal(inv, 0.0)
    return np.einsum("ij,ijk->ik", inv, d)


def simulate(omega, amp, cfg: ThomsonConfig, seed: int = 42) -> dict:
    """Same physics as run_thomson_three_drives.simulate, vectorised.

    Status:
      BLOW_KE   kinetic runaway
      BLOW_WALL packing at the wall (>= WALL_FRAC of particles pinned, averaged
                over the last quarter). WALL_FRAC=0.25 matches
                run_thomson_stability_scan.FRAC_LEAK_BLOW.
      HOT       late KE >= 10x the drive-free baseline
      STABLE    otherwise
    """
    rng = np.random.default_rng(seed)
    phases = rng.uniform(0.0, 2.0 * np.pi, size=len(omega))
    N = cfg.N
    ang = np.linspace(0.0, 2.0 * np.pi, N, endpoint=False)
    pos = np.stack([np.cos(ang), np.sin(ang)], axis=1) * 1.5
    vel = np.zeros_like(pos)

    n_steps = int(cfg.T_MAX / cfg.DT)
    ke = np.zeros(n_steps); rmax = np.zeros(n_steps); pinned = np.zeros(n_steps)
    status = "STABLE"
    om = np.asarray(omega, float); a = np.asarray(amp, float)

    for step in range(n_steps):
        t = step * cfg.DT
        com = pos.mean(axis=0); rel = pos - com
        r = np.linalg.norm(rel, axis=1, keepdims=True) + 1e-8
        radial = rel / r
        tang = np.stack([-rel[:, 1], rel[:, 0]], axis=1)
        tang /= np.linalg.norm(tang, axis=1, keepdims=True) + 1e-8
        s = float(np.sum(a * np.sin(om * t + phases)))
        mod = 1.0 + 0.12 * np.tanh((r[:, 0] - r.mean()) / (r.std() + 1e-6))
        f_ar = cfg.F_AMP * s * (0.65 * radial + 0.35 * tang) * mod[:, None]

        lor = np.stack([vel[:, 1] * cfg.B_FIELD, -vel[:, 0] * cfg.B_FIELD], axis=1)
        acc = _coulomb_acc(pos, cfg.COULOMB, cfg.SOFT) + lor + f_ar - cfg.DRAG * vel
        vel += acc * cfg.DT
        pos += vel * cfg.DT

        rr = np.linalg.norm(pos, axis=1)
        out = rr > cfg.WALL
        if out.any():
            pos[out] *= (cfg.WALL / rr[out])[:, None]
            vel[out] *= -0.5
        ke[step] = 0.5 * np.sum(vel ** 2)
        rmax[step] = rr.max()
        pinned[step] = np.mean(rr >= 0.98 * cfg.WALL)

        if not np.isfinite(ke[step]) or ke[step] > cfg.KE_BLOW:
            status = "BLOW_KE"
            ke[step:] = ke[step]; rmax[step:] = rmax[step]; pinned[step:] = pinned[step]
            break

    late = slice(int(0.75 * n_steps), None)
    ke_late = float(np.mean(ke[late]))
    pin_late = float(np.mean(pinned[late]))
    if status == "STABLE":
        if pin_late >= cfg.WALL_FRAC:
            status = "BLOW_WALL"
    return dict(status=status, KE_late=ke_late, KE_max=float(np.max(ke)),
                KE_final=float(ke[-1]), rmax_late=float(np.mean(rmax[late])),
                pinned_late=pin_late)


def baseline_ke(cfg: ThomsonConfig, seed: int = 42) -> float:
    """Drive-free late KE, for the HOT threshold."""
    c = ThomsonConfig(**{**cfg.__dict__, "F_AMP": 0.0})
    return simulate(np.array([1.0]), np.array([0.0]), c, seed=seed)["KE_late"]


if __name__ == "__main__":
    import time
    cfg = ThomsonConfig(N=8, T_MAX=40.0)
    d = build_drives()
    print(f"{'drive':16s} {'band':>18s} {'sum a^2':>11s}  {'KE_late':>11s}  status   t(s)")
    for name, (om, a) in d.items():
        t0 = time.time(); r = simulate(om, a, cfg); dt = time.time() - t0
        st = drive_stats(om, a)
        print(f"{name:16s} [{st['band_lo']:6.3f},{st['band_hi']:7.3f}] "
              f"{st['sum_a2']:11.4e}  {r['KE_late']:11.4e}  {r['status']:9s} {dt:.2f}")
    print(f"\nbaseline (F=0): KE_late = {baseline_ke(cfg):.4e}")
