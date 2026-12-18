"""
CAMPAIGN-2D planta P1 — Plasma Onsager (live campaign wrapper).

Provenance: SCRIPT Testado e organizado/ZetaFlow Engine/
            ZetaRadiant_Plasma_Onsager_Engine_V2/ZetaRadiant_Plasma_Onsager_Engine_V2.py

Change for campaign: p^{-0.5} weights replaced by C1 w_n(k) under S1 budget.
Natural frequencies remain p·ln p (plant-declared band).
numpy RK4 — no torch dependency for reproducible smoke/partial runs.
"""
from __future__ import annotations

from typing import Optional

import numpy as np

from common_weights import (
    K_DESIGN,
    W_FLOOR,
    S1_ref_gap,
    arm_weights,
    first_primes,
    m_eff,
)

# Plant defaults from V2
N_IONS = 50
T_MAX = 25.0
DT = 0.01
COULOMB_K = 0.2
LORENTZ_B = 1.5
PLASMA_DRAG = 0.05
WALL_RADIUS = 7.0
WALL_RESTITUTION = 0.5
FORCING_AMP = 0.40
M_PRIMES_P1 = 8  # natural mode set of the plant


def plant_frequencies(primes: np.ndarray) -> np.ndarray:
    """P1 declared map: ω_n = p · ln p."""
    return primes * np.log(primes)


def band_of_primes(primes: np.ndarray) -> tuple[float, float]:
    om = plant_frequencies(primes)
    return float(om.min()), float(om.max())


def force_amp_vector(
    arm: str,
    primes: np.ndarray,
    S1_ref: float,
    seed: int = 0,
    k: float = K_DESIGN,
    floor: float = W_FLOOR,
) -> tuple[np.ndarray, np.ndarray, dict]:
    """Return (amps, omegas, meta) for multi-tone acceleration."""
    w, gaps_u, meta = arm_weights(arm, primes, S1_ref, seed=seed, k=k, floor=floor)
    # a_n = w / sqrt(p); plant multiplies FORCING_AMP * a
    a = w / np.sqrt(primes)
    if arm == "random-band":
        lo, hi = band_of_primes(primes)
        rng = np.random.default_rng(seed + 77_001)
        om = rng.uniform(lo, hi, size=len(primes))
    else:
        om = plant_frequencies(primes)
    info = {
        **meta,
        "norm_F": float(np.linalg.norm(a)),
        "n_cells_hit": int(len(primes)),  # all tones present (time domain)
        "band_lo": float(om.min()),
        "band_hi": float(om.max()),
        "sum_a2": float(np.sum(a ** 2)),
        "m_eff": m_eff(w),
        "amps": a,
        "omegas": om,
        "gaps_used": gaps_u,
    }
    return a, om, info


def plasma_kernel(t, state, mode_flags, phases, amps, omegas, N):
    pos = state[: N * 2].reshape(N, 2)
    vel = state[N * 2 :].reshape(N, 2)
    acc = np.zeros_like(pos)

    # Coulomb
    diff = pos[:, None, :] - pos[None, :, :]
    dist_sq = np.sum(diff ** 2, axis=-1, keepdims=True) + 1e-3
    dist = np.sqrt(dist_sq)
    f_coulomb = COULOMB_K * (diff / (dist_sq * dist))
    np.fill_diagonal(f_coulomb[:, :, 0], 0.0)
    np.fill_diagonal(f_coulomb[:, :, 1], 0.0)
    acc = acc + np.sum(f_coulomb, axis=1)

    if mode_flags.get("magnetic", True):
        f_lorentz = np.stack([vel[:, 1], -vel[:, 0]], axis=-1) * LORENTZ_B
        acc = acc + f_lorentz

    if mode_flags.get("primes", True):
        f_primes = np.zeros_like(pos)
        for i in range(len(omegas)):
            phase = t * omegas[i] + phases[i]
            amp = FORCING_AMP * amps[i]
            f_primes[:, 0] += amp * np.sin(phase) * np.cos(pos[:, 1])
            f_primes[:, 1] += amp * np.cos(phase) * np.sin(pos[:, 0])
        acc = acc + f_primes

    if mode_flags.get("drag", True):
        acc = acc - PLASMA_DRAG * vel
        v_sq = np.sum(vel ** 2, axis=-1, keepdims=True)
        acc = acc - 0.02 * vel * v_sq

    return np.concatenate([vel.ravel(), acc.ravel()])


def apply_wall_collisions(state, N):
    p_current = state[: N * 2].reshape(N, 2).copy()
    v_current = state[N * 2 :].reshape(N, 2).copy()
    radii = np.sqrt(np.sum(p_current ** 2, axis=-1))
    hit_mask = radii >= WALL_RADIUS
    n_hits = int(np.sum(hit_mask))
    if n_hits == 0:
        return state, 0

    normals = p_current[hit_mask] / radii[hit_mask, None]
    v_hit = v_current[hit_mask]
    v_normal_mag = np.sum(v_hit * normals, axis=-1, keepdims=True)
    outward = (v_normal_mag.ravel() > 0)
    if np.any(outward):
        idx = np.where(hit_mask)[0][outward]
        nrm = normals[outward]
        vh = v_current[idx]
        vn_mag = np.sum(vh * nrm, axis=-1, keepdims=True)
        v_normal = vn_mag * nrm
        v_tangential = vh - v_normal
        v_reflected = v_tangential - WALL_RESTITUTION * v_normal
        p_current[idx] = nrm * (WALL_RADIUS - 1e-2)
        v_current[idx] = v_reflected
        n_hits = int(idx.size)
    else:
        p_current[hit_mask] = (
            p_current[hit_mask]
            / radii[hit_mask, None]
            * (WALL_RADIUS - 1e-2)
        )
        n_hits = 0
    return np.concatenate([p_current.ravel(), v_current.ravel()]), n_hits


def run_plasma(
    arm: str = "gap",
    seed: int = 0,
    N: int = N_IONS,
    t_max: float = T_MAX,
    dt: float = DT,
    M_primes: int = M_PRIMES_P1,
    k: float = K_DESIGN,
    floor: float = W_FLOOR,
    mode_flags: Optional[dict] = None,
) -> dict:
    primes = first_primes(M_primes)
    S1_ref = S1_ref_gap(primes, k=k, floor=floor)
    amps, omegas, finfo = force_amp_vector(arm, primes, S1_ref, seed=seed, k=k, floor=floor)

    rng = np.random.default_rng(seed)
    phases = rng.uniform(0, 2 * np.pi, size=len(primes))
    pos = rng.uniform(-1.0, 1.0, size=(N, 2))
    vel = rng.uniform(-0.25, 0.25, size=(N, 2))
    state = np.concatenate([pos.ravel(), vel.ravel()])

    if mode_flags is None:
        mode_flags = {"primes": True, "magnetic": True, "drag": True}

    steps = int(t_max / dt)
    t = 0.0
    wall_strikes = 0
    max_radius = 0.0
    e_kin_hist = []

    for _ in range(steps):
        k1 = plasma_kernel(t, state, mode_flags, phases, amps, omegas, N)
        k2 = plasma_kernel(t + 0.5 * dt, state + 0.5 * dt * k1, mode_flags, phases, amps, omegas, N)
        k3 = plasma_kernel(t + 0.5 * dt, state + 0.5 * dt * k2, mode_flags, phases, amps, omegas, N)
        k4 = plasma_kernel(t + dt, state + dt * k3, mode_flags, phases, amps, omegas, N)
        state = state + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        t += dt
        state, n_hits = apply_wall_collisions(state, N)
        wall_strikes += n_hits
        p = state[: N * 2].reshape(N, 2)
        r = np.sqrt(np.sum(p ** 2, axis=1))
        max_radius = max(max_radius, float(np.max(r)))
        v = state[N * 2 :].reshape(N, 2)
        e_kin_hist.append(float(0.5 * np.sum(v ** 2)))

    e_kin_hist = np.asarray(e_kin_hist, dtype=float)
    n_late = max(1, int(0.20 * len(e_kin_hist)))
    e_kin_late = float(np.median(e_kin_hist[-n_late:]))
    e_kin_final = float(e_kin_hist[-1])

    status = "OK"
    if not np.isfinite(e_kin_final) or e_kin_final > 1e6:
        status = "BLOW"
    if max_radius > WALL_RADIUS + 0.5:
        status = "BLOW"

    return {
        "plant": "P1",
        "arm": arm,
        "seed": seed,
        "M1": e_kin_late,
        "M1_final": e_kin_final,
        "M2_max_radius": max_radius,
        "M2_wall_strikes": wall_strikes,
        "status": status,
        "S1": finfo["S1"],
        "sum_a2": finfo["sum_a2"],
        "band_lo": finfo["band_lo"],
        "band_hi": finfo["band_hi"],
        "n_cells_hit": finfo["n_cells_hit"],
        "m_eff": finfo["m_eff"],
        "norm_F": finfo["norm_F"],
        "S1_ref": S1_ref,
    }


def force_vector_for_assert(arm: str, seed: int = 0, M_primes: int = M_PRIMES_P1) -> tuple[np.ndarray, dict]:
    """Amplitude vector used as F for EXP-2D-0 support / non-invariance."""
    primes = first_primes(M_primes)
    S1_ref = S1_ref_gap(primes)
    a, om, info = force_amp_vector(arm, primes, S1_ref, seed=seed)
    return a, info
