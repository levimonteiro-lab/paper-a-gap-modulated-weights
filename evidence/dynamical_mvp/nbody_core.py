"""
Shared N-body integrator for revalidation (Fase 2).

Channels:
  B   — soft gravity only (no arithmetic force)
  P   — + prime-gap forcing
  Z   — + zeta-zero forcing
  M   — + Möbius forcing (optional)

ψ: optional force-modulated damping  d = -ψ v <|F|>
   evolution: ψ̇ = α/(1+Σv²) - β ψ

All radii/escape use CM frame optional; escape by lab max |x|.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from _common import (  # noqa: E402
    K_DESIGN,
    first_primes,
    gap_weights,
    load_zeros,
    log_weights,
    mobius_mu_upto,
    random_gap_weights,
    uniform_weights,
)


@dataclass
class NBodyConfig:
    n_part: int = 30
    dim: int = 2
    t_final: float = 40.0
    dt: float = 0.01
    seed: int = 137
    k: float = K_DESIGN
    n_primes: int = 40
    n_zeros: int = 30
    n_mobius: int = 40
    force_amp: float = 0.15
    zero_amp: float = 0.08
    mobius_amp: float = 0.05
    zero_length: float = 40.0
    soft: float = 0.3
    grav_amp: float = 0.02
    alpha: float = 0.8
    beta: float = 0.3
    v_scale: float = 1.2
    escape_radius: float = 25.0
    late_frac: float = 0.30
    w_floor: float = 0.05  # dynamics: positivity floor
    use_primes: bool = True
    use_zeros: bool = False
    use_mobius: bool = False
    use_psi: bool = False
    # prime weight mode when use_primes: gap | uniform | log | random_gap
    weight_mode: str = "gap"
    channel_label: str = "B"


def kuramoto_unit_v(v: np.ndarray) -> float:
    norms = np.linalg.norm(v, axis=1, keepdims=True) + 1e-12
    u = v / norms
    if v.shape[1] >= 2:
        z = np.mean(u[:, 0] + 1j * u[:, 1])
        return float(np.abs(z))
    return 0.0


def velocity_entropy(v: np.ndarray, n_bins: int = 20) -> float:
    """Shannon entropy of speed histogram (nats)."""
    speeds = np.linalg.norm(v, axis=1)
    hist, _ = np.histogram(speeds, bins=n_bins, density=True)
    hist = hist[hist > 0]
    # convert density*bin_width approx: use counts-based
    counts, _ = np.histogram(speeds, bins=n_bins)
    p = counts.astype(float)
    p = p[p > 0]
    p = p / p.sum()
    return float(-np.sum(p * np.log(p)))


def prime_weights(cfg: NBodyConfig, primes: np.ndarray) -> np.ndarray:
    """Build prime-channel weights according to cfg.weight_mode."""
    mode = (cfg.weight_mode or "gap").lower().replace("-", "_")
    if mode in ("gap", "p", "prime_gap"):
        return gap_weights(primes, cfg.k, w_floor=cfg.w_floor)
    if mode in ("uniform", "uni", "ones"):
        return uniform_weights(primes)
    if mode in ("log", "logarithmic", "log_mean1"):
        w = log_weights(primes)
        if cfg.w_floor is not None:
            w = np.maximum(w, cfg.w_floor)
        return w
    if mode in ("random_gap", "random", "shuffle"):
        return random_gap_weights(
            primes, cfg.k, seed=cfg.seed, w_floor=cfg.w_floor, mode="shuffle"
        )
    raise ValueError(f"unknown weight_mode: {cfg.weight_mode}")


def build_forcing_data(cfg: NBodyConfig):
    primes = first_primes(cfg.n_primes)
    w_p = prime_weights(cfg, primes) if cfg.use_primes else np.ones(cfg.n_primes)
    gammas = load_zeros(cfg.n_zeros) if cfg.use_zeros else np.array([])
    if cfg.use_mobius:
        mu = mobius_mu_upto(cfg.n_mobius)[1:].astype(np.float64)
        n_m = np.arange(1, cfg.n_mobius + 1, dtype=np.float64)
    else:
        mu, n_m = np.array([]), np.array([])
    return primes, w_p, gammas, n_m, mu


def arithmetic_force(
    x: np.ndarray,
    t: float,
    cfg: NBodyConfig,
    primes: np.ndarray,
    w_p: np.ndarray,
    gammas: np.ndarray,
    n_m: np.ndarray,
    mu: np.ndarray,
) -> np.ndarray:
    F = np.zeros_like(x)
    if cfg.use_primes:
        for p, w in zip(primes, w_p):
            phase = t * np.log(p)
            for d in range(cfg.dim):
                F[:, d] += (
                    cfg.force_amp
                    * w
                    / np.sqrt(p)
                    * np.sin(phase)
                    * np.cos(2 * np.pi * x[:, d] / p)
                )
    if cfg.use_zeros and gammas.size:
        for j, g in enumerate(gammas):
            a = cfg.zero_amp / np.sqrt(j + 1.0)
            phase = t * g
            for d in range(cfg.dim):
                F[:, d] += a * np.sin(phase) * np.cos(g * x[:, d] / cfg.zero_length)
    if cfg.use_mobius and mu.size:
        for n, m in zip(n_m, mu):
            if m == 0:
                continue
            phase = t * np.log(n)
            for d in range(cfg.dim):
                F[:, d] += (
                    cfg.mobius_amp
                    * m
                    / np.sqrt(n)
                    * np.sin(phase)
                    * np.cos(2 * np.pi * x[:, d] / max(n, 1.0))
                )
    return F


def soft_gravity(x: np.ndarray, cfg: NBodyConfig) -> np.ndarray:
    acc = np.zeros_like(x)
    n = cfg.n_part
    for i in range(n):
        dx = x - x[i]
        r2 = np.sum(dx**2, axis=1) + cfg.soft**2
        r2[i] = np.inf
        acc[i] = np.sum(dx / (r2[:, None] ** 1.5), axis=0) * cfg.grav_amp
    return acc


def simulate(cfg: NBodyConfig, x0: np.ndarray, v0: np.ndarray) -> dict:
    primes, w_p, gammas, n_m, mu = build_forcing_data(cfg)
    x = np.array(x0, dtype=float, copy=True)
    v = np.array(v0, dtype=float, copy=True)
    psi = 0.5 if cfg.use_psi else 0.0
    n_steps = int(cfg.t_final / cfg.dt)

    kin = np.zeros(n_steps)
    maxv = np.zeros(n_steps)
    maxr = np.zeros(n_steps)
    kur = np.zeros(n_steps)
    psi_h = np.zeros(n_steps)
    ent_v = np.zeros(n_steps)

    t_escape = None
    for step in range(n_steps):
        t = step * cfg.dt
        F = arithmetic_force(x, t, cfg, primes, w_p, gammas, n_m, mu)
        acc_g = soft_gravity(x, cfg)

        if cfg.use_psi:
            v2 = float(np.sum(v**2))
            psi = max(psi + cfg.dt * (cfg.alpha / (1.0 + v2) - cfg.beta * psi), 0.0)
            fmag = float(np.mean(np.abs(F))) if cfg.use_primes or cfg.use_zeros or cfg.use_mobius else 0.0
            # if no arithmetic force, use mild speed damping scale
            scale = fmag if fmag > 1e-12 else 0.05
            damp = -psi * v * scale
        else:
            psi = 0.0
            damp = 0.0

        acc = acc_g + F + damp
        v = v + cfg.dt * acc
        x = x + cfg.dt * v

        ke = 0.5 * float(np.sum(v**2))
        mv = float(np.max(np.linalg.norm(v, axis=1)))
        mr = float(np.max(np.linalg.norm(x, axis=1)))
        kin[step] = ke
        maxv[step] = mv
        maxr[step] = mr
        kur[step] = kuramoto_unit_v(v)
        psi_h[step] = psi
        if step % max(1, n_steps // 50) == 0:
            ent_v[step] = velocity_entropy(v)
        else:
            ent_v[step] = ent_v[step - 1] if step else velocity_entropy(v)

        if t_escape is None and mr >= cfg.escape_radius:
            t_escape = t

    late = slice(int((1.0 - cfg.late_frac) * n_steps), None)
    return {
        "cfg": cfg,
        "t": np.arange(n_steps) * cfg.dt,
        "kin": kin,
        "maxv": maxv,
        "maxr": maxr,
        "kur": kur,
        "psi": psi_h,
        "ent_v": ent_v,
        "KE_final": float(kin[-1]),
        "KE_max": float(kin.max()),
        "KE_late": float(np.mean(kin[late])),
        "maxv_late": float(np.mean(maxv[late])),
        "maxr_late": float(np.mean(maxr[late])),
        "K_late": float(np.mean(kur[late])),
        "ent_v_late": float(np.mean(ent_v[late])),
        "t_escape": t_escape if t_escape is not None else float(cfg.t_final),
        "escaped": t_escape is not None,
        "mean_w": float(np.mean(w_p)) if cfg.use_primes else float("nan"),
        "final_x": x,
        "final_v": v,
    }


def make_ic(cfg: NBodyConfig) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(cfg.seed)
    x0 = rng.uniform(-2.0, 2.0, size=(cfg.n_part, cfg.dim))
    v0 = rng.normal(0.0, cfg.v_scale, size=(cfg.n_part, cfg.dim))
    return x0, v0


def channel_config(
    base: NBodyConfig,
    *,
    use_primes: bool,
    use_zeros: bool,
    use_mobius: bool = False,
    use_psi: bool = False,
    k: Optional[float] = None,
    weight_mode: Optional[str] = None,
    label: Optional[str] = None,
) -> NBodyConfig:
    cfg = NBodyConfig(**{**base.__dict__})
    cfg.use_primes = use_primes
    cfg.use_zeros = use_zeros
    cfg.use_mobius = use_mobius
    cfg.use_psi = use_psi
    if k is not None:
        cfg.k = float(k)
    if weight_mode is not None:
        cfg.weight_mode = weight_mode
    parts = []
    if use_primes:
        wm = cfg.weight_mode if cfg.weight_mode != "gap" else "P"
        if cfg.weight_mode == "gap":
            parts.append("P")
        elif cfg.weight_mode == "uniform":
            parts.append("Puni")
        elif cfg.weight_mode in ("log", "logarithmic", "log_mean1"):
            parts.append("Plog")
        elif cfg.weight_mode in ("random_gap", "random", "shuffle"):
            parts.append("Prand")
        else:
            parts.append(f"P[{cfg.weight_mode}]")
    if use_zeros:
        parts.append("Z")
    if use_mobius:
        parts.append("M")
    cfg.channel_label = label if label else ("+".join(parts) if parts else "B")
    if use_psi:
        cfg.channel_label += "+psi"
    return cfg
