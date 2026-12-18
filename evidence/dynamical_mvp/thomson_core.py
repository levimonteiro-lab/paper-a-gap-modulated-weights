"""
2D Thomson-like N-body: Coulomb repulsion + harmonic confinement.

Equilibrium of pure Coulomb+harmonic is a ring-like configuration
(classical 2D Thomson problem). Arithmetic channels add the same
prime/zero forcing family as 01_nbody (projected in plane).

Channels: B / P / P+Z / weight_mode controls; optional ψ.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional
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
    log_weights,
    random_gap_weights,
    uniform_weights,
)


@dataclass
class ThomsonConfig:
    n_part: int = 20
    dim: int = 2
    t_final: float = 30.0
    dt: float = 0.01
    seed: int = 137
    k: float = K_DESIGN
    n_primes: int = 40
    n_zeros: int = 30
    force_amp: float = 0.10
    zero_amp: float = 0.05
    zero_length: float = 20.0
    coulomb: float = 0.15
    soft: float = 0.15
    conf: float = 0.08  # harmonic spring
    drag: float = 0.05  # linear friction (helps settle)
    alpha: float = 0.8
    beta: float = 0.3
    v_scale: float = 0.4
    escape_radius: float = 12.0
    late_frac: float = 0.30
    w_floor: float = 0.05
    use_primes: bool = False
    use_zeros: bool = False
    use_psi: bool = False
    weight_mode: str = "gap"
    channel_label: str = "B"


def prime_weights(cfg: ThomsonConfig, primes: np.ndarray) -> np.ndarray:
    mode = (cfg.weight_mode or "gap").lower().replace("-", "_")
    if mode == "gap":
        return gap_weights(primes, cfg.k, w_floor=cfg.w_floor)
    if mode == "uniform":
        return uniform_weights(primes)
    if mode in ("log", "logarithmic"):
        w = log_weights(primes)
        return np.maximum(w, cfg.w_floor) if cfg.w_floor is not None else w
    if mode in ("random_gap", "random", "shuffle"):
        return random_gap_weights(
            primes, cfg.k, seed=cfg.seed, w_floor=cfg.w_floor, mode="shuffle"
        )
    raise ValueError(mode)


def coulomb_harmonic(x: np.ndarray, cfg: ThomsonConfig) -> tuple[np.ndarray, float]:
    """Return accelerations and Coulomb configuration energy."""
    n = cfg.n_part
    acc = -cfg.conf * x  # harmonic
    E_c = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            dx = x[i] - x[j]
            r2 = float(np.dot(dx, dx)) + cfg.soft**2
            r = np.sqrt(r2)
            E_c += cfg.coulomb / r
            f = cfg.coulomb * dx / (r2 * r)  # ~ r̂ / r²
            acc[i] += f
            acc[j] -= f
    return acc, E_c


def arithmetic_force(x, t, cfg, primes, w_p, gammas) -> np.ndarray:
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
            phase = t * float(g)
            for d in range(cfg.dim):
                F[:, d] += a * np.sin(phase) * np.cos(float(g) * x[:, d] / cfg.zero_length)
    return F


def angular_gap_stats(x: np.ndarray) -> dict:
    """Angular spacing uniformity on the ring (sorted polar angles)."""
    ang = np.arctan2(x[:, 1], x[:, 0])
    ang = np.sort(ang)
    gaps = np.diff(ang, append=ang[0] + 2 * np.pi)
    ideal = 2 * np.pi / len(ang)
    return {
        "gap_std": float(np.std(gaps)),
        "gap_cv": float(np.std(gaps) / (ideal + 1e-15)),
        "R_mean": float(np.mean(np.linalg.norm(x, axis=1))),
        "R_std": float(np.std(np.linalg.norm(x, axis=1))),
    }


def simulate(cfg: ThomsonConfig, x0: np.ndarray, v0: np.ndarray) -> dict:
    primes = first_primes(cfg.n_primes)
    w_p = prime_weights(cfg, primes) if cfg.use_primes else np.ones(cfg.n_primes)
    gammas = load_zeros(cfg.n_zeros) if cfg.use_zeros else np.array([])

    x = np.array(x0, float, copy=True)
    v = np.array(v0, float, copy=True)
    psi = 0.5 if cfg.use_psi else 0.0
    n_steps = int(cfg.t_final / cfg.dt)

    kin = np.zeros(n_steps)
    Ec = np.zeros(n_steps)
    Rmean = np.zeros(n_steps)
    gap_cv = np.zeros(n_steps)
    t_escape = None

    for step in range(n_steps):
        t = step * cfg.dt
        acc_ch, E_c = coulomb_harmonic(x, cfg)
        F = arithmetic_force(x, t, cfg, primes, w_p, gammas)
        acc = acc_ch + F - cfg.drag * v

        if cfg.use_psi:
            v2 = float(np.sum(v**2))
            psi = max(psi + cfg.dt * (cfg.alpha / (1.0 + v2) - cfg.beta * psi), 0.0)
            fmag = float(np.mean(np.abs(F))) if (cfg.use_primes or cfg.use_zeros) else 0.05
            acc = acc - psi * v * max(fmag, 0.05)
        else:
            psi = 0.0

        v = v + cfg.dt * acc
        x = x + cfg.dt * v

        ke = 0.5 * float(np.sum(v**2))
        stats = angular_gap_stats(x)
        kin[step] = ke
        Ec[step] = E_c
        Rmean[step] = stats["R_mean"]
        gap_cv[step] = stats["gap_cv"]
        rmax = float(np.max(np.linalg.norm(x, axis=1)))
        if t_escape is None and rmax >= cfg.escape_radius:
            t_escape = t

    late = slice(int((1.0 - cfg.late_frac) * n_steps), None)
    fin = angular_gap_stats(x)
    return {
        "cfg": cfg,
        "t": np.arange(n_steps) * cfg.dt,
        "kin": kin,
        "Ec": Ec,
        "Rmean": Rmean,
        "gap_cv": gap_cv,
        "KE_late": float(np.mean(kin[late])),
        "Ec_late": float(np.mean(Ec[late])),
        "Ec_final": float(Ec[-1]),
        "R_late": float(np.mean(Rmean[late])),
        "gap_cv_late": float(np.mean(gap_cv[late])),
        "gap_cv_final": fin["gap_cv"],
        "R_std_final": fin["R_std"],
        "t_escape": t_escape if t_escape is not None else float(cfg.t_final),
        "escaped": t_escape is not None,
        "mean_w": float(np.mean(w_p)) if cfg.use_primes else float("nan"),
        "final_x": x,
    }


def make_ic(cfg: ThomsonConfig):
    rng = np.random.default_rng(cfg.seed)
    # start near unit circle with small angular noise
    ang = np.linspace(0, 2 * np.pi, cfg.n_part, endpoint=False)
    ang = ang + rng.normal(0, 0.05, size=cfg.n_part)
    r = 1.0 + rng.normal(0, 0.05, size=cfg.n_part)
    x0 = np.stack([r * np.cos(ang), r * np.sin(ang)], axis=1)
    v0 = rng.normal(0, cfg.v_scale, size=(cfg.n_part, cfg.dim))
    return x0, v0


def channel_config(
    base: ThomsonConfig,
    *,
    use_primes: bool,
    use_zeros: bool,
    use_psi: bool = False,
    weight_mode: str = "gap",
    k: Optional[float] = None,
    label: Optional[str] = None,
) -> ThomsonConfig:
    cfg = ThomsonConfig(**{**base.__dict__})
    cfg.use_primes = use_primes
    cfg.use_zeros = use_zeros
    cfg.use_psi = use_psi
    cfg.weight_mode = weight_mode
    if k is not None:
        cfg.k = float(k)
    if label:
        cfg.channel_label = label
    else:
        parts = []
        if use_primes:
            parts.append({"gap": "P", "uniform": "Puni", "log": "Plog", "random_gap": "Prand"}.get(weight_mode, "P"))
        if use_zeros:
            parts.append("Z")
        cfg.channel_label = "+".join(parts) if parts else "B"
    if use_psi:
        cfg.channel_label += "+psi"
    return cfg
