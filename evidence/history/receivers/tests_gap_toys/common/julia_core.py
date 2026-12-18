"""
Julia-set probe with arithmetic modulation of the iteration map.

Base map: z <- z^2 + c  (fixed reference c)
Arithmetic channels perturb the iterate by a small additive term built from
primes / zeros / weight modes (same family as spectral toys, not a claim of
equivalence to T(s)).

Metrics:
  - mean / median escape iteration
  - escape fraction
  - image Shannon entropy of escape field
  - optional rough boundary box-count dimension (secondary)
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from local_common import (  # noqa: E402
    K_DESIGN,
    first_primes,
    gap_weights,
    load_zeros,
    log_weights,
    random_gap_weights,
    resolve_weight_mode,
    uniform_weights,
)


@dataclass
class JuliaConfig:
    # classic seahorse valley-ish / interesting c
    c_re: float = -0.8
    c_im: float = 0.156
    # grid
    width: int = 320
    height: int = 320
    x_min: float = -1.6
    x_max: float = 1.6
    y_min: float = -1.2
    y_max: float = 1.2
    max_iter: int = 120
    escape_r: float = 4.0
    # arithmetic
    k: float = K_DESIGN
    n_primes: int = 20
    n_zeros: int = 15
    force_amp: float = 0.02
    zero_amp: float = 0.01
    w_floor: float = 0.05
    seed: int = 137
    use_primes: bool = False
    use_zeros: bool = False
    weight_mode: str = "gap"
    channel_label: str = "B"


def prime_weights(cfg, primes: np.ndarray) -> np.ndarray:
    """Build prime-channel weights (canonical + non-canonical schemes)."""
    return resolve_weight_mode(
        primes, cfg.weight_mode or "gap", cfg.k, w_floor=cfg.w_floor, seed=cfg.seed
    )


def arithmetic_delta(z: complex, n_iter: int, cfg: JuliaConfig, primes, w_p, gammas) -> complex:
    """Small complex kick depending on Re/Im(z) and iteration index."""
    d = 0.0 + 0.0j
    x, y = z.real, z.imag
    if cfg.use_primes:
        for p, w in zip(primes, w_p):
            phase = n_iter * np.log(p)
            amp = cfg.force_amp * w / np.sqrt(p)
            d += amp * (np.sin(phase) * np.cos(2 * np.pi * x / p)
                        + 1j * np.cos(phase) * np.sin(2 * np.pi * y / p))
    if cfg.use_zeros and gammas.size:
        for j, g in enumerate(gammas):
            g = float(g)
            a = cfg.zero_amp / np.sqrt(j + 1.0)
            phase = n_iter * g * 0.01  # scale γ down for map stability
            d += a * (np.sin(phase + g * x / 50.0) + 1j * np.cos(phase + g * y / 50.0))
    return d


def escape_field(cfg: JuliaConfig) -> dict:
    primes = first_primes(cfg.n_primes)
    w_p = prime_weights(cfg, primes) if cfg.use_primes else np.ones(cfg.n_primes)
    gammas = load_zeros(cfg.n_zeros) if cfg.use_zeros else np.array([])

    xs = np.linspace(cfg.x_min, cfg.x_max, cfg.width)
    ys = np.linspace(cfg.y_min, cfg.y_max, cfg.height)
    # escape iteration count (max_iter if never escapes)
    field = np.zeros((cfg.height, cfg.width), dtype=np.int32)
    c = complex(cfg.c_re, cfg.c_im)
    R2 = cfg.escape_r**2

    for iy, y in enumerate(ys):
        for ix, x in enumerate(xs):
            z = complex(x, y)
            escaped = False
            for n in range(cfg.max_iter):
                z = z * z + c + arithmetic_delta(z, n, cfg, primes, w_p, gammas)
                if z.real * z.real + z.imag * z.imag > R2:
                    field[iy, ix] = n + 1
                    escaped = True
                    break
            if not escaped:
                field[iy, ix] = cfg.max_iter

    escaped_mask = field < cfg.max_iter
    esc_frac = float(np.mean(escaped_mask))
    if np.any(escaped_mask):
        mean_esc = float(np.mean(field[escaped_mask]))
        median_esc = float(np.median(field[escaped_mask]))
    else:
        mean_esc = float(cfg.max_iter)
        median_esc = float(cfg.max_iter)

    # Shannon entropy of escape image (normalized histogram)
    hist, _ = np.histogram(field.ravel(), bins=min(64, cfg.max_iter), density=False)
    p = hist.astype(float)
    p = p[p > 0]
    p = p / p.sum()
    H = float(-np.sum(p * np.log(p)))

    # crude boundary box-count on binary "near max_iter" edge
    binary = field >= (cfg.max_iter - 1)
    # boundary via xor with shifted
    bnd = binary ^ np.roll(binary, 1, 0) | binary ^ np.roll(binary, 1, 1)
    Df = boxcount_dim(bnd)

    return {
        "field": field,
        "escape_frac": esc_frac,
        "mean_escape_iter": mean_esc,
        "median_escape_iter": median_esc,
        "mean_field": float(np.mean(field)),
        "image_entropy": H,
        "boundary_Df": Df,
        "mean_w": float(np.mean(w_p)) if cfg.use_primes else float("nan"),
    }


def boxcount_dim(binary: np.ndarray, min_size: int = 2) -> float:
    """Rough Minkowski–Bouligand dim of binary image; returns nan if empty."""
    if not np.any(binary):
        return float("nan")
    H, W = binary.shape
    max_pow = int(np.floor(np.log2(min(H, W))))
    sizes = []
    counts = []
    img = binary.astype(bool)
    for e in range(1, max_pow):
        s = 2**e
        if s < min_size:
            continue
        # pad
        hp = (s - H % s) % s
        wp = (s - W % s) % s
        pad = np.pad(img, ((0, hp), (0, wp)), mode="constant", constant_values=False)
        hh, ww = pad.shape
        blocks = pad.reshape(hh // s, s, ww // s, s)
        # any True in block
        occupied = np.any(blocks, axis=(1, 3))
        n_occ = int(np.sum(occupied))
        if n_occ > 0:
            sizes.append(s)
            counts.append(n_occ)
    if len(sizes) < 2:
        return float("nan")
    sizes = np.array(sizes, float)
    counts = np.array(counts, float)
    # N ~ s^{-D} => log N = a - D log s
    coeff = np.polyfit(np.log(sizes), np.log(counts), 1)
    return float(-coeff[0])


def channel_config(
    base: JuliaConfig,
    *,
    use_primes: bool,
    use_zeros: bool,
    weight_mode: str = "gap",
    k: Optional[float] = None,
    label: Optional[str] = None,
) -> JuliaConfig:
    cfg = JuliaConfig(**{**base.__dict__})
    cfg.use_primes = use_primes
    cfg.use_zeros = use_zeros
    cfg.weight_mode = weight_mode
    if k is not None:
        cfg.k = float(k)
    if label:
        cfg.channel_label = label
    else:
        parts = []
        if use_primes:
            parts.append(
                {"gap": "P", "uniform": "Puni", "log": "Plog", "random_gap": "Prand"}.get(
                    weight_mode, "P"
                )
            )
        if use_zeros:
            parts.append("Z")
        cfg.channel_label = "+".join(parts) if parts else "B"
    return cfg
