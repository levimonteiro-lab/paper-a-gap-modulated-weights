"""
Prime lists, gaps, and gap-modulation weights for revalidation tests.

Canonical weight (paper Document A):
    w_p = 1 + k * (g_p / log p)
    optional floor: clamp(w, min=w_floor)

No silent defaults that hide k: callers must pass k and w_floor explicitly
if they want clamping. Default w_floor=None means no clamp.
"""

from __future__ import annotations

from typing import Optional

import numpy as np

# Extra k sample points used in some paper tables / continuity checks.
# Numerically equal to ±(√5 - 1)/2 ≈ ±0.618034 (same value as ±1/φ).
# Included only as specific k probes — not a privileged design parameter.
K_PM618 = (np.sqrt(5.0) - 1.0) / 2.0   # ≈ 0.618034
K_PLUS_0618 = K_PM618
K_MINUS_0618 = -K_PM618

# Official k-grid for sweeps (see STATUS_E_PASSO_A_PASSO.md)
# Includes ±0.618… as ordinary sample points on the line.
K_GRID_DEFAULT = np.array(
    sorted(
        {
            -1.5, -1.0, -0.75, K_MINUS_0618, -0.5, -0.25,
            0.0, 0.25, 0.5, K_PLUS_0618, 1.0,
        }
    ),
    dtype=float,
)
K_DESIGN = -0.5


def first_primes(n: int) -> np.ndarray:
    """Return the first n primes as float64 array."""
    if n < 1:
        raise ValueError("n must be >= 1")
    primes: list[int] = []
    cand = 2
    while len(primes) < n:
        if all(cand % p != 0 for p in primes):
            primes.append(cand)
        cand += 1
    return np.asarray(primes, dtype=np.float64)


def primes_up_to(limit: int) -> np.ndarray:
    """Sieve: all primes <= limit."""
    if limit < 2:
        return np.asarray([], dtype=np.float64)
    sieve = np.ones(limit + 1, dtype=bool)
    sieve[0:2] = False
    for i in range(2, int(limit**0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = False
    return np.flatnonzero(sieve).astype(np.float64)


def prime_gaps(primes: np.ndarray) -> np.ndarray:
    """
    Gap associated with each prime in `primes`.

    Convention (paper): for p_n, use preceding-style length-aligned gaps:
        g[0] = g[1]  (copy first diff)
        g[i] = p[i] - p[i-1] for i >= 1
    so g has the same length as primes.
    """
    primes = np.asarray(primes, dtype=np.float64)
    if primes.size < 2:
        raise ValueError("need at least 2 primes for gaps")
    diffs = np.diff(primes)
    g = np.empty_like(primes)
    g[0] = diffs[0]
    g[1:] = diffs
    return g


def gap_weights(
    primes: np.ndarray,
    k: float,
    *,
    w_floor: Optional[float] = None,
) -> np.ndarray:
    """
    w_p = 1 + k * (g_p / log p).

    Parameters
    ----------
    primes : array
    k : gap modulation parameter
    w_floor : if not None, clamp weights to >= w_floor (e.g. 0.05).
              If None, weights may be negative (allowed for Dirichlet T(s)).
    """
    primes = np.asarray(primes, dtype=np.float64)
    g = prime_gaps(primes)
    w = 1.0 + float(k) * (g / np.log(primes))
    if w_floor is not None:
        w = np.maximum(w, float(w_floor))
    return w


def mean_weight(
    primes: np.ndarray,
    k: float,
    *,
    w_floor: Optional[float] = None,
) -> float:
    return float(np.mean(gap_weights(primes, k, w_floor=w_floor)))


def weight_diagnostics(
    primes: np.ndarray,
    k: float,
    *,
    w_floor: Optional[float] = None,
) -> dict:
    """Summary stats for a single k — use in reports."""
    w_raw = gap_weights(primes, k, w_floor=None)
    w = gap_weights(primes, k, w_floor=w_floor)
    out = {
        "k": float(k),
        "n_primes": int(primes.size),
        "mean_w": float(np.mean(w)),
        "std_w": float(np.std(w)),
        "min_w": float(np.min(w)),
        "max_w": float(np.max(w)),
        "mean_w_raw": float(np.mean(w_raw)),
        "frac_raw_negative": float(np.mean(w_raw < 0)),
        "w_floor": w_floor,
    }
    if w_floor is not None:
        out["frac_at_floor"] = float(np.mean(np.isclose(w, w_floor) | (w <= w_floor + 1e-15)))
    else:
        out["frac_at_floor"] = 0.0
    return out


def uniform_weights(primes: np.ndarray) -> np.ndarray:
    return np.ones(len(primes), dtype=np.float64)


def log_weights(primes: np.ndarray) -> np.ndarray:
    """Pure logarithmic control: w ∝ 1/log p, normalized to mean 1."""
    primes = np.asarray(primes, dtype=np.float64)
    w = 1.0 / np.log(primes)
    return w / np.mean(w)


def random_gap_weights(
    primes: np.ndarray,
    k: float,
    *,
    seed: int,
    w_floor: Optional[float] = None,
    mode: str = "shuffle",
) -> np.ndarray:
    """
    Control for gap modulation: same k and same primes, but gaps are NOT
    the true successive gaps.

    mode:
      "shuffle" (default, fair control) — permute the true gap multiset and
                reassign to primes (destroys gap–prime pairing only).
      "exponential" — i.i.d. Exp(mean=mean true gap); weaker / different null.

    Then w = 1 + k * (g_rand / log p), optional floor.
    """
    primes = np.asarray(primes, dtype=np.float64)
    g_true = prime_gaps(primes)
    rng = np.random.default_rng(seed)
    mode = mode.lower()
    if mode == "shuffle":
        g_rand = g_true.copy()
        rng.shuffle(g_rand)
    elif mode in ("exponential", "exp", "iid"):
        g_rand = rng.exponential(scale=float(np.mean(g_true)), size=primes.size)
    else:
        raise ValueError(f"unknown random_gap mode: {mode}")
    w = 1.0 + float(k) * (g_rand / np.log(primes))
    if w_floor is not None:
        w = np.maximum(w, float(w_floor))
    return w


def k_from_mean_weight_target(
    primes: np.ndarray,
    target: float = 0.5,
) -> float:
    """
    Solve <1 + k g/log p> = target  =>  k = (target - 1) / <g/log p>.
    No clamp. Used to check the design relation near k ≈ -0.5.
    """
    primes = np.asarray(primes, dtype=np.float64)
    g = prime_gaps(primes)
    ratio = g / np.log(primes)
    den = float(np.mean(ratio))
    if abs(den) < 1e-15:
        raise ZeroDivisionError("mean(g/log p) is zero")
    return (float(target) - 1.0) / den
