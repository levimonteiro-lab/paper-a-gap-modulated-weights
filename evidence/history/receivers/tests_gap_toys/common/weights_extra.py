"""Non-canonical weight schemes for discrepancy study (local folder only)."""
from __future__ import annotations

from typing import Optional

import numpy as np


def _preceding_gaps(primes: np.ndarray) -> np.ndarray:
    primes = np.asarray(primes, dtype=np.float64)
    if primes.size < 2:
        raise ValueError("need at least 2 primes")
    diffs = np.diff(primes)
    g = np.empty_like(primes)
    g[0] = diffs[0]
    g[1:] = diffs
    return g


def exp_gap_weights(
    primes: np.ndarray,
    k: float,
    *,
    w_floor: Optional[float] = None,
    rms: bool = False,
) -> np.ndarray:
    """w = exp(k * x), x = g/log p - mean (SCRIPT N-body / vortex style)."""
    primes = np.asarray(primes, dtype=np.float64)
    g = _preceding_gaps(primes)
    x = g / np.log(primes)
    x = x - float(np.mean(x))
    w = np.exp(float(k) * x)
    if rms:
        w = w / np.sqrt(np.mean(w**2) + 1e-12)
    if w_floor is not None:
        w = np.maximum(w, float(w_floor))
    return w


def power_prime_weights(
    primes: np.ndarray,
    k: float,
    *,
    w_floor: Optional[float] = None,
    rms: bool = False,
) -> np.ndarray:
    """w = p^k = exp(k log p) (plasma V2 style; no gaps)."""
    primes = np.asarray(primes, dtype=np.float64)
    w = np.exp(float(k) * np.log(primes))
    if rms:
        w = w / np.sqrt(np.mean(w**2) + 1e-12)
    if w_floor is not None:
        w = np.maximum(w, float(w_floor))
    return w


def rms_normalize(w: np.ndarray) -> np.ndarray:
    w = np.asarray(w, dtype=np.float64)
    return w / np.sqrt(np.mean(w**2) + 1e-12)
