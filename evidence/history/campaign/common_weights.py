"""
CAMPAIGN-2D — shared C1 weights, S1 budget, primes/gaps.

SOURCE: PREREGISTRATION_2D_GAP_FORCING.md (frozen 2026-08-09).
Does not touch Paper A canonical claims.
"""
from __future__ import annotations

import hashlib
from typing import Optional

import numpy as np

K_DESIGN = -0.5
W_FLOOR = 0.05
SEED_BASE = 20260809


def first_primes(n: int) -> np.ndarray:
    if n <= 0:
        return np.array([], dtype=float)
    if n == 1:
        return np.array([2.0])
    if n < 6:
        limit = 15
    else:
        nn = float(n)
        limit = int(nn * (np.log(nn) + np.log(np.log(nn))) + max(100, int(0.1 * nn)))
        limit = max(limit, n * 2 + 10)
    while True:
        sieve = np.ones(limit + 1, dtype=bool)
        sieve[0:2] = False
        rmax = int(limit ** 0.5) + 1
        for p in range(2, rmax):
            if sieve[p]:
                sieve[p * p :: p] = False
        found = np.flatnonzero(sieve)
        if found.size >= n:
            return found[:n].astype(float)
        limit = max(int(limit * 1.25) + 50, limit + n)


def preceding_gaps(primes: np.ndarray) -> np.ndarray:
    """g_1 = 1 (convention); g_n = p_n - p_{n-1} for n>=2. Preceding gap."""
    g = np.empty_like(primes, dtype=float)
    g[0] = 1.0
    g[1:] = primes[1:] - primes[:-1]
    return g


def weights_from_gaps(
    primes: np.ndarray,
    gaps: np.ndarray,
    k: float = K_DESIGN,
    floor: float = W_FLOOR,
) -> np.ndarray:
    logp = np.log(primes)
    return np.maximum(1.0 + k * (gaps / logp), floor)


def S1_budget(w: np.ndarray, primes: np.ndarray) -> float:
    return float(np.sum(np.abs(w) * primes ** (-0.5)))


def S1_normalize(w: np.ndarray, S1_ref: float, primes: np.ndarray) -> np.ndarray:
    b = S1_budget(w, primes)
    if b <= 1e-15 or S1_ref <= 1e-15:
        raise ValueError(f"invalid S1 budget: S1(w)={b}, S1_ref={S1_ref}")
    return np.asarray(w, dtype=float) * (S1_ref / b)


def m_eff(w: np.ndarray) -> float:
    a = np.abs(w)
    s = float(np.sum(a))
    if s <= 0:
        return 0.0
    p = a / s
    return float(np.exp(-np.sum(p * np.log(p + 1e-30))))


def primes_hash(primes: np.ndarray) -> str:
    raw = primes.astype(np.float64).tobytes()
    return hashlib.sha256(raw).hexdigest()[:16]


def arm_weights(
    arm: str,
    primes: np.ndarray,
    S1_ref: float,
    seed: int = 0,
    k: float = K_DESIGN,
    floor: float = W_FLOOR,
    rng: Optional[np.random.Generator] = None,
) -> tuple[np.ndarray, np.ndarray, dict]:
    """
    Returns (w_S1, gaps_used, meta).
    Arms: gap | uniform | shuffle-gaps | random-band
    (random-band returns same w as gap; positions handled by plant.)
    """
    gaps_nat = preceding_gaps(primes)
    if arm == "gap":
        gaps_u = gaps_nat
        w_raw = weights_from_gaps(primes, gaps_u, k=k, floor=floor)
    elif arm == "uniform":
        gaps_u = gaps_nat  # unused for w
        w_raw = np.ones(len(primes), dtype=float)
    elif arm == "shuffle-gaps":
        if rng is None:
            rng = np.random.default_rng(seed)
        gaps_u = rng.permutation(gaps_nat)
        w_raw = weights_from_gaps(primes, gaps_u, k=k, floor=floor)
    elif arm == "random-band":
        # Same amplitudes as gap; plant remaps frequencies randomly.
        gaps_u = gaps_nat
        w_raw = weights_from_gaps(primes, gaps_u, k=k, floor=floor)
    else:
        raise ValueError(f"unknown arm: {arm!r}")

    w = S1_normalize(w_raw, S1_ref, primes)
    meta = {
        "arm": arm,
        "S1": S1_budget(w, primes),
        "S1_raw": S1_budget(w_raw, primes),
        "sum_a2": float(np.sum((w / np.sqrt(primes)) ** 2)),
        "m_eff": m_eff(w),
        "floor_frac": float(np.mean(w_raw <= floor + 1e-12)),
    }
    return w, gaps_u, meta


def S1_ref_gap(primes: np.ndarray, k: float = K_DESIGN, floor: float = W_FLOOR) -> float:
    g = preceding_gaps(primes)
    w = weights_from_gaps(primes, g, k=k, floor=floor)
    return S1_budget(w, primes)
