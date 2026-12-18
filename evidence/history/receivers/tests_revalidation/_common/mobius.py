"""
Möbius function μ(n) helpers for optional channel M.

Used later in arithmetic truncations and dynamical forcings.
"""

from __future__ import annotations

import numpy as np


def mobius_mu_upto(n_max: int) -> np.ndarray:
    """
    Return array mu[0..n_max] with mu[0]=0, mu[1]=1, ...
    Linear sieve.
    """
    if n_max < 1:
        raise ValueError("n_max must be >= 1")
    mu = np.zeros(n_max + 1, dtype=np.int8)
    primes: list[int] = []
    is_comp = np.zeros(n_max + 1, dtype=bool)
    mu[1] = 1
    for i in range(2, n_max + 1):
        if not is_comp[i]:
            primes.append(i)
            mu[i] = -1
        for p in primes:
            if i * p > n_max:
                break
            is_comp[i * p] = True
            if i % p == 0:
                mu[i * p] = 0
                break
            mu[i * p] = -mu[i]
    return mu


def mobius_support(n_max: int) -> tuple[np.ndarray, np.ndarray]:
    """Return (n, mu(n)) for n=1..n_max with mu(n) != 0 (optional denser use all)."""
    mu = mobius_mu_upto(n_max)
    n = np.arange(1, n_max + 1, dtype=np.int64)
    return n, mu[1:].astype(np.float64)
