"""
Smoke test for _common. Run:

    python smoke_test_common.py

Exit 0 only if primes, weights, zeros file, and mobius all work.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

# allow `python smoke_test_common.py` from this folder
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from _common import (
    K_DESIGN,
    K_GRID_DEFAULT,
    K_MINUS_0618,
    K_PLUS_0618,
    first_primes,
    gap_weights,
    header_lines,
    k_from_mean_weight_target,
    load_zeros,
    mean_weight,
    mobius_mu_upto,
    resolve_zero_file,
    weight_diagnostics,
    zeros_info,
)


def main() -> int:
    print("=== _common smoke test ===")

    primes = first_primes(20)
    assert primes[0] == 2 and primes[-1] == 71, primes

    w = gap_weights(primes, K_DESIGN, w_floor=None)
    print(f"  primes[0:5]={primes[:5]}  mean_w(k=-0.5)={w.mean():.6f}")

    assert abs(K_PLUS_0618 - 0.6180339887) < 1e-9
    assert abs(K_MINUS_0618 + K_PLUS_0618) < 1e-15
    assert K_MINUS_0618 in K_GRID_DEFAULT or np.any(
        np.isclose(K_GRID_DEFAULT, K_MINUS_0618)
    )
    print(f"  k probe ±0.618: {K_MINUS_0618:.6f}, {K_PLUS_0618:.6f}")
    print(f"  K_GRID_DEFAULT={np.round(K_GRID_DEFAULT, 6).tolist()}")
    print(f"  mean_w(k={K_MINUS_0618:.4f})={gap_weights(primes, K_MINUS_0618).mean():.6f}")

    k_star = k_from_mean_weight_target(first_primes(10_000), target=0.5)
    print(f"  k* for <w>=1/2 on 10k primes: {k_star:.6f}")

    zpath = resolve_zero_file()
    zeros = load_zeros(10, path=zpath)
    info = zeros_info()
    print(f"  zeros source={info['source']}")
    print(f"  first 5 zeros={zeros[:5]}")
    assert abs(zeros[0] - 14.1347) < 0.01

    mu = mobius_mu_upto(10)
    # μ(1)=1, μ(2)=-1, μ(3)=-1, μ(4)=0, μ(6)=1
    assert mu[1] == 1 and mu[2] == -1 and mu[4] == 0 and mu[6] == 1

    d = weight_diagnostics(primes, -1.5, w_floor=0.05)
    print(f"  k=-1.5 floor diag: mean_w={d['mean_w']:.4f} frac_at_floor={d['frac_at_floor']:.3f}")

    h = header_lines(
        script="smoke_test_common.py",
        structure="common",
        channel="B",
        seed=137,
        k=K_DESIGN,
        psi="na",
        extra={"n_primes": 20, "n_zeros": 10},
    )
    print("  header sample:")
    for line in h:
        print(f"    {line}")

    print("=== OK ===")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
