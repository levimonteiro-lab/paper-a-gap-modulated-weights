"""Local shim: no dependency on tests_revalidation/_common."""
from __future__ import annotations

from weights_lib import (  # noqa: F401
    K_DESIGN,
    first_primes,
    gap_weights,
    log_weights,
    random_gap_weights,
    uniform_weights,
)
from weights_extra import (  # noqa: F401
    exp_gap_weights,
    power_prime_weights,
    rms_normalize,
)
from zeros_lib import load_zeros  # noqa: F401


def mobius_mu_upto(n: int):
    """Minimal Möbius stub (unused in weight-scheme A/B)."""
    import numpy as np

    mu = np.zeros(n + 1, dtype=np.float64)
    mu[1] = 1.0
    return mu


def resolve_weight_mode(
    primes,
    mode: str,
    k: float,
    *,
    w_floor=0.05,
    seed: int = 137,
):
    """
    Canonical and non-canonical weight factories.

    gap          : paper linear 1 + k g/log p
    gap_rms      : same + RMS
    exp_gap      : exp(k * centered g/log p)
    exp_gap_rms  : exp_gap + RMS
    power        : p**k
    power_rms    : p**k + RMS
    uniform, log, shuffle
    """
    import numpy as np

    mode = (mode or "gap").lower().replace("-", "_")
    # explicit no-floor / floor flags in mode name
    if mode in ("gap_nofloor", "gap_unc", "canonical_nofloor"):
        return gap_weights(primes, k, w_floor=None)
    if mode in ("gap", "prime_gap", "canonical", "gap_floor"):
        return gap_weights(primes, k, w_floor=w_floor if w_floor is not None else 0.05)
    if mode in ("gap_rms", "canonical_rms"):
        wf = w_floor if w_floor is not None else 0.05
        return rms_normalize(gap_weights(primes, k, w_floor=wf))
    if mode in ("exp_gap", "exp"):
        return exp_gap_weights(primes, k, w_floor=None, rms=False)
    if mode in ("exp_gap_rms", "exp_rms"):
        return exp_gap_weights(primes, k, w_floor=None, rms=True)
    if mode in ("power", "power_k", "pk", "plasma"):
        return power_prime_weights(primes, k, w_floor=w_floor, rms=False)
    if mode in ("power_rms", "pk_rms"):
        return power_prime_weights(primes, k, w_floor=w_floor, rms=True)
    if mode in ("uniform", "uni", "ones"):
        return uniform_weights(primes)
    if mode in ("log", "logarithmic"):
        w = log_weights(primes)
        if w_floor is not None:
            w = np.maximum(w, float(w_floor))
        return w
    if mode in ("shuffle", "random_gap", "random"):
        return random_gap_weights(
            primes, k, seed=seed, w_floor=w_floor, mode="shuffle"
        )
    raise ValueError(f"unknown weight mode: {mode}")
