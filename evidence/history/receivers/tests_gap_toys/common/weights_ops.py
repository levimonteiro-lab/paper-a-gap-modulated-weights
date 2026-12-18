"""Weight factory + S1 normalisation + spectral diagnostics (shared).

Protocol (paper-aligned toy layer):
  - S1 equalisation mandatory for comparative claims
  - spectral: R_E, H_spec, R_delta (triad leakage)
  - dynamical (A/B): KE_late, escape_frac  (zeros channel ON)
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from local_common import first_primes, load_zeros, resolve_weight_mode  # noqa: E402
from gap_config import COLD_LINEAR, FLOOR_DEFAULT  # noqa: E402


def make_weights(scheme: str, primes: np.ndarray, k: float, seed: int) -> np.ndarray:
    sch = scheme.lower().replace("-", "_")
    if sch in ("gap", "gap_nofloor", "canonical"):
        return resolve_weight_mode(primes, "gap_nofloor", k, w_floor=None, seed=seed)
    if sch in ("exp_gap", "exp_gap_rms", "power"):
        return resolve_weight_mode(primes, sch, k, w_floor=None, seed=seed)
    if sch == "gap_floor":
        return resolve_weight_mode(primes, "gap_floor", k, w_floor=FLOOR_DEFAULT, seed=seed)
    return resolve_weight_mode(primes, sch, k, w_floor=FLOOR_DEFAULT, seed=seed)


def S1_budget(primes: np.ndarray, w: np.ndarray) -> float:
    return float(np.sum(np.abs(w) / np.sqrt(primes)))


def normalize_weights(primes, w, w_ref, method: str) -> np.ndarray:
    method = (method or "none").lower()
    w = np.asarray(w, dtype=np.float64).copy()
    if method in ("none", "raw", ""):
        return w
    if method in ("s1", "budget"):
        s, s_ref = S1_budget(primes, w), S1_budget(primes, w_ref)
        return w if s < 1e-15 else w * (s_ref / s)
    if method in ("mean1", "mean"):
        m, m_ref = float(np.mean(w)), float(np.mean(w_ref))
        return w if abs(m) < 1e-15 else w * (m_ref / m)
    raise ValueError(method)


def weights_for_run(scheme: str, primes: np.ndarray, k: float, seed: int, norm: str):
    w_ref = make_weights(COLD_LINEAR, primes, k, seed=137)
    w_raw = make_weights(scheme, primes, k, seed)
    w = normalize_weights(primes, w_raw, w_ref, norm)
    floor = FLOOR_DEFAULT
    return w, w_ref, {
        "mean_w": float(np.mean(w)),
        "std_w": float(np.std(w)),
        "min_w": float(np.min(w)),
        "max_w": float(np.max(w)),
        "S1": S1_budget(primes, w),
        "S1_ref": S1_budget(primes, w_ref),
        "frac_neg": float(np.mean(w < 0)),
        "frac_floor": float(np.mean(np.abs(w - floor) < 1e-12 * max(1.0, floor))),
    }


def triad_leakage_R_delta(
    primes: np.ndarray,
    w: np.ndarray,
    delta: float = 0.1,
) -> float:
    """
    Near-resonant triad leakage under modal amplitudes a = w / (p^{1/2}+1).

    R_delta = sum W_delta |a_i a_j a_k| / (sum a^2)^{3/2}
    with W_delta = exp(-(p_i+p_j-p_k)^2 / (delta * target)^2) when
    |p_i+p_j - p_k| <= delta * (p_i+p_j).  O(N_p^2 log N_p).
    """
    primes = np.asarray(primes, dtype=np.float64)
    w = np.asarray(w, dtype=np.float64)
    a = w / (np.sqrt(primes) + 1.0)
    total = float(np.sum(a * a) + 1e-30)
    n = primes.size
    triad_sum = 0.0
    for i in range(n):
        pi = primes[i]
        ai = a[i]
        for j in range(i, n):
            target = pi + primes[j]
            tol = delta * target
            idx = int(np.searchsorted(primes, target))
            best = -1
            best_d = np.inf
            for cand in (idx - 1, idx):
                if 0 <= cand < n:
                    d = abs(primes[cand] - target)
                    if d < best_d:
                        best_d = d
                        best = cand
            if best < 0 or best_d > tol:
                continue
            w_delta = float(np.exp(-((best_d / (tol + 1e-9)) ** 2)))
            triad_sum += w_delta * abs(ai * a[j] * a[best])
    return float(triad_sum / (total ** 1.5))


def dirichlet_RE_H(
    primes: np.ndarray,
    w: np.ndarray,
    zeros: np.ndarray,
    w_uniform: np.ndarray | None = None,
) -> dict:
    """
    Linear spectral diagnostics at σ=1/2 on probe zeros:
      R_E = <E_uniform> / <E_scheme>
      H_spec = Shannon entropy of E over zeros.
    Pass w_uniform (e.g. S1-matched ones) so R_E is fair under equalised budget.
    """
    logp = np.log(primes)
    w_u = np.ones_like(w) if w_uniform is None else np.asarray(w_uniform, dtype=np.float64)
    Eg, Eu = [], []
    for t in zeros:
        z = np.exp((-0.5 - 1j * float(t)) * logp)
        Eg.append(abs(np.sum(w * z)) ** 2)
        Eu.append(abs(np.sum(w_u * z)) ** 2)
    Eg = np.asarray(Eg, float)
    Eu = np.asarray(Eu, float)
    p = Eg / (Eg.sum() + 1e-30)
    p = p[p > 0]
    return {
        "R_E": float(Eu.mean() / (Eg.mean() + 1e-30)),
        "H_spec": float(-np.sum(p * np.log(p))),
        "E_scheme_mean": float(Eg.mean()),
        "E_uniform_mean": float(Eu.mean()),
    }


def spectral_suite(
    primes: np.ndarray,
    w: np.ndarray,
    zeros: np.ndarray,
    norm: str,
    w_ref: np.ndarray | None = None,
    delta: float = 0.1,
) -> dict:
    """
    Full spectral pack used by A/B/C:
      R_E, H_spec (linear) + R_delta (nonlinear triad).
    Under S1, uniform baseline is also S1-rescaled to the same budget.
    """
    method = (norm or "none").lower()
    if method in ("s1", "budget"):
        if w_ref is None:
            w_ref = make_weights(COLD_LINEAR, primes, k=-0.5, seed=137)
        w_u = normalize_weights(primes, np.ones_like(w), w_ref, "s1")
    else:
        w_u = np.ones_like(w)
    dd = dirichlet_RE_H(primes, w, zeros, w_uniform=w_u)
    rd = triad_leakage_R_delta(primes, w, delta=delta)
    return {**dd, "R_delta": rd, "R_delta_delta": float(delta)}


def bootstrap_ci(x, n_boot=1000, alpha=0.05, seed=0):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return float("nan"), float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    boots = np.empty(n_boot)
    for i in range(n_boot):
        boots[i] = rng.choice(x, size=x.size, replace=True).mean()
    boots.sort()
    return float(x.mean()), float(boots[int(alpha / 2 * n_boot)]), float(boots[int((1 - alpha / 2) * n_boot)])
