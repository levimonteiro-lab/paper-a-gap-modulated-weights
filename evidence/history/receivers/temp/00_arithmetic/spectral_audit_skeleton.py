#!/usr/bin/env python3
"""
Spectral audit skeleton — R_E, R_delta, H_spec, WSRLI, bootstrap CI
Aligned with dual audit protocol (gap weights, strict S1, k-sweep).
Optimized for manuscript generation.
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

# ============================================================
# CONFIG
# ============================================================
OUT = Path("audit_out")
OUT.mkdir(exist_ok=True)

N_P = 100
N_Z = 30          # number of zeta-zero probes
N_SHUFFLE = 10
N_BOOT = 1000
FLOOR = 0.05
K_GRID = np.round(np.arange(-2.50, 0.55, 0.25), 2)
# Design anchor for mean-weight / S1_REF calibration (paper: k ≈ -0.5).
# This is a *representative* operating point in the spectral neighbourhood
# of mild negative modulation — not a rigid lower bound, hard optimum, or
# minimisation constraint.  The full K_GRID explores the neighbourhood;
# validity near the anchor is further gated by floor saturation (≲20%).
K_DESIGN = -0.5
# Triad proximity δ (interpretation depends on TRIAD_MODE):
#   mode='log'    → absolute tolerance in log-frequency units (ln p)
#                   e.g. DELTA_TRIAD=0.1 means |Δω| ≤ 0.1  (≈ multiplicative
#                   factor e^{0.1}≈1.105 on products p_i p_j vs p_k)
#   mode='linear' → relative tolerance on additive primes
#                   |p_i+p_j−p_k| ≤ δ |p_i+p_j|
DELTA_TRIAD = 0.1
# Default triad scale: "log" = ω_p = log p (paper Dirichlet modes);
# "linear" = ω_p = p (legacy additive prime matching).
TRIAD_MODE = "log"
SEED = 42
# Parallelism: ProcessPool over k-grid and shuffle seeds (None = cpu_count)
N_WORKERS = None

# Single Generator API — do not call np.random.seed (avoids mixed RNGs).
# Use RNG / pass rng= into any routine that needs randomness.
RNG = np.random.default_rng(SEED)
EPS = float(np.finfo(float).eps)

# ============================================================
# PRIMES, GAPS, ZEROS (probes)
# ============================================================
def first_primes(n: int) -> np.ndarray:
    """First n primes via the sieve of Eratosthenes.

    Bound: for n≥6 use Dusart-style n(log n + log log n) with slack;
    expand and re-sieve until at least n primes are found.  Reliable for
    N_P up to 10^5–10^6; prefer sympy.primerange only if available elsewhere.
    """
    if n <= 0:
        return np.array([], dtype=float)
    if n == 1:
        return np.array([2.0])
    # Known small cases / safe lower bound for p_n
    if n < 6:
        limit = 15
    else:
        nn = float(n)
        # Rosser–Schoenfeld / Dusart style upper bound + margin
        limit = int(nn * (np.log(nn) + np.log(np.log(nn))) + max(100, int(0.1 * nn)))
        limit = max(limit, n * 2 + 10)

    while True:
        # Boolean sieve on [0, limit]
        sieve = np.ones(limit + 1, dtype=bool)
        sieve[0:2] = False
        rmax = int(limit**0.5) + 1
        for p in range(2, rmax):
            if sieve[p]:
                sieve[p * p :: p] = False
        found = np.flatnonzero(sieve)
        if found.size >= n:
            return found[:n].astype(float)
        # Expand: next bound ~ 1.25x, never stall
        limit = max(int(limit * 1.25) + 50, limit + n)

def preceding_gaps(primes: np.ndarray) -> np.ndarray:
    g = np.empty_like(primes)
    g[0] = 1.0  # convention g_2 = 1
    g[1:] = primes[1:] - primes[:-1]
    return g

primes = first_primes(N_P)
gaps = preceding_gaps(primes)
logp = np.log(primes)


def load_zeta_zeros(n: int, path=None) -> np.ndarray:
    """Load first n imaginary parts of nontrivial zeros (real tables).

    Search order: explicit path, local file, project _common/data.
    [ZERO_USAGE_AUDIT] NO linspace proxy. Missing table → raise FileNotFoundError.
    Paper numbers must never come from fake zeros with only a stdout WARNING.
    """
    here = Path(__file__).resolve().parent
    if path is not None:
        p = Path(path)
        if not p.is_file():
            raise FileNotFoundError(
                f"zeta zeros file not found: {p} — refusing linspace proxy (Z4)"
            )
        candidates = [p]
    else:
        candidates = [
            here / "zeta_zeros_500.txt",
            here.parent / "_common" / "data" / "zeta_zeros_500.txt",
            # portable relatives only — no absolute Windows path
            here.parent.parent / "Paper_A_Arithmetic_Spectral" / "data" / "zeta_zeros_500.txt",
            here.parent.parent / "tests_revalidation" / "_common" / "data" / "zeta_zeros_500.txt",
        ]
    tried = []
    for p in candidates:
        p = Path(p)
        tried.append(str(p))
        if not p.is_file():
            continue
        z = np.loadtxt(p, dtype=float).ravel()
        z = np.sort(z[np.isfinite(z) & (z > 0)])
        if z.size < n:
            raise ValueError(f"only {z.size} zeros in {p}, need {n}")
        print(f"Probes: {n} real zeta zeros from {p}  "
              f"(range [{z[0]:.4f}, {z[n-1]:.4f}])")
        return z[:n]
    raise FileNotFoundError(
        "zeta_zeros_500.txt not found — refusing linspace proxy "
        "(ZERO_USAGE_AUDIT Z4). Place the table under _common/data/ or "
        f"pass path=. Tried:\n  " + "\n  ".join(tried)
    )


gamma = load_zeta_zeros(N_Z)

# ============================================================
# WEIGHTS
# ============================================================
def weights_gap(k: float, floor: float | None = FLOOR) -> np.ndarray:
    """Canonical gap weights w = 1 + k g/log p.

    Parameters
    ----------
    floor :
        If not None, apply positivity floor max(w, floor).
        Paper dual-audit / S1 protocol uses floor=FLOOR (0.05).
        Pass floor=None for unconstrained (critical-line style) weights.
    """
    w = 1.0 + k * (gaps / logp)
    if floor is None:
        return w
    return np.maximum(w, floor)

def weights_uniform() -> np.ndarray:
    return np.ones(N_P)

def weights_shuffle(
    k: float,
    seed: int | None = None,
    floor: float = FLOOR,
    rng: np.random.Generator | None = None,
) -> np.ndarray:
    """Random-gap control: permute the true gap multiset onto fixed primes.

    Intentionally *destroys* the ordered pairing (p_n, g_n) while preserving
    the marginal multiset of gaps (same values, random assignment).

    Reproducibility: pass either ``rng`` or an explicit ``seed`` (spawned from
    the module RNG via ``default_rng(seed)``). Prefer a dedicated Generator
    for the ensemble rather than ``np.random.seed``.
    """
    if rng is None:
        if seed is None:
            raise ValueError("weights_shuffle requires seed= or rng=")
        rng = np.random.default_rng(seed)
    g_sh = rng.permutation(gaps)  # multiset preserved; pairing broken
    w = 1.0 + k * (g_sh / logp)
    return np.maximum(w, floor)

S1_REF_MIN = max(1e-12, 1000.0 * EPS)  # reject pathological / near-zero budgets


def S1_budget(w: np.ndarray, primes_arr: np.ndarray | None = None) -> float:
    p = primes if primes_arr is None else np.asarray(primes_arr, dtype=float)
    return float(np.sum(np.abs(w) * p ** (-0.5)))


def S1_normalize(w: np.ndarray, S1_ref: float, primes_arr: np.ndarray | None = None) -> np.ndarray:
    """Rescale w so S1(w) = S1_ref. Raises if S1_ref or S1(w) is invalid."""
    if not np.isfinite(S1_ref) or S1_ref <= S1_REF_MIN:
        raise ValueError(
            f"Invalid S1_ref={S1_ref!r}: must be finite and > {S1_REF_MIN}"
        )
    b = S1_budget(w, primes_arr=primes_arr)
    if not np.isfinite(b) or b <= S1_REF_MIN:
        raise ValueError(
            f"Invalid S1(w)={b!r}: cannot normalise (near-zero or non-finite budget)"
        )
    return np.asarray(w, dtype=float) * (S1_ref / b)

def floor_fraction(w: np.ndarray, floor: float = FLOOR, tol: float | None = None) -> float:
    """Fraction of weights at/below the floor (clipping / saturation).

    Pass pre-S1 weights (e.g. w_g_raw after max(·, floor)) so the audit
    reflects true floor hits, not an artefact of later rescaling.
    """
    if tol is None:
        tol = 100.0 * EPS
    return float(np.mean(w <= floor + tol))

# ------------------------------------------------------------------
# S1_REF protocol (paper dual-audit / S1 equalisation)
# ------------------------------------------------------------------
# Calibrate the reference budget on the *floored* design gap weights
# at k = K_DESIGN (representative anchor k≈-0.5, not a rigid bound):
#   w_ref = max(1 + k g/log p, FLOOR)   with FLOOR = 0.05
#   S1_REF = sum |w_ref| p^{-1/2}
# This matches the manuscript protocol: "w^ref = gap-floor design at k≈-0.5"
# (see sec:S1-budget / nonlin S1 audit).  Unconstrained (no-floor) S1_REF
# would differ slightly whenever any weight would have sat below FLOOR.
# All schemes in the S1 arm are then rescaled to this same S1_REF.
w_ref_design = weights_gap(K_DESIGN, floor=FLOOR)  # floor applied
S1_REF = S1_budget(w_ref_design)
if not np.isfinite(S1_REF) or S1_REF <= S1_REF_MIN:
    raise ValueError(
        f"S1_REF invalid ({S1_REF!r}): design-point budget must be finite "
        f"and > {S1_REF_MIN}. Check N_P, FLOOR, and weights_gap."
    )
print(
    f"S1_REF (gap k={K_DESIGN}, floor={FLOOR}) = {S1_REF:.6f}  "
    f"[f_floor={100*floor_fraction(w_ref_design):.1f}%]"
)

# ============================================================
# METRICS
# ============================================================
def dirichlet_T_energy(w: np.ndarray, t_probes: np.ndarray) -> float:
    """E = mean |sum w p^{-1/2 - i t}|^2 over probes."""
    amp = w * np.exp(-0.5 * logp)
    phases = np.exp(-1j * np.outer(t_probes, logp))
    T = phases @ amp
    return float(np.mean(T.real ** 2 + T.imag ** 2))

def spectral_entropy(w: np.ndarray, t_probes: np.ndarray) -> float:
    """Shannon entropy of |T|^2 distribution over probes (normalized).

    Amplitudes use amp = w * p^{-1/2} = w * exp(-0.5 log p).
    Probability mass: p = e / (e.sum() + eps) with eps = np.finfo(float).eps.
    """
    amp = w * np.exp(-0.5 * logp)
    phases = np.exp(-1j * np.outer(t_probes, logp))
    T = phases @ amp
    e = T.real ** 2 + T.imag ** 2
    p = e / (float(np.sum(e)) + EPS)
    # drop zeros for log stability (p can be ~0 if e~0)
    p = p[p > 0]
    return float(-np.sum(p * np.log(p + EPS)))

def _nearest_mode_indices(ω: np.ndarray, targets: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """For each target, nearest index in sorted 1-D ω and distance |ω[k]-target|.

    Prefers scipy.spatial.cKDTree when available; otherwise np.searchsorted
    on sorted ω (equivalent 1-D binning / binary search).
    """
    n = int(ω.size)
    try:
        from scipy.spatial import cKDTree  # type: ignore

        tree = cKDTree(ω.reshape(-1, 1))
        best_d, best = tree.query(targets.reshape(-1, 1), k=1)
        best = np.asarray(best, dtype=int).ravel()
        best_d = np.asarray(best_d, dtype=float).ravel()
        return best, best_d
    except Exception:
        # Fallback: searchsorted on sorted logp / ω (no SciPy required)
        idx = np.searchsorted(ω, targets)
        idx0 = np.clip(idx - 1, 0, n - 1)
        idx1 = np.clip(idx, 0, n - 1)
        d0 = np.abs(ω[idx0] - targets)
        d1 = np.abs(ω[idx1] - targets)
        use1 = d1 < d0
        best = np.where(use1, idx1, idx0)
        best_d = np.where(use1, d1, d0)
        return best, best_d


def R_delta_triad(
    w: np.ndarray,
    delta: float = DELTA_TRIAD,
    primes_arr: np.ndarray | None = None,
    mode: str = TRIAD_MODE,
) -> float:
    """Near-resonant triad leakage index R_δ.

    Units / scale
    -------------
    Modal amplitudes (dimensionless after S1 rescale of w):
        a_n = w_n / (p_n^{1/2} + 1)

    Matching coordinate ω (sorted ascending with primes):
      * mode='log'  (default, paper-aligned):
            ω_p = ln p   (natural log-frequency; dimensionless)
            resonance: |ω_i + ω_j − ω_k| ≤ δ
            with δ in **log-frequency units** (e.g. δ=0.1).
            Equivalent multiplicative band:
                e^{-δ} ≤ p_k / (p_i p_j) ≤ e^{+δ}
            Matches Dirichlet phases e^{-i t log p}.
      * mode='linear'  (legacy diagnostic):
            ω_p = p       (same units as primes)
            resonance: |p_i + p_j − p_k| ≤ δ |p_i + p_j|
            δ is **relative** (dimensionless).  Not the paper default.

    W_δ = exp(−(Δω / tol)²) with tol = δ (log) or δ|target| (linear).
    R_δ = Σ W_δ |a_i a_j a_k| / (Σ a²)^{3/2}  is scale-homogeneous in w.

    Implementation (vectorised O(n² log n)):
      targets = ω[i]+ω[j] for i≤j (triu of outer sum)
      nearest k via cKDTree if SciPy available, else searchsorted on sorted ω.
    """
    mode = (mode or "log").lower()
    if mode not in ("log", "linear"):
        raise ValueError(f"mode must be 'log' or 'linear', got {mode!r}")

    p = primes if primes_arr is None else np.asarray(primes_arr, dtype=float)
    w = np.asarray(w, dtype=float)
    if w.shape != p.shape:
        raise ValueError(f"w shape {w.shape} != primes shape {p.shape}")
    a = w / (np.sqrt(p) + 1.0)
    E = float(np.sum(a * a) + EPS)

    if mode == "log":
        ω = np.log(p)  # natural log-frequency; sorted with primes
    else:
        ω = p.copy()   # linear primes

    n = int(ω.size)
    if n == 0:
        return 0.0

    # Upper triangle (i ≤ j): n(n+1)/2 pairs — triu(add.outer(ω, ω))
    ii, jj = np.triu_indices(n)
    targets = ω[ii] + ω[jj]
    amp_ij = np.abs(a[ii] * a[jj])

    best, best_d = _nearest_mode_indices(ω, targets)

    # log: absolute δ in log-frequency units; linear: relative δ
    if mode == "log":
        tol = np.full_like(targets, float(delta) + EPS)
    else:
        tol = delta * np.abs(targets) + EPS

    hit = best_d <= tol
    if not np.any(hit):
        return 0.0

    Wd = np.exp(-((best_d[hit] / tol[hit]) ** 2))
    triad_sum = float(np.sum(Wd * amp_ij[hit] * np.abs(a[best[hit]])))
    return float(triad_sum / (E ** 1.5))


def bootstrap_ci(
    samples: np.ndarray,
    n_boot: int = N_BOOT,
    alpha: float = 0.05,
    rng: np.random.Generator | None = None,
):
    """Bootstrap CI of the sample mean (percentile method).

    Parameters
    ----------
    rng :
        Optional ``np.random.Generator``. Defaults to a child of module
        ``RNG`` (not ``np.random.seed``).

    Returns
    -------
    center, lo, hi
        Median of the bootstrap means; lower/upper percentile bounds
        at ``100*alpha/2`` and ``100*(1-alpha/2)`` via ``np.percentile``.
    """
    samples = np.asarray(samples, dtype=float)
    if samples.size == 0:
        return np.nan, np.nan, np.nan
    if rng is None:
        # Child stream from module Generator (never np.random.seed)
        rng = np.random.default_rng(SEED + 7)
    means = np.empty(n_boot, dtype=float)
    n = samples.size
    for i in range(n_boot):
        means[i] = float(np.mean(rng.choice(samples, size=n, replace=True)))
    lo = float(np.percentile(means, 100.0 * (alpha / 2.0)))
    hi = float(np.percentile(means, 100.0 * (1.0 - alpha / 2.0)))
    return float(np.median(means)), lo, hi

# ============================================================
# PARALLEL WORKERS (must be top-level for ProcessPoolExecutor / Windows spawn)
# ============================================================
# R_delta_triad is O(n² log n) with outer-sum + searchsorted/KDTree
# (not O(n³)).  N_P=100 is cheap; N_P~2000 is the practical limit for memory.
# Parallelism: ProcessPool over k (gap metrics) and over (k, seed) shuffles.


def _eval_gap_metrics(k: float) -> dict:
    """Gap/uniform metrics at one k under raw + S1 (no shuffle ensemble)."""
    k = float(k)
    w_g_raw = weights_gap(k)
    w_u_raw = weights_uniform()
    Eg_raw = dirichlet_T_energy(w_g_raw, gamma)
    Eu_raw = dirichlet_T_energy(w_u_raw, gamma)
    RE_raw = Eu_raw / (Eg_raw + EPS)
    w_g = S1_normalize(w_g_raw, S1_REF)
    w_u = S1_normalize(w_u_raw, S1_REF)
    Eg_S1 = dirichlet_T_energy(w_g, gamma)
    Eu_S1 = dirichlet_T_energy(w_u, gamma)
    RE_S1 = Eu_S1 / (Eg_S1 + EPS)
    return {
        "k": k,
        "RE_raw": RE_raw,
        "RE_S1": RE_S1,
        "H_S1": spectral_entropy(w_g, gamma),
        "Rd_S1": R_delta_triad(w_g, mode=TRIAD_MODE),
        "floor_pct": 100.0 * floor_fraction(w_g_raw),
    }


def _eval_shuffle_seed(item: tuple[float, int]) -> tuple[float, int, float]:
    """One shuffle seed at fixed k under S1 → (k, seed, R_delta)."""
    k, seed = float(item[0]), int(item[1])
    w = S1_normalize(weights_shuffle(k, seed=seed), S1_REF)
    rd = R_delta_triad(w, mode=TRIAD_MODE)
    return k, seed, rd


def _design_Rdelta_pair(_: None = None) -> tuple[float, float]:
    """(R_delta gap, R_delta uniform) at design k under S1."""
    w_design = S1_normalize(weights_gap(K_DESIGN), S1_REF)
    w_uni_S1 = S1_normalize(weights_uniform(), S1_REF)
    return (
        R_delta_triad(w_design, mode=TRIAD_MODE),
        R_delta_triad(w_uni_S1, mode=TRIAD_MODE),
    )


# ============================================================
# MAIN SWEEP + OUTPUT (skipped on import — unit tests)
# ============================================================
def main() -> None:
    import csv
    import json
    import os
    from collections import defaultdict
    from concurrent.futures import ProcessPoolExecutor, as_completed

    shuffle_seeds = list(range(N_SHUFFLE))  # explicit, reproducible ensemble

    k_grid_list = [float(k) for k in K_GRID]
    k_grid_str = ";".join(f"{k:.6g}" for k in k_grid_list)
    n_workers = N_WORKERS if N_WORKERS is not None else (os.cpu_count() or 2)
    n_workers = max(1, int(n_workers))

    # Protocol metadata written into every CSV row + side JSON
    # Required CSV metadata: S1_REF, SEED, K_GRID, N_BOOT
    protocol = {
        "N_P": int(N_P),
        "N_Z": int(N_Z),
        "N_SHUFFLE": int(N_SHUFFLE),
        "N_BOOT": int(N_BOOT),
        "FLOOR": float(FLOOR),
        "K_DESIGN": float(K_DESIGN),
        "K_DESIGN_note": (
            "Representative design anchor k≈-0.5 for mean-weight matching and "
            "S1_REF calibration; not a rigid lower bound or hard spectral limit. "
            "Neighbourhood flexibility is explored via K_GRID; design-valid "
            "points further require floor saturation ≲20%."
        ),
        "K_DESIGN_role": "anchor_representative",
        "DELTA_TRIAD": float(DELTA_TRIAD),
        "TRIAD_MODE": str(TRIAD_MODE),
        "SEED": int(SEED),
        "EPS": float(EPS),
        "N_WORKERS": int(n_workers),
        "parallel": "ProcessPoolExecutor over k-grid and shuffle (k,seed) pairs",
        "R_delta_complexity": "O(n^2 log n) vectorised outer-sum + searchsorted/KDTree",
        "rng_api": "numpy.random.Generator (default_rng)",
        "S1_REF": float(S1_REF),
        "S1_REF_MIN": float(S1_REF_MIN),
        "shuffle_seeds": shuffle_seeds,
        "bootstrap_seed_offset": int(SEED + 7),
        "K_GRID": k_grid_list,
        "weight_ref": "gap_floor at K_DESIGN (representative anchor k≈-0.5)",
        "triad_matching": (
            "log-frequency omega=ln p" if TRIAD_MODE == "log"
            else "linear omega=p (legacy)"
        ),
        "triad_units": (
            f"omega=ln p (log-frequency); delta={DELTA_TRIAD} absolute in log units "
            f"(|Δω|≤δ; multiplicative band e^{{-δ}}..e^{{+δ}})"
            if TRIAD_MODE == "log"
            else f"omega=p (prime units); delta={DELTA_TRIAD} relative on |p_i+p_j|"
        ),
        "delta_triad_interpretation": (
            "absolute_log_frequency" if TRIAD_MODE == "log" else "relative_linear"
        ),
        "zeros_n": int(len(gamma)),
        "zeros_range": [float(gamma[0]), float(gamma[-1])],
    }

    print(f"{'k':>7} {'RE_raw':>8} {'RE_S1':>8} {'H_S1':>7} {'Rd_S1':>8} {'Floor%':>7} {'Rd_sh':>8}")
    print("-" * 60)
    print(
        f"Parallel: ProcessPoolExecutor n_workers={n_workers}  "
        f"| k-jobs={len(k_grid_list)}  shuffle-jobs={len(k_grid_list)*len(shuffle_seeds)}  "
        f"| R_δ = O(N_P² log N_P) with N_P={N_P}"
    )

    # ---- Phase 1: gap metrics over k (process pool) ----
    # ---- Phase 2: shuffle (k, seed) pairs (same pool) ----
    shuffle_jobs = [(float(k), int(s)) for k in K_GRID for s in shuffle_seeds]
    gap_by_k: dict[float, dict] = {}
    shuf_by_k: dict[float, list[float]] = defaultdict(list)

    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        fut_gap = {ex.submit(_eval_gap_metrics, float(k)): float(k) for k in K_GRID}
        fut_sh = {ex.submit(_eval_shuffle_seed, job): job for job in shuffle_jobs}
        fut_des = ex.submit(_design_Rdelta_pair, None)

        for fut in as_completed(fut_gap):
            row = fut.result()
            gap_by_k[float(row["k"])] = row

        for fut in as_completed(fut_sh):
            k, seed, rd = fut.result()
            shuf_by_k[float(k)].append(float(rd))

        Rd_gap, Rd_uni = fut_des.result()

    # ---- Assemble rows (deterministic k order) + bootstrap CI on shuffles ----
    rows = []
    for k in k_grid_list:
        base = gap_by_k[k]
        rd_sh = np.asarray(shuf_by_k[k], dtype=float)
        # stable order not required for bootstrap; re-seed per k for reproducibility
        # seed must be non-negative (k can be < 0)
        k_boot = np.random.default_rng(
            (SEED + 7 + int(round((k + 10.0) * 1000))) % (2**32 - 1)
        )
        Rd_sh_mean, Rd_sh_lo, Rd_sh_hi = bootstrap_ci(rd_sh, rng=k_boot)

        row = {
            "k": k,
            "RE_raw": base["RE_raw"],
            "RE_S1": base["RE_S1"],
            "H_S1": base["H_S1"],
            "Rd_S1": base["Rd_S1"],
            "floor_pct": base["floor_pct"],
            "Rd_shuffle_mean": Rd_sh_mean,
            "Rd_shuffle_lo": Rd_sh_lo,
            "Rd_shuffle_hi": Rd_sh_hi,
            # required CSV metadata
            "S1_REF": protocol["S1_REF"],
            "SEED": protocol["SEED"],
            "K_GRID": k_grid_str,
            "N_BOOT": protocol["N_BOOT"],
            # additional reproducibility / protocol (same on every row)
            "N_P": protocol["N_P"],
            "N_Z": protocol["N_Z"],
            "N_SHUFFLE": protocol["N_SHUFFLE"],
            "FLOOR": protocol["FLOOR"],
            "K_DESIGN": protocol["K_DESIGN"],
            "K_DESIGN_role": protocol["K_DESIGN_role"],
            "K_DESIGN_note": protocol["K_DESIGN_note"],
            "DELTA_TRIAD": protocol["DELTA_TRIAD"],
            "TRIAD_MODE": protocol["TRIAD_MODE"],
            "EPS": protocol["EPS"],
            "N_WORKERS": protocol["N_WORKERS"],
            "shuffle_seeds": ";".join(str(s) for s in shuffle_seeds),
            "bootstrap_seed_offset": protocol["bootstrap_seed_offset"],
            "triad_matching": protocol["triad_matching"],
            "triad_units": protocol["triad_units"],
            "zeros_range": f"{protocol['zeros_range'][0]:.6f}:{protocol['zeros_range'][1]:.6f}",
        }
        rows.append(row)
        print(
            f"{k:7.2f} {row['RE_raw']:8.3f} {row['RE_S1']:8.3f} {row['H_S1']:7.3f} "
            f"{row['Rd_S1']:8.3f} {row['floor_pct']:6.1f}% {row['Rd_shuffle_mean']:8.3f}"
        )

    print(
        f"\nDesign k={K_DESIGN}: R_delta gap={Rd_gap:.4f}  "
        f"uniform={Rd_uni:.4f}  S1_REF={S1_REF:.4f}"
    )

    # ---- SAVE CSV + protocol JSON ----
    csv_path = OUT / "spectral_audit_k_sweep.csv"
    fieldnames = list(rows[0].keys())
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    print(f"CSV -> {csv_path}")

    meta_path = OUT / "spectral_audit_protocol.json"
    protocol["Rd_gap_design"] = float(Rd_gap)
    protocol["Rd_uni_design"] = float(Rd_uni)
    meta_path.write_text(json.dumps(protocol, indent=2), encoding="utf-8")
    print(f"Protocol -> {meta_path}")

    # ---- FIGURES ----
    k_arr = np.array([r["k"] for r in rows])
    RE_raw_arr = np.array([r["RE_raw"] for r in rows])
    RE_S1_arr = np.array([r["RE_S1"] for r in rows])
    Rd = np.array([r["Rd_S1"] for r in rows])
    Rd_sh = np.array([r["Rd_shuffle_mean"] for r in rows])
    Rd_lo = np.array([r["Rd_shuffle_lo"] for r in rows])
    Rd_hi = np.array([r["Rd_shuffle_hi"] for r in rows])
    H = np.array([r["H_S1"] for r in rows])
    fl = np.array([r["floor_pct"] for r in rows])

    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    ax.plot(k_arr, RE_raw_arr, "o-", lw=2, label=r"$R_E^{\mathrm{raw}}$")
    ax.plot(k_arr, RE_S1_arr, "s--", lw=2, label=r"$R_E^{S1}$")
    ax.axvline(K_DESIGN, color="crimson", ls=":", label=r"$k=-0.5$ design")
    ax.axhline(1.0, color="gray", ls="--", alpha=0.5)
    ax.set_xlabel(r"$k$")
    ax.set_ylabel(r"$R_E$")
    ax.set_title(r"Energy ratio vs $k$ (raw vs strict $S1$)")
    ax.legend()
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "RE_vs_k.png", dpi=160)
    plt.close()

    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    ax.plot(k_arr, Rd, "o-", lw=2, color="#1f77b4", label=r"$R_\delta$ gap $(S1)$")
    ax.plot(k_arr, Rd_sh, "^-.", color="#2ca02c", label=r"$R_\delta$ shuffle mean $(S1)$")
    ax.fill_between(k_arr, Rd_lo, Rd_hi, color="#2ca02c", alpha=0.2, label="shuffle bootstrap CI")
    ax.axhline(Rd_uni, color="#ff7f0e", ls="--", label=r"$R_\delta$ uniform $(S1)$")
    ax.axvline(K_DESIGN, color="crimson", ls=":", label=r"$k=-0.5$")
    ax.set_xlabel(r"$k$")
    ax.set_ylabel(r"$R_\delta$")
    ax.set_title(r"Triad leakage vs $k$ under strict $S1$")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "Rdelta_vs_k.png", dpi=160)
    plt.close()

    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    ax[0].plot(k_arr, fl, "o-", color="purple")
    ax[0].axvline(K_DESIGN, color="crimson", ls=":")
    ax[0].set_xlabel(r"$k$")
    ax[0].set_ylabel("Floor saturation [%]")
    ax[0].set_title("Floor audit")
    ax[0].grid(True, alpha=0.3)

    ax[1].plot(k_arr, H, "o-", color="teal", label=r"$H_{\mathrm{spec}}^{S1}$ (gap)")
    ax[1].axvline(K_DESIGN, color="crimson", ls=":")
    ax[1].set_xlabel(r"$k$")
    ax[1].set_ylabel(r"$H_{\mathrm{spec}}$")
    ax[1].set_title("Spectral entropy under $S1$")
    ax[1].grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "floor_Hspec_vs_k.png", dpi=160)
    plt.close()

    print(f"Figures -> {OUT}/RE_vs_k.png, Rdelta_vs_k.png, floor_Hspec_vs_k.png")
    print("Execution completed successfully.")


if __name__ == "__main__":
    main()
