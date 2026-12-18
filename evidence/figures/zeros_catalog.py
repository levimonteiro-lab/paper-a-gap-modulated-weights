#!/usr/bin/env python3
"""
Canonical Riemann-zero catalogue for Paper A.  SINGLE SOURCE OF TRUTH.

Replaces (a) the silent linspace-proxy fallback in spectral_audit_skeleton and
(b) the 8-zero literal array copy-pasted into 13 drive scripts.

Design rules, from ZERO_USAGE_AUDIT_2026-08-08.md:

  1. NO PROXY. If the table is missing this module raises. A paper number must
     never be produced from linspace(14.13, 100, n) because a path failed.
  2. Provenance is machine-checkable: sha256 + range are returned and belong in
     every meta.json.
  3. Zeros have TWO distinct roles and the module makes you name which one:
       - ordinate  : gamma as a HEIGHT, the argument t of a Dirichlet sum.
                     Use raw gamma. (master notes, sec:mirror-half)
       - band grid : gamma as a FREQUENCY, to be compared against {ln p}.
                     MUST be affinely mapped into the target band first.
                     (master notes, sec:three-ops; filter_zeros_band_matched_ANC)
     Mixing the two is the defect this module exists to prevent.
  4. Any claim of zero advantage requires a band-matched random control of equal
     cardinality; `random_band_control` provides it. (master notes, sec:limits)
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np

_HERE = Path(__file__).resolve().parent
_CANDIDATES = [
    _HERE.parent / "data" / "zeta_zeros_500.txt",     # canonical, in-repo
    _HERE / "zeta_zeros_500.txt",
    _HERE.parent.parent / "temp" / "_common" / "data" / "zeta_zeros_500.txt",
]

EXPECTED_SHA256_PREFIX = "69cbcdf8f37f6818"
EXPECTED_N = 500


class ZeroCatalogError(RuntimeError):
    """Raised when the real zero table cannot be loaded. Never fall back."""


def _locate() -> Path:
    for p in _CANDIDATES:
        if p.is_file():
            return p
    raise ZeroCatalogError(
        "Riemann zero table not found. Looked in:\n  "
        + "\n  ".join(str(p) for p in _CANDIDATES)
        + "\n\nRefusing to substitute a linspace proxy: paper numbers must come "
          "from the real ordinates. Restore data/zeta_zeros_500.txt."
    )


def catalog_info() -> dict:
    """Provenance block. Put this in every meta.json that uses zeros."""
    p = _locate()
    raw = p.read_bytes()
    z = np.loadtxt(p, dtype=float).ravel()
    z = np.sort(z[np.isfinite(z) & (z > 0)])
    return {
        "path": str(p),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "n_available": int(z.size),
        "range": [float(z[0]), float(z[-1])],
        "is_proxy": False,
    }


def load_zeros(n: int) -> np.ndarray:
    """First `n` ordinates gamma_1 < ... < gamma_n. Raises rather than guessing."""
    if n <= 0:
        raise ValueError(f"n must be positive, got {n}")
    p = _locate()
    z = np.loadtxt(p, dtype=float).ravel()
    z = np.sort(z[np.isfinite(z) & (z > 0)])
    if z.size < n:
        raise ZeroCatalogError(f"requested {n} zeros, table {p} has {z.size}")
    if z.size != EXPECTED_N:
        raise ZeroCatalogError(f"table {p} has {z.size} rows, expected {EXPECTED_N}")
    return z[:n]


# ----------------------------------------------------------------- role 1
def as_ordinates(n: int) -> np.ndarray:
    """gamma as HEIGHT (argument t of a Dirichlet sum). Raw, unmapped.

    Correct for: probing |T(sigma + i gamma)|, R_E / R_delta, zero-probed
    diagnostics. This is the role in Paper A C3.
    """
    return load_zeros(n)


# ----------------------------------------------------------------- role 2
def as_band_grid(n: int, band: tuple[float, float]) -> np.ndarray:
    """gamma as FREQUENCY, affinely mapped into `band`.

    Correct for: comparing a zero drive against a {ln p} drive, potential wells
    V(omega), D_zeta proximity, ANC probe grids -- anything where gamma has to
    live on the same axis as ln p.

    Using raw gamma here is the Achado-1 defect: gamma in [14.1, 43.3] against
    ln p in [0.69, 3.37] is a 13.6x band mismatch, so any energy comparison is
    confounded by frequency, not arithmetic.
    """
    lo, hi = float(band[0]), float(band[1])
    if not np.isfinite([lo, hi]).all() or hi <= lo:
        raise ValueError(f"invalid band {band!r}")
    g = load_zeros(n)
    if g[-1] == g[0]:
        raise ZeroCatalogError("degenerate zero span")
    a = (hi - lo) / (g[-1] - g[0])
    return a * (g - g[0]) + lo


def band_of(omega: np.ndarray) -> tuple[float, float]:
    """Band occupied by a reference drive, e.g. band_of(np.log(primes))."""
    omega = np.asarray(omega, dtype=float)
    return float(omega.min()), float(omega.max())


# ----------------------------------------------------------------- control
def random_band_control(n: int, band: tuple[float, float], seed: int,
                        min_sep: float | None = None) -> np.ndarray:
    """Mandatory falsification control: n random centres in the same band.

    master notes, sec:limits -- "Band-matched random controls remain mandatory
    whenever zero advantage is claimed."

    `min_sep` optionally enforces a minimum spacing so the control cannot win or
    lose purely by accidental clustering; pass e.g. 0.25 * mean spacing.
    """
    lo, hi = float(band[0]), float(band[1])
    rng = np.random.default_rng(seed)
    if min_sep is None:
        return np.sort(rng.uniform(lo, hi, size=n))
    for _ in range(10_000):
        c = np.sort(rng.uniform(lo, hi, size=n))
        if np.min(np.diff(c)) >= min_sep:
            return c
    raise ZeroCatalogError(
        f"could not place {n} centres in [{lo},{hi}] with min_sep={min_sep}"
    )


# ----------------------------------------------------------------- T4 spacing
def equispaced_band(n: int, band: tuple[float, float]) -> np.ndarray:
    """Strictly equispaced frequencies in `band` (maximal level repulsion)."""
    lo, hi = float(band[0]), float(band[1])
    if n <= 0 or hi <= lo:
        raise ValueError(f"invalid n/band n={n} band={band!r}")
    if n == 1:
        return np.array([0.5 * (lo + hi)])
    return np.linspace(lo, hi, n)


def gue_band_grid(n: int, band: tuple[float, float], seed: int) -> np.ndarray:
    """Synthetic GUE eigenvalue spectrum, affinely mapped into `band`.

    T4 falsification control (ZERO_USAGE_AUDIT / CANONICAL T4): if level
    repulsion — not zeta arithmetic — drives Thomson suppression, a GUE grid
    in the same band with equal power must reproduce the zero-grid effect.
    """
    lo, hi = float(band[0]), float(band[1])
    if n <= 0 or hi <= lo:
        raise ValueError(f"invalid n/band n={n} band={band!r}")
    rng = np.random.default_rng(seed)
    # GUE: Hermitian (A + A†)/√2 with complex Gaussian A
    A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    H = (A + A.conj().T) / np.sqrt(2.0)
    ev = np.sort(np.linalg.eigvalsh(H).real)
    if ev[-1] <= ev[0]:
        return equispaced_band(n, band)
    a = (hi - lo) / (ev[-1] - ev[0])
    return a * (ev - ev[0]) + lo


def bk_semiclassical(n: int) -> np.ndarray:
    """Berry-Keating semiclassical ordinates: invert the smooth zero count.

    N(T) = (T/2pi) ln(T/2pi) - T/2pi   solved for N(gamma_j) = j - 1/2.

    This is the SMOOTH part of the counting function only: it reproduces the
    mean density of the zeta ordinates (1.14% at n=100) and carries none of
    their fluctuations. That is exactly why it is useful as a control -- it
    separates the counting function from the local statistics, which in every
    other family in this repository vary together.

    NOT a Berry-Keating spectrum in any strong sense, and not evidence about
    the conjecture in either direction. See
    02.Engineering_Applications/PREREGISTRATION_BK_GRID.md.
    """
    out = np.empty(n, float)
    for j in range(1, n + 1):
        target = j - 0.5
        lo, hi = 1.0, 1.0e6
        for _ in range(300):                      # biseccao: N e monotona
            mid = 0.5 * (lo + hi)
            v = (mid / (2 * np.pi)) * np.log(mid / (2 * np.pi)) - mid / (2 * np.pi)
            if v < target:
                lo = mid
            else:
                hi = mid
        out[j - 1] = 0.5 * (lo + hi)
    return out


def bk_band_grid(n: int, band: tuple[float, float]) -> np.ndarray:
    """bk_semiclassical(n) affinely mapped into `band` (same map as as_band_grid).

    Deterministic, like `as_band_grid` and `equispaced_band`: report as a
    percentile of an ensemble, never against an ensemble median (checklist S6).
    """
    g = bk_semiclassical(n)
    lo, hi = float(band[0]), float(band[1])
    return lo + (g - g.min()) * (hi - lo) / (g.max() - g.min())


def beatty_raw(n: int, alpha: float) -> np.ndarray:
    """First n terms of the Beatty sequence floor(k*alpha), k=1..n.

    For irrational alpha>1 the sequence is strictly increasing and
    non-periodic — a deterministic irregular packing of the line.
    Used only as a third irregular non-random *grid shape* control
    (Paper C / SPECTRAL_DESIGN_RULE limitation), not as number theory of Beatty.
    """
    if n <= 0:
        raise ValueError(f"n must be positive, got {n}")
    if not np.isfinite(alpha) or alpha <= 1.0:
        raise ValueError(f"need irrational alpha>1, got {alpha}")
    k = np.arange(1, n + 1, dtype=float)
    return np.floor(k * float(alpha))


def beatty_band_grid(n: int, band: tuple[float, float],
                     alpha: float = float(np.sqrt(2.0))) -> np.ndarray:
    """Beatty sequence affinely mapped into `band` (same map as as_band_grid).

    Deterministic. Report as percentile of ensembles, never vs ensemble median (S6).
    Default alpha = sqrt(2). Companion alpha' = alpha/(alpha-1) is the dual Beatty
    partition of the integers; we use a single sequence as one grid.
    """
    g = beatty_raw(n, alpha)
    lo, hi = float(band[0]), float(band[1])
    if g[-1] <= g[0]:
        return equispaced_band(n, band)
    return lo + (g - g[0]) * (hi - lo) / (g[-1] - g[0])


def spacing_stats(omega: np.ndarray) -> dict:
    """Min / mean / CV of consecutive spacings (mechanism diagnostic)."""
    o = np.sort(np.asarray(omega, dtype=float))
    if len(o) < 2:
        return dict(min_sep=float("nan"), mean_sep=float("nan"), cv_sep=float("nan"))
    d = np.diff(o)
    m = float(np.mean(d))
    return dict(
        min_sep=float(np.min(d)),
        mean_sep=m,
        cv_sep=float(np.std(d, ddof=1) / m) if m > 0 and len(d) > 1 else 0.0,
    )


if __name__ == "__main__":
    info = catalog_info()
    print("catalogue:", info["path"])
    print("sha256   :", info["sha256"])
    print("n / range:", info["n_available"], info["range"])
    assert info["sha256"].startswith(EXPECTED_SHA256_PREFIX), "catalogue changed!"

    primes = np.array([2.0, 3, 5, 7, 11, 13, 17, 19, 23, 29])
    band = band_of(np.log(primes))
    print(f"\nln p band            : [{band[0]:.4f}, {band[1]:.4f}]")
    print(f"gamma raw (8)        : [{as_ordinates(8)[0]:.4f}, {as_ordinates(8)[-1]:.4f}]  <- role 1")
    gb = as_band_grid(8, band)
    print(f"gamma mapped (8)     : [{gb[0]:.4f}, {gb[-1]:.4f}]  <- role 2")
    rc = random_band_control(8, band, seed=0)
    print(f"random control (8)   : [{rc[0]:.4f}, {rc[-1]:.4f}]")
    print("\nOK")
