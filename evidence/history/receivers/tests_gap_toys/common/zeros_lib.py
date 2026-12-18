"""
Load nontrivial zeta zeros (imaginary parts γ_n).

Search order (first hit wins):
  1) explicit path argument
  2) _common/data/zeta_zeros_500.txt
  3) Drafting/zeta_zeros_500.txt (parent of tests_revalidation)
  4) cwd / zeta_zeros_500.txt

Never silently invent a long list without saying so: if fallback is used,
load_zeros(..., allow_fallback=True) prints a warning. Default allow_fallback=False
raises FileNotFoundError so tests fail loudly instead of using wrong data.
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional, Sequence, Union

import numpy as np

_COMMON_DIR = Path(__file__).resolve().parent
_DATA_DIR = _COMMON_DIR / "data"
_DEFAULT_NAME = "zeta_zeros_500.txt"

# Short emergency list only if allow_fallback=True (first 50 Im ρ)
_FALLBACK_50 = np.array(
    [
        14.134725, 21.022040, 25.010858, 30.424876, 32.935062,
        37.586178, 40.918719, 43.327073, 48.005151, 49.773832,
        52.970321, 56.446248, 59.347044, 60.831779, 65.112544,
        67.079811, 69.546402, 72.067158, 75.704691, 77.144840,
        79.337375, 82.910381, 84.735493, 87.425275, 88.809111,
        92.491899, 94.651344, 95.870634, 98.831194, 101.317851,
        103.725538, 105.446623, 107.168611, 111.029536, 111.874659,
        114.320221, 116.226680, 118.790783, 121.370125, 122.946829,
        124.256819, 127.516684, 129.578704, 131.087688, 133.497737,
        134.756510, 138.116042, 139.736209, 141.123707, 143.111846,
    ],
    dtype=np.float64,
)


def default_zero_candidates() -> list[Path]:
    here = Path(__file__).resolve().parent
    return [
        here / _DEFAULT_NAME,
        here / "data" / _DEFAULT_NAME,
        Path.cwd() / _DEFAULT_NAME,
    ]


def resolve_zero_file(path: Optional[Union[str, Path]] = None) -> Path:
    if path is not None:
        p = Path(path)
        if not p.is_file():
            raise FileNotFoundError(f"zeta zeros file not found: {p}")
        return p.resolve()
    for cand in default_zero_candidates():
        if cand.is_file():
            return cand.resolve()
    tried = "\n  ".join(str(c) for c in default_zero_candidates())
    raise FileNotFoundError(
        "No zeta zeros file found. Place zeta_zeros_500.txt in _common/data/ "
        f"or Drafting/.\nTried:\n  {tried}"
    )


def load_zeros(
    n: Optional[int] = None,
    *,
    path: Optional[Union[str, Path]] = None,
    allow_fallback: bool = False,
) -> np.ndarray:
    """
    Load sorted positive imaginary parts.

    Parameters
    ----------
    n : if set, return only the first n zeros
    path : optional explicit file
    allow_fallback : if True and file missing, use embedded 50 zeros (prints warning)
    """
    try:
        zpath = resolve_zero_file(path)
        z = np.loadtxt(zpath, dtype=np.float64).ravel()
        z = z[np.isfinite(z) & (z > 0)]
        z = np.sort(z)
        source = str(zpath)
    except FileNotFoundError:
        if not allow_fallback:
            raise
        print("[zeros] WARNING: using embedded FALLBACK_50 — not for paper numbers")
        z = _FALLBACK_50.copy()
        source = "FALLBACK_50"

    if n is not None:
        if n > z.size:
            raise ValueError(f"requested n={n} zeros but only {z.size} available from {source}")
        z = z[: int(n)]

    # stash source for reports
    load_zeros.last_source = source  # type: ignore[attr-defined]
    load_zeros.last_count = int(z.size)  # type: ignore[attr-defined]
    return np.asarray(z, dtype=np.float64)


def zeros_info() -> dict:
    """Metadata from the last successful load_zeros call."""
    return {
        "source": getattr(load_zeros, "last_source", None),
        "count": getattr(load_zeros, "last_count", None),
    }
