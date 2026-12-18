"""
Shared defaults for revalidation tests.

Change values here only with a diary entry in STATUS_E_PASSO_A_PASSO.md.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .weights import K_DESIGN, K_GRID_DEFAULT, K_MINUS_0618, K_PLUS_0618

# Paths
COMMON_DIR = Path(__file__).resolve().parent
ROOT_DIR = COMMON_DIR.parent  # tests_revalidation/
DRAFTING_DIR = ROOT_DIR.parent
DATA_DIR = COMMON_DIR / "data"
REPORTS_DIR = ROOT_DIR / "reports"
FIGURES_DIR = REPORTS_DIR / "figures"

# Seeds (same seed across A/B lines)
SEED_DEFAULT = 137
SEED_WEIGHTS = 137
SEED_CRITICAL = 137
SEED_NBODY = 137

# Arithmetic defaults
N_PRIMES_DEFAULT = 200
N_ZEROS_PROBE = 10          # first zeros for critical-line table style
N_ZEROS_SINE = 200
W_FLOOR_DYNAMICS = 0.05     # only for dynamical toys; Dirichlet may use None
W_FLOOR_DIRICHLET = None    # allow negative weights in T(s)

# Official grids (already includes ±0.618… as ordinary probe points)
K_GRID = K_GRID_DEFAULT
K_DESIGN_VALUE = K_DESIGN

# Channels (labels only)
CHANNEL_BASE = "B"
CHANNEL_PRIMES = "P"
CHANNEL_ZETA = "Z"
CHANNEL_MOBIUS = "M"
CHANNEL_OTHER = "O"


def channel_label(*parts: str) -> str:
    """Build channel string like P+Z+M; empty -> B."""
    parts = tuple(p for p in parts if p)
    return "+".join(parts) if parts else CHANNEL_BASE
