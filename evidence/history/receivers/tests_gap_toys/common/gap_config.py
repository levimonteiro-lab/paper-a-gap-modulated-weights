"""Shared config for gap investigation (A Julia / B N-body / C spectral).

Unified comparative protocol (paper-aligned):
  1. zeros ON in dynamical toys (spectral structure in the drive)
  2. S1 always for comparative runs (amplitude not a confounder)
  3. spectral metrics: R_E, H_spec, R_delta (triad leakage)
  4. dynamical metrics: KE_late (N-body), escape_frac (Julia)
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

K_DESIGN = -0.5
K_GRID = [-1.5, -1.0, -0.75, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0]
FLOOR_DEFAULT = 0.05

# Regimes
COLD_LINEAR = "gap_floor"  # canonical linear gap + floor (dynamics default)
TURBULENT_RMS = "exp_gap_rms"  # gaps → centered exp(k·x) → RMS
CONTROLS = ["uniform", "shuffle"]

# Pass schemes
PASS1_SCHEMES = [COLD_LINEAR, "uniform", "shuffle"]
PASS2_SCHEMES = [COLD_LINEAR, TURBULENT_RMS, "uniform", "shuffle"]
JULIA_SCHEMES = [COLD_LINEAR, TURBULENT_RMS, "uniform", "shuffle"]
SPECTRAL_SCHEMES = [COLD_LINEAR, "gap", TURBULENT_RMS, "uniform", "shuffle", "power", "log"]

REGIME_LABEL = {
    "gap": "cold/linear (no floor)",
    "gap_floor": "cold/linear",
    "exp_gap_rms": "turbulent/RMS",
    "uniform": "control/uniform",
    "shuffle": "control/shuffle",
    "power": "non-gap p^k",
    "log": "control/log",
}

N_PRIMES_TOY = 40
N_ZEROS_PROBE = 20
# Comparative default: S1 only (use --norms none,S1 to also run raw)
DEFAULT_NORMS = "S1"
# Dynamical toys: zeros channel on by default
DEFAULT_USE_ZEROS = True
LATE_FRAC = 0.25
V_CRIT = 100.0
SEED0 = 137
# N-body integration horizon: never shorter than 40
T_FINAL_NBODY_MIN = 40.0
T_FINAL_NBODY = 40.0
assert T_FINAL_NBODY >= T_FINAL_NBODY_MIN

# Metric packs (for summaries / decision tables)
SPECTRAL_METRICS = ("R_E", "H_spec", "R_delta")
DYN_NBODY_METRICS = ("KE_late", "cluster_frac", "escaped")
DYN_JULIA_METRICS = ("escape_frac", "mean_escape_iter", "esc_p90", "esc_p95")


def seeds(n: int) -> list[int]:
    return list(range(SEED0, SEED0 + n))
