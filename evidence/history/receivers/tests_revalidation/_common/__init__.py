"""
Shared utilities for paper revalidation tests.

Usage (from any test script under tests_revalidation/):

    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from _common import first_primes, gap_weights, load_zeros, header_lines
"""

from .config import (
    CHANNEL_BASE,
    CHANNEL_MOBIUS,
    CHANNEL_OTHER,
    CHANNEL_PRIMES,
    CHANNEL_ZETA,
    DATA_DIR,
    FIGURES_DIR,
    K_DESIGN_VALUE,
    K_GRID,
    N_PRIMES_DEFAULT,
    N_ZEROS_PROBE,
    REPORTS_DIR,
    SEED_DEFAULT,
    W_FLOOR_DIRICHLET,
    W_FLOOR_DYNAMICS,
    channel_label,
)
from .io_report import (
    ensure_report_dirs,
    header_lines,
    print_header,
    write_npz,
    write_report,
)
from .mobius import mobius_mu_upto, mobius_support
from .weights import (
    K_DESIGN,
    K_GRID_DEFAULT,
    K_MINUS_0618,
    K_PLUS_0618,
    K_PM618,
    first_primes,
    gap_weights,
    k_from_mean_weight_target,
    log_weights,
    mean_weight,
    prime_gaps,
    primes_up_to,
    random_gap_weights,
    uniform_weights,
    weight_diagnostics,
)
from .zeros import load_zeros, resolve_zero_file, zeros_info

__all__ = [
    "CHANNEL_BASE",
    "CHANNEL_MOBIUS",
    "CHANNEL_OTHER",
    "CHANNEL_PRIMES",
    "CHANNEL_ZETA",
    "DATA_DIR",
    "FIGURES_DIR",
    "K_DESIGN",
    "K_DESIGN_VALUE",
    "K_GRID",
    "K_GRID_DEFAULT",
    "K_MINUS_0618",
    "K_PLUS_0618",
    "K_PM618",
    "N_PRIMES_DEFAULT",
    "N_ZEROS_PROBE",
    "REPORTS_DIR",
    "SEED_DEFAULT",
    "W_FLOOR_DIRICHLET",
    "W_FLOOR_DYNAMICS",
    "channel_label",
    "ensure_report_dirs",
    "first_primes",
    "gap_weights",
    "header_lines",
    "k_from_mean_weight_target",
    "load_zeros",
    "log_weights",
    "mean_weight",
    "mobius_mu_upto",
    "mobius_support",
    "prime_gaps",
    "primes_up_to",
    "print_header",
    "random_gap_weights",
    "resolve_zero_file",
    "uniform_weights",
    "weight_diagnostics",
    "write_npz",
    "write_report",
    "zeros_info",
]
