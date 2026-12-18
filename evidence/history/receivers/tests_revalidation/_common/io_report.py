"""
Standard report headers and table writers for revalidation tests.

Every .txt report should start with header_lines(...) so runs are auditable.
"""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Mapping, Optional, Sequence, Union

import numpy as np

REPORTS_DIR = Path(__file__).resolve().parent.parent / "reports"
FIGURES_DIR = REPORTS_DIR / "figures"


def ensure_report_dirs() -> None:
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)


def header_lines(
    *,
    script: str,
    structure: str,
    channel: str,
    seed: Optional[int] = None,
    k: Optional[float] = None,
    psi: Optional[str] = None,
    extra: Optional[Mapping[str, Any]] = None,
) -> list[str]:
    """
    Build key=value header lines (no blank line until caller adds one).

    structure: arithmetic|nbody|thomson|julia|mandelbrot|common
    channel: B|P|Z|M|O|P+Z|...
    psi: on|off|na
    """
    lines = [
        f"timestamp_utc={datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
        f"script={script}",
        f"structure={structure}",
        f"channel={channel}",
    ]
    if seed is not None:
        lines.append(f"seed={seed}")
    if k is not None:
        lines.append(f"k={k}")
    if psi is not None:
        lines.append(f"psi={psi}")
    if extra:
        for key, val in extra.items():
            lines.append(f"{key}={val}")
    return lines


def write_report(
    path: Union[str, Path],
    header: Sequence[str],
    columns: Sequence[str],
    rows: Iterable[Sequence[Any]],
    *,
    comment: Optional[str] = None,
) -> Path:
    """Write header + tab-separated table."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        for line in header:
            f.write(line.rstrip() + "\n")
        if comment:
            f.write(f"# {comment}\n")
        f.write("\t".join(columns) + "\n")
        for row in rows:
            f.write("\t".join(_fmt(x) for x in row) + "\n")
    return path.resolve()


def write_npz(
    path: Union[str, Path],
    **arrays: Any,
) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(path, **arrays)
    return path.resolve()


def _fmt(x: Any) -> str:
    if isinstance(x, (float, np.floating)):
        return repr(float(x))
    return str(x)


def print_header(header: Sequence[str]) -> None:
    print("--- report header ---")
    for line in header:
        print(line)
    print("---------------------")
