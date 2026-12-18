#!/usr/bin/env python3
"""
Three-panel figure for the paper:
  (a) R_E^{raw} vs N_p  (truncation curve, unconstrained)
  (b) R_delta^{S1} vs k  (comprehensive audit grid)
  (c) KE_late vs k       (N-body toys under S1)

Clear legends on normalisation mode.
"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent  # .../temp/00_arithmetic
TEMP = HERE.parent  # .../temp
DRAFT = TEMP.parent  # .../Drafting
REPORTS = TEMP / "reports"
TOYS = DRAFT / "tests_gap_toys"
WS = DRAFT / "tests_weight_schemes" / "reports"

# ---- load (a) truncation R_E raw vs N_p ----
re_path = REPORTS / "u_curve_RE_vs_Np_z10_floor0.05.csv"
if not re_path.is_file():
    re_path = DRAFT / "tests_revalidation" / "reports" / "u_curve_RE_vs_Np_z10_floor0.05.csv"

with re_path.open(encoding="utf-8") as f:
    rows_a = list(csv.DictReader(f))
Np = np.array([float(r["N_p"]) for r in rows_a])
RE_raw = np.array([float(r["R_E"]) for r in rows_a])

# ---- load (b) audit R_delta S1 vs k ----
audit_path = HERE / "comprehensive_audit_results.csv"
with audit_path.open(encoding="utf-8") as f:
    rows_b = list(csv.DictReader(f))
k_b = np.array([float(r["k"]) for r in rows_b])
rd_gap = np.array([float(r["R_delta_S1"]) for r in rows_b])
rd_shuf_m = np.array([float(r["shuf_R_delta_mean"]) for r in rows_b])
rd_shuf_s = np.array([float(r["shuf_R_delta_std"]) for r in rows_b])
floor = np.array([100 * float(r["frac_floor"]) for r in rows_b])
# uniform R_delta under S1 at k=0 equals uniform always (same after S1 of ones)
rd_uni = float(next(r["R_delta_S1"] for r in rows_b if abs(float(r["k"])) < 1e-12))

# ---- load (c) KE_late vs k under S1 ----
ke_path = WS / "summary_nbody_lean.csv"
# fallback: gap toys only at k=-0.5
with ke_path.open(encoding="utf-8") as f:
    rows_c = [
        r
        for r in csv.DictReader(f)
        if r.get("metric") == "KE_late"
        and r.get("norm") == "S1"
        and float(r.get("amp_scale", 1)) == 1.0
        and r.get("toy", "nbody") in ("nbody", "")
    ]

schemes_c = ["gap_floor", "uniform", "shuffle", "exp_gap_rms"]
colors = {
    "gap_floor": "#2ca02c",
    "uniform": "#1f77b4",
    "shuffle": "#7f7f7f",
    "exp_gap_rms": "#d62728",
}
labels = {
    "gap_floor": r"gap floor (S1)",
    "uniform": r"uniform (S1)",
    "shuffle": r"shuffle (S1)",
    "exp_gap_rms": r"exp\_gap\_rms (S1)",
}

# ---- figure ----
fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0))

# (a)
ax = axes[0]
ax.semilogx(Np, RE_raw, "o-", color="#1f77b4", lw=2, ms=5, label=r"$R_E^{\mathrm{raw}}$ (unconstrained)")
ax.axhline(1.0, color="k", ls=":", lw=0.9, alpha=0.5)
ax.set_xlabel(r"$N_p$ (truncation)")
ax.set_ylabel(r"$R_E^{\mathrm{raw}} = \langle E_{\mathrm{uni}}\rangle/\langle E_{\mathrm{gap}}\rangle$")
ax.set_title(r"(a) Truncation curve — raw / unconstrained")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8, loc="best")
ax.text(
    0.03,
    0.04,
    r"norm: \textbf{none (raw)}" "\n" r"floor $0.05$, $N_z=10$",
    transform=ax.transAxes,
    fontsize=7.5,
    va="bottom",
    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.7", alpha=0.9),
)

# (b)
ax = axes[1]
ax.plot(k_b, rd_gap, "g-o", ms=3.5, lw=2, label=r"gap $R_\delta^{S1}$")
ax.plot(k_b, rd_shuf_m, "k--", lw=1.5, label=r"shuffle mean $R_\delta^{S1}$")
ax.fill_between(
    k_b,
    rd_shuf_m - rd_shuf_s,
    rd_shuf_m + rd_shuf_s,
    color="k",
    alpha=0.12,
    label=r"shuffle $\pm$std ($N=10$)",
)
ax.axhline(rd_uni, color="orange", ls=":", lw=1.5, label=r"uniform $R_\delta^{S1}$")
ax.axvline(-0.5, color="crimson", ls="--", lw=1.0, label=r"design $k=-0.5$")
# shade non design-valid floor > 20%
ax2 = ax.twinx()
ax2.fill_between(
    k_b,
    0,
    floor,
    where=floor > 20,
    color="red",
    alpha=0.08,
    label=r"Floor $>20\%$ (not design-valid)",
)
ax2.plot(k_b, floor, color="red", alpha=0.35, lw=1.0)
ax2.set_ylabel("Floor saturation (%)", color="red", fontsize=8)
ax2.tick_params(axis="y", labelcolor="red", labelsize=7)
ax2.set_ylim(0, 100)
ax.set_xlabel(r"$k$")
ax.set_ylabel(r"$R_\delta^{S1}$")
ax.set_title(r"(b) Triad leakage under $S1$ budget")
ax.grid(True, alpha=0.3)
# merge legends
h1, l1 = ax.get_legend_handles_labels()
h2, l2 = ax2.get_legend_handles_labels()
ax.legend(h1 + h2, l1 + l2, fontsize=6.5, loc="upper left")
ax.text(
    0.97,
    0.04,
    r"norm: \textbf{S1 equalised}" "\n" r"$S1_{\mathrm{REF}}$ @ $k=-0.5$" "\n" r"$N_p=100$, $N_z=30$",
    transform=ax.transAxes,
    fontsize=7.5,
    va="bottom",
    ha="right",
    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.7", alpha=0.9),
)

# (c)
ax = axes[2]
for sch in schemes_c:
    pts = sorted(
        [r for r in rows_c if r["scheme"] == sch],
        key=lambda z: float(z["k"]),
    )
    if not pts:
        continue
    kk = np.array([float(p["k"]) for p in pts])
    mu = np.array([float(p["mean"]) for p in pts])
    sd = np.array([float(p["std"]) for p in pts])
    ax.errorbar(
        kk,
        mu,
        yerr=sd,
        fmt="o-",
        color=colors.get(sch, "C0"),
        lw=1.8 if sch == "gap_floor" else 1.2,
        ms=4,
        capsize=2,
        label=labels.get(sch, sch),
    )
ax.axvline(-0.5, color="crimson", ls="--", lw=1.0)
ax.set_xlabel(r"$k$")
ax.set_ylabel(r"$\mathrm{KE_{late}}$ (mean $\pm$ std)")
ax.set_title(r"(c) $N$-body $\mathrm{KE_{late}}$ under $S1$")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=7, loc="best")
ax.text(
    0.03,
    0.04,
    r"norm: \textbf{S1 equalised}" "\n" r"zeros ON; $\psi$ OFF" "\n" r"toy $N_p$ (lean protocol)",
    transform=ax.transAxes,
    fontsize=7.5,
    va="bottom",
    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.7", alpha=0.9),
)

fig.suptitle(
    r"Raw vs $S1$ diagnostics: truncation $R_E^{\mathrm{raw}}$, "
    r"triad $R_\delta^{S1}$, and dynamical $\mathrm{KE_{late}}$ under $S1$",
    fontsize=11,
    y=1.02,
)
fig.tight_layout()

out1 = HERE / "panel_RE_raw_Rdelta_S1_KE.png"
out2 = DRAFT / "temp" / "reports" / "figures" / "panel_RE_raw_Rdelta_S1_KE.png"
out2.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out1, dpi=180, bbox_inches="tight")
fig.savefig(out2, dpi=180, bbox_inches="tight")
plt.close(fig)
print(f"Saved:\n  {out1}\n  {out2}")
print(f"(a) source: {re_path.name}  n={len(Np)}")
print(f"(b) source: {audit_path.name}  n_k={len(k_b)}")
print(f"(c) source: {ke_path.name}  rows={len(rows_c)}")
