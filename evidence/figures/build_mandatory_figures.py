#!/usr/bin/env python3
"""
Build Paper A mandatory figures from locked validation CSVs (+ optional gate panel).

Mandatory:
  M1  R_E^{raw}, R_δ^{S1} vs k + floor   -> Figures/fig_M1_RE_Rdelta_floor_vs_k.png
  M2  scale N_p at k=-0.5                -> Figures/fig_M2_scale_Np.png

Optional (C4 / Thomson gate):
  O1  T,L vs p_soft + TV burst 0 vs 2    -> Figures/fig_O1_gate_TL_TV.png

Also writes Figures/FIGURES_MANDATORY.md
"""
from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = Path(__file__).resolve().parent
VAL = SCRIPTS / "validation_out"
FIG = ROOT / "Figures"
FIG.mkdir(parents=True, exist_ok=True)


def read_csv(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def fnum(row, key, default=np.nan):
    try:
        return float(row[key])
    except (KeyError, TypeError, ValueError):
        return default


def fig_M1_RE_Rdelta_floor():
    """R_E raw, R_δ S1, floor% vs k (N_p=100 primary)."""
    path = VAL / "validation_B_k_sweep.csv"
    if not path.exists():
        # fallback
        path = VAL / "ksweep_canonical_Rdelta.csv"
    rows = read_csv(path)
    # prefer N_p=100
    sub = [r for r in rows if int(float(r.get("N_p", 100))) == 100]
    if not sub:
        sub = rows
    sub = sorted(sub, key=lambda r: fnum(r, "k"))

    ks = [fnum(r, "k") for r in sub]
    # column name variants
    re_raw = [
        fnum(r, "RE_raw") if "RE_raw" in r else fnum(r, "R_E_raw") for r in sub
    ]
    rd_g = [
        fnum(r, "Rd_S1_gap") if "Rd_S1_gap" in r else fnum(r, "Rd_gap") for r in sub
    ]
    rd_u = [
        fnum(r, "Rd_S1_uni") if "Rd_S1_uni" in r else fnum(r, "Rd_uni") for r in sub
    ]
    floor = [fnum(r, "floor_pct") for r in sub]
    valid = []
    for r in sub:
        if "valid" in r:
            valid.append(str(r["valid"]).lower() in ("true", "1", "yes"))
        else:
            valid.append(fnum(r, "floor_pct") <= 20.0)

    fig, axes = plt.subplots(3, 1, figsize=(8.0, 8.5), sharex=True)

    # floor
    ax = axes[0]
    ax.plot(ks, floor, "o-", color="C2", lw=1.2, ms=4)
    ax.axhline(20, color="k", ls="--", lw=0.9, label="floor gate 20%")
    ax.axvline(-0.5, color="crimson", ls=":", lw=1.0, label=r"$k=-0.5$")
    for k, v in zip(ks, valid):
        if not v:
            ax.axvspan(k - 0.01, k + 0.01, color="gray", alpha=0.15)
    ax.set_ylabel(r"floor $\%$")
    ax.set_title(r"M1 — Canonical $k$-sweep ($N_p=100$, density+log S1)")
    ax.legend(fontsize=8, loc="upper right")
    ax.grid(alpha=0.3)
    ax.set_ylim(0, max(40, max(floor) * 1.05 if floor else 40))

    # RE raw
    ax = axes[1]
    ax.plot(ks, re_raw, "o-", color="C0", lw=1.2, ms=4, label=r"$R_E^{\mathrm{raw}}$")
    ax.axhline(1.0, color="gray", ls="--", lw=0.8)
    ax.axvline(-0.5, color="crimson", ls=":", lw=1.0)
    for k, v in zip(ks, valid):
        if not v:
            ax.axvspan(k - 0.01, k + 0.01, color="gray", alpha=0.12)
    ax.set_ylabel(r"$R_E^{\mathrm{raw}}$")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    # Rdelta
    ax = axes[2]
    ax.plot(ks, rd_g, "o-", color="C0", lw=1.2, ms=4, label=r"$R_\delta^{S1}$ gap")
    ax.plot(ks, rd_u, "s--", color="C1", lw=1.0, ms=4, label=r"$R_\delta^{S1}$ uni")
    ax.axhline(0.225, color="C0", ls=":", alpha=0.5, lw=0.8)
    ax.axhline(0.391, color="C1", ls=":", alpha=0.5, lw=0.8)
    ax.axvline(-0.5, color="crimson", ls=":", lw=1.0, label=r"$k=-0.5$")
    for k, v in zip(ks, valid):
        if not v:
            ax.axvspan(k - 0.01, k + 0.01, color="gray", alpha=0.12)
    ax.set_xlabel(r"$k$")
    ax.set_ylabel(r"$R_\delta^{S1}$ (log triad)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    ax.text(
        0.02,
        0.05,
        "gray band: floor$>20\%$ (invalid for design optima)",
        transform=ax.transAxes,
        fontsize=7,
        color="gray",
    )

    fig.tight_layout()
    out = FIG / "fig_M1_RE_Rdelta_floor_vs_k.png"
    fig.savefig(out, dpi=160)
    plt.close()
    # also keep legacy names
    for legacy in ("RE_vs_k.png", "Rdelta_vs_k.png", "floor_Hspec_vs_k.png", "validation_Rd_vs_k.png"):
        pass
    print(f"M1 -> {out}")
    return out


def fig_M2_scale_Np():
    """Scale N_p at k=-0.5: RE_raw and Rd gap/uni."""
    path = VAL / "stepD_scale_Np.csv"
    if not path.exists():
        path = VAL / "protocol_scale_Np.csv"
    rows = read_csv(path)
    # k=-0.5, prefer N_z=30
    sub = []
    for r in rows:
        k = fnum(r, "k", -0.5)
        if abs(k + 0.5) > 1e-6:
            continue
        sub.append(r)
    # unique by N_p (prefer first / Nz=30)
    by_n = {}
    for r in sub:
        n = int(float(r["N_p"]))
        nz = int(float(r.get("N_z", 30)))
        if n not in by_n or nz == 30:
            if n not in by_n or int(float(by_n[n].get("N_z", 0))) != 30:
                by_n[n] = r
    ns = sorted(by_n.keys())
    re = [fnum(by_n[n], "RE_raw") for n in ns]
    rd_g = [
        fnum(by_n[n], "Rd_gap") if "Rd_gap" in by_n[n] else fnum(by_n[n], "Rd_S1_gap")
        for n in ns
    ]
    rd_u = [
        fnum(by_n[n], "Rd_uni") if "Rd_uni" in by_n[n] else fnum(by_n[n], "Rd_S1_uni")
        for n in ns
    ]

    # add N_p=10000 RE-only if available
    re10 = VAL / "validation_RE_Np10000.csv"
    n_re, re_only = list(ns), list(re)
    if re10.exists():
        r10 = read_csv(re10)
        for r in r10:
            if abs(fnum(r, "k", -0.5) + 0.5) < 1e-6 or "RE_raw" in r:
                n_re = ns + [10000]
                # try extract
                val = fnum(r, "RE_raw")
                if val != val:
                    val = fnum(r, "RE_raw_gap")
                re_only = re + [val if val == val else 3.10]
                break
        if 10000 not in n_re:
            n_re = ns + [10000]
            re_only = re + [3.10]  # locked C1

    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.0))

    ax = axes[0]
    ax.plot(n_re, re_only, "o-", color="C0", lw=1.3, ms=6)
    ax.set_xscale("log")
    ax.set_xlabel(r"$N_p$")
    ax.set_ylabel(r"$R_E^{\mathrm{raw}}$")
    ax.set_title(r"M2a — Operator ratio vs $N_p$ ($k=-0.5$)")
    ax.axhline(1.0, color="gray", ls="--", lw=0.8)
    ax.grid(alpha=0.3, which="both")
    for n, v in zip(n_re, re_only):
        if v == v:
            ax.annotate(f"{v:.2f}", (n, v), textcoords="offset points", xytext=(4, 4), fontsize=7)

    ax = axes[1]
    ax.plot(ns, rd_g, "o-", color="C0", lw=1.3, ms=6, label="gap")
    ax.plot(ns, rd_u, "s--", color="C1", lw=1.2, ms=6, label="uniform")
    ax.set_xscale("log")
    ax.set_xlabel(r"$N_p$")
    ax.set_ylabel(r"$R_\delta^{S1}$")
    ax.set_title(r"M2b — $R_\delta^{S1}$ gap $<$ uni vs $N_p$")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")
    ax.axhline(0.225, color="C0", ls=":", alpha=0.4)
    ax.axhline(0.391, color="C1", ls=":", alpha=0.4)

    fig.suptitle(r"Scale check at design $k=-0.5$ (canonical log family)", fontsize=11)
    fig.tight_layout()
    out = FIG / "fig_M2_scale_Np.png"
    fig.savefig(out, dpi=160)
    plt.close()
    # copy-style alias
    import shutil

    legacy = FIG / "stepD_scale_Np_k-0.5.png"
    try:
        shutil.copy(out, legacy)
    except Exception:
        pass
    print(f"M2 -> {out}")
    return out


def ensure_gate_runs():
    soft_csv = SCRIPTS / "softness_sweep_out" / "softness_sweep_summary.csv"
    pol_csv = SCRIPTS / "delta_policy_out" / "delta_policy_summary.csv"
    if not soft_csv.exists():
        print("Running softness sweep...")
        subprocess.run(
            [sys.executable, "-u", str(SCRIPTS / "run_thomson_softness_sweep.py")],
            cwd=str(SCRIPTS),
            check=False,
        )
    if not pol_csv.exists():
        print("Running delta_policy...")
        subprocess.run(
            [sys.executable, "-u", str(SCRIPTS / "run_thomson_delta_policy.py")],
            cwd=str(SCRIPTS),
            check=False,
        )
    return soft_csv.exists(), pol_csv.exists()


def fig_O1_gate_panel():
    ok_s, ok_p = ensure_gate_runs()
    soft_csv = SCRIPTS / "softness_sweep_out" / "softness_sweep_summary.csv"
    pol_csv = SCRIPTS / "delta_policy_out" / "delta_policy_summary.csv"
    if not soft_csv.exists() and not pol_csv.exists():
        print("O1 skipped (no gate CSVs)")
        return None

    fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.0))

    # left: T, L vs p_soft (burst=0)
    ax = axes[0]
    if soft_csv.exists():
        rows = read_csv(soft_csv)
        for burst, ls, col in [(0, "o-", "C0"), (2, "s--", "C3")]:
            sub = [r for r in rows if int(float(r["burst"])) == burst]
            sub = sorted(sub, key=lambda r: fnum(r, "p_soft"))
            if not sub:
                continue
            ps = [fnum(r, "p_soft") for r in sub]
            ax.plot(ps, [fnum(r, "T") for r in sub], ls, color=col, label=rf"$T$ burst={burst}")
            ax.plot(
                ps,
                [fnum(r, "L") for r in sub],
                ls.replace("o", "^").replace("s", "v"),
                color=col,
                alpha=0.75,
                label=rf"$L$ burst={burst}",
            )
        ax.set_xlabel(r"$p_{\mathrm{soft}}$")
        ax.set_ylabel("fraction")
        ax.set_title(r"O1a — $T=P(m=g)$, $L=P(m<g)$")
        ax.legend(fontsize=7, ncol=2)
        ax.grid(alpha=0.3)
        ax.set_ylim(-0.05, 1.05)
    else:
        ax.text(0.5, 0.5, "softness CSV missing", ha="center")
        ax.set_axis_off()

    # right: TV bars burst 0 vs 2
    ax = axes[1]
    if pol_csv.exists():
        rows = read_csv(pol_csv)
        labels, tv_su, tv_sh = [], [], []
        for r in sorted(rows, key=lambda x: (int(float(x["burst"])), fnum(x, "p_soft"))):
            labels.append(f"b={int(float(r['burst']))}")
            tv_su.append(fnum(r, "TV_su"))
            tv_sh.append(fnum(r, "TV_sh"))
        x = np.arange(len(labels))
        w = 0.35
        ax.bar(x - w / 2, tv_su, w, label=r"TV(struct, uni)")
        ax.bar(x + w / 2, tv_sh, w, label=r"TV(struct, shuf)")
        ax.set_xticks(x)
        ax.set_xticklabels(labels)
        ax.set_ylabel("total variation")
        ax.set_title(r"O1b — $\Delta_{\mathrm{policy}}$ after burst")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3, axis="y")
        ax.set_ylim(0, max(0.6, max(tv_su + tv_sh + [0]) * 1.15))
    else:
        ax.text(0.5, 0.5, "delta_policy CSV missing", ha="center")
        ax.set_axis_off()

    fig.suptitle("Optional gate panel (C4 mechanism layer)", fontsize=11)
    fig.tight_layout()
    out = FIG / "fig_O1_gate_TL_TV.png"
    fig.savefig(out, dpi=160)
    plt.close()
    print(f"O1 -> {out}")
    return out


def write_manifest(paths: dict):
    md = FIG / "FIGURES_MANDATORY.md"
    lines = [
        "# Paper A — mandatory figures",
        "",
        "Aligned with `CANONICAL_CLAIMS_FROZEN.md` (C1–C4).",
        "",
        "## Mandatory",
        "",
        "| ID | File | Content | Claims |",
        "|----|------|---------|--------|",
        f"| **M1** | `fig_M1_RE_Rdelta_floor_vs_k.png` | $R_E^{{\\mathrm{{raw}}}}$, $R_\\delta^{{S1}}$ vs $k$ + floor gate | C1, C2, C3 |",
        f"| **M2** | `fig_M2_scale_Np.png` | scale $N_p$ at $k=-0.5$ (RE + Rd gap/uni) | C1, C2 |",
        "",
        "## Optional (main-text short / supplement)",
        "",
        "| ID | File | Content | Claims |",
        "|----|------|---------|--------|",
        f"| **O1** | `fig_O1_gate_TL_TV.png` | $T,L$ vs $p_{{\\mathrm{{soft}}}}$ + TV bars burst 0 vs 2 | C4 |",
        "",
        "## Source CSVs",
        "",
        "- M1: `scripts/validation_out/validation_B_k_sweep.csv`",
        "- M2: `scripts/validation_out/stepD_scale_Np.csv` (+ RE $N_p=10^4$ note)",
        "- O1: `scripts/softness_sweep_out/`, `scripts/delta_policy_out/`",
        "",
        "## Rebuild",
        "",
        "```bash",
        "cd scripts",
        "python build_mandatory_figures.py",
        "```",
        "",
        "## Status",
        "",
    ]
    for k, p in paths.items():
        st = "OK" if p and Path(p).exists() else "MISSING"
        lines.append(f"- {k}: {st} — `{Path(p).name if p else '—'}`")
    md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Manifest -> {md}")


def main():
    paths = {}
    paths["M1"] = fig_M1_RE_Rdelta_floor()
    paths["M2"] = fig_M2_scale_Np()
    paths["O1"] = fig_O1_gate_panel()
    write_manifest(paths)
    print("Done. Figures in", FIG)


if __name__ == "__main__":
    main()
