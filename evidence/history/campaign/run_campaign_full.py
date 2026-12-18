"""
CAMPAIGN-2D — full ensemble n=40, both plants (after EXP-2D-0 GREEN).

Framing: falsification of H1, not effect-hunting.
Paper A / C1–C4 untouched. feeds_frozen_text = false.

Usage:
  python run_campaign_full.py --plant P1
  python run_campaign_full.py --plant P2
  python run_campaign_full.py --plant both
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from common_weights import SEED_BASE

OUT = Path(__file__).resolve().parent / "out"
OUT.mkdir(exist_ok=True)

ARMS = ["gap", "uniform", "shuffle-gaps", "random-band"]
N_SEEDS_FULL = 40
N_STEPS_P2 = 4000


def _run_p1_one(args):
    arm, seed = args
    from plasma_onsager_p1 import run_plasma
    return run_plasma(arm=arm, seed=seed)


def _run_p2_one(args):
    arm, seed, n_steps = args
    from nova_prime_spectral_p2 import NovaPrimeSpectralP2
    import numpy as np

    plant = NovaPrimeSpectralP2(seed=seed, arm=arm)
    plant.run(steps=n_steps)
    m1 = plant.phi_late(0.20)
    m2 = plant.max_abs_phi()
    status = "OK"
    if not np.isfinite(m1) or not np.isfinite(m2) or m2 > 1e3:
        status = "BLOW"
    return {
        "plant": "P2",
        "arm": arm,
        "seed": seed,
        "M1": float(m1),
        "M2_max_abs_phi": float(m2),
        "status": status,
        "S1": float(plant.weight_meta["S1"]),
        "sum_a2": float(plant.force_info["sum_a2"]),
        "band_lo": float(plant.force_info["band_lo"]),
        "band_hi": float(plant.force_info["band_hi"]),
        "n_cells_hit": int(plant.force_info["n_cells_hit"]),
        "m_eff": float(plant.weight_meta["m_eff"]),
        "norm_F": float(plant.force_info["norm_F"]),
        "S1_ref": float(plant.S1_ref),
    }


def summarize(rows, arms=ARMS):
    summary = {}
    for arm in arms:
        vals = [r["M1"] for r in rows if r["arm"] == arm and r["status"] == "OK"]
        blow = sum(1 for r in rows if r["arm"] == arm and r["status"] != "OK")
        arr = np.asarray(vals, dtype=float) if vals else np.array([np.nan])
        summary[arm] = {
            "n_ok": len(vals),
            "n_blow": blow,
            "blow_frac": blow / max(1, len(vals) + blow),
            "M1_median": float(np.nanmedian(arr)),
            "M1_mean": float(np.nanmean(arr)),
            "M1_std": float(np.nanstd(arr)) if len(vals) > 1 else 0.0,
            "M1_p5": float(np.nanpercentile(arr, 5)) if len(vals) else float("nan"),
            "M1_p95": float(np.nanpercentile(arr, 95)) if len(vals) else float("nan"),
        }
    return summary


def h1_test(rows):
    """Pre-registered H1: median(gap) < p5(shuffle); empirical one-sided p."""
    gap_vals = [r["M1"] for r in rows if r["arm"] == "gap" and r["status"] == "OK"]
    shuf_vals = [r["M1"] for r in rows if r["arm"] == "shuffle-gaps" and r["status"] == "OK"]
    if not gap_vals or not shuf_vals:
        return {"pass": False, "reason": "missing arms"}
    gap_med = float(np.median(gap_vals))
    shuf_p5 = float(np.percentile(shuf_vals, 5))
    # permutation-style: fraction of shuffle realizations colder-or-equal than gap median
    p_emp = float(np.mean(np.asarray(shuf_vals) <= gap_med))
    # also: how often a shuffle seed is below gap of same seed? (paired optional)
    d = gap_med - float(np.median(shuf_vals))
    # Cohen-ish on raw lists
    all_g = np.asarray(gap_vals)
    all_s = np.asarray(shuf_vals)
    pooled = np.sqrt(0.5 * (all_g.var() + all_s.var()) + 1e-30)
    cohen_d = float((all_g.mean() - all_s.mean()) / pooled)
    return {
        "gap_median": gap_med,
        "shuffle_median": float(np.median(shuf_vals)),
        "shuffle_p5": shuf_p5,
        "gap_lt_shuf_p5": bool(gap_med < shuf_p5),
        "H1_pass": bool(gap_med < shuf_p5 and p_emp < 0.01),
        "empirical_p_one_sided_shuf_le_gap_med": p_emp,
        "delta_med_gap_minus_shuf": d,
        "cohen_d_gap_minus_shuf": cohen_d,
        "n_gap": len(gap_vals),
        "n_shuf": len(shuf_vals),
        "note": "H1 expects gap colder (lower M1). Positive delta = gap hotter.",
    }


def arm_separation(summary):
    """How much M1 separates arms (sensitivity diagnostic)."""
    meds = {a: summary[a]["M1_median"] for a in ARMS}
    vals = list(meds.values())
    spread = float(max(vals) - min(vals))
    mid = float(np.median(vals))
    rel = spread / (abs(mid) + 1e-30)
    order = sorted(ARMS, key=lambda a: meds[a])
    return {
        "medians": meds,
        "order_cold_to_hot": order,
        "spread_abs": spread,
        "spread_rel_to_median": rel,
        "low_sensitivity": rel < 0.02,  # <2% relative arm spread
    }


def run_plant(plant: str, n_seeds: int, seed_base: int, workers: int, n_steps_p2: int):
    jobs = []
    for s in range(n_seeds):
        seed = seed_base + s
        for arm in ARMS:
            if plant == "P1":
                jobs.append((arm, seed))
            else:
                jobs.append((arm, seed, n_steps_p2))

    rows = []
    t0 = time.time()
    fn = _run_p1_one if plant == "P1" else _run_p2_one
    n_total = len(jobs)
    print(f"=== {plant} full: {n_seeds} seeds × {len(ARMS)} arms = {n_total}  workers={workers}")

    if workers <= 1:
        for i, job in enumerate(jobs, 1):
            r = fn(job)
            rows.append(r)
            print(f"  [{i:3d}/{n_total}] seed={r['seed']} arm={r['arm']:14s} M1={r['M1']:.6g} {r['status']}")
    else:
        done = 0
        with ProcessPoolExecutor(max_workers=workers) as ex:
            futs = {ex.submit(fn, job): job for job in jobs}
            for fut in as_completed(futs):
                r = fut.result()
                rows.append(r)
                done += 1
                print(
                    f"  [{done:3d}/{n_total}] seed={r['seed']} arm={r['arm']:14s} "
                    f"M1={r['M1']:.6g} {r['status']}",
                    flush=True,
                )

    # stable order
    rows.sort(key=lambda r: (r["seed"], ARMS.index(r["arm"]) if r["arm"] in ARMS else 99))
    elapsed = time.time() - t0
    summary = summarize(rows)
    h1 = h1_test(rows)
    sep = arm_separation(summary)

    csv_path = OUT / f"campaign2d_{plant}_full.csv"
    fields = sorted({k for r in rows for k in r.keys()})
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    meta = {
        "experiment": f"CAMPAIGN-2D-{plant}-full",
        "claim_id": "CAMPAIGN-2D",
        "status": "FULL_RUN",
        "plant": plant,
        "n_seeds": n_seeds,
        "seed_base": seed_base,
        "arms": ARMS,
        "n_steps_p2": n_steps_p2 if plant == "P2" else None,
        "workers": workers,
        "summary": summary,
        "H1": h1,
        "arm_separation": sep,
        "elapsed_s": elapsed,
        "csv": csv_path.name,
        "protocol": "PREREGISTRATION_2D_GAP_FORCING.md",
        "feeds_frozen_text": False,
        "framing": "falsification of H1; not effect-hunting; Paper A independent",
        "timestamp": datetime.now(timezone.utc).isoformat(),
    }
    meta_path = OUT / f"campaign2d_{plant}_full_meta.json"
    with open(meta_path, "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=2)

    print(f"\n{plant} done in {elapsed:.1f}s")
    print("M1 median by arm:")
    for arm in ARMS:
        print(f"  {arm:14s}  {summary[arm]['M1_median']:.6g}  blow={summary[arm]['n_blow']}")
    print(f"H1: pass={h1.get('H1_pass')}  gap_med={h1.get('gap_median')}  "
          f"shuf_p5={h1.get('shuffle_p5')}  p={h1.get('empirical_p_one_sided_shuf_le_gap_med')}")
    print(f"separation rel={sep['spread_rel_to_median']:.4f}  "
          f"low_sensitivity={sep['low_sensitivity']}  order={sep['order_cold_to_hot']}")
    print(f"Wrote {csv_path}")
    print(f"Wrote {meta_path}")
    return meta


def write_joint_result(meta_p1, meta_p2):
    """RESULT_CAMPAIGN_2D.md — both plants, falsification framing."""
    h1p1 = meta_p1["H1"]
    h1p2 = meta_p2["H1"]
    sep1 = meta_p1["arm_separation"]
    sep2 = meta_p2["arm_separation"]

    # plant-level H1 pass/fail for matrix
    p1_pass = bool(h1p1.get("H1_pass"))
    p2_pass = bool(h1p2.get("H1_pass"))
    if p1_pass and p2_pass:
        verdict = "replicado"
        write_line = "effect of ordering on two physical plants"
    elif (not p1_pass) and (not p2_pass):
        verdict = "nulo limpo"
        write_line = (
            "Under 2D plants with C1+S1, gap pairing did not reduce late energy "
            "vs shuffle/random-band; diagnostic only."
        )
    else:
        verdict = "discordância"
        write_line = (
            "The effect depends on the dynamical plant and does not transfer; "
            "no design rule is derived."
        )

    md = OUT / "RESULT_CAMPAIGN_2D.md"
    lines = []
    lines.append("# RESULT — CAMPAIGN-2D (full n=40)\n")
    lines.append("**Pré-registo:** `PREREGISTRATION_2D_GAP_FORCING.md`  \n")
    lines.append("**Framing:** falsificação de H1, não caça a efeito positivo.  \n")
    lines.append("**Paper A / C1–C4:** não dependem; `feeds_frozen_text = false`.\n")
    lines.append("\n## Veredicto entre plantas\n\n")
    lines.append(f"| P1 H1 | P2 H1 | célula |\n|---|---|---|\n")
    lines.append(f"| {'PASS' if p1_pass else 'FAIL'} | {'PASS' if p2_pass else 'FAIL'} | **{verdict}** |\n")
    lines.append(f"\n**Frase (suplemento, máx.):**\n\n> {write_line}\n")

    for tag, meta, h1, sep in [
        ("P1", meta_p1, h1p1, sep1),
        ("P2", meta_p2, h1p2, sep2),
    ]:
        lines.append(f"\n## {tag}\n\n")
        lines.append(f"- n_seeds = {meta['n_seeds']}, elapsed = {meta['elapsed_s']:.1f}s\n")
        lines.append(f"- CSV: `{meta['csv']}`\n")
        lines.append("\n| arm | n_ok | n_blow | M1 median | M1 std |\n")
        lines.append("|---|---:|---:|---:|---:|\n")
        for arm in ARMS:
            s = meta["summary"][arm]
            lines.append(
                f"| {arm} | {s['n_ok']} | {s['n_blow']} | "
                f"{s['M1_median']:.6g} | {s['M1_std']:.6g} |\n"
            )
        lines.append(f"\n**Ordenação (frio→quente):** `{' < '.join(sep['order_cold_to_hot'])}`\n")
        lines.append(
            f"\n**H1:** pass={h1.get('H1_pass')} · "
            f"gap_med={h1.get('gap_median'):.6g} · "
            f"shuf_p5={h1.get('shuffle_p5'):.6g} · "
            f"p_emp={h1.get('empirical_p_one_sided_shuf_le_gap_med')} · "
            f"Δmed(gap−shuf)={h1.get('delta_med_gap_minus_shuf'):.6g} · "
            f"Cohen d={h1.get('cohen_d_gap_minus_shuf'):.4f}\n"
        )
        lines.append(
            f"\n**Separação de braços:** spread_rel={sep['spread_rel_to_median']:.4%} · "
            f"low_sensitivity={sep['low_sensitivity']}\n"
        )
        if tag == "P2" and sep["low_sensitivity"]:
            lines.append(
                "\n> P2: M1 quase não separa braços apesar de EXP-2D-0 "
                "(‖F‖>0, ΔF/‖F‖~1% no shuffle). Planta pouco sensível ao pareamento "
                "sob saturação — não é bug de suporte.\n"
            )

    lines.append("\n## Escopo\n\n")
    lines.append("- ✅ fecha a pergunta 2D sob o prereg (H1)\n")
    lines.append("- ❌ não altera C1–C4, wells, Möbius, Paper A frozen text\n")
    lines.append("- ❌ não reabre o bloco 2D retirado nem os números `p∼10⁻⁹`\n")
    lines.append("\n## Proveniência\n\n")
    lines.append("- EXP-2D-0: `out/EXP_2D_0_meta.json`\n")
    lines.append("- Parcial P1 (indício): `out/NOTE_P1_PARTIAL_INTERPRETATION.md`\n")
    lines.append("- Meta P1/P2: `campaign2d_{P1,P2}_full_meta.json`\n")

    md.write_text("".join(lines), encoding="utf-8")
    print(f"Wrote {md}")

    joint = {
        "experiment": "CAMPAIGN-2D-full",
        "verdict_cell": verdict,
        "write_line": write_line,
        "P1_H1_pass": p1_pass,
        "P2_H1_pass": p2_pass,
        "feeds_frozen_text": False,
        "timestamp": datetime.now(timezone.utc).isoformat(),
    }
    with open(OUT / "campaign2d_joint_meta.json", "w", encoding="utf-8") as f:
        json.dump(joint, f, indent=2)
    return joint


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plant", choices=["P1", "P2", "both"], default="both")
    ap.add_argument("--n-seeds", type=int, default=N_SEEDS_FULL)
    ap.add_argument("--seed-base", type=int, default=SEED_BASE)
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 4) - 1))
    ap.add_argument("--n-steps-p2", type=int, default=N_STEPS_P2)
    ap.add_argument("--skip-gate", action="store_true")
    args = ap.parse_args()

    meta_path = OUT / "EXP_2D_0_meta.json"
    if not args.skip_gate:
        if not meta_path.is_file():
            raise SystemExit("ABORT: EXP_2D_0_meta.json missing")
        with open(meta_path, encoding="utf-8") as f:
            exp0 = json.load(f)
        if exp0.get("P2", {}).get("status") != "GREEN":
            raise SystemExit("ABORT: EXP-2D-0 P2 not GREEN — full campaign refused")
        print("[gate] EXP-2D-0 P2 GREEN — full campaign allowed")

    meta_p1 = meta_p2 = None
    if args.plant in ("P1", "both"):
        meta_p1 = run_plant("P1", args.n_seeds, args.seed_base, args.workers, args.n_steps_p2)
    if args.plant in ("P2", "both"):
        # P2 is heavy; cap workers modestly to avoid RAM thrash (128² × processes)
        w2 = min(args.workers, 4)
        meta_p2 = run_plant("P2", args.n_seeds, args.seed_base, w2, args.n_steps_p2)

    # joint report if both available (this run or disk)
    if meta_p1 is None and (OUT / "campaign2d_P1_full_meta.json").is_file():
        with open(OUT / "campaign2d_P1_full_meta.json", encoding="utf-8") as f:
            meta_p1 = json.load(f)
    if meta_p2 is None and (OUT / "campaign2d_P2_full_meta.json").is_file():
        with open(OUT / "campaign2d_P2_full_meta.json", encoding="utf-8") as f:
            meta_p2 = json.load(f)
    if meta_p1 and meta_p2:
        write_joint_result(meta_p1, meta_p2)


if __name__ == "__main__":
    main()
