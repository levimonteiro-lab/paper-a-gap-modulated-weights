#!/usr/bin/env python3
"""
Protocol B — N-body gap investigation (paper-aligned comparative defaults).

Pass 1: gap_floor vs uniform vs shuffle  (cold baseline)
Pass 2: + exp_gap_rms                    (turbulent/RMS hypothesis)
Soft gravity ON, psi OFF.
Defaults: zeros ON · S1 only · spectral R_E/H_spec/R_delta · KE_late dynamical.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
COMMON = HERE.parent / "common"
sys.path.insert(0, str(COMMON))

from gap_config import (  # noqa: E402
    DEFAULT_NORMS,
    DYN_NBODY_METRICS,
    K_DESIGN,
    LATE_FRAC,
    N_PRIMES_TOY,
    N_ZEROS_PROBE,
    PASS1_SCHEMES,
    PASS2_SCHEMES,
    REGIME_LABEL,
    SPECTRAL_METRICS,
    T_FINAL_NBODY,
    T_FINAL_NBODY_MIN,
    V_CRIT,
    seeds as make_seeds,
)
from local_common import first_primes, load_zeros  # noqa: E402
from weights_ops import bootstrap_ci, spectral_suite, weights_for_run  # noqa: E402

REPORTS = HERE / "reports"
FIGURES = REPORTS / "figures"
REPORTS.mkdir(exist_ok=True)
FIGURES.mkdir(exist_ok=True)


def cluster_frac_cm(x: np.ndarray, r_c: float = 2.0) -> float:
    """Fraction of particles within r_c of center of mass."""
    cm = x.mean(axis=0)
    d = np.linalg.norm(x - cm, axis=1)
    return float(np.mean(d < r_c))


def _nbody_one(payload: dict) -> dict:
    from nbody_core import NBodyConfig, make_ic, simulate
    import nbody_core as nb

    scheme = payload["scheme"]
    k = payload["k"]
    seed = payload["seed"]
    amp = payload["amp"]
    norm = payload["norm"]
    n_primes = payload["n_primes"]
    late_frac = payload["late_frac"]
    v_crit = payload["v_crit"]
    r_c = payload["r_c"]

    primes = first_primes(n_primes)
    n_zeros = int(payload["n_zeros"])
    zeros = load_zeros(n_zeros)
    use_zeros = bool(payload.get("use_zeros", True))
    w, w_ref, wr = weights_for_run(scheme, primes, k, seed, norm)
    dd = spectral_suite(primes, w, zeros, norm=norm, w_ref=w_ref)

    t_final = max(float(payload.get("t_final", T_FINAL_NBODY)), T_FINAL_NBODY_MIN)
    cfg = NBodyConfig(
        n_part=30,
        t_final=t_final,
        dt=0.01,
        seed=seed,
        k=k,
        n_primes=n_primes,
        n_zeros=n_zeros,
        force_amp=0.15 * amp,
        use_primes=True,
        use_zeros=use_zeros,
        use_mobius=False,
        use_psi=False,
        weight_mode="gap",
        w_floor=0.05,
        late_frac=late_frac,
        escape_radius=100.0,
        channel_label=f"NB[{scheme}|{norm}|Z{'on' if use_zeros else 'off'}]",
    )

    # primes + weights; zeros channel for dynamics when use_zeros
    gammas = zeros if use_zeros else np.array([])

    def _build(_cfg):
        return primes, w, gammas, np.array([]), np.array([])

    old = nb.build_forcing_data
    nb.build_forcing_data = _build
    try:
        x0, v0 = make_ic(cfg)
        res = simulate(cfg, x0, v0)
    finally:
        nb.build_forcing_data = old

    kin = res["kin"]
    n = len(kin)
    late = slice(int((1.0 - late_frac) * n), None)
    maxv = res["maxv"]
    maxv_max = float(np.max(maxv))
    finite_ok = np.all(np.isfinite(maxv)) and np.all(np.isfinite(kin))
    exploded = int((not finite_ok) or (maxv_max > v_crit))
    cl = cluster_frac_cm(res["final_x"], r_c=r_c)

    # keep curve only for seed0 design body schemes
    keep = seed == payload["seed0"] and float(k) == K_DESIGN and amp == 1.0

    return {
        "toy": "nbody",
        "pass": payload["pass_id"],
        "scheme": scheme,
        "regime": REGIME_LABEL.get(scheme, scheme),
        "norm": norm,
        "k": float(k),
        "seed": int(seed),
        "amp_scale": float(amp),
        "KE_late": float(np.mean(kin[late])),
        "KE_final": float(kin[-1]),
        "KE_max": float(np.max(kin)),
        "KE_std": float(np.std(kin)),
        "K_late": float(np.mean(res["kur"][late])),
        "K_final": float(res["kur"][-1]),
        "maxv_max": maxv_max,
        "maxv_late": float(np.mean(maxv[late])),
        "cluster_frac": cl,
        "r_c": r_c,
        "exploded": exploded,
        "escaped": int(bool(res["escaped"])),
        "t_escape": float(res["t_escape"]),
        "R_E": dd["R_E"],
        "H_spec": dd["H_spec"],
        "R_delta": dd["R_delta"],
        "use_psi": 0,
        "use_zeros": int(use_zeros),
        "n_zeros_force": int(gammas.size),
        **wr,
        "kin": res["kin"] if keep else None,
        "kur": res["kur"] if keep else None,
        "t": res["t"] if keep else None,
    }


def write_csv(path: Path, rows: list[dict]):
    if not rows:
        return
    skip = {"kin", "kur", "t"}
    fields = []
    for r in rows:
        for k in r:
            if k not in skip and k not in fields:
                fields.append(k)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k) for k in fields})


def main():
    ap = argparse.ArgumentParser(description="Protocol B: N-body gap investigation")
    ap.add_argument("--pass", dest="pass_mode", choices=["1", "2", "both"], default="1")
    ap.add_argument("--n-seeds", type=int, default=5)
    ap.add_argument(
        "--norms",
        type=str,
        default=DEFAULT_NORMS,
        help="comma list; default S1 only (use none,S1 for raw+equalised)",
    )
    ap.add_argument("--n-primes", type=int, default=N_PRIMES_TOY)
    ap.add_argument("--amps", type=str, default="1,2")
    ap.add_argument("--r-c", type=float, default=2.0, help="clustering radius about CM")
    ap.add_argument("--workers", type=int, default=0)
    ap.add_argument("--tag", type=str, default="nbody_gap")
    ap.add_argument(
        "--zeros",
        dest="use_zeros",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="include zeta-zero forcing channel (default: on)",
    )
    ap.add_argument("--n-zeros", type=int, default=N_ZEROS_PROBE, help="number of zeros for force + R_E")
    args = ap.parse_args()

    norms = [x.strip() for x in args.norms.split(",") if x.strip()]
    amps = [float(x) for x in args.amps.split(",") if x.strip()]
    seds = make_seeds(args.n_seeds)
    n_workers = args.workers if args.workers > 0 else max(1, __import__("os").cpu_count() or 2)

    passes = []
    if args.pass_mode in ("1", "both"):
        passes.append((1, PASS1_SCHEMES))
    if args.pass_mode in ("2", "both"):
        passes.append((2, PASS2_SCHEMES))

    jobs = []
    for pass_id, schemes in passes:
        for sch in schemes:
            for amp in amps:
                for norm in norms:
                    for seed in seds:
                        jobs.append(
                            {
                                "pass_id": pass_id,
                                "scheme": sch,
                                "k": K_DESIGN,
                                "seed": seed,
                                "seed0": seds[0],
                                "amp": amp,
                                "norm": norm,
                                "n_primes": args.n_primes,
                                "n_zeros": args.n_zeros,
                                "use_zeros": bool(args.use_zeros),
                                "late_frac": LATE_FRAC,
                                "v_crit": V_CRIT,
                                "r_c": args.r_c,
                                "t_final": T_FINAL_NBODY,
                            }
                        )

    print("=== Protocol B N-body gap ===", flush=True)
    print(f"pass={args.pass_mode} jobs={len(jobs)} workers={n_workers}", flush=True)
    print("pass1:", PASS1_SCHEMES, " | pass2:", PASS2_SCHEMES, flush=True)
    print(
        f"psi=OFF soft_gravity=ON zeros_force={'ON' if args.use_zeros else 'OFF'} "
        f"n_zeros={args.n_zeros} norms={norms} V_crit={V_CRIT} t_final={T_FINAL_NBODY} "
        f"(min {T_FINAL_NBODY_MIN})",
        flush=True,
    )
    print("spectral: R_E, H_spec, R_delta | dynamical: KE_late, escape/cluster", flush=True)

    rows = []
    t0 = time.perf_counter()

    def _run_all(joblist):
        out = []
        if n_workers == 1:
            for i, p in enumerate(joblist, 1):
                r = _nbody_one(p)
                out.append(r)
                print(
                    f"  [{i}/{len(joblist)}] pass{r['pass']} {r['scheme']:12s} {r['norm']:5s} "
                    f"KE_late={r['KE_late']:.3g} cl={r['cluster_frac']:.3f} "
                    f"R_E={r['R_E']:.3f} Rδ={r['R_delta']:.3f}",
                    flush=True,
                )
        else:
            with ProcessPoolExecutor(max_workers=n_workers) as ex:
                futs = {ex.submit(_nbody_one, p): p for p in joblist}
                done = 0
                for fut in as_completed(futs):
                    r = fut.result()
                    out.append(r)
                    done += 1
                    print(
                        f"  [{done}/{len(joblist)}] pass{r['pass']} {r['scheme']:12s} {r['norm']:5s} "
                        f"KE_late={r['KE_late']:.3g} cl={r['cluster_frac']:.3f} "
                        f"R_E={r['R_E']:.3f} Rδ={r['R_delta']:.3f}",
                        flush=True,
                    )
        return out

    rows = _run_all(jobs)
    tag = args.tag
    write_csv(REPORTS / f"raw_{tag}.csv", rows)

    summary = []
    groups = defaultdict(list)
    for r in rows:
        groups[(r["pass"], r["scheme"], r["norm"], r["k"], r["amp_scale"])].append(r)
    for key, rs in sorted(groups.items()):
        pass_id, sch, norm, k, amp = key
        for met in (*DYN_NBODY_METRICS, "K_late", "maxv_max", *SPECTRAL_METRICS):
            vals = np.array([r.get(met, np.nan) for r in rs], float)
            m, lo, hi = bootstrap_ci(vals)
            summary.append(
                {
                    "pass": pass_id,
                    "scheme": sch,
                    "regime": REGIME_LABEL.get(sch, sch),
                    "norm": norm,
                    "k": k,
                    "amp_scale": amp,
                    "metric": met,
                    "n": int(np.sum(np.isfinite(vals))),
                    "mean": m,
                    "std": float(np.nanstd(vals, ddof=1)) if np.sum(np.isfinite(vals)) > 1 else 0.0,
                    "ci95_lo": lo,
                    "ci95_hi": hi,
                }
            )
    write_csv(REPORTS / f"summary_{tag}.csv", summary)

    # KE(t) band: pass2 schemes if present else pass1
    for norm in norms:
        fig, ax = plt.subplots(figsize=(8.5, 4.5))
        any_c = False
        for sch in PASS2_SCHEMES:
            curves = [
                r
                for r in rows
                if r["scheme"] == sch
                and r["norm"] == norm
                and float(r["k"]) == K_DESIGN
                and float(r["amp_scale"]) == 1.0
                and r.get("kin") is not None
            ]
            if not curves:
                continue
            any_c = True
            stack = np.vstack([r["kin"] for r in curves])
            t = curves[0]["t"]
            mu = stack.mean(0)
            sd = stack.std(0, ddof=1) if stack.shape[0] > 1 else np.zeros_like(mu)
            ax.plot(t, mu, lw=2 if sch == "gap_floor" else 1.3, label=f"{sch}")
            ax.fill_between(t, mu - sd, mu + sd, alpha=0.15)
        if any_c:
            ax.set_xlabel("t")
            ax.set_ylabel("KE(t)")
            ax.set_title(f"B N-body KE(t) | k={K_DESIGN} norm={norm} psi=off")
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=8)
            fig.tight_layout()
            fig.savefig(FIGURES / f"KEcurve_norm{norm}_{tag}.png", dpi=150)
        plt.close(fig)

    # clustering bars amp1
    for norm in norms:
        for pass_id in sorted({r["pass"] for r in rows}):
            fig, ax = plt.subplots(figsize=(7, 4))
            schemes = PASS1_SCHEMES if pass_id == 1 else PASS2_SCHEMES
            xs, means, errs = [], [], []
            labs = []
            for i, sch in enumerate(schemes):
                pts = [
                    s
                    for s in summary
                    if s["pass"] == pass_id
                    and s["scheme"] == sch
                    and s["norm"] == norm
                    and s["amp_scale"] == 1.0
                    and s["metric"] == "cluster_frac"
                ]
                if not pts:
                    continue
                xs.append(i)
                means.append(pts[0]["mean"])
                errs.append(pts[0]["std"])
                labs.append(sch)
            if not xs:
                plt.close(fig)
                continue
            ax.bar(xs, means, yerr=errs, capsize=4)
            ax.set_xticks(xs)
            ax.set_xticklabels(labs, rotation=15)
            ax.set_ylabel(f"cluster_frac (r_c={args.r_c})")
            ax.set_title(f"B pass{pass_id} clustering | k={K_DESIGN} norm={norm}")
            ax.grid(True, axis="y", alpha=0.3)
            fig.tight_layout()
            fig.savefig(FIGURES / f"cluster_pass{pass_id}_norm{norm}_{tag}.png", dpi=150)
            plt.close(fig)

    meta = {
        "tag": tag,
        "protocol": "B_nbody_gap",
        "pass_mode": args.pass_mode,
        "pass1": PASS1_SCHEMES,
        "pass2": PASS2_SCHEMES,
        "use_psi": False,
        "use_zeros": bool(args.use_zeros),
        "n_zeros": args.n_zeros,
        "norms": norms,
        "spectral_metrics": list(SPECTRAL_METRICS),
        "dynamical_metrics": list(DYN_NBODY_METRICS),
        "soft_gravity": True,
        "n_seeds": args.n_seeds,
        "n_jobs": len(jobs),
        "seconds": time.perf_counter() - t0,
        "note": "Comparative default: zeros ON + S1; R_delta spectral vs KE_late dynamical.",
    }
    (REPORTS / f"meta_{tag}.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"Done {meta['seconds']:.1f}s → reports/raw_{tag}.csv", flush=True)


if __name__ == "__main__":
    main()
