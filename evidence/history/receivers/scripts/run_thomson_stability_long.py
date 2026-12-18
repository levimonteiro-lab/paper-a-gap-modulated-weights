#!/usr/bin/env python3
"""
Thomson long stability campaign (up to ~10 h wall-clock)
=======================================================
Dense N x T grid + F_AMP sweep on zeros + long horizons.
Progress appended to OUT/progress.log (line-buffered).
Resume-friendly: skips tags already present in results.csv.
"""
from __future__ import annotations

from pathlib import Path
import csv
import json
import sys
import time
import numpy as np

# =============================================================================
# [MIGRADO 2026-08-08 — band-matched] ZERO_USAGE_AUDIT_2026-08-08.md
# Antes: omega_z = gamma CRU (banda [14.1,43.3]) contra ln p ([0.69,3.37]),
#        orcamento exp(clip(omega,0,25)/2) -> canal de zeros com 7e6x mais
#        potencia sob o mesmo F. O resultado "Zeros = HOT" era artefato.
# Agora: gamma mapeado afim na banda {ln p} (Z1) + orcamento independente de
#        banda, potencia injetada igual (Z2). Ordinais vem de zeros_catalog (Z6).
# Numeros deste script anteriores a esta data estao RETIRADOS.
# =============================================================================
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
from zeros_catalog import as_ordinates as _as_ordinates, as_band_grid as _as_band_grid, band_of as _band_of


OUT = Path("thomson_stability_long")
OUT.mkdir(parents=True, exist_ok=True)

DT = 0.025
WALL = 6.0
COULOMB = 0.25
SOFT = 1e-3
B_FIELD = 1.0
DRAG = 0.10
K_GAP = -0.5
FLOOR = 0.05
SEED = 42

KE_BLOW = 500.0
R_BLOW = WALL * 0.98
FRAC_LEAK_BLOW = 0.25

# --- campaign grid (full) ---
N_LIST = [8, 12, 16, 20, 24, 32, 40, 48, 64]
T_LIST = [40.0, 80.0, 160.0, 320.0, 640.0]
F_GAP = [0.10]  # Dirichlet / VM fixed design F
F_ZEROS = [0.10, 0.06, 0.04, 0.02, 0.01]

PRIMES = np.array([2.0, 3, 5, 7, 11, 13, 17, 19, 23, 29], dtype=float)
ZEROS = _as_ordinates(8)  # Z6: catalogo canonico, nao hardcode

PROGRESS = OUT / "progress.log"
RESULTS = OUT / "results.csv"
FIELDNAMES = [
    "tag",
    "arm",
    "drive",
    "N",
    "T_MAX",
    "F_AMP",
    "status",
    "KE_late",
    "KE_peak",
    "R_late",
    "R_peak",
    "frac_wall",
    "n_wall",
    "t_blow_ke",
    "t_blow_r",
    "t_nonfinite",
    "t_first_blow",
    "blow_reason",
    "KE_final",
    "wall_clock_s",
]


def log(msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(PROGRESS, "a", encoding="utf-8") as f:
        f.write(line + "\n")


def gaps_preceding(primes):
    g = np.empty_like(primes)
    g[0] = 1.0
    g[1:] = primes[1:] - primes[:-1]
    return g


def gap_weights(primes, k=K_GAP, floor=FLOOR):
    g = gaps_preceding(primes)
    return np.maximum(1.0 + k * (g / np.log(primes)), floor)


def von_mangoldt_terms(n_max=30.0):
    primes = PRIMES[PRIMES <= n_max]
    w_p = gap_weights(primes)
    w_map = {int(p): float(w) for p, w in zip(primes, w_p)}
    ns, lams, ws = [], [], []
    for p in primes:
        pk = float(p)
        while pk <= n_max:
            ns.append(pk)
            lams.append(np.log(p))
            ws.append(w_map[int(p)])
            pk *= p
    return np.asarray(ns), np.asarray(lams), np.asarray(ws)


def s1_equalize(amp, omega, ref):
    """[CORRIGIDO 2026-08-08] Orcamento independente de banda: potencia igual.

    A versao anterior dividia por exp(clip(omega,0,25)/2), que CRESCE com a
    banda -- um canal em frequencia mais alta era premiado com amplitude maior,
    e o clip em 25 saturava 6 dos 8 zeros e nenhum primo. Ver ZERO_USAGE_AUDIT.
    `ref` agora e a POTENCIA de referencia sum a^2 (nao mais o pseudo-S1).
    """
    a = np.asarray(amp, dtype=float)
    p = float(np.sum(a ** 2))
    if p < 1e-300 or not np.isfinite(p):
        return a
    return a * np.sqrt(float(ref) / p)


def build_drives():
    w_d = gap_weights(PRIMES)
    omega_d = np.log(PRIMES)
    amp_d = w_d / np.sqrt(PRIMES)
    n_vm, lam, w_vm = von_mangoldt_terms(30.0)
    omega_vm = np.log(n_vm)
    amp_vm = (w_vm * lam) / np.sqrt(n_vm)
    omega_z = _as_band_grid(len(ZEROS), _band_of(omega_d))  # Z1: mapeado, nao cru
    amp_z = np.ones(len(omega_z))  # peso plano; a forma antiga 1/(1+0.05g) usava gamma cru
    ref = float(np.sum(amp_d ** 2))  # Z2: potencia de referencia
    return {
        "dirichlet": (omega_d, s1_equalize(amp_d, omega_d, ref)),
        "von_mangoldt": (omega_vm, s1_equalize(amp_vm, omega_vm, ref)),
        "riemann_zeros": (omega_z, s1_equalize(amp_z, omega_z, ref)),
    }


def coulomb_acc(pos):
    n = pos.shape[0]
    acc = np.zeros_like(pos)
    for i in range(n):
        for j in range(i + 1, n):
            d = pos[i] - pos[j]
            r2 = np.dot(d, d) + SOFT
            inv = COULOMB / (r2 * np.sqrt(r2))
            acc[i] += inv * d
            acc[j] -= inv * d
    return acc


def lorentz_acc(vel):
    return np.stack([vel[:, 1] * B_FIELD, -vel[:, 0] * B_FIELD], axis=1)


def arith_force(t, pos, omega, amp, phases, f_amp):
    com = pos.mean(axis=0)
    rel = pos - com
    r = np.linalg.norm(rel, axis=1, keepdims=True) + 1e-8
    radial = rel / r
    tang = np.stack([-rel[:, 1], rel[:, 0]], axis=1)
    tang /= np.linalg.norm(tang, axis=1, keepdims=True) + 1e-8
    s = 0.0
    for w, a, ph in zip(omega, amp, phases):
        s += a * np.sin(w * t + ph)
    mod = 1.0 + 0.12 * np.tanh((r[:, 0] - r.mean()) / (r.std() + 1e-6))
    return f_amp * s * (0.65 * radial + 0.35 * tang) * mod[:, None]


def simulate(n_bodies, t_max, omega, amp, f_amp, seed=SEED):
    rng = np.random.default_rng(seed)
    phases = rng.uniform(0, 2 * np.pi, size=len(omega))
    ang = np.linspace(0, 2 * np.pi, n_bodies, endpoint=False)
    rad0 = 1.5 * np.sqrt(n_bodies / 8.0)
    pos = np.stack([rad0 * np.cos(ang), rad0 * np.sin(ang)], axis=1)
    vel = 0.2 * np.stack([-np.sin(ang), np.cos(ang)], axis=1)
    vel += 0.02 * rng.normal(size=vel.shape)

    n_steps = int(t_max / DT)
    hist_ke = np.zeros(n_steps)
    hist_rmax = np.zeros(n_steps)

    t_blow_ke = None
    t_blow_r = None
    t_nonfinite = None
    first_blow = None
    blow_reason = ""

    for step in range(n_steps):
        t = step * DT
        acc = (
            coulomb_acc(pos)
            + lorentz_acc(vel)
            + arith_force(t, pos, omega, amp, phases, f_amp)
            - DRAG * vel
        )
        if not np.all(np.isfinite(acc)):
            t_nonfinite = t
            first_blow = t if first_blow is None else first_blow
            blow_reason = blow_reason or "nonfinite_acc"
            hist_ke[step:] = np.nan
            hist_rmax[step:] = np.nan
            break

        vel = vel + DT * acc
        pos = pos + DT * vel
        if not (np.all(np.isfinite(pos)) and np.all(np.isfinite(vel))):
            t_nonfinite = t
            first_blow = t if first_blow is None else first_blow
            blow_reason = blow_reason or "nonfinite_state"
            hist_ke[step:] = np.nan
            hist_rmax[step:] = np.nan
            break

        r = np.linalg.norm(pos, axis=1)
        leak_mask = r > WALL
        if np.any(leak_mask):
            pos[leak_mask] *= (WALL / r[leak_mask])[:, None]
            vel[leak_mask] *= 0.5

        ke = 0.5 * float(np.sum(vel**2))
        rmax = float(np.linalg.norm(pos, axis=1).max())
        hist_ke[step] = ke
        hist_rmax[step] = rmax

        if t_blow_ke is None and ke >= KE_BLOW:
            t_blow_ke = t
            if first_blow is None:
                first_blow = t
                blow_reason = "KE"
        if t_blow_r is None and rmax >= R_BLOW:
            t_blow_r = t
            if first_blow is None and ke >= 0.25 * KE_BLOW:
                first_blow = t
                blow_reason = "Rmax+KE"

    burn = int(0.65 * n_steps)
    ke_sl = hist_ke[burn:]
    ke_sl = ke_sl[np.isfinite(ke_sl)]
    r_sl = hist_rmax[burn:]
    r_sl = r_sl[np.isfinite(r_sl)]

    ke_late = float(np.mean(ke_sl)) if len(ke_sl) else float("nan")
    ke_peak = float(np.nanmax(hist_ke)) if np.any(np.isfinite(hist_ke)) else float("nan")
    r_peak = float(np.nanmax(hist_rmax)) if np.any(np.isfinite(hist_rmax)) else float("nan")
    r_late = float(np.mean(r_sl)) if len(r_sl) else float("nan")
    ke_final = float(hist_ke[np.isfinite(hist_ke)][-1]) if np.any(np.isfinite(hist_ke)) else float("nan")

    if np.all(np.isfinite(pos)):
        r_final = np.linalg.norm(pos, axis=1)
        frac_wall = float(np.mean(r_final >= WALL * 0.98))
        n_wall = int(np.sum(r_final >= WALL * 0.98))
    else:
        frac_wall = 1.0
        n_wall = n_bodies

    if t_nonfinite is not None:
        status = "CRASH"
    elif (np.isfinite(ke_peak) and ke_peak >= KE_BLOW) or (
        np.isfinite(ke_late) and ke_late >= 0.5 * KE_BLOW
    ):
        status = "BLOW_KE"
    elif frac_wall >= FRAC_LEAK_BLOW:
        status = "BLOW_WALL"
    elif np.isfinite(ke_late) and ke_late >= 50.0:
        status = "HOT"
    elif np.isfinite(ke_late) and ke_late >= 5.0:
        status = "WARM"
    else:
        status = "STABLE"

    return {
        "status": status,
        "KE_late": ke_late,
        "KE_peak": ke_peak,
        "R_late": r_late,
        "R_peak": r_peak,
        "frac_wall": frac_wall,
        "n_wall": n_wall,
        "t_blow_ke": t_blow_ke if t_blow_ke is not None else -1.0,
        "t_blow_r": t_blow_r if t_blow_r is not None else -1.0,
        "t_nonfinite": t_nonfinite if t_nonfinite is not None else -1.0,
        "t_first_blow": first_blow if first_blow is not None else -1.0,
        "blow_reason": blow_reason,
        "KE_final": ke_final,
    }


def load_done_tags():
    done = set()
    if not RESULTS.exists():
        return done
    with open(RESULTS, newline="", encoding="utf-8") as f:
        r = csv.DictReader(f)
        for row in r:
            done.add(row["tag"])
    return done


def append_row(row: dict) -> None:
    write_header = not RESULTS.exists()
    with open(RESULTS, "a", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=FIELDNAMES)
        if write_header:
            w.writeheader()
        w.writerow({k: row.get(k, "") for k in FIELDNAMES})


def build_jobs(packs):
    jobs = []
    # gap-type
    for key, arm in [("dirichlet", "Dirichlet"), ("von_mangoldt", "vonMangoldt")]:
        omega, amp = packs[key]
        for f in F_GAP:
            for n in N_LIST:
                for t_max in T_LIST:
                    tag = f"{arm}_N{n}_T{int(t_max)}_F{f:.2f}"
                    jobs.append((tag, arm, key, n, t_max, f, omega, amp))
    # zeros F sweep
    omega, amp = packs["riemann_zeros"]
    for f in F_ZEROS:
        arm = "zeros" if abs(f - 0.10) < 1e-9 else f"zeros_F{f:.2f}"
        for n in N_LIST:
            for t_max in T_LIST:
                tag = f"{arm}_N{n}_T{int(t_max)}_F{f:.2f}"
                jobs.append((tag, arm, "riemann_zeros", n, t_max, f, omega, amp))
    return jobs


def write_summary():
    if not RESULTS.exists():
        return
    rows = list(csv.DictReader(open(RESULTS, newline="", encoding="utf-8")))
    # status counts
    from collections import Counter, defaultdict

    by_arm = defaultdict(Counter)
    onset = []
    for r in rows:
        by_arm[r["arm"]][r["status"]] += 1
        if r["drive"] == "riemann_zeros" and float(r["t_blow_ke"]) >= 0:
            onset.append(
                (
                    r["arm"],
                    int(r["N"]),
                    float(r["F_AMP"]),
                    float(r["T_MAX"]),
                    float(r["t_blow_ke"]),
                    r["status"],
                )
            )

    lines = []
    lines.append("LONG STABILITY CAMPAIGN SUMMARY")
    lines.append(f"configs completed: {len(rows)}")
    lines.append(f"KE_BLOW={KE_BLOW} WALL={WALL} DT={DT}")
    lines.append("")
    for arm, ctr in sorted(by_arm.items()):
        lines.append(f"{arm}: " + ", ".join(f"{k}={v}" for k, v in sorted(ctr.items())))
    lines.append("")
    lines.append("zeros KE blow onset (t_blow_ke >= 0), sorted by N, F:")
    onset.sort(key=lambda x: (x[2], x[1], x[3]))
    for arm, n, f, tmax, tb, st in onset:
        lines.append(f"  {arm:14s} N={n:3d} F={f:.2f} T={tmax:6.0f}  t_blow={tb:8.2f}  {st}")

    # frontier: min F that is STABLE/WARM for each N at T=160
    lines.append("")
    lines.append("Frontier (zeros): softest F with status in {STABLE,WARM} at each N (any T>=160 preferred):")
    for n in N_LIST:
        ok = [
            r
            for r in rows
            if r["drive"] == "riemann_zeros"
            and int(r["N"]) == n
            and r["status"] in ("STABLE", "WARM")
        ]
        if not ok:
            lines.append(f"  N={n}: no STABLE/WARM in campaign")
        else:
            # max F that still stable/warm (strongest still-safe drive)
            best = max(ok, key=lambda r: float(r["F_AMP"]))
            lines.append(
                f"  N={n}: max safe-ish F={float(best['F_AMP']):.2f} "
                f"({best['status']}, T={best['T_MAX']}, KE_late={float(best['KE_late']):.3g})"
            )

    text = "\n".join(lines) + "\n"
    with open(OUT / "summary.txt", "w", encoding="utf-8") as f:
        f.write(text)
    log("Wrote summary.txt")
    print(text, flush=True)

    # checkpoint table: N | drive | F | T_max | KE_late | t_blow | status
    try:
        ck = OUT / "checkpoint_N_drive_F_T.csv"
        with open(RESULTS, newline="", encoding="utf-8") as f:
            all_rows = list(csv.DictReader(f))
        all_rows.sort(
            key=lambda r: (
                r["drive"],
                float(r["F_AMP"]),
                int(r["N"]),
                float(r["T_MAX"]),
            )
        )
        with open(ck, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(
                f,
                fieldnames=["N", "drive", "F", "T_max", "KE_late", "t_blow", "status"],
            )
            w.writeheader()
            for r in all_rows:
                tb = float(r.get("t_blow_ke", -1) or -1)
                w.writerow(
                    {
                        "N": int(r["N"]),
                        "drive": r["drive"],
                        "F": float(r["F_AMP"]),
                        "T_max": float(r["T_MAX"]),
                        "KE_late": r["KE_late"],
                        "t_blow": tb if tb >= 0 else "",
                        "status": r["status"],
                    }
                )
        log(f"Wrote checkpoint table {ck.name} ({len(all_rows)} rows)")
    except Exception as e:
        log(f"checkpoint export failed: {e}")


def main():
    packs = build_drives()
    jobs = build_jobs(packs)
    done = load_done_tags()

    # estimate rough work: prioritize shorter jobs first so early progress is useful
    jobs.sort(key=lambda j: (j[3] ** 2) * j[4])  # ~ cost ~ N^2 * T

    remaining = [j for j in jobs if j[0] not in done]
    log(
        f"Campaign start: total={len(jobs)} done={len(done)} remaining={len(remaining)} "
        f"N={N_LIST} T={T_LIST} F_zeros={F_ZEROS}"
    )

    meta = {
        "N_LIST": N_LIST,
        "T_LIST": T_LIST,
        "F_GAP": F_GAP,
        "F_ZEROS": F_ZEROS,
        "DT": DT,
        "WALL": WALL,
        "KE_BLOW": KE_BLOW,
        "total_jobs": len(jobs),
        "note": "resume-safe; appends results.csv",
    }
    with open(OUT / "params.json", "w") as f:
        json.dump(meta, f, indent=2)

    t_campaign = time.time()
    for i, (tag, arm, key, n, t_max, f_amp, omega, amp) in enumerate(remaining, 1):
        log(f"[{i}/{len(remaining)}] RUN {tag} ...")
        t0 = time.time()
        try:
            r = simulate(n, t_max, omega, amp, f_amp=f_amp)
            wall = time.time() - t0
            row = {
                "tag": tag,
                "arm": arm,
                "drive": key,
                "N": n,
                "T_MAX": t_max,
                "F_AMP": f_amp,
                "wall_clock_s": round(wall, 3),
                **r,
            }
            append_row(row)
            log(
                f"  -> {r['status']:10s} KE_late={r['KE_late']:.4g} KE_peak={r['KE_peak']:.4g} "
                f"t_blow_ke={r['t_blow_ke']:.2f} frac_wall={r['frac_wall']:.2f} "
                f"({wall:.1f}s)"
            )
        except Exception as e:
            log(f"  !! FAIL {tag}: {e}")
            append_row(
                {
                    "tag": tag,
                    "arm": arm,
                    "drive": key,
                    "N": n,
                    "T_MAX": t_max,
                    "F_AMP": f_amp,
                    "status": "FAIL",
                    "KE_late": float("nan"),
                    "KE_peak": float("nan"),
                    "R_late": float("nan"),
                    "R_peak": float("nan"),
                    "frac_wall": float("nan"),
                    "n_wall": -1,
                    "t_blow_ke": -1.0,
                    "t_blow_r": -1.0,
                    "t_nonfinite": -1.0,
                    "t_first_blow": -1.0,
                    "blow_reason": str(e)[:200],
                    "KE_final": float("nan"),
                    "wall_clock_s": round(time.time() - t0, 3),
                }
            )

        # periodic summary every 10 jobs
        if i % 10 == 0 or i == len(remaining):
            write_summary()
            elapsed = time.time() - t_campaign
            rate = i / max(elapsed, 1e-6)
            eta = (len(remaining) - i) / max(rate, 1e-9)
            log(f"  progress {i}/{len(remaining)}  elapsed={elapsed/3600:.2f}h  ETA≈{eta/3600:.2f}h")

    write_summary()
    log(f"Campaign complete in {(time.time()-t_campaign)/3600:.2f}h")
    return 0


if __name__ == "__main__":
    sys.exit(main())
