#!/usr/bin/env python3
"""
Δ_policy sweep — burst=2, struct vs uniform vs shuffle
======================================================
Breaks threshold trapping with a two-mode burst, then measures
policy contrast via total variation on the conditional spectrum
p(m | m ≥ g).

Δ_policy definitions (reported):
  TV(struct, uniform)
  TV(struct, shuffle)
  TV(uniform, shuffle)

Also reports intensive gate observables:
  T = P(m=g),  U = P(m>g),  L = P(m<g),  Δm = ⟨m⟩−g

Outputs:
  delta_policy_out/delta_policy_summary.csv
  delta_policy_out/delta_policy_rows.csv
  delta_policy_out/delta_policy_bars.png
  delta_policy_out/meta.json
"""
from __future__ import annotations

from pathlib import Path
import csv
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path("delta_policy_out")
OUT.mkdir(parents=True, exist_ok=True)

# -----------------------------------------------------------------------------
# Parameters
# -----------------------------------------------------------------------------
N = 8
T_MAX = 24.0
DT = 0.04
WALL = 6.0
COULOMB = 0.25
SOFT_C = 1e-3
B_FIELD = 1.0
DRAG = 0.10
RECOIL = 0.015
F_AMP = 0.10
ETA = 0.05
K_GAP = -0.5
H_PLANCK = 0.25
SIGMA = 5.0
GATE = 2
BURST = 2
N_MODES = 12
FLOOR = 0.05
P_SOFT = 0.0          # hard gate; burst opens above-threshold channel
EMIT_ATTEMPTS = 5
SEEDS = [11, 22, 33, 44, 55]
MODES = ("struct", "uniform", "shuffle")

PRIMES = np.array(
    [2.0, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53],
    dtype=float,
)

# Optional extras (set True to also scan p_soft or gate)
SCAN_PSOFT = False
P_SOFT_GRID = [0.0, 0.25, 0.5, 0.75, 1.0]
SCAN_GATE = False
GATE_GRID = [1, 2, 3, 4]

# -----------------------------------------------------------------------------
# Arithmetic
# -----------------------------------------------------------------------------
def prime_gaps(p: np.ndarray) -> np.ndarray:
    g = np.empty_like(p)
    g[0] = 1.0
    g[1:] = p[1:] - p[:-1]
    return g


def build_modes(n_modes: int = N_MODES, floor: float = FLOOR):
    p = PRIMES[:n_modes]
    gaps = prime_gaps(p)
    w = np.maximum(1.0 + K_GAP * (gaps / np.log(p)), floor)
    om = np.log(p)
    amp = w / np.sqrt(p)
    amp = amp / (np.linalg.norm(amp) + 1e-15)
    return om, amp, w


def pack_emission(om, amp, h, seed: int, mode: str):
    E = h * om / (2.0 * np.pi)
    pref = np.abs(amp) ** 2
    pref = pref / (pref.sum() + 1e-15)
    rng = np.random.default_rng(seed + 999)
    if mode == "uniform":
        pref = np.ones_like(pref) / len(pref)
    elif mode == "shuffle":
        pref = rng.permutation(pref)
        pref = pref / (pref.sum() + 1e-15)
    # mode == "struct": keep gap-weighted pref
    return {"E": E, "pref": pref}


# -----------------------------------------------------------------------------
# Dynamics
# -----------------------------------------------------------------------------
def coulomb_acc(pos: np.ndarray) -> np.ndarray:
    n = pos.shape[0]
    a = np.zeros_like(pos)
    for i in range(n):
        for j in range(i + 1, n):
            d = pos[i] - pos[j]
            r2 = float(np.dot(d, d)) + SOFT_C
            inv = COULOMB / (r2 * np.sqrt(r2))
            a[i] += inv * d
            a[j] -= inv * d
    return a


def drive_force(t, pos, om, amp, phases, f_amp):
    com = pos.mean(axis=0)
    rel = pos - com
    r = np.linalg.norm(rel, axis=1, keepdims=True) + 1e-8
    rad = rel / r
    tang = np.stack([-rel[:, 1], rel[:, 0]], axis=1)
    tang /= np.linalg.norm(tang, axis=1, keepdims=True) + 1e-8
    s = sum(a * np.sin(w * t + ph) for w, a, ph in zip(om, amp, phases))
    return f_amp * s * (0.65 * rad + 0.35 * tang)


def try_emit(reservoir, em, counts, rng, gate, p_soft, burst_modes, sigma):
    E, pref = em["E"], em["pref"]
    M = len(E)
    gate = int(np.clip(gate, 0, M - 1))

    if burst_modes and burst_modes > 0:
        idxs = [min(gate + k, M - 1) for k in range(burst_modes)]
        need = float(sum(E[i] for i in idxs))
    else:
        need = float(E[gate])

    if reservoir < need:
        return reservoir

    for _ in range(EMIT_ATTEMPTS):
        hard = np.where((E <= reservoir) & (np.arange(M) >= gate))[0]
        if p_soft > 0.0 and rng.random() < p_soft:
            below = np.where((E <= reservoir) & (np.arange(M) < gate))[0]
            if len(hard) == 0:
                elig = below
            elif len(below):
                elig = np.unique(np.concatenate([hard, below]))
            else:
                elig = hard
        else:
            elig = hard

        if len(elig) == 0:
            break

        band = np.exp(-((E[elig] - reservoir) ** 2) / (2.0 * sigma ** 2))
        ww = pref[elig] * band
        s = float(ww.sum())
        if s <= 0:
            break
        ww = ww / s
        i = int(elig[int(rng.choice(len(elig), p=ww))])
        reservoir -= float(E[i])
        counts[i] += 1

        if burst_modes and burst_modes > 0:
            if reservoir < need:
                break
        elif reservoir < E[gate] and p_soft <= 0:
            break

    return reservoir


def simulate(om, amp, em, *, gate, p_soft, burst, seed):
    rng = np.random.default_rng(seed)
    phases = rng.uniform(0, 2 * np.pi, len(om))
    ang = np.linspace(0, 2 * np.pi, N, endpoint=False)
    pos = np.stack([1.5 * np.cos(ang), 1.5 * np.sin(ang)], axis=1)
    vel = 0.2 * np.stack([-np.sin(ang), np.cos(ang)], axis=1)
    vel += 0.02 * rng.normal(size=(N, 2))

    n_steps = int(T_MAX / DT)
    reservoir = 0.0
    counts = np.zeros(len(em["E"]), dtype=int)

    for step in range(n_steps):
        t = step * DT
        acc = coulomb_acc(pos)
        acc += np.stack([vel[:, 1] * B_FIELD, -vel[:, 0] * B_FIELD], axis=1)
        acc += drive_force(t, pos, om, amp, phases, F_AMP)
        acc -= DRAG * vel

        a2 = np.sum(acc ** 2, axis=1)
        reservoir += float(ETA * np.sum(a2)) * DT

        speed = np.linalg.norm(vel, axis=1, keepdims=True) + 1e-12
        acc = acc - RECOIL * np.sqrt(a2)[:, None] * (vel / speed)

        reservoir = try_emit(
            reservoir, em, counts, rng, gate, p_soft, burst, SIGMA
        )

        vel = vel + DT * acc
        pos = pos + DT * vel
        r = np.linalg.norm(pos, axis=1)
        if np.any(r > WALL):
            m = r > WALL
            pos[m] *= (WALL / r[m])[:, None]
            vel[m] *= 0.5

    tot = int(counts.sum())
    g = int(gate)
    M = len(counts)
    if tot > 0:
        mean_m = float(np.dot(np.arange(M), counts) / tot)
        T = float(counts[g] / tot)
        U = float(counts[g + 1 :].sum() / tot) if g + 1 < M else 0.0
        L = float(counts[:g].sum() / tot) if g > 0 else 0.0
        delta_m = mean_m - g
        # conditional distribution p(m | m ≥ g)
        above = counts[g:].astype(float)
        if above.sum() > 0:
            p_cond = above / above.sum()
        else:
            p_cond = np.zeros_like(above)
    else:
        mean_m = T = U = L = delta_m = 0.0
        p_cond = np.zeros(M - g)

    return {
        "photons": tot,
        "mean_mode": mean_m,
        "T": T,
        "U": U,
        "L": L,
        "delta_m": delta_m,
        "p_cond": p_cond,
        "counts": counts,
    }


def total_variation(p, q) -> float:
    p = np.asarray(p, dtype=float)
    q = np.asarray(q, dtype=float)
    if p.sum() <= 0 or q.sum() <= 0:
        return float("nan")
    p = p / p.sum()
    q = q / q.sum()
    return 0.5 * float(np.abs(p - q).sum())


# -----------------------------------------------------------------------------
# One condition: fixed (gate, p_soft, burst)
# -----------------------------------------------------------------------------
def run_condition(om, amp, gate, p_soft, burst):
    """Return mean metrics + TV distances across policies."""
    pcs = {m: [] for m in MODES}
    metrics = {m: [] for m in MODES}

    for mode in MODES:
        for seed in SEEDS:
            em = pack_emission(om, amp, H_PLANCK, seed, mode=mode)
            r = simulate(
                om, amp, em, gate=gate, p_soft=p_soft, burst=burst, seed=seed
            )
            pcs[mode].append(r["p_cond"])
            metrics[mode].append(r)

    mean_pc = {}
    for m in MODES:
        stacked = np.stack(pcs[m], axis=0)
        mean_pc[m] = stacked.mean(axis=0)

    def avg(mode, key):
        return float(np.mean([r[key] for r in metrics[mode]]))

    out = {
        "gate": gate,
        "p_soft": p_soft,
        "burst": burst,
        "TV_su": total_variation(mean_pc["struct"], mean_pc["uniform"]),
        "TV_sh": total_variation(mean_pc["struct"], mean_pc["shuffle"]),
        "TV_uh": total_variation(mean_pc["uniform"], mean_pc["shuffle"]),
        "T_s": avg("struct", "T"),
        "U_s": avg("struct", "U"),
        "L_s": avg("struct", "L"),
        "dm_s": avg("struct", "delta_m"),
        "ph_s": avg("struct", "photons"),
        "T_u": avg("uniform", "T"),
        "dm_u": avg("uniform", "delta_m"),
        "T_h": avg("shuffle", "T"),
        "dm_h": avg("shuffle", "delta_m"),
    }
    return out, metrics


# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------
def main():
    om, amp, w = build_modes()

    # baseline: hard gate + burst=2 (main claim)
    conditions = [(GATE, P_SOFT, BURST)]

    # optional: also report burst=0 (trapping → TV≈0)
    conditions.append((GATE, P_SOFT, 0))

    if SCAN_PSOFT:
        for ps in P_SOFT_GRID:
            conditions.append((GATE, ps, BURST))

    if SCAN_GATE:
        for g in GATE_GRID:
            conditions.append((g, P_SOFT, BURST))

    # unique preserve order
    seen = set()
    uniq = []
    for c in conditions:
        if c not in seen:
            seen.add(c)
            uniq.append(c)
    conditions = uniq

    summary = []
    detail = []

    print("=" * 72)
    print(f"Δ_policy  N={N}  gate={GATE}  burst main={BURST}  p_soft={P_SOFT}")
    print("=" * 72)

    for gate, p_soft, burst in conditions:
        row, metrics = run_condition(om, amp, gate, p_soft, burst)
        summary.append(row)
        print(
            f"  g={gate} burst={burst} p_soft={p_soft:.2f}  "
            f"TV(s,u)={row['TV_su']:.3f}  TV(s,h)={row['TV_sh']:.3f}  "
            f"T_s={row['T_s']:.2f}  U_s={row['U_s']:.2f}  Δm_s={row['dm_s']:.2f}"
        )
        for mode in MODES:
            for seed, r in zip(SEEDS, metrics[mode]):
                detail.append(
                    {
                        "gate": gate,
                        "p_soft": p_soft,
                        "burst": burst,
                        "mode": mode,
                        "seed": seed,
                        "T": r["T"],
                        "U": r["U"],
                        "L": r["L"],
                        "delta_m": r["delta_m"],
                        "photons": r["photons"],
                        "mean_mode": r["mean_mode"],
                    }
                )

    # CSV summary
    sum_keys = [
        "gate", "p_soft", "burst",
        "TV_su", "TV_sh", "TV_uh",
        "T_s", "U_s", "L_s", "dm_s", "ph_s",
        "T_u", "dm_u", "T_h", "dm_h",
    ]
    with open(OUT / "delta_policy_summary.csv", "w", newline="") as f:
        wcsv = csv.DictWriter(f, fieldnames=sum_keys)
        wcsv.writeheader()
        for r in summary:
            wcsv.writerow({k: r[k] for k in sum_keys})

    det_keys = [
        "gate", "p_soft", "burst", "mode", "seed",
        "T", "U", "L", "delta_m", "photons", "mean_mode",
    ]
    with open(OUT / "delta_policy_rows.csv", "w", newline="") as f:
        wcsv = csv.DictWriter(f, fieldnames=det_keys)
        wcsv.writeheader()
        for r in detail:
            wcsv.writerow({k: r[k] for k in det_keys})

    # Bar chart: TV at burst=0 vs burst=2
    fig, ax = plt.subplots(figsize=(6, 4))
    labels, tv_su, tv_sh = [], [], []
    for r in summary:
        labels.append(f"b={r['burst']}\nps={r['p_soft']:.1f}")
        tv_su.append(r["TV_su"] if r["TV_su"] == r["TV_su"] else 0.0)
        tv_sh.append(r["TV_sh"] if r["TV_sh"] == r["TV_sh"] else 0.0)
    x = np.arange(len(labels))
    width = 0.35
    ax.bar(x - width / 2, tv_su, width, label=r"TV(struct, uniform)")
    ax.bar(x + width / 2, tv_sh, width, label=r"TV(struct, shuffle)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Total variation")
    ax.set_title(r"$\Delta_{\mathrm{policy}}$ after burst opens $m \geq g$")
    ax.legend()
    ax.grid(True, axis="y", alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "delta_policy_bars.png", dpi=140)
    plt.close()

    meta = {
        "N": N,
        "GATE": GATE,
        "BURST": BURST,
        "P_SOFT": P_SOFT,
        "SEEDS": SEEDS,
        "MODES": list(MODES),
        "TV_definition": "0.5 * || p(m|m>=g)_a - p(m|m>=g)_b ||_1",
        "note": "burst=0 → trapping → TV≈0; burst=2 → policy contrast visible",
    }
    with open(OUT / "meta.json", "w") as f:
        json.dump(meta, f, indent=2)

    # headline for paper
    main_row = next(
        (r for r in summary if r["burst"] == BURST and r["p_soft"] == P_SOFT),
        summary[0],
    )
    trap_row = next((r for r in summary if r["burst"] == 0), None)

    print("\n" + "=" * 72)
    print("HEADLINE")
    if trap_row is not None:
        print(
            f"  burst=0 (trapping):  TV(s,h)={trap_row['TV_sh']:.3f}  "
            f"T={trap_row['T_s']:.2f}"
        )
    print(
        f"  burst=2 (shaping):   TV(s,u)={main_row['TV_su']:.3f}  "
        f"TV(s,h)={main_row['TV_sh']:.3f}  "
        f"T={main_row['T_s']:.2f}  U={main_row['U_s']:.2f}"
    )
    print(f"Outputs -> {OUT.resolve()}")


if __name__ == "__main__":
    main()
