#!/usr/bin/env python3
"""
Softness sweep — Thomson gate response
======================================
Sweep p_soft ∈ {0, 0.1, ..., 1.0} at fixed gate, for burst depth 0, 2, 3.

Observables (intensive):
  T      = P(m = g)          trapping fraction
  L      = P(m < g)          below-gate leakage
  U      = P(m > g)          above-gate fraction
  Δm     = ⟨m⟩ − g
  σ_m    = √⟨(m − g)²⟩

Outputs:
  softness_sweep_out/softness_sweep_summary.csv
  softness_sweep_out/softness_sweep_rows.csv
  softness_sweep_out/T_L_vs_psoft.png
  softness_sweep_out/meta.json
"""
from __future__ import annotations

from pathlib import Path
import csv
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path("softness_sweep_out")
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
N_MODES = 12
FLOOR = 0.05
EMIT_ATTEMPTS = 5
SEEDS = [11, 22, 33, 44, 55]

P_SOFT_GRID = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
BURST_GRID = [0, 2, 3]

PRIMES = np.array(
    [2.0, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53],
    dtype=float,
)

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
    return om, amp


def pack_emission(om, amp, h, seed: int, mode: str = "struct"):
    E = h * om / (2.0 * np.pi)
    pref = np.abs(amp) ** 2
    pref = pref / (pref.sum() + 1e-15)
    rng = np.random.default_rng(seed + 999)
    if mode == "uniform":
        pref = np.ones_like(pref) / len(pref)
    elif mode == "shuffle":
        pref = rng.permutation(pref)
        pref = pref / (pref.sum() + 1e-15)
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
        sigma_m = float(np.sqrt(np.dot((np.arange(M) - g) ** 2, counts) / tot))
    else:
        mean_m = T = U = L = delta_m = sigma_m = 0.0

    return {
        "photons": tot,
        "mean_mode": mean_m,
        "T": T,
        "U": U,
        "L": L,
        "delta_m": delta_m,
        "sigma_m": sigma_m,
        "counts": counts.tolist(),
    }


# -----------------------------------------------------------------------------
# Sweep
# -----------------------------------------------------------------------------
def main():
    om, amp = build_modes()
    summary = []
    detail_rows = []

    print("=" * 72)
    print(f"Softness sweep  gate={GATE}  N={N}  bursts={BURST_GRID}")
    print("=" * 72)

    for burst in BURST_GRID:
        print(f"\n--- burst = {burst} ---")
        for p_soft in P_SOFT_GRID:
            seed_metrics = []
            for seed in SEEDS:
                em = pack_emission(om, amp, H_PLANCK, seed, mode="struct")
                r = simulate(
                    om, amp, em, gate=GATE, p_soft=p_soft, burst=burst, seed=seed
                )
                seed_metrics.append(r)
                detail_rows.append(
                    {
                        "burst": burst,
                        "p_soft": p_soft,
                        "seed": seed,
                        "T": r["T"],
                        "U": r["U"],
                        "L": r["L"],
                        "delta_m": r["delta_m"],
                        "sigma_m": r["sigma_m"],
                        "photons": r["photons"],
                        "mean_mode": r["mean_mode"],
                    }
                )

            def avg(key):
                return float(np.mean([m[key] for m in seed_metrics]))

            def std(key):
                return float(np.std([m[key] for m in seed_metrics]))

            row = {
                "burst": burst,
                "p_soft": p_soft,
                "T": avg("T"),
                "T_std": std("T"),
                "U": avg("U"),
                "L": avg("L"),
                "L_std": std("L"),
                "delta_m": avg("delta_m"),
                "sigma_m": avg("sigma_m"),
                "photons": avg("photons"),
                "mean_mode": avg("mean_mode"),
            }
            summary.append(row)
            print(
                f"  p_soft={p_soft:.1f}  T={row['T']:.3f}  L={row['L']:.3f}  "
                f"U={row['U']:.3f}  Δm={row['delta_m']:.2f}  phot={row['photons']:.1f}"
            )

    # CSV summary
    sum_keys = [
        "burst", "p_soft", "T", "T_std", "U", "L", "L_std",
        "delta_m", "sigma_m", "photons", "mean_mode",
    ]
    with open(OUT / "softness_sweep_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=sum_keys)
        w.writeheader()
        for r in summary:
            w.writerow({k: r[k] for k in sum_keys})

    # CSV per-seed
    det_keys = [
        "burst", "p_soft", "seed", "T", "U", "L",
        "delta_m", "sigma_m", "photons", "mean_mode",
    ]
    with open(OUT / "softness_sweep_rows.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=det_keys)
        w.writeheader()
        for r in detail_rows:
            w.writerow({k: r[k] for k in det_keys})

    # Figure: T and L vs p_soft for each burst
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharex=True)
    for burst in BURST_GRID:
        sub = [r for r in summary if r["burst"] == burst]
        ps = [r["p_soft"] for r in sub]
        axes[0].plot(ps, [r["T"] for r in sub], "o-", label=f"burst={burst}")
        axes[1].plot(ps, [r["L"] for r in sub], "s-", label=f"burst={burst}")

    axes[0].set_ylabel(r"$T = P(m=g)$")
    axes[0].set_xlabel(r"$p_{\mathrm{soft}}$")
    axes[0].set_title("Trapping fraction")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend()

    axes[1].set_ylabel(r"$L = P(m<g)$")
    axes[1].set_xlabel(r"$p_{\mathrm{soft}}$")
    axes[1].set_title("Below-gate leakage")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend()

    fig.suptitle(f"Gate response vs soft probability (gate={GATE}, N={N})")
    fig.tight_layout()
    fig.savefig(OUT / "T_L_vs_psoft.png", dpi=140)
    plt.close()

    meta = {
        "N": N,
        "T_MAX": T_MAX,
        "GATE": GATE,
        "ETA": ETA,
        "P_SOFT_GRID": P_SOFT_GRID,
        "BURST_GRID": BURST_GRID,
        "SEEDS": SEEDS,
        "observables": ["T", "U", "L", "delta_m", "sigma_m"],
    }
    with open(OUT / "meta.json", "w") as f:
        json.dump(meta, f, indent=2)

    print("\n" + "=" * 72)
    print(f"Outputs -> {OUT.resolve()}")
    print("  softness_sweep_summary.csv")
    print("  softness_sweep_rows.csv")
    print("  T_L_vs_psoft.png")
    print("  meta.json")


if __name__ == "__main__":
    main()
