#!/usr/bin/env python3
"""
Thomson + Arithmetic Motor + Zero-Indexed Probe Response (High-Pressure Burst)
=================================================================
Classical motor : primes, gap weights w_p(k), Coulomb + Lorentz + drag
Radiation       : P ∝ |a|² → reservoir (η)
Quantum toy     : emission levels = Riemann zeros γ_m
                  static filter R_pr(γ) = |Σ (w_p/√p) exp(-i γ ln p)|²
                  NB (2026-08-28): 'resonator' evitado de proposito.
                  R_pr e' um Dirichlet FIXO, AVALIADO nos ordinais.
                  NAO e' o resonator R_L(s)=sum r(n) n^-s de
                  Montgomery-Odlyzko / Inoue (arXiv:2604.05733),
                  onde r(n) e' OPTIMIZADO.  Ver lock, adenda 2026-08-28.
Gate            : high-pressure burst, E ≥ E[γ4], modes ≥ γ3
Controls        : gap | shuffle | uniform | σ→∞ | greedy

Protocol (paper table):
  N=24, T_max=40, dt=0.025, η=3e-3, h=1.0, k*=-0.15, σ=6.0, seeds=5
  g2=1, floor=0.05
"""
from __future__ import annotations

from pathlib import Path
import json
import numpy as np
import torch
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = Path(__file__).resolve().parent
OUT = SCRIPT_DIR / "artifacts" / "quantum_cal_out"
OUT.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# Protocol parameters
# ---------------------------------------------------------------------------
N = 24
T_MAX = 40.0
DT = 0.025
COULOMB = 0.2
SOFT = 1e-3
B_FIELD = 1.2
DRAG = 0.12
F_AMP = 0.08
ETA = 3e-3
H_PLANCK = 1.0
K_GAP = -0.15
SIGMA = 6.0
FLOOR = 0.05
SEEDS = [137, 1, 2, 3, 5]

PRIMES = torch.tensor([2.0, 3, 5, 7, 11, 13, 17, 19])
LOGP = torch.log(PRIMES)
GAPS0 = torch.empty_like(PRIMES)
GAPS0[0] = 1.0
GAPS0[1:] = PRIMES[1:] - PRIMES[:-1]

ZEROS = np.array(
    [14.1347, 21.0220, 25.0108, 30.4248, 32.9350, 37.5861, 40.9187, 43.3270]
)


def gap_weights(k: float, gaps: torch.Tensor, uniform: bool = False) -> torch.Tensor:
    if uniform:
        return torch.ones_like(PRIMES)
    return torch.clamp(1.0 + float(k) * (gaps / LOGP), FLOOR, 3.0)


def R_pr(w_np: np.ndarray, zeros: np.ndarray, primes: np.ndarray) -> np.ndarray:
    """Static cavity filter R(γ) = |Σ (w/√p) e^{-i γ ln p}|²."""
    amps = w_np / np.sqrt(primes)
    logp = np.log(primes)
    out = np.zeros(len(zeros))
    for j, g in enumerate(zeros):
        phase = -g * logp
        out[j] = np.sum(amps * np.cos(phase)) ** 2 + np.sum(amps * np.sin(phase)) ** 2
    return out


def run(
    mode: str = "gap",
    sigma: float = SIGMA,
    seed: int = 137,
    shuffle_seed: int | None = None,
    greedy: bool = False,
) -> dict:
    """
    mode: 'gap' | 'shuffle' | 'uniform'
    sigma: energy window; use >= 1e6 for σ→∞
    greedy: low-threshold gate (MIN=E[γ1], all modes)
    """
    torch.manual_seed(seed)
    np.random.seed(seed)

    gaps = GAPS0.clone()
    if mode == "shuffle":
        ss = shuffle_seed if shuffle_seed is not None else seed
        rng = np.random.default_rng(ss)
        g = gaps.numpy().copy()
        gaps = torch.tensor(g[rng.permutation(len(g))], dtype=torch.float32)

    uniform = mode == "uniform"
    w = gap_weights(K_GAP, gaps, uniform=uniform)
    if mode == "shuffle":
        w_ref = gap_weights(K_GAP, GAPS0)
        w = w * (w_ref.abs().sum() / (w.abs().sum() + 1e-12))

    w_np = w.numpy()
    primes_np = PRIMES.numpy()
    E_q = H_PLANCK * (ZEROS / (2.0 * np.pi))
    R = R_pr(w_np, ZEROS, primes_np)

    phases = torch.rand(len(PRIMES)) * 2 * np.pi
    pos = torch.rand(N, 2) * 2.0 - 1.0
    vel = torch.rand(N, 2) * 0.3 - 0.15
    steps = int(T_MAX / DT)
    reservoir = 0.0
    counts = np.zeros(len(ZEROS), dtype=int)
    use_gauss = np.isfinite(sigma) and sigma < 1e6

    def forces(t, p, v):
        diff = p.unsqueeze(0) - p.unsqueeze(1)
        d2 = (diff ** 2).sum(-1, keepdim=True) + SOFT
        d = torch.sqrt(d2)
        f = COULOMB * diff / (d2 * d)
        eye = torch.eye(N, dtype=torch.bool)
        f = f.masked_fill(eye.unsqueeze(-1), 0.0)
        a = f.sum(1) + torch.stack([v[:, 1], -v[:, 0]], dim=-1) * B_FIELD
        for i, pr in enumerate(PRIMES):
            amp = (F_AMP * w[i]) / torch.sqrt(pr)
            ph = t * pr * torch.log(pr + 1e-9) + phases[i]
            a[:, 0] = a[:, 0] + amp * torch.sin(ph) * torch.cos(p[:, 1])
            a[:, 1] = a[:, 1] + amp * torch.cos(ph) * torch.sin(p[:, 0])
        return a - DRAG * v

    t = 0.0
    for step in range(steps):
        a1 = forces(t, pos, vel)
        reservoir += ETA * float((a1 ** 2).sum().item()) * DT

        if greedy:
            # low-threshold: emit as soon as γ1 is affordable
            if reservoir >= E_q[0]:
                for _ in range(3):
                    aff = np.where(E_q <= reservoir)[0]
                    if len(aff) == 0:
                        break
                    ww = R[aff]
                    s = ww.sum()
                    if s <= 0:
                        break
                    ww = ww / s
                    i = int(np.random.choice(aff, p=ww))
                    reservoir -= E_q[i]
                    counts[i] += 1
        else:
            # high-pressure burst: MIN = E[γ4], modes ≥ γ3
            if reservoir >= E_q[3]:
                for _ in range(3):
                    aff = np.where((E_q <= reservoir) & (E_q >= E_q[2]))[0]
                    if len(aff) == 0:
                        break
                    if use_gauss:
                        rf = np.exp(
                            -((E_q[aff] - reservoir) ** 2) / (2.0 * sigma ** 2)
                        )
                        ww = R[aff] * rf
                    else:
                        ww = R[aff].copy()
                    s = ww.sum()
                    if s <= 0:
                        break
                    ww = ww / s
                    i = int(np.random.choice(aff, p=ww))
                    reservoir -= E_q[i]
                    counts[i] += 1
                    speed2 = float((vel ** 2).sum())
                    if speed2 > 1e-8:
                        vel = vel * (
                            1.0 - min(0.005, E_q[i] / (speed2 + 1e-8))
                        )

        vm = vel + 0.5 * DT * a1
        pm = pos + 0.5 * DT * vel
        a2 = forces(t + 0.5 * DT, pm, vm)
        vel = vel + DT * a2
        pos = pos + DT * vm
        t += DT

    total = int(counts.sum())
    if greedy:
        if total > 0:
            Rn = R / (R.sum() + 1e-15)
            Cn = counts / (total + 1e-15)
            corr = float(np.corrcoef(Rn, Cn)[0, 1])
        else:
            corr = 0.0
    else:
        mask = slice(2, None)  # band γ ≥ γ3
        if total > 0 and counts[mask].sum() > 0:
            Rn = np.array(R[mask])
            Rn = Rn / (Rn.sum() + 1e-15)
            Cn = counts[mask].astype(float)
            Cn = Cn / (Cn.sum() + 1e-15)
            corr = float(np.corrcoef(Rn, Cn)[0, 1])
        else:
            corr = 0.0

    return {
        "mode": mode,
        "greedy": greedy,
        "sigma": None if not use_gauss else float(sigma),
        "photons": total,
        "counts": counts.tolist(),
        "R": R.tolist(),
        "corr_R": corr,
        "n_occ": int(np.sum(counts > 0)),
    }


def ensemble(mode: str = "gap", sigma: float = SIGMA, greedy: bool = False) -> dict:
    runs = []
    for s in SEEDS:
        if mode == "shuffle":
            runs.append(
                run("shuffle", sigma=sigma, seed=s, shuffle_seed=s + 99, greedy=greedy)
            )
        else:
            runs.append(run(mode, sigma=sigma, seed=s, greedy=greedy))
    C = np.mean([r["counts"] for r in runs], axis=0)
    corrs = [r["corr_R"] for r in runs]
    return {
        "mode": mode,
        "greedy": greedy,
        "sigma": "inf" if sigma >= 1e6 else sigma,
        "mean_counts": C.tolist(),
        "mean_corr": float(np.mean(corrs)),
        "std_corr": float(np.std(corrs)),
        "mean_photons": float(np.mean([r["photons"] for r in runs])),
        "mean_R": np.mean([r["R"] for r in runs], axis=0).tolist(),
        "runs": runs,
    }


def main():
    print("=" * 72)
    print("HIGH-PRESSURE EMISSION TOY + FALSIFICATION CONTROLS")
    print(f"k*={K_GAP}  eta={ETA}  h={H_PLANCK}  sigma={SIGMA}  T={T_MAX}")
    print("=" * 72)

    base = ensemble("gap", SIGMA)
    shuf = ensemble("shuffle", SIGMA)
    uni = ensemble("uniform", SIGMA)
    nog = ensemble("gap", sigma=1e9)
    greed = ensemble("gap", sigma=SIGMA, greedy=True)

    for name, res in [
        ("GAP k=-0.15", base),
        ("SHUFFLE", shuf),
        ("UNIFORM w=1", uni),
        ("GAP σ→∞", nog),
        ("GREEDY (ref)", greed),
    ]:
        print(
            f"{name:14s}  corr={res['mean_corr']:.3f}±{res['std_corr']:.3f}  "
            f"photons={res['mean_photons']:.1f}  "
            f"counts={np.round(res['mean_counts'], 1).tolist()}"
        )

    summary = {
        "gap": {
            "corr": base["mean_corr"],
            "std": base["std_corr"],
            "counts": base["mean_counts"],
        },
        "shuffle": {
            "corr": shuf["mean_corr"],
            "std": shuf["std_corr"],
            "counts": shuf["mean_counts"],
        },
        "uniform": {
            "corr": uni["mean_corr"],
            "std": uni["std_corr"],
            "counts": uni["mean_counts"],
        },
        "sigma_inf": {
            "corr": nog["mean_corr"],
            "std": nog["std_corr"],
            "counts": nog["mean_counts"],
        },
        "greedy": {
            "corr": greed["mean_corr"],
            "std": greed["std_corr"],
            "counts": greed["mean_counts"],
        },
    }
    with open(OUT / "falsification_controls.json", "w") as f:
        json.dump(summary, f, indent=2)

    # figure: four panels
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    labels = [f"{g:.1f}" for g in ZEROS]
    for ax, res, title in zip(
        axes.ravel(),
        [base, shuf, uni, nog],
        ["GAP k=-0.15", "SHUFFLE", "UNIFORM w=1", r"GAP $\sigma\to\infty$"],
    ):
        ax.bar(labels, res["mean_counts"], color="darkred", alpha=0.85)
        Rn = np.array(res["mean_R"])
        Rn = Rn / (Rn.sum() + 1e-15)
        ax2 = ax.twinx()
        ax2.plot(labels, Rn, "o-", color="steelblue", ms=4)
        ax.set_title(f"{title}\ncorr={res['mean_corr']:.2f}±{res['std_corr']:.2f}")
        ax.tick_params(axis="x", rotation=40)
        ax.set_ylabel("mean counts")
    fig.suptitle("Falsification controls — high-pressure gate", fontsize=12)
    fig.tight_layout()
    fig.savefig(OUT / "falsification_controls.png", dpi=140)
    plt.close()

    print(f"\nSaved → {OUT}")


if __name__ == "__main__":
    main()
