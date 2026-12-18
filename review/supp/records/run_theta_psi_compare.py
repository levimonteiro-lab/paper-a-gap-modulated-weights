#!/usr/bin/env python3
"""
Compare Riemann–Siegel θ(t), Hardy-style phase reference, and arithmetic packet phase Ψ_k(t).

Ψ_k(t) = sum_p w_p(k) p^{-1/2} exp(-i t log p)
θ(t)   = arg Γ(1/4 + i t/2) - (t/2) log π

Diagnostic only: does NOT claim Ψ ~ ζ or Hardy Z.
"""
from __future__ import annotations

from pathlib import Path
import json
import csv
import sys
import numpy as np
from scipy.special import loggamma
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Z6: real table only — never a hardcoded short list (ZERO_USAGE_AUDIT Achado 3)
sys.path.insert(0, str(Path(__file__).resolve().parent))
from zeros_catalog import as_ordinates, catalog_info  # noqa: E402

OUT = Path("artifacts/theta_psi_compare")
OUT.mkdir(parents=True, exist_ok=True)

# -----------------------------------------------------------------------------
# Primes, gaps, weights (paper convention: g2 = 1)
# -----------------------------------------------------------------------------
def first_primes(n: int) -> np.ndarray:
    if n < 1:
        return np.array([], dtype=float)
    primes = [2]
    x = 3
    while len(primes) < n:
        lim = int(x**0.5) + 1
        if all(x % p for p in primes if p < lim):
            primes.append(x)
        x += 2
    return np.array(primes, dtype=float)


N_P = 100
PRIMES = first_primes(N_P)
LOGP = np.log(PRIMES)
GAPS = np.empty_like(PRIMES)
GAPS[0] = 1.0  # paper: g_2 = 1
GAPS[1:] = PRIMES[1:] - PRIMES[:-1]


def gap_weights(k: float, floor: float = 0.05) -> np.ndarray:
    w = 1.0 + k * (GAPS / LOGP)
    return np.maximum(w, floor)


def s1_norm(w: np.ndarray) -> float:
    return float(np.sum(np.abs(w) / np.sqrt(PRIMES)))


def equalize_s1(w: np.ndarray, s1_ref: float) -> np.ndarray:
    s = s1_norm(w)
    if s < 1e-15:
        return w.copy()
    return w * (s1_ref / s)


# -----------------------------------------------------------------------------
# Riemann–Siegel theta
# -----------------------------------------------------------------------------
def rs_theta(t: np.ndarray) -> np.ndarray:
    """θ(t) = arg(Γ(1/4 + i t/2)) - (t/2) log(π), continuous, θ(0)=0."""
    t = np.asarray(t, dtype=float)
    z = 0.25 + 0.5j * t
    return np.imag(loggamma(z)) - 0.5 * t * np.log(np.pi)


def rs_theta_deriv_asymp(t: np.ndarray) -> np.ndarray:
    """θ'(t) ≈ (1/2) log(t / (2π))."""
    t = np.asarray(t, dtype=float)
    return 0.5 * np.log(np.maximum(t, 1e-12) / (2 * np.pi))


# -----------------------------------------------------------------------------
# Arithmetic packet
# -----------------------------------------------------------------------------
def psi_packet(t: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Ψ(t) = sum w_p / sqrt(p) * exp(-i t log p)."""
    t = np.asarray(t, dtype=float)
    amps = w / np.sqrt(PRIMES)
    phase = -np.outer(t, LOGP)  # (n_t, n_p)
    return (amps * np.exp(1j * phase)).sum(axis=1)


def phase_metrics(psi: np.ndarray, dt: float | None = None) -> dict:
    amp = np.abs(psi)
    arg = np.angle(psi)
    unwrapped = np.unwrap(arg)
    out = {
        "amp": amp,
        "arg": arg,
        "unwrapped": unwrapped,
        "S_A_proxy": 1.0 / (amp**2 + 1e-12),
        "psi_dot": None,
    }
    if dt is not None and len(psi) > 2:
        out["psi_dot"] = np.gradient(unwrapped, dt)
    return out


# Probe ordinates — first N_Z real zeros from in-repo catalogue (Z4/Z6)
N_Z = 30
ZEROS = as_ordinates(N_Z)


def main() -> None:
    k_design = -0.5
    floor = 0.05

    w_gap = gap_weights(k_design, floor)
    s1_ref = s1_norm(w_gap)
    w_gap_s1 = equalize_s1(w_gap, s1_ref)
    w_uni = equalize_s1(np.ones_like(PRIMES), s1_ref)

    rng = np.random.default_rng(42)
    g_shuf = GAPS.copy()
    rng.shuffle(g_shuf)
    w_shuf = np.maximum(1.0 + k_design * (g_shuf / LOGP), floor)
    w_shuf = equalize_s1(w_shuf, s1_ref)

    schemes = {
        "gap": w_gap_s1,
        "uniform": w_uni,
        "shuffle": w_shuf,
    }

    # Dense grid through first zeros
    t_min, t_max = 5.0, 105.0
    dt = 0.05
    t_grid = np.arange(t_min, t_max + dt, dt)
    theta = rs_theta(t_grid)
    theta_z = rs_theta(ZEROS)

    rows = []
    phase_at_zeros = {name: {} for name in schemes}

    fig, axes = plt.subplots(3, 2, figsize=(12, 10))

    for name, w in schemes.items():
        psi = psi_packet(t_grid, w)
        met = phase_metrics(psi, dt=dt)
        psi_z = psi_packet(ZEROS, w)
        met_z = phase_metrics(psi_z)

        th_dot = np.gradient(theta, dt)
        mask = (t_grid > 20) & (t_grid < 100)
        if met["psi_dot"] is not None:
            c_vel = float(np.corrcoef(met["psi_dot"][mask], th_dot[mask])[0, 1])
        else:
            c_vel = float("nan")

        amp_z = np.abs(psi_z)
        sa_z = 1.0 / (amp_z**2 + 1e-12)
        mean_sa = float(np.mean(sa_z))
        mean_amp = float(np.mean(amp_z))
        R_z = float(np.abs(np.mean(np.exp(1j * np.angle(psi_z)))))

        rows.append(
            {
                "scheme": name,
                "k": k_design,
                "S1_ref": s1_ref,
                "N_p": N_P,
                "mean_|Psi|_at_zeros": mean_amp,
                "mean_S_A_at_zeros": mean_sa,
                "resultant_R_at_zeros": R_z,
                "corr_phase_vel_vs_theta_prime": c_vel,
                "floor_frac": float(np.mean(w <= floor + 1e-15)),
            }
        )
        phase_at_zeros[name] = {
            "amp": amp_z.tolist(),
            "arg": np.angle(psi_z).tolist(),
            "S_A": sa_z.tolist(),
            "theta": theta_z.tolist(),
        }

        axes[0, 0].plot(t_grid, met["amp"], label=name, lw=0.9, alpha=0.85)
        axes[0, 1].plot(t_grid, met["unwrapped"], label=name, lw=0.9, alpha=0.85)
        axes[1, 0].plot(t_grid, met["S_A_proxy"], label=name, lw=0.8, alpha=0.8)
        axes[1, 1].plot(ZEROS, amp_z, "o-", label=name, ms=4)
        axes[2, 0].plot(ZEROS, sa_z, "o-", label=name, ms=4)

    axes[2, 1].plot(t_grid, theta, color="k", lw=1.2, label="θ(t)")
    axes[2, 1].plot(
        t_grid,
        rs_theta_deriv_asymp(t_grid),
        "--",
        color="gray",
        lw=1,
        label="θ'(t) asymp",
    )
    for z in ZEROS[:15]:
        axes[2, 1].axvline(z, color="crimson", alpha=0.15, lw=0.6)

    axes[0, 0].set_title(r"$|\Psi_k(t)|$ on critical-height grid")
    axes[0, 0].set_xlabel("t")
    axes[0, 0].legend(fontsize=8)
    axes[0, 0].grid(alpha=0.3)

    axes[0, 1].set_title(r"unwrapped Arg $\Psi_k(t)$")
    axes[0, 1].set_xlabel("t")
    axes[0, 1].legend(fontsize=8)
    axes[0, 1].grid(alpha=0.3)

    axes[1, 0].set_title(r"phase-action proxy $1/|\Psi|^2$")
    axes[1, 0].set_xlabel("t")
    axes[1, 0].set_yscale("log")
    axes[1, 0].legend(fontsize=8)
    axes[1, 0].grid(alpha=0.3)

    axes[1, 1].set_title(r"$|\Psi_k|$ at Riemann zeros $\gamma_n$")
    axes[1, 1].set_xlabel(r"$\gamma_n$")
    axes[1, 1].legend(fontsize=8)
    axes[1, 1].grid(alpha=0.3)

    axes[2, 0].set_title(r"$S_A$ proxy at zeros")
    axes[2, 0].set_xlabel(r"$\gamma_n$")
    axes[2, 0].set_yscale("log")
    axes[2, 0].legend(fontsize=8)
    axes[2, 0].grid(alpha=0.3)

    axes[2, 1].set_title("Riemann–Siegel θ(t) and θ' asymptotic")
    axes[2, 1].set_xlabel("t")
    axes[2, 1].legend(fontsize=8)
    axes[2, 1].grid(alpha=0.3)

    fig.suptitle(
        f"RS θ vs arithmetic packet  |  N_p={N_P}, k={k_design}, "
        f"S1-equalized, floor={floor}",
        fontsize=12,
    )
    fig.tight_layout()
    fig.savefig(OUT / "theta_psi_panels.png", dpi=150)
    plt.close()

    # Visual-only scaled overlay (do not interpret as Ψ following θ)
    fig2, ax = plt.subplots(figsize=(10, 4))
    ax.plot(t_grid, theta, "k-", lw=1.5, label="θ(t) RS")
    mask = (t_grid > 20) & (t_grid < 100)
    for name, w in schemes.items():
        psi = psi_packet(t_grid, w)
        uw = np.unwrap(np.angle(psi))
        scale = (np.ptp(theta[mask]) + 1e-12) / (np.ptp(uw[mask]) + 1e-12)
        uw_s = (uw - uw[mask][0]) * scale + theta[mask][0]
        ax.plot(t_grid, uw_s, lw=0.9, alpha=0.8, label=f"{name} (scaled unwrap)")
    for z in ZEROS[:12]:
        ax.axvline(z, color="crimson", alpha=0.2, lw=0.7)
    ax.set_xlabel("t")
    ax.set_ylabel("phase (θ natural; Ψ scaled for display)")
    ax.set_title("RS θ(t) vs scaled unwrapped Arg Ψ_k (visual only — different objects)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig2.tight_layout()
    fig2.savefig(OUT / "theta_vs_argpsi_scaled.png", dpi=150)
    plt.close()

    with open(OUT / "summary_schemes.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)

    with open(OUT / "phase_at_zeros.json", "w") as f:
        json.dump(
            {
                "zeros": ZEROS.tolist(),
                "theta_at_zeros": theta_z.tolist(),
                **phase_at_zeros,
            },
            f,
            indent=2,
        )

    meta = {
        "N_p": N_P,
        "k": k_design,
        "floor": floor,
        "S1_ref": s1_ref,
        "t_grid": [t_min, t_max, dt],
        "n_zeros": len(ZEROS),
        "gap_g2": 1.0,
        "zeros_catalog": catalog_info(),
        "note": (
            "Arg Ψ is arithmetic packet phase; θ is archimedean RS phase. "
            "Scaled plot is visual only. Not a claim that Ψ ~ ζ."
        ),
    }
    with open(OUT / "meta.json", "w") as f:
        json.dump(meta, f, indent=2)

    print("=== Summary (k=-0.5, S1-equalized, N_p=100) ===")
    print(f"S1_ref = {s1_ref:.6f}")
    print(
        f"{'scheme':<10} {'mean|Ψ|_γ':>12} {'mean S_A':>12} "
        f"{'R_zeros':>10} {'corr(ψ̇,θ′)':>12}"
    )
    for r in rows:
        print(
            f"{r['scheme']:<10} {r['mean_|Psi|_at_zeros']:12.6f} "
            f"{r['mean_S_A_at_zeros']:12.4e} {r['resultant_R_at_zeros']:10.4f} "
            f"{r['corr_phase_vel_vs_theta_prime']:12.4f}"
        )
    print(f"\nArtifacts: {OUT.resolve()}")
    print("Files:", ", ".join(sorted(p.name for p in OUT.iterdir())))


if __name__ == "__main__":
    main()
