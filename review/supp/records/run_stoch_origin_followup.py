#!/usr/bin/env python3
"""
Stochastic origin follow-up:
  (1) Height-jitter grid σ_t ∈ {0.1, 0.25, 0.5, 1.0}
      — ranking preservation: gap vs shuffle / uniform on |Ψ| and S_A at zeros
  (2) Canonical-style R_δ^log under none vs logfreq centre jitter

Diagnostic / robustness only. Does not claim Ψ ~ ζ.
"""
from __future__ import annotations

from pathlib import Path
import json
import csv
import sys
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Z6: real table only — never a hardcoded short list (ZERO_USAGE_AUDIT Achado 3)
sys.path.insert(0, str(Path(__file__).resolve().parent))
from zeros_catalog import as_ordinates, catalog_info  # noqa: E402

OUT = Path("artifacts/stoch_origin_followup")
OUT.mkdir(parents=True, exist_ok=True)


def first_primes(n: int) -> np.ndarray:
    primes = [2]
    x = 3
    while len(primes) < n:
        lim = int(x**0.5) + 1
        if all(x % p for p in primes if p < lim):
            primes.append(x)
        x += 2
    return np.array(primes, dtype=float)


N_P = 100
N_Z = 30
PRIMES = first_primes(N_P)
LOGP = np.log(PRIMES)
GAPS0 = np.empty_like(PRIMES)
GAPS0[0] = 1.0  # paper: g_2 = 1
GAPS0[1:] = PRIMES[1:] - PRIMES[:-1]
SQRTP = np.sqrt(PRIMES)

K = -0.5
FLOOR = 0.05
N_SEEDS = 40
DELTA = 0.1  # absolute tolerance on ln p for triads

ZEROS = as_ordinates(N_Z)


def weights_from_gaps(gaps: np.ndarray, k: float = K, floor: float = FLOOR) -> np.ndarray:
    return np.maximum(1.0 + k * (gaps / LOGP), floor)


def s1_norm(w: np.ndarray) -> float:
    return float(np.sum(np.abs(w) / SQRTP))


def equalize(w: np.ndarray, s1_ref: float) -> np.ndarray:
    s = s1_norm(w)
    return w * (s1_ref / s) if s > 1e-15 else w.copy()


def R_delta_triad_log(w: np.ndarray, omega: np.ndarray | None = None, delta: float = DELTA) -> float:
    """
    Log-frequency triad leakage (pipeline-local implementation).
    ω = ln p (or shifted), a = w/(√p+1), W = exp(-(Δω/δ)²)
    R = Σ W |a_i a_j a_k| / (Σ a²)^{3/2}

    Absolute scale may differ from other codepaths; use orderings within this script.
    """
    if omega is None:
        omega = LOGP
    a = w / (SQRTP + 1.0)
    n = len(a)
    energy = float(np.sum(a * a))
    if energy < 1e-30:
        return 0.0
    denom = energy**1.5
    acc = 0.0
    for i in range(n):
        for j in range(i, n):  # i <= j
            wij = omega[i] + omega[j]
            ai_aj = abs(a[i] * a[j])
            for k in range(n):
                dom = abs(wij - omega[k])
                if dom <= delta * 3:
                    W = np.exp(-((dom / delta) ** 2))
                    if W < 1e-8:
                        continue
                    acc += W * ai_aj * abs(a[k])
    return float(acc / denom)


def psi_at_zeros(w: np.ndarray, t_shift: float, zeros: np.ndarray):
    """Mean |Ψ| and mean S_A ~ 1/|Ψ|² at shifted zero ordinates."""
    t = zeros + t_shift
    amps = w / SQRTP
    phase = -np.outer(t, LOGP)
    psi = (amps * np.exp(1j * phase)).sum(axis=1)
    amp = np.abs(psi)
    sa = 1.0 / (amp**2 + 1e-12)
    return float(np.mean(amp)), float(np.mean(sa))


def main() -> None:
    w_gap0 = weights_from_gaps(GAPS0)
    S1_REF = s1_norm(w_gap0)
    w_gap = equalize(w_gap0, S1_REF)
    w_uni = equalize(np.ones_like(PRIMES), S1_REF)

    Rd_gap = R_delta_triad_log(w_gap)
    Rd_uni = R_delta_triad_log(w_uni)
    print(f"S1_ref={S1_REF:.5f}")
    print(f"R_delta log  gap={Rd_gap:.6f}  uniform={Rd_uni:.6f}")

    # -------------------------------------------------------------------------
    # (1) Height jitter grid
    # -------------------------------------------------------------------------
    SIGMAS = [0.1, 0.25, 0.5, 1.0]
    height_rows = []
    print("\n=== (1) Height jitter grid ===")
    print(
        f"{'sigma_t':>8} {'SA g<s':>8} {'SA g<u':>8} "
        f"{'amp g>s':>8} {'amp g>u':>8} {'SA_g':>10} {'SA_s':>10}"
    )

    for sigma_t in SIGMAS:
        sa_g, sa_u, sa_s = [], [], []
        am_g, am_u, am_s = [], [], []
        for seed in range(N_SEEDS):
            rng = np.random.default_rng(20_000 + seed)
            g_shuf = GAPS0.copy()
            rng.shuffle(g_shuf)
            w_shuf = equalize(weights_from_gaps(g_shuf), S1_REF)
            dt = float(rng.normal(0.0, sigma_t))
            for w, sa_l, am_l in [
                (w_gap, sa_g, am_g),
                (w_uni, sa_u, am_u),
                (w_shuf, sa_s, am_s),
            ]:
                amp, sa = psi_at_zeros(w, dt, ZEROS)
                sa_l.append(sa)
                am_l.append(amp)

        sa_g, sa_u, sa_s = map(np.array, (sa_g, sa_u, sa_s))
        am_g, am_u, am_s = map(np.array, (am_g, am_u, am_s))
        rec = {
            "sigma_t": sigma_t,
            "frac_SA_gap_lt_shuf": float(np.mean(sa_g < sa_s)),
            "frac_SA_gap_lt_uni": float(np.mean(sa_g < sa_u)),
            "frac_amp_gap_gt_shuf": float(np.mean(am_g > am_s)),
            "frac_amp_gap_gt_uni": float(np.mean(am_g > am_u)),
            "SA_gap_mean": float(sa_g.mean()),
            "SA_uni_mean": float(sa_u.mean()),
            "SA_shuf_mean": float(sa_s.mean()),
            "amp_gap_mean": float(am_g.mean()),
            "amp_shuf_mean": float(am_s.mean()),
        }
        height_rows.append(rec)
        print(
            f"{sigma_t:8.2f} {rec['frac_SA_gap_lt_shuf']:8.2f} {rec['frac_SA_gap_lt_uni']:8.2f} "
            f"{rec['frac_amp_gap_gt_shuf']:8.2f} {rec['frac_amp_gap_gt_uni']:8.2f} "
            f"{rec['SA_gap_mean']:10.3e} {rec['SA_shuf_mean']:10.3e}"
        )

    # -------------------------------------------------------------------------
    # (2) R_δ log: none vs logfreq centre jitter
    # Height/phase do not change R_δ (weights-only). logfreq shifts ω = ln p - μ.
    # -------------------------------------------------------------------------
    print("\n=== (2) R_δ log under weight schemes + logfreq jitter ===")
    SIGMA_MU = 0.05
    shift_list = ["none", "logfreq"]
    rd_records = {st: {sch: [] for sch in ["gap", "uniform", "shuffle"]} for st in shift_list}
    rd_rows = []

    for seed in range(N_SEEDS):
        rng = np.random.default_rng(30_000 + seed)
        g_shuf = GAPS0.copy()
        rng.shuffle(g_shuf)
        w_shuf = equalize(weights_from_gaps(g_shuf), S1_REF)
        schemes = {"gap": w_gap, "uniform": w_uni, "shuffle": w_shuf}
        dmu = float(rng.normal(0.0, SIGMA_MU))

        for sch, w in schemes.items():
            rd = R_delta_triad_log(w, omega=LOGP)
            rd_records["none"][sch].append(rd)
            rd_rows.append(
                {"seed": seed, "shift": "none", "scheme": sch, "R_delta": rd, "mu": 0.0}
            )

        omega_shift = LOGP - dmu
        for sch, w in schemes.items():
            rd = R_delta_triad_log(w, omega=omega_shift)
            rd_records["logfreq"][sch].append(rd)
            rd_rows.append(
                {"seed": seed, "shift": "logfreq", "scheme": sch, "R_delta": rd, "mu": dmu}
            )

    print(
        f"{'shift':<10} {'scheme':<10} {'Rd_mean':>10} {'Rd_std':>10} "
        f"{'frac g<s':>10} {'frac g<u':>10}"
    )
    for st in shift_list:
        rg = np.array(rd_records[st]["gap"])
        ru = np.array(rd_records[st]["uniform"])
        rs = np.array(rd_records[st]["shuffle"])
        f_gs = float(np.mean(rg < rs))
        f_gu = float(np.mean(rg < ru))
        for sch, arr in [("gap", rg), ("uniform", ru), ("shuffle", rs)]:
            print(f"{st:<10} {sch:<10} {arr.mean():10.4f} {arr.std():10.4f}", end="")
            if sch == "shuffle":
                print(f" {f_gs:10.2f} {f_gu:10.2f}")
            else:
                print()

    # -------------------------------------------------------------------------
    # Figures
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    sigs = [r["sigma_t"] for r in height_rows]
    axes[0].plot(sigs, [r["frac_SA_gap_lt_shuf"] for r in height_rows], "o-", label="SA: gap<shuf")
    axes[0].plot(sigs, [r["frac_amp_gap_gt_shuf"] for r in height_rows], "s-", label="|Ψ|: gap>shuf")
    axes[0].plot(sigs, [r["frac_SA_gap_lt_uni"] for r in height_rows], "^-", label="SA: gap<uni")
    axes[0].axhline(0.7, color="gray", ls="--", lw=1, label="0.7 threshold")
    axes[0].axhline(0.5, color="lightgray", ls=":", lw=1)
    axes[0].set_xlabel(r"height jitter $\sigma_t$")
    axes[0].set_ylabel("fraction of seeds")
    axes[0].set_ylim(0, 1.05)
    axes[0].set_title("(1) Ranking vs height jitter")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)

    data = [
        rd_records["none"]["gap"],
        rd_records["none"]["uniform"],
        rd_records["none"]["shuffle"],
        rd_records["logfreq"]["gap"],
        rd_records["logfreq"]["uniform"],
        rd_records["logfreq"]["shuffle"],
    ]
    bp = axes[1].boxplot(
        data,
        tick_labels=["g", "u", "s", "g-μ", "u-μ", "s-μ"],
        patch_artist=True,
    )
    cols = ["C0", "C1", "C2", "C0", "C1", "C2"]
    for patch, c in zip(bp["boxes"], cols):
        patch.set_facecolor(c)
        patch.set_alpha(0.55)
    axes[1].set_ylabel(r"$R_\delta^{\log}$")
    axes[1].set_title(r"(2) $R_\delta$ none vs logfreq jitter")
    axes[1].grid(alpha=0.3, axis="y")
    fig.suptitle(f"Follow-up: height grid + R_δ  | N_p={N_P} k={K} seeds={N_SEEDS}")
    fig.tight_layout()
    fig.savefig(OUT / "followup_height_Rd.png", dpi=140)
    plt.close()

    with open(OUT / "height_grid.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(height_rows[0].keys()))
        wr.writeheader()
        wr.writerows(height_rows)

    with open(OUT / "rd_rows.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rd_rows[0].keys()))
        wr.writeheader()
        wr.writerows(rd_rows)

    meta = {
        "N_p": N_P,
        "n_zeros": int(len(ZEROS)),
        "k": K,
        "S1_ref": S1_REF,
        "N_seeds": N_SEEDS,
        "DELTA_log": DELTA,
        "Rd_gap": Rd_gap,
        "Rd_uni": Rd_uni,
        "sigmas_t": SIGMAS,
        "sigma_mu": SIGMA_MU,
        "zeros_catalog": catalog_info(),
        "note": (
            "R_delta uses a=w/(sqrt(p)+1), omega=ln p, Gaussian W_delta; "
            "height does not affect R_delta. Absolute R_delta scale is pipeline-local."
        ),
    }
    with open(OUT / "meta.json", "w") as f:
        json.dump(meta, f, indent=2)

    print(f"\nArtifacts: {OUT.resolve()}")
    print("Files:", ", ".join(sorted(p.name for p in OUT.iterdir())))


if __name__ == "__main__":
    main()
