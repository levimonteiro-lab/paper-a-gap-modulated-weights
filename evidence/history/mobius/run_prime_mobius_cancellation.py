#!/usr/bin/env python3
"""
PM-01 — prime-Mobius cancellation at zeta zeros, against density-matched nulls.

Protocol frozen in PREREGISTRATION_PM01.md. Do not change decision thresholds
in this file; they are mirrored here only so meta.json records them.

Weights follow Paper A C1 verbatim: w_p(k) = max(1 + k g_p/ln p, 0.05), g_2 = 1.
S1 budget follows C2: S1(w) = sum |w_p| p^{-1/2} rescaled to the k=-0.5 design.
"""

from __future__ import annotations

import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "pm01_out"
OUT.mkdir(exist_ok=True)

# ------------------------------------------------------------------ config
SEED_BASE = 20260808
N_SEEDS = 20
N_PERM = 10_000
N_BOOT = 2_000
FLOOR = 0.05
K_DESIGN = -0.5
K_GRID = np.round(np.arange(-1.00, 0.5001, 0.05), 3)
OFFSETS = [0.05, 0.1, 0.25, 0.5, 1.0]
PLATEAU = (-0.60, -0.25)          # Paper A measured plateau
THRESH_P = 0.01
THRESH_R = 0.05

# (N_p, N_z) points: design + scale
SCALES = [(100, 30), (500, 100)]

ZEROS_FILE_CANDIDATES = [
    HERE.parent.parent / "Drafting" / "Paper_A_Arithmetic_Spectral" / "data" / "zeta_zeros_500.txt",  # 2026-09-05 (C105): caminho canonico; os tres abaixo foram arquivados/movidos em C104
    HERE.parent.parent / "Drafting" / "temp" / "_common" / "data" / "zeta_zeros_500.txt",
    HERE.parent.parent / "Drafting" / "Old" / "zeta_zeros_500.txt",
    HERE.parent.parent / "Drafting" / "tests_gap_toys" / "common" / "zeta_zeros_500.txt",
]

# ------------------------------------------------------------------ number theory
def sieve_primes(limit: int) -> np.ndarray:
    s = np.ones(limit + 1, dtype=bool)
    s[:2] = False
    for p in range(2, int(limit**0.5) + 1):
        if s[p]:
            s[p * p :: p] = False
    return np.flatnonzero(s)


def first_primes(n: int) -> np.ndarray:
    limit = 100
    while True:
        pr = sieve_primes(limit)
        if pr.size >= n:
            return pr[:n].astype(float)
        limit *= 2


def mobius_upto(limit: int) -> np.ndarray:
    """mu(n) for n = 0..limit via linear sieve."""
    mu = np.ones(limit + 1, dtype=np.int8)
    primes = []
    is_comp = np.zeros(limit + 1, dtype=bool)
    mu[0] = 0
    for i in range(2, limit + 1):
        if not is_comp[i]:
            primes.append(i)
            mu[i] = -1
        for p in primes:
            ip = i * p
            if ip > limit:
                break
            is_comp[ip] = True
            if i % p == 0:
                mu[ip] = 0
                break
            mu[ip] = -mu[i]
    return mu


def preceding_gaps(primes: np.ndarray) -> np.ndarray:
    g = np.empty_like(primes)
    g[0] = 1.0
    g[1:] = primes[1:] - primes[:-1]
    return g


# ------------------------------------------------------------------ weights (C1/C2)
def weights_gap(gaps, logp, k, floor=FLOOR):
    return np.maximum(1.0 + k * (gaps / logp), floor)


def S1_budget(w, primes):
    return float(np.sum(np.abs(w) * primes ** -0.5))


def floor_fraction(w, floor=FLOOR):
    return float(np.mean(w <= floor + 100 * np.finfo(float).eps))


# ------------------------------------------------------------------ fields
def field(t, amp, lam):
    """sum_j amp_j exp(-i t lam_j) and its first two t-derivatives."""
    t = np.atleast_1d(np.asarray(t, dtype=float))
    ph = np.exp(-1j * np.outer(t, lam))        # (T, J)
    a = amp[None, :]
    T0 = (ph * a).sum(axis=1)
    T1 = (ph * a * (-1j * lam)[None, :]).sum(axis=1)
    T2 = (ph * a * (-(lam**2))[None, :]).sum(axis=1)
    return T0, T1, T2


def metrics(t, w, primes, mu_amp, mu_lam):
    lp = np.log(primes)
    ap = w * primes**-0.5
    Tp, Tp1, Tp2 = field(t, ap, lp)
    Tm, Tm1, Tm2 = field(t, mu_amp, mu_lam)
    S, S1_, S2_ = Tp + Tm, Tp1 + Tm1, Tp2 + Tm2

    denom = np.sqrt(np.abs(Tp) ** 2 + np.abs(Tm) ** 2)
    C = np.abs(S) / np.maximum(denom, 1e-300)
    cosd = np.real(Tp * np.conj(Tm)) / np.maximum(np.abs(Tp) * np.abs(Tm), 1e-300)
    A = np.abs(S)
    E = A**2
    Epp = 2 * np.real(S2_ * np.conj(S)) + 2 * np.abs(S1_) ** 2
    return dict(C=C, cosd=cosd, A=A, E=E, Epp=Epp,
                absTp=np.abs(Tp), absTm=np.abs(Tm))


# ------------------------------------------------------------------ unfolding
def N_count(T):
    T = np.asarray(T, dtype=float)
    x = T / (2 * np.pi)
    return x * (np.log(np.maximum(x, 1e-12)) - 1.0) + 0.875


def N_inv(u, lo=5.0, hi=1e6):
    """Numeric inverse of N_count, vectorised bisection."""
    u = np.atleast_1d(np.asarray(u, dtype=float))
    a = np.full_like(u, lo)
    b = np.full_like(u, hi)
    for _ in range(200):
        m = 0.5 * (a + b)
        f = N_count(m) - u
        a = np.where(f < 0, m, a)
        b = np.where(f < 0, b, m)
    return 0.5 * (a + b)


def gue_unfolded(n, rng):
    """n GUE eigenvalues, unfolded to mean spacing 1 (bulk, semicircle unfold)."""
    m = max(4 * n, 64)
    g = (rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m))) / np.sqrt(2.0)
    H = (g + g.conj().T) / 2.0
    ev = np.sort(np.linalg.eigvalsh(H))
    R = 2.0 * np.sqrt(m)                       # semicircle radius for this scaling
    x = np.clip(ev / R, -1, 1)
    # cumulative semicircle -> uniform density
    u = (m / np.pi) * (x * np.sqrt(1 - x**2) + np.arcsin(x))
    u = u - u.min()
    lo = (u.size - n) // 2                     # take bulk
    seg = u[lo : lo + n]
    return seg - seg[0]


# ------------------------------------------------------------------ probe sets
def build_probes(zeros, n_z, rng, seed):
    z = zeros[:n_z]
    uz = N_count(z)
    u0, u1 = uz[0], uz[-1]
    out = {}
    out["zeros"] = z

    # density-matched uniform: uniform in unfolded coordinate
    u = np.sort(rng.uniform(u0, u1, size=n_z))
    out["rand_dens"] = N_inv(u)

    # gap-shuffled zeros: permute unfolded spacings
    d = np.diff(uz)
    us = np.concatenate([[u0], u0 + np.cumsum(rng.permutation(d))])
    out["zeros_shuffled"] = N_inv(us)

    # GUE surrogate scaled to the same unfolded span
    gu = gue_unfolded(n_z, rng)
    if gu[-1] > 0:
        gu = gu * ((u1 - u0) / gu[-1])
    out["gue"] = N_inv(u0 + gu)

    # naive uniform in t (diagnostic of the density confound only)
    out["rand_unif"] = np.sort(rng.uniform(z[0], z[-1], size=n_z))
    return out


# ------------------------------------------------------------------ statistics
def perm_p(a, b, rng, n_perm=N_PERM):
    """Two-sided permutation test on the difference of medians."""
    a, b = np.asarray(a), np.asarray(b)
    obs = np.median(a) - np.median(b)
    pool = np.concatenate([a, b])
    na = a.size
    cnt = 0
    for _ in range(n_perm):
        pr = rng.permutation(pool)
        d = np.median(pr[:na]) - np.median(pr[na:])
        if abs(d) >= abs(obs) - 1e-15:
            cnt += 1
    return obs, (cnt + 1) / (n_perm + 1)


def boot_ci(x, rng, n_boot=N_BOOT, q=(2.5, 97.5)):
    x = np.asarray(x)
    idx = rng.integers(0, x.size, size=(n_boot, x.size))
    meds = np.median(x[idx], axis=1)
    return float(np.percentile(meds, q[0])), float(np.percentile(meds, q[1]))


# ------------------------------------------------------------------ main
def load_zeros():
    for p in ZEROS_FILE_CANDIDATES:
        if p.is_file():
            z = np.loadtxt(p, dtype=float).ravel()
            z = np.sort(z[np.isfinite(z) & (z > 0)])
            return z, str(p)
    raise FileNotFoundError("zeta_zeros_500.txt not found")


def run_scale(n_p, n_z, zeros, rows_probe, rows_k, rows_off, log):
    primes = first_primes(n_p)
    gaps = preceding_gaps(primes)
    logp = np.log(primes)
    X_p = int(primes[-1])
    X_mu = X_p                                   # symmetric truncation (draft default)

    mu = mobius_upto(X_mu)
    n_idx = np.arange(1, X_mu + 1)
    keep = mu[1:] != 0
    mu_amp = mu[1:][keep].astype(float) * n_idx[keep] ** -0.5
    mu_lam = np.log(n_idx[keep].astype(float))

    w_des = weights_gap(gaps, logp, K_DESIGN)
    S1_REF = S1_budget(w_des, primes)
    f_floor = floor_fraction(w_des)
    log.append(f"[Np={n_p} Nz={n_z}] X_p=X_mu={X_p}  S1_REF={S1_REF:.6f}  floor={100*f_floor:.1f}%")

    # ---- H1/H3/H4: design k, raw arm, probes vs controls
    pooled = {k: [] for k in ["rand_dens", "zeros_shuffled", "gue", "rand_unif"]}
    pooled_cos = {k: [] for k in pooled}
    z_m = None
    for s in range(N_SEEDS):
        rng = np.random.default_rng(SEED_BASE + 1000 * s + n_p)
        pr = build_probes(zeros, n_z, rng, s)
        for tag, t in pr.items():
            m = metrics(t, w_des, primes, mu_amp, mu_lam)
            if tag == "zeros":
                if z_m is None:
                    z_m = m
                continue
            pooled[tag].append(m["C"])
            pooled_cos[tag].append(m["cosd"])
    pooled = {k: np.concatenate(v) for k, v in pooled.items()}
    pooled_cos = {k: np.concatenate(v) for k, v in pooled_cos.items()}

    rng = np.random.default_rng(SEED_BASE + 7)
    med_z = float(np.median(z_m["C"]))
    ciz = boot_ci(z_m["C"], rng)
    rows_probe.append(dict(N_p=n_p, N_z=n_z, X_p=X_p, X_mu=X_mu, arm="raw", k=K_DESIGN,
                           probe="zeros", n=int(z_m["C"].size),
                           med_C=med_z, ci_lo=ciz[0], ci_hi=ciz[1],
                           med_cos=float(np.median(z_m["cosd"])),
                           med_A=float(np.median(z_m["A"])),
                           med_absTp=float(np.median(z_m["absTp"])),
                           med_absTm=float(np.median(z_m["absTm"])),
                           med_Epp=float(np.median(z_m["Epp"])),
                           delta_med="", p_perm="", rel_effect=""))
    for tag, arr in pooled.items():
        d, p = perm_p(z_m["C"], arr, rng)
        mc = float(np.median(arr))
        ci = boot_ci(arr, rng)
        _, p_cos = perm_p(z_m["cosd"], pooled_cos[tag], rng)
        rows_probe.append(dict(N_p=n_p, N_z=n_z, X_p=X_p, X_mu=X_mu, arm="raw", k=K_DESIGN,
                               probe=tag, n=int(arr.size),
                               med_C=mc, ci_lo=ci[0], ci_hi=ci[1],
                               med_cos=float(np.median(pooled_cos[tag])),
                               med_A="", med_absTp="", med_absTm="", med_Epp="",
                               delta_med=d, p_perm=p,
                               rel_effect=1.0 - med_z / mc if mc else ""))
        log.append(f"   zeros vs {tag:16s} med_C {med_z:.4f} vs {mc:.4f}  "
                   f"R={1-med_z/mc:+.4f}  p={p:.4g}  (cos p={p_cos:.4g})")

    # ---- H2: k-sweep, S1 arm (and raw for contrast)
    for arm in ("S1", "raw"):
        for k in K_GRID:
            w = weights_gap(gaps, logp, float(k))
            ff = floor_fraction(w)
            if arm == "S1":
                w = w * (S1_REF / S1_budget(w, primes))
            m = metrics(zeros[:n_z], w, primes, mu_amp, mu_lam)
            rows_k.append(dict(N_p=n_p, N_z=n_z, arm=arm, k=float(k),
                               floor_pct=100 * ff,
                               med_C=float(np.median(m["C"])),
                               med_cos=float(np.median(m["cosd"])),
                               med_A=float(np.median(m["A"])),
                               med_Epp=float(np.median(m["Epp"]))))

    # ---- H5: offsets
    for dlt in OFFSETS:
        m = metrics(zeros[:n_z] + dlt, w_des, primes, mu_amp, mu_lam)
        rows_off.append(dict(N_p=n_p, N_z=n_z, offset=dlt,
                             med_C=float(np.median(m["C"])),
                             med_cos=float(np.median(m["cosd"])),
                             med_A=float(np.median(m["A"]))))

    # ---- robustness: asymmetric truncation X_mu != X_p
    asym = []
    for fac in (0.25, 0.5, 2.0, 4.0):
        Xm = max(4, int(X_p * fac))
        mu2 = mobius_upto(Xm)
        ni = np.arange(1, Xm + 1)
        kp = mu2[1:] != 0
        amp2 = mu2[1:][kp].astype(float) * ni[kp] ** -0.5
        lam2 = np.log(ni[kp].astype(float))
        mz = metrics(zeros[:n_z], w_des, primes, amp2, lam2)
        rng2 = np.random.default_rng(SEED_BASE + 31)
        ctl = []
        for s in range(N_SEEDS):
            r = np.random.default_rng(SEED_BASE + 1000 * s + n_p)
            pr = build_probes(zeros, n_z, r, s)
            ctl.append(metrics(pr["rand_dens"], w_des, primes, amp2, lam2)["C"])
        ctl = np.concatenate(ctl)
        _, p = perm_p(mz["C"], ctl, rng2, n_perm=2000)
        mc = float(np.median(ctl))
        mzz = float(np.median(mz["C"]))
        asym.append(dict(N_p=n_p, N_z=n_z, X_p=X_p, X_mu=Xm, ratio=fac,
                         med_C_zeros=mzz, med_C_rand=mc,
                         rel_effect=1 - mzz / mc, p_perm=p))
    return dict(med_z=med_z, pooled={k: float(np.median(v)) for k, v in pooled.items()},
                med_A=float(np.median(z_m["A"])),
                med_A_rand=float(np.median(
                    np.concatenate([metrics(build_probes(zeros, n_z, np.random.default_rng(SEED_BASE + 1000 * s + n_p), s)["rand_dens"],
                                            w_des, primes, mu_amp, mu_lam)["A"] for s in range(N_SEEDS)]))),
                cos_z=float(np.median(z_m["cosd"])),
                cos_rand=float(np.median(pooled_cos["rand_dens"])),
                S1_REF=S1_REF, floor_pct=100 * f_floor, X_p=X_p, asym=asym)


def write_csv(path, rows):
    if not rows:
        return
    keys = list(rows[0].keys())
    with open(path, "w", encoding="utf-8") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join("" if r.get(k, "") == "" else
                             (f"{r[k]:.6g}" if isinstance(r[k], (int, float, np.floating)) else str(r[k]))
                             for k in keys) + "\n")


def main():
    zeros, zpath = load_zeros()
    log = [f"PM-01 run {datetime.now(timezone.utc).isoformat()}", f"zeros: {zpath} (n={zeros.size})"]
    rows_probe, rows_k, rows_off = [], [], []
    summary = {}
    for n_p, n_z in SCALES:
        summary[f"Np{n_p}_Nz{n_z}"] = run_scale(n_p, n_z, zeros, rows_probe, rows_k, rows_off, log)

    write_csv(OUT / "pm01_probes.csv", rows_probe)
    write_csv(OUT / "pm01_ksweep.csv", rows_k)
    write_csv(OUT / "pm01_offsets.csv", rows_off)
    asym_rows = [a for s in summary.values() for a in s["asym"]]
    write_csv(OUT / "pm01_asymmetric_truncation.csv", asym_rows)

    meta = dict(
        protocol="PM-01", prereg="PREREGISTRATION_PM01.md",
        run_utc=datetime.now(timezone.utc).isoformat(),
        seed_base=SEED_BASE, n_seeds=N_SEEDS, n_perm=N_PERM, n_boot=N_BOOT,
        floor=FLOOR, k_design=K_DESIGN, k_grid=[float(x) for x in K_GRID],
        offsets=OFFSETS, scales=SCALES, plateau=PLATEAU,
        thresholds=dict(p=THRESH_P, rel_effect=THRESH_R),
        zeros_source=zpath,
        python=sys.version, numpy=np.__version__, platform=platform.platform(),
        summary={k: {kk: vv for kk, vv in v.items() if kk != "asym"} for k, v in summary.items()},
    )
    (OUT / "pm01_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    (OUT / "pm01_run.log").write_text("\n".join(log), encoding="utf-8")
    print("\n".join(log))
    print("\nwrote:", OUT)


if __name__ == "__main__":
    main()
# [2026-09-05 C105] caminho(s) relativo(s) ajustado(s) apos mover para tests_prime_mobius/ (um nivel abaixo). Sem alteracao de fisica.
