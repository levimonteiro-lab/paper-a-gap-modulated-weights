#!/usr/bin/env python3
"""
EXP-PM-03 — runner.  CONTRA `PREREGISTRATION_PM03_ALPHA_K.md` §1/§2.

    python3 run_pm03.py --selftest
    python3 run_pm03.py --execute [--smoke]

So' calcula campos: C(t; alpha, k) = |T_p + alpha T_mu| / sqrt(|T_p|^2 + alpha^2 |T_mu|^2) em t = zeros ordinais
e nos controlos do PM-01 (build_probes, mesmos seeds), braco S1, para a grelha A_ALL x K_GRID.
Toda a estatistica e' do `analyse_pm03.py`.  Reutiliza o motor do PM-01 (run_prime_mobius_cancellation.py).
"""
from __future__ import annotations

import argparse, hashlib, json, platform, sys, time
from datetime import datetime, timezone
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "pm03_out"
PREREG = HERE / "PREREGISTRATION_PM03_ALPHA_K.md"
sys.path.insert(0, str(HERE))
import run_prime_mobius_cancellation as PM  # noqa: E402  (first_primes, preceding_gaps, mobius_upto, weights_gap, S1_budget, build_probes, load_zeros)

SCALES = [(500, 100), (1229, 200)]
A_ALL = [0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 4.0]
K_GRID = np.round(np.arange(-1.00, 0.5001, 0.05), 3)
K_DESIGN = -0.5
N_SEEDS = 20
SEED_BASE = PM.SEED_BASE            # 20260808 — os seeds do PM-01
CONTROLOS = ("rand_dens", "zeros_shuffled", "gue", "rand_unif")
REPRO_PM01 = {-0.5: 0.791194, 0.0: 0.784166}


def sha16(p: Path) -> str:
    return hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()[:16]


def field0(t, amp, lam, chunk=256):
    """sum_j amp_j exp(-i t lam_j), em blocos de t (memoria)."""
    t = np.asarray(t, float); out = np.empty(t.size, dtype=complex)
    for i in range(0, t.size, chunk):
        out[i:i + chunk] = (np.exp(-1j * np.outer(t[i:i + chunk], lam)) * amp[None, :]).sum(axis=1)
    return out


def montar_pontos(zeros, n_z, n_p):
    t, lab, seed = [list(zeros[:n_z])], ["zeros"] * n_z, [-1] * n_z
    for s in range(N_SEEDS):
        rng = np.random.default_rng(SEED_BASE + 1000 * s + n_p)
        pr = PM.build_probes(zeros, n_z, rng, s)
        for tag in CONTROLOS:
            t.append(pr[tag]); lab += [tag] * n_z; seed += [s] * n_z
    return np.concatenate(t), np.array(lab), np.array(seed)


def mobius_terms(X):
    mu = PM.mobius_upto(X); n = np.arange(1, X + 1); keep = mu[1:] != 0
    return mu[1:][keep].astype(float) * n[keep] ** -0.5, np.log(n[keep].astype(float)), n[keep], mu[1:][keep]


def campos_escala(n_p, n_z, zeros, alphas=A_ALL, kgrid=K_GRID):
    primes = PM.first_primes(n_p); gaps = PM.preceding_gaps(primes); logp = np.log(primes); X = int(primes[-1])
    mu_amp, mu_lam, n_sf, mu_sf = mobius_terms(X)
    t, lab, seed = montar_pontos(zeros, n_z, n_p)
    Tmu = field0(t, mu_amp, mu_lam)
    S1_REF = PM.S1_budget(PM.weights_gap(gaps, logp, K_DESIGN), primes)
    Tp, S1 = {}, {}
    for k in kgrid:
        w = PM.weights_gap(gaps, logp, float(k)); w = w * (S1_REF / PM.S1_budget(w, primes))
        Tp[float(k)] = field0(t, w * primes ** -0.5, logp); S1[float(k)] = PM.S1_budget(w, primes)
    cells = [(a, float(k)) for a in alphas for k in kgrid]
    C = np.empty((len(cells), t.size))
    for i, (a, k) in enumerate(cells):
        S = Tp[k] + a * Tmu; C[i] = np.abs(S) / np.maximum(np.sqrt(np.abs(Tp[k]) ** 2 + a * a * np.abs(Tmu) ** 2), 1e-300)
    # V2 — identidade no ponto degenerado (w = 1, alpha = 1): T_p + T_mu = T_composite, nos zeros
    tz = t[lab == "zeros"]; Tp1 = field0(tz, primes ** -0.5, logp); Tm = field0(tz, mu_amp, mu_lam)
    comp = ~np.isin(n_sf, primes.astype(int)); Tc = field0(tz, mu_amp[comp], mu_lam[comp])
    ident = float(np.max(np.abs(Tp1 + Tm - Tc)))
    # V-SIGN — a metrica ve o sinal de mu (celula alpha = 1, k = -0.5, zeros): mu vs |mu|
    Tabs = field0(tz, np.abs(mu_amp), mu_lam); Tpd = Tp[K_DESIGN][lab == "zeros"]; Tmd = Tmu[lab == "zeros"]
    c_mu = np.median(np.abs(Tpd + Tmd) / np.sqrt(np.abs(Tpd) ** 2 + np.abs(Tmd) ** 2))
    c_abs = np.median(np.abs(Tpd + Tabs) / np.sqrt(np.abs(Tpd) ** 2 + np.abs(Tabs) ** 2))
    return dict(C=C, alpha=np.array([c[0] for c in cells]), k=np.array([c[1] for c in cells]), label=lab, seed=seed, t=t,
                S1=np.array([S1[c[1]] for c in cells]), S1_REF=S1_REF, X=X, n_sf=int(mu_amp.size),
                identity_err=ident, sign_diff=float(abs(c_mu - c_abs)))


def execute(smoke: bool):
    if not PREREG.exists():
        raise SystemExit("RECUSADO: pre-registo em falta.")
    OUT.mkdir(exist_ok=True)
    zeros, zsrc = PM.load_zeros()
    escalas = SCALES[:1] if smoke else SCALES
    meta = dict(protocol="EXP-PM-03", prereg="PREREGISTRATION_PM03_ALPHA_K.md (congelado 2026-09-18)", sha_prereg=sha16(PREREG),
                sha_analyse=sha16(HERE / "analyse_pm03.py"), sha_engine_pm01=sha16(HERE / "run_prime_mobius_cancellation.py"),
                zeros_source=zsrc, gamma1=float(zeros[0]), seed_base=SEED_BASE, n_seeds=N_SEEDS, alphas=A_ALL, k_grid=[float(k) for k in K_GRID],
                k_design=K_DESIGN, floor=PM.FLOOR, scales=[], smoke=bool(smoke), completo=False,
                run_utc=datetime.now(timezone.utc).isoformat(), python=sys.version, numpy=np.__version__, platform=platform.platform())
    t0 = time.time()
    for n_p, n_z in escalas:
        t1 = time.time(); d = campos_escala(n_p, n_z, zeros)
        np.savez(OUT / f"pm03_fields_{n_p}_{n_z}.npz", **{k: d[k] for k in ("C", "alpha", "k", "label", "seed", "t", "S1", "S1_REF")})
        meta["scales"].append(dict(N_p=n_p, N_z=n_z, X=d["X"], n_squarefree=d["n_sf"], S1_REF=d["S1_REF"], identity_err=d["identity_err"],
                                   sign_diff=d["sign_diff"], n_points=int(d["t"].size), segundos=round(time.time() - t1, 1)))
        if (n_p, n_z) == (500, 100):
            meta["identity_err"] = d["identity_err"]; meta["sign_diff"] = d["sign_diff"]
        print(f"  [{n_p},{n_z}] X={d['X']} sq-free {d['n_sf']}  S1_REF {d['S1_REF']:.6f}  identidade {d['identity_err']:.2e}  sign_diff {d['sign_diff']:.4f}  ({time.time() - t1:.0f}s)", flush=True)
    meta["completo"] = bool(not smoke and len(escalas) == len(SCALES)); meta["segundos"] = round(time.time() - t0, 1)
    (OUT / "meta.json").write_text(json.dumps(meta, indent=2))
    print(f"\n  escrito {OUT}/  ({meta['segundos']}s)\n  Seguinte: python3 analyse_pm03.py   (UMA vez; smoke nao adjudica)")


def selftest() -> int:
    ok = True
    def chk(c, m):
        nonlocal ok
        print(("  ok   " if c else "  FALHA") + " " + m); ok &= bool(c)
    zeros, _ = PM.load_zeros()
    chk(abs(zeros[0] - 14.134725141734695) < 1e-12, f"zeros reais (gamma_1 = {zeros[0]})")
    chk(np.allclose(K_GRID, PM.K_GRID), "K_GRID = PM-01")
    d = campos_escala(500, 100, zeros, alphas=[1.0], kgrid=np.array([-0.5, 0.0]))
    lab = d["label"]
    for k0, v in REPRO_PM01.items():
        i = int(np.flatnonzero(np.abs(d["k"] - k0) < 1e-9)[0]); m = float(np.median(d["C"][i][lab == "zeros"]))
        chk(abs(m - v) < 1e-5, f"reproducao PM-01 (500,100) S1 alpha=1 k={k0}: med C(zeros) {m:.6f} = {v}")
    chk(abs(d["S1_REF"] - 9.809115) < 1e-6, f"S1_REF(500) = {d['S1_REF']:.6f} (PM-01: 9.809115)")
    chk(np.max(np.abs(d["S1"] - d["S1_REF"])) < 1e-9, "S1(w(k)) = S1_REF em todos os k")
    chk(d["identity_err"] < 1e-10, f"identidade T_p(w=1) + T_mu = T_composite: {d['identity_err']:.2e}")
    chk(d["sign_diff"] > 1e-3, f"V-SIGN: |med C(mu) - med C(|mu|)| = {d['sign_diff']:.4f} > 1e-3 (Z7)")
    chk(int(np.sum(lab == "zeros")) == 100 and int(np.sum(lab == "rand_dens")) == 2000, "pontos: 100 zeros + 20x100 rand_dens")
    # alpha abre o ponto degenerado: com w = 1 (raw) T_p + alpha T_mu - T_comp = (1 - alpha) T_p^unit != 0 para alpha != 1
    primes = PM.first_primes(50); lp = np.log(primes); mu_amp, mu_lam, n_sf, _ = mobius_terms(int(primes[-1])); tz = zeros[:10]
    comp = ~np.isin(n_sf, primes.astype(int))
    Tp1 = field0(tz, primes ** -0.5, lp); Tm = field0(tz, mu_amp, mu_lam); Tc = field0(tz, mu_amp[comp], mu_lam[comp])
    chk(np.max(np.abs((Tp1 + 0.5 * Tm) - (0.5 * Tp1 + 0.5 * Tc))) < 1e-12, "alpha != 1: T = (1 - alpha) T_p^unit + alpha T_composite (algebra)")
    print("\n  SELFTEST", "OK" if ok else "FALHOU")
    return 0 if ok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true"); ap.add_argument("--execute", action="store_true"); ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    if a.execute:
        execute(a.smoke)
