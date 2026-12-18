#!/usr/bin/env python3
"""
EXP-ZENV-03 -- RUNNER.  Contra PREREGISTRATION_ZENV_03.md.  NAO ADJUDICA.
Cego: imprime so' regime (fase 0), gates de instrumento e custo. Nenhum W/varE de braco.

  python3 run_zenv03.py --dimensiona   # fase 0: A* pela regra congelada -> regime.json
  python3 run_zenv03.py --smoke        # 3 replicas, pasta descartavel; custo
  python3 run_zenv03.py --execute      # 20 replicas; Q1 eq+cru, Q2 eq

Sistema DECLARADO (nao e' o toy do autor): NS 2D vorticidade, nu=2e-3, alpha=0.1, 64^2,
dt=0.02, ETDRK4 (Kassam-Trefethen), dealiasing 2/3, k=0 projectado. T_burn=60, T_meas=60.
Reutiliza de run_zenv01.py: construtores de forcing (autor), compute_wsrl (autor, stable),
casado_espacial, pshuf, nbar/nbar_inv (envelope N2).  S normalizada por log(N^2) (C59).
"""
import sys, json, csv, time, hashlib
import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_zenv01 as Z                                   # noqa: E402

SMOKE = "--smoke" in sys.argv
OUT   = HERE / ("zenv03_smoke_descartado" if SMOKE else "zenv03_out")
PREREG = HERE / "PREREGISTRATION_ZENV_03.md"
# ---- CONGELADO (§1) ------------------------------------------------------------
N = 64; Lbox = 2*np.pi; dx = Lbox/N; dt = 0.02; nu = 2e-3; alpha = 0.1
T_BURN, T_MEAS = 60.0, 60.0; NB, NM = int(T_BURN/dt), int(T_MEAS/dt)
GRELHA_A = (1.0, 2.0, 4.0, 8.0); CHAOS_MIN, CFL_MAX = 0.1, 0.6
XI, M_ZEROS, SEED = 0.5, 30, 20260902
# --------------------------------------------------------------------------------
k = 2*np.pi*np.fft.fftfreq(N, d=dx); KX, KY = np.meshgrid(k, k); K2 = KX**2 + KY**2
K2i = K2.copy(); K2i[0, 0] = 1.0; KMOD = np.sqrt(K2)
Lop = -nu*K2 - alpha; E1 = np.exp(dt*Lop); E2 = np.exp(dt*Lop/2)
_M = 32; _r = np.exp(1j*np.pi*(np.arange(1, _M+1) - 0.5)/_M); _LR = dt*Lop[..., None] + _r
Qc = dt*np.mean((np.exp(_LR/2) - 1)/_LR, axis=-1).real
F1 = dt*np.mean((-4 - _LR + np.exp(_LR)*(4 - 3*_LR + _LR**2))/_LR**3, axis=-1).real
F2 = dt*np.mean((2 + _LR + np.exp(_LR)*(-2 + _LR))/_LR**3, axis=-1).real
F3 = dt*np.mean((-4 - 3*_LR - _LR**2 + np.exp(_LR)*(4 - _LR))/_LR**3, axis=-1).real
DEAL = (np.abs(KX) < 2/3*k.max()) & (np.abs(KY) < 2/3*k.max())


def NL(wh, fh):
    psi = wh/K2i; u = np.fft.ifft2(1j*KY*psi).real; v = np.fft.ifft2(-1j*KX*psi).real
    wx = np.fft.ifft2(1j*KX*wh).real; wy = np.fft.ifft2(1j*KY*wh).real
    n = DEAL*np.fft.fft2(-(u*wx + v*wy)) + fh; n[0, 0] = 0.0; return n, u, v


def step(wh, fh):
    Nv, u, v = NL(wh, fh); a = E2*wh + Qc*Nv; Na, _, _ = NL(a, fh)
    b = E2*wh + Qc*Na; Nb, _, _ = NL(b, fh); c = E2*a + Qc*(2*Nb - Nv); Nc, _, _ = NL(c, fh)
    return E1*wh + Nv*F1 + 2*(Na + Nb)*F2 + Nc*F3, max(np.abs(u).max(), np.abs(v).max())


def entropia_corr(wh):
    E = np.abs(wh)**2; p = E/(E.sum() + 1e-12)
    return float(-np.sum(p*np.log(p + 1e-12))/np.log(p.size))          # log(N^2): correccao C59


def base_de(fh):
    b = np.fft.ifft2(fh).real; return b/b.std()                          # rms = 1 (equalizacao)


def run_ns(base, A, ic_seed, env=None, pair=False):
    """Uma corrida. env: array de NB+NM factores [1+xi*Gamma]. Observaveis so' em [NB, NB+NM)."""
    rng = np.random.default_rng(ic_seed); w0 = 0.1*rng.standard_normal((N, N))
    wh = np.fft.fft2(w0); wh[0, 0] = 0
    wh2 = None
    if pair:
        wh2 = np.fft.fft2(w0 + 1e-6*rng.standard_normal((N, N))); wh2[0, 0] = 0
    fhat0 = np.fft.fft2(A*base)
    S_l, W_l, E_t, cfl, nan = [], [], np.empty(NM), 0.0, 0
    for t in range(NB + NM):
        fh = fhat0*(1.0 if env is None else env[t])
        wh, um = step(wh, fh); cfl = max(cfl, um*dt/dx)
        if pair: wh2, _ = step(wh2, fh)
        if t >= NB:
            om = np.fft.ifft2(wh).real; E_t[t-NB] = float(np.sum(om**2))
            if not np.isfinite(E_t[t-NB]): nan += 1
            if (t-NB) % 20 == 0:
                S_l.append(entropia_corr(wh)); W_l.append(Z.compute_wsrl(wh, stable=True))
    om = np.fft.ifft2(wh).real; Ek = np.abs(wh)**2
    out = dict(S=float(np.mean(S_l)), W=float(np.mean(W_l)), varE=float(np.var(E_t, ddof=1)),
               meanE=float(np.mean(E_t)), highk=float(Ek[KMOD > 16].sum()/max(Ek.sum(), 1e-300)),
               wrms=float(np.sqrt(np.mean(om**2))), cfl=float(cfl), nan=nan)
    if pair:
        d = np.fft.ifft2(wh - wh2).real; out["chaos"] = float(np.sqrt(np.mean(d**2))/max(out["wrms"], 1e-300))
    return out


def dimensiona():
    OUT.mkdir(exist_ok=True); base = base_de(Z.build_prime_forcing()); tab = []
    print(f"   {'A':>5s} {'wrms':>7s} {'chaos':>7s} {'cfl':>6s}   (PRIME-eq, 3 sementes; burn-in so')")
    for A in GRELHA_A:
        rs = []
        for s in (900, 901, 902):
            # so' burn-in: mede divergencia do par no fim de T_burn (sem observaveis)
            rng = np.random.default_rng(s); w0 = 0.1*rng.standard_normal((N, N))
            wh = np.fft.fft2(w0); wh[0, 0] = 0; wh2 = np.fft.fft2(w0 + 1e-6*rng.standard_normal((N, N))); wh2[0, 0] = 0
            fh = np.fft.fft2(A*base); cfl = 0.0
            for t in range(NB):
                wh, um = step(wh, fh); wh2, _ = step(wh2, fh); cfl = max(cfl, um*dt/dx)
            om = np.fft.ifft2(wh).real; wr = float(np.sqrt(np.mean(om**2)))
            rs.append(dict(wrms=wr, chaos=float(np.sqrt(np.mean(np.fft.ifft2(wh-wh2).real**2))/max(wr, 1e-300)), cfl=cfl))
        m = {kk: float(np.mean([r[kk] for r in rs])) for kk in ("wrms", "chaos", "cfl")}; m["A"] = A; tab.append(m)
        print(f"   {A:5.1f} {m['wrms']:7.3f} {m['chaos']:7.3f} {m['cfl']:6.3f}")
    ok = [m for m in tab if m["chaos"] > CHAOS_MIN and m["cfl"] < CFL_MAX]
    A_star = ok[0]["A"] if ok else None
    reg = dict(grelha=tab, A_star=A_star, regra="menor A com chaos>0.1 e cfl<0.6",
               chaos_at_Astar=(ok[0]["chaos"] if ok else 0.0), wrms_at_Astar=(ok[0]["wrms"] if ok else None))
    (OUT / "regime.json").write_text(json.dumps(reg, indent=2))
    print(f"   A* = {A_star}" if A_star else "   BLOQUEADO: nenhum A satisfaz a regra. PARA e traz regime.json.")


def envelopes3(rng_env, gamma, wrms):
    """Gamma(t) para NB+NM passos; c pela dinamica: c*om_M = 2*pi*wrms (prereg §1)."""
    tt = np.arange(NB + NM)*dt
    om = gamma*np.log(gamma); c = 2*np.pi*wrms/om[-1]
    s = np.diff(Z.nbar(gamma)); s = np.append(s, s[-1]); w = np.maximum(1.0 - 0.5*s, 0.05)
    def G(oms, ws, ph=None):
        ph = np.zeros_like(oms) if ph is None else ph
        return (ws[None, :]*np.sin(c*oms[None, :]*tt[:, None] + ph[None, :])).mean(axis=1)
    g0 = G(om, w); vr = g0.var()
    u = Z.nbar(gamma); pts = np.sort(rng_env.uniform(u[0], u[-1], len(gamma))); gs = Z.nbar_inv(pts)
    gc = G(gs*np.log(gs), rng_env.permutation(w)); gc *= np.sqrt(vr/gc.var())
    gp = G(om, w, rng_env.uniform(0, 2*np.pi, len(om))); gp *= np.sqrt(vr/gp.var())
    gper = np.sin(c*om.mean()*tt); gper *= np.sqrt(vr/gper.var())
    g1 = G(om, np.ones_like(w)); g1 *= np.sqrt(vr/g1.var())
    envs = {"NONE": np.ones(NB+NM), "ZERO": 1+XI*g0, "ZERO-w1": 1+XI*g1, "CASADO-T": 1+XI*gc, "PHASE": 1+XI*gp, "PER": 1+XI*gper}
    return envs, dict(c=float(c), omega_max_frac_nyq=float(c*om[-1]/(np.pi/dt)), var_gamma=float(vr),
                      min_env=float(min(e.min() for e in envs.values())))


def main():
    if not PREREG.exists(): sys.exit("RECUSADO: pre-registo em falta.")
    if "--dimensiona" in sys.argv: return dimensiona()
    if not (SMOKE or "--execute" in sys.argv): sys.exit(__doc__)
    regp = HERE / "zenv03_out" / "regime.json"
    if not regp.exists(): sys.exit("RECUSADO: fase 0 em falta (--dimensiona).")
    reg = json.loads(regp.read_text()); A = reg.get("A_star")
    if A is None: sys.exit("RECUSADO: fase 0 BLOQUEADO (sem A*).")
    wrms0 = reg["wrms_at_Astar"]
    OUT.mkdir(exist_ok=True); t0 = time.time(); NREP = 3 if SMOKE else 20

    prime_hat = Z.build_prime_forcing(); base_p = base_de(prime_hat)
    # V-DECAY: A=0 vs A* (mesma IC), so' <E> (instrumento)
    e0 = run_ns(base_p, 0.0, 800)["meanE"]; eA = run_ns(base_p, A, 800)["meanE"]
    decay = e0/max(eA, 1e-300); print(f"   V-DECAY <E>(A=0)/<E>(A*) = {decay:.1e}   (exige < 1e-3)   [{time.time()-t0:.0f} s, 2 corridas]")

    gamma = np.loadtxt(Z.CAT)[:M_ZEROS]
    sha_g = hashlib.sha256(",".join(f"{x:.6f}" for x in gamma).encode()).hexdigest()
    rng = np.random.default_rng(SEED)
    cols = ("S", "W", "varE", "meanE", "highk", "wrms", "cfl", "nan")
    linhas = [["q", "braco", "orc", "replica"] + list(cols)]; budget = 0.0; n = 0

    def grava(q, b, orc, i, r):
        nonlocal n
        linhas.append([q, b, orc, i] + [f"{r[c]:.8g}" for c in cols]); n += 1

    for i in range(NREP):
        ic = 1000 + i
        arms = {"HARM": Z.build_harmonic_forcing(), "RAND": Z.build_random_forcing(seed=100+i),
                "PRIME": prime_hat, "CASADO": Z.casado_espacial(rng, prime_hat), "PSHUF": Z.pshuf(rng, prime_hat)}
        for b, fh in arms.items():
            be = base_de(fh); budget = max(budget, abs(be.std() - 1.0))
            grava("Q1", b, "eq", i, run_ns(be, A, ic))
            braw = np.fft.ifft2(fh).real; braw = braw*(base_p.std()/max(braw.std(), 1e-300))*np.sqrt(np.sum(np.abs(fh)**2)/np.sum(np.abs(prime_hat)**2))
            grava("Q1", b, "raw", i, run_ns(braw, A, ic))          # cru: potencia relativa ao PRIME
    env_meta = None
    for i in range(NREP):
        ic = 2000 + i
        envs, env_meta = envelopes3(np.random.default_rng(3000 + i), gamma, wrms0)
        for b, e in envs.items():
            grava("Q2", b, "eq", i, run_ns(base_p, A, ic, env=e))

    with open(OUT / "zenv03_trials.csv", "w", newline="") as f: csv.writer(f).writerows(linhas)
    meta = dict(A_star=A, decay_ratio=float(decay), budget_max_dev=float(budget), sha_gamma=sha_g, nrep=NREP,
                xi=XI, recalculos=0, smoke=SMOKE, **env_meta, nu=nu, alpha=alpha, dt=dt, T_burn=T_BURN, T_meas=T_MEAS,
                l2_corridas=n, l2_segundos=round(time.time()-t0, 1), l2_s_por_corrida=round((time.time()-t0)/max(n, 1), 2))
    (OUT / "meta.json").write_text(json.dumps(meta, indent=2))
    print(f"   A*={A:g}   V-BUDGET {budget:.1e}   V-NYQ {env_meta['omega_max_frac_nyq']:.3f} pi/dt   min(1+xiG)={env_meta['min_env']:.3f}")
    print(f"   corridas {n}   {meta['l2_segundos']} s   ({meta['l2_s_por_corrida']} s/corrida)   escrito: {OUT/'zenv03_trials.csv'}")
    print("   ADJUDICACAO: python3 analyse_zenv03.py  (runner nao adjudica)")


if __name__ == "__main__":
    main()
