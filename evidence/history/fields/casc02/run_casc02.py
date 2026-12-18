#!/usr/bin/env python3
"""
EXP-CASC-02 -- RUNNER.  Contra PREREGISTRATION_CASC_02.md.  NAO ADJUDICA.
Cego: fase 0 imprime so' nucleacao / <phi>(T) / dF/F / <k>; execute imprime so' custo.

  python3 run_casc02.py --dimensiona   # fase 0: eps*, A_p*, k_match -> regime.json
  python3 run_casc02.py --smoke        # 2 replicas, pasta descartavel
  python3 run_casc02.py --execute      # 20 replicas x 3 bracos, emparelhadas

Sistema DECLARADO (nao e' o modelo do autor): Allen-Cahn com poco duplo inclinado (h),
ruido termico Theta, pulso acima do limiar de nucleacao.  Mantido do autor: forcing de 6
primos, controlador psi (verbatim do CASC-01 = v4), acoplamento f*(1+0.25k), k0=-0.5.
"""
import sys, json, csv, time, hashlib, inspect
import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent / "casc01"))
import run_casc01 as C1                                          # noqa: E402  (forcing + laplaciano + params psi)

SMOKE = "--smoke" in sys.argv
OUT = HERE / ("casc02_smoke_descartado" if SMOKE else "casc02_out")
PREREG = HERE / "PREREGISTRATION_CASC_02.md"
# ---- CONGELADO (§1) ------------------------------------------------------------
N, L, dt, T_final = 200, 100.0, 0.05, 700.0   # T=700 declarado antes da fase 0 (alcance do t_relax)
D, h, THETA = 1.0, 0.15, 1e-3
t_pert, pert_sigma = 50.0, 5.5
D_psi, gamma, beta, eta, lambda_psi, k0 = C1.D_psi, C1.gamma, C1.beta, C1.eta, C1.lambda_psi, C1.k0
GRELHA_EPS, GRELHA_AP = (0.02, 0.05, 0.10), (0.5, 1.0, 1.5, 2.0)
dx = L/N; STEPS = int(T_final/dt); TP = int(t_pert/dt)
X = np.linspace(0, L, N)[:, None]; Y = np.linspace(0, L, N)[None, :]
DIST2 = (X - L/2)**2 + (Y - L/2)**2; PULSO = np.exp(-DIST2/(2*pert_sigma**2))
# --------------------------------------------------------------------------------
lap = C1.laplace_np
_f = C1.prime_forcing(); FORCING = _f/_f.std()                    # rms 1 antes de eps


def psi_step(phi, psi):
    """Controlador do autor, VERBATIM do v4/CASC-01 (hash em meta: V-CTRL)."""
    gx, gy = np.gradient(phi, dx); R = np.sqrt(gx**2 + gy**2) + 0.05*np.abs(phi)
    E = 0.5*phi**2 + 0.25*phi**4
    dpsi = D_psi*lap(psi)/dx**2 - gamma*psi + beta*R - eta*E
    psi = psi + dt*dpsi; psi = np.clip(psi, -2.5, 2.5)
    return psi, k0 + lambda_psi*psi


def F_gl(phi):
    gx, gy = np.gradient(phi, dx)
    return float(np.sum(0.25*phi**4 - 0.5*phi**2 - h*phi + 0.5*D*(gx**2 + gy**2))*dx*dx)


def run(seed, mode, eps, A_p, k_fixed=None, pulso=True):
    """Uma corrida. Ruido e IC da semente (emparelhados entre bracos: mesma semente, mesma ordem de draws)."""
    rng = np.random.default_rng(seed)
    phi = -1.0 + 0.05*rng.standard_normal((N, N)); psi = np.zeros((N, N))
    I_t = np.empty(STEPS); F_pre = np.nan; kbar = 0.0
    for s in range(STEPS):
        if mode == "ADAPT":
            psi, k_loc = psi_step(phi, psi); Leff = eps*FORCING*(1 + 0.25*k_loc); kbar += float(k_loc.mean())
        else:
            kk = k0 if mode == "FIX" else k_fixed; Leff = eps*FORCING*(1 + 0.25*kk); kbar += kk
        if s == TP:
            F_pre = F_gl(phi)
            if pulso: phi = phi + A_p*PULSO
        dphi = D*lap(phi)/dx**2 + phi - phi**3 + h + Leff
        phi = phi + dt*dphi + np.sqrt(2*THETA*dt)*rng.standard_normal((N, N))
        gx, gy = np.gradient(phi, dx); I_t[s] = float(np.sum(np.sqrt(gx**2 + gy**2)))
    F_T = F_gl(phi)
    post = I_t[TP:]; pk = int(np.argmax(post)); t_peak = pk*dt; t_relax = np.nan
    for i in range(pk, len(post)):
        if post[i] <= post[pk]*0.25: t_relax = (i - pk)*dt; break
    return dict(t_peak=t_peak, t_relax=t_relax, dF=F_pre - F_T, F0=F_pre, FT=F_T, I_peak=float(post[pk]),
                phi_T=float(phi.mean()), nuc=int(phi.mean() > 0), kbar_run=kbar/STEPS,
                nan_phi=int(not np.all(np.isfinite(phi))))


def v_ctrl():
    """V-CTRL numerico: psi_step == passo de psi da classe verbatim do autor (cascade_v4_verbatim, exige scipy)."""
    try:
        import cascade_v4_verbatim as V
        cfg = V.CascadeConfig(); sim = V.CascadeSimulator(cfg, use_adaptive_psi=True)
    except Exception as e:
        print("   V-CTRL: verbatim/scipy indisponivel ->", e); return 9.0
    rng = np.random.default_rng(3); phi0 = -1.0 + 0.3*rng.standard_normal((N, N))
    sim.phi = phi0.copy(); sim.psi[:] = 0.0; sim.current_time = 0.0; sim.step()      # dx, dt, params iguais (N=200, L=100, dt=0.05)
    psi_mine, _ = psi_step(phi0, np.zeros((N, N)))
    return float(np.abs(sim.psi - psi_mine).max())


def dimensiona():
    OUT.mkdir(exist_ok=True); reg = dict(quiet={}, pulso={}, regra="eps*=maior com V-QUIET; A_p*=menor com 3/3 nuc e dF/F>1%")
    print("   fase 0.1 -- V-QUIET (FIX, sem pulso, 3 sementes): eps -> nucleacoes espontaneas")
    eps_star = None
    for eps in GRELHA_EPS:
        nuc = [run(900+s, "FIX", eps, 0.0, pulso=False)["nuc"] for s in range(3)]
        reg["quiet"][str(eps)] = nuc; print(f"      eps={eps:.2f}  nuc={nuc}")
        if sum(nuc) == 0: eps_star = eps
    if eps_star is None: reg["eps_star"] = None; (OUT/"regime.json").write_text(json.dumps(reg, indent=2)); print("   BLOQUEADO: sem eps quieto."); return
    print(f"   eps* = {eps_star}")
    print("   fase 0.2 -- pulso (FIX, 3 sementes): A_p -> nuc, dF/F")
    ap_star = None
    for A in GRELHA_AP:
        rs = [run(900+s, "FIX", eps_star, A) for s in range(3)]
        nuc = [r["nuc"] for r in rs]; dff = float(np.mean([r["dF"]/abs(r["F0"]) for r in rs]))
        reg["pulso"][str(A)] = dict(nuc=nuc, dF_over_F=dff); print(f"      A_p={A:.1f}  nuc={nuc}  dF/F={dff:.4f}")
        if ap_star is None and sum(nuc) == 3 and dff > 0.01: ap_star = A
    reg["eps_star"] = eps_star; reg["A_p_star"] = ap_star
    if ap_star is None: (OUT/"regime.json").write_text(json.dumps(reg, indent=2)); print("   BLOQUEADO: sem A_p que nucleie 3/3 com dF/F>1%."); return
    ks = [run(900+s, "ADAPT", eps_star, ap_star)["kbar_run"] for s in range(3)]
    reg["kbar"] = float(np.mean(ks)); reg["k_match"] = round(float(np.mean(ks)), 4)
    (OUT/"regime.json").write_text(json.dumps(reg, indent=2))
    print(f"   A_p* = {ap_star}   k_match = {reg['k_match']} (sementes {np.round(ks, 4)})")


def main():
    if not PREREG.exists(): sys.exit("RECUSADO: pre-registo em falta.")
    if "--dimensiona" in sys.argv: return dimensiona()
    if not (SMOKE or "--execute" in sys.argv): sys.exit(__doc__)
    regp = HERE / "casc02_out" / "regime.json"
    if not regp.exists(): sys.exit("RECUSADO: fase 0 em falta.")
    reg = json.loads(regp.read_text())
    if reg.get("eps_star") is None or reg.get("A_p_star") is None: sys.exit("RECUSADO: fase 0 BLOQUEADA.")
    eps, A, km = reg["eps_star"], reg["A_p_star"], reg["k_match"]
    OUT.mkdir(exist_ok=True); t0 = time.time(); NREP = 2 if SMOKE else 20
    ctrl = v_ctrl(); print(f"   V-CTRL: |psi_autor - psi_runner| apos 1 passo = {ctrl:.1e} (exige <= 1e-12; scipy necessario)")
    cols = ("t_peak", "t_relax", "dF", "F0", "FT", "I_peak", "phi_T", "nuc", "kbar_run", "nan_phi")
    linhas = [["braco", "replica", "seed"] + list(cols)]; n = 0
    for i in range(NREP):
        seed = 1000 + i
        for b in ("ADAPT", "FIX", "KMATCH"):
            r = run(seed, b, eps, A, k_fixed=km); linhas.append([b, i, seed] + [f"{r[c]:.8g}" for c in cols]); n += 1
        print(f"   replica {i+1}/{NREP} ok  [{time.time()-t0:.0f} s]")
    with open(OUT / "casc02_trials.csv", "w", newline="") as f: csv.writer(f).writerows(linhas)
    meta = dict(eps=eps, A_p=A, k_match=km, theta=THETA, h=h, D=D, dt=dt, stab=D*dt/dx**2, nrep=NREP, recalculos=0, smoke=SMOKE,
                ctrl_dev=float(ctrl), l2_corridas=n, l2_segundos=round(time.time()-t0, 1), l2_s_por_corrida=round((time.time()-t0)/max(n, 1), 1))
    (OUT / "meta.json").write_text(json.dumps(meta, indent=2))
    print(f"   corridas {n}   {meta['l2_segundos']} s   ({meta['l2_s_por_corrida']} s/corrida)   escrito: {OUT/'casc02_trials.csv'}")
    print("   ADJUDICACAO: python3 analyse_casc02.py  (runner nao adjudica)")


if __name__ == "__main__":
    main()
