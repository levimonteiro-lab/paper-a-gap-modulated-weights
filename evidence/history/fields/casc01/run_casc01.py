#!/usr/bin/env python3
"""
EXP-CASC-01 -- RUNNER.  Contra PREREGISTRATION_CASC_01.md.  NAO ADJUDICA.
Cego: imprime so' k-bar (fase 0), V-REPRO, custo. Nenhum t_peak/t_relax/dF de braco.

  python3 run_casc01.py --dimensiona   # fase 0: k_match = <k_local> do ADAPT (3 sementes) -> regime.json
  python3 run_casc01.py --smoke        # V-REPRO + 2 replicas, pasta descartavel
  python3 run_casc01.py --execute      # 20 replicas x 3 bracos (ADAPT, FIX, KMATCH), ICs emparelhadas

Modelo = cascade_simulation_v4 do autor (copia verbatim: cascade_v4_verbatim.py), passo a passo
reproduzido em numpy puro (laplaciano 'symmetric' == scipy.ndimage.laplace 'reflect').
Correccoes de estimador (prereg): sementes, ICs emparelhadas, sd, F_GL completa, n=20.
"""
import sys, json, csv, time, hashlib
import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
SMOKE = "--smoke" in sys.argv
OUT = HERE / ("casc01_smoke_descartado" if SMOKE else "casc01_out")
PREREG = HERE / "PREREGISTRATION_CASC_01.md"

# ---- parametros do autor (CascadeConfig v4), CONGELADOS ------------------------
N, L, dt, T_final = 200, 100.0, 0.05, 500.0
r, D, mu = 0.90, 0.80, 1.0
D_psi, gamma, beta, eta, lambda_psi, k0 = 0.35, 0.10, 0.65, 0.35, 0.85, -0.5
t_pert, pert_strength, pert_sigma = 180.0, 1.30, 5.5
PRIMES = np.array([2, 3, 5, 7, 11, 13, 17, 19, 23, 29])
dx = L/N; STEPS = int(T_final/dt)
X = np.linspace(0, L, N)[:, None]; Y = np.linspace(0, L, N)[None, :]
DIST2 = (X - L/2)**2 + (Y - L/2)**2; DIST = np.sqrt(DIST2)
PERT = pert_strength*np.exp(-DIST2/(2*pert_sigma**2))
# --------------------------------------------------------------------------------


def laplace_np(f):
    """== scipy.ndimage.laplace(f) (mode='reflect' = numpy 'symmetric')."""
    p = np.pad(f, 1, mode="symmetric")
    return (p[:-2, 1:-1] + p[2:, 1:-1] + p[1:-1, :-2] + p[1:-1, 2:] - 4*f)


def prime_forcing():
    forcing = np.zeros((N, N)); primes = PRIMES[:6]
    for i, p in enumerate(primes):
        gap = primes[i] - primes[i-1] if i > 0 else 2.0
        forcing += np.exp(-0.45*gap/8.0)*np.sin(2*np.pi*p*X/L)*np.cos(2*np.pi*p*Y/L)
    return forcing


def ic_phi(seed):
    np.random.seed(seed); return np.random.randn(N, N)*0.08 + 0.15


def run(phi0, mode, k_fixed=None):
    """mode: 'ADAPT' | 'FIX' (k0) | 'KMATCH' (k_fixed). Passo verbatim do v4."""
    phi = phi0.copy(); psi = np.zeros((N, N)); forcing = prime_forcing(); t = 0.0
    interface, energy_v4, radius, F_gl = [], [], [], []
    kbar_acc = 0.0; clip_acc = 0.0
    for s in range(STEPS):
        if mode == "ADAPT":
            gx, gy = np.gradient(phi, dx); R = np.sqrt(gx**2 + gy**2) + 0.05*np.abs(phi)
            E = 0.5*phi**2 + 0.25*phi**4
            dpsi = D_psi*laplace_np(psi)/dx**2 - gamma*psi + beta*R - eta*E
            psi = psi + dt*dpsi; psi = np.clip(psi, -2.5, 2.5)
            k_local = k0 + lambda_psi*psi; L_eff = forcing*(1 + k_local*0.25)
            kbar_acc += float(k_local.mean()); clip_acc += float(np.mean(np.abs(psi) >= 2.5))
        else:
            kk = k0 if mode == "FIX" else k_fixed; L_eff = forcing*(1 + kk*0.25); kbar_acc += kk
        dphi = r*phi - mu*phi**3 + D*laplace_np(phi)/dx**2 + L_eff
        if abs(t - t_pert) < dt/2: dphi = dphi + PERT
        phi = phi + dt*dphi; t += dt
        gx, gy = np.gradient(phi, dx); gm = np.sqrt(gx**2 + gy**2)
        interface.append(float(np.sum(gm)))
        energy_v4.append(float(np.mean(0.5*phi**2 + 0.25*phi**4)))
        F_gl.append(float(np.sum(0.5*phi**2 + 0.25*phi**4 + 0.5*gm**2)*dx*dx))
        mask = np.abs(phi) > 0.4; radius.append(float(np.max(DIST[mask])) if np.any(mask) else 0.0)
    return dict(interface=np.array(interface), energy_v4=np.array(energy_v4), F=np.array(F_gl),
                radius=np.array(radius), kbar=kbar_acc/STEPS, clip=clip_acc/STEPS, nan_phi=int(not np.all(np.isfinite(phi))))


def metrics_v4(m):
    """calculate_metrics do autor, verbatim (t_peak, t_relax, speed) + dF (texto)."""
    tps = int(t_pert/dt); post = m["interface"][tps:]
    peak = int(np.argmax(post)); t_peak = peak*dt; t_relax = np.nan
    for i in range(peak, len(post)):
        if post[i] <= post[peak]*0.25: t_relax = (i - peak)*dt; break
    speed = float(np.mean(np.diff(m["radius"])/dt))
    F0 = float(m["F"][tps-1]); FT = float(m["F"][-1])
    return dict(t_peak=t_peak, t_relax=t_relax, dF=F0 - FT, speed_v4=speed, I_peak=float(post[peak]), F0=F0, FT=FT)


def repro():
    """V-REPRO: passo do runner == classe verbatim do autor (exige scipy na maquina)."""
    out = dict(scipy_ok=False, phi_max_dev=9.0, lap_max_dev=9.0)
    try:
        from scipy.ndimage import laplace
        import cascade_v4_verbatim as V
    except Exception as e:
        print("   V-REPRO: scipy/verbatim indisponivel ->", e); return out
    out["scipy_ok"] = True
    f = np.random.default_rng(1).standard_normal((N, N)); out["lap_max_dev"] = float(np.abs(laplace(f) - laplace_np(f)).max())
    dev = 0.0
    for adaptive in (True, False):
        cfg = V.CascadeConfig(); sim = V.CascadeSimulator(cfg, use_adaptive_psi=adaptive)
        np.random.seed(7); sim.phi = np.random.randn(N, N)*0.08 + 0.15; sim.psi[:] = 0; sim.current_time = 0.0
        phi0 = sim.phi.copy()
        for _ in range(200): sim.step()
        # runner, 200 passos, mesma IC
        phi = phi0.copy(); psi = np.zeros((N, N)); forcing = prime_forcing(); t = 0.0
        for _ in range(200):
            if adaptive:
                gx, gy = np.gradient(phi, dx); R = np.sqrt(gx**2 + gy**2) + 0.05*np.abs(phi); E = 0.5*phi**2 + 0.25*phi**4
                psi = np.clip(psi + dt*(D_psi*laplace_np(psi)/dx**2 - gamma*psi + beta*R - eta*E), -2.5, 2.5)
                L_eff = forcing*(1 + (k0 + lambda_psi*psi)*0.25)
            else: L_eff = forcing*(1 + k0*0.25)
            dphi = r*phi - mu*phi**3 + D*laplace_np(phi)/dx**2 + L_eff
            if abs(t - t_pert) < dt/2: dphi = dphi + PERT
            phi = phi + dt*dphi; t += dt
        dev = max(dev, float(np.abs(phi - sim.phi).max()))
    out["phi_max_dev"] = dev
    print(f"   V-REPRO: |phi runner - phi verbatim| max {dev:.1e} (200 passos, adapt+fixo)   |lap np - scipy| {out['lap_max_dev']:.1e}")
    return out


def dimensiona():
    OUT.mkdir(exist_ok=True); ks, cl = [], []
    for s in (900, 901, 902):
        m = run(ic_phi(s), "ADAPT"); ks.append(m["kbar"]); cl.append(m["clip"])
    kbar = float(np.mean(ks)); reg = dict(kbar=kbar, kbar_por_semente=ks, clip_psi=float(np.mean(cl)), k_match=round(kbar, 4), regra="k_match = <k_local>_{x,t} do ADAPT, media de 3 sementes")
    (OUT / "regime.json").write_text(json.dumps(reg, indent=2))
    print(f"   fase 0: k_bar = {kbar:.4f} (sementes {np.round(ks, 4)})   fraccao psi no clip = {np.mean(cl):.1%}   -> k_match = {reg['k_match']}")


def main():
    if not PREREG.exists(): sys.exit("RECUSADO: pre-registo em falta.")
    if "--dimensiona" in sys.argv: return dimensiona()
    if not (SMOKE or "--execute" in sys.argv): sys.exit(__doc__)
    regp = HERE / "casc01_out" / "regime.json"
    if not regp.exists(): sys.exit("RECUSADO: fase 0 em falta (--dimensiona).")
    k_match = json.loads(regp.read_text())["k_match"]
    OUT.mkdir(exist_ok=True); t0 = time.time(); NREP = 2 if SMOKE else 20
    rep = repro()
    cols = ("t_peak", "t_relax", "dF", "speed_v4", "I_peak", "F0", "FT", "kbar_run", "nan_phi")
    linhas = [["braco", "replica", "ic_hash"] + list(cols)]; n = 0
    for i in range(NREP):
        phi0 = ic_phi(1000 + i); h = hashlib.sha256(phi0.tobytes()).hexdigest()[:12]
        for b in ("ADAPT", "FIX", "KMATCH"):
            m = run(phi0, b, k_fixed=k_match); mt = metrics_v4(m); mt["kbar_run"] = m["kbar"]; mt["nan_phi"] = m["nan_phi"]
            linhas.append([b, i, h] + [f"{mt[c]:.8g}" for c in cols]); n += 1
        print(f"   replica {i+1}/{NREP} ok  [{time.time()-t0:.0f} s]")
    with open(OUT / "casc01_trials.csv", "w", newline="") as f: csv.writer(f).writerows(linhas)
    meta = dict(repro=rep, k_match=k_match, nrep=NREP, recalculos=0, smoke=SMOKE,
                l2_corridas=n, l2_segundos=round(time.time()-t0, 1), l2_s_por_corrida=round((time.time()-t0)/max(n, 1), 1))
    (OUT / "meta.json").write_text(json.dumps(meta, indent=2))
    print(f"   corridas {n}   {meta['l2_segundos']} s   ({meta['l2_s_por_corrida']} s/corrida)   escrito: {OUT/'casc01_trials.csv'}")
    print("   ADJUDICACAO: python3 analyse_casc01.py  (runner nao adjudica)")


if __name__ == "__main__":
    main()
