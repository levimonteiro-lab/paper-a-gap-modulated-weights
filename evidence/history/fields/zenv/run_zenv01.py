#!/usr/bin/env python3
"""
EXP-ZENV-01 -- RUNNER.  Contra PREREGISTRATION_ZENV_01.md.  NAO ADJUDICA.
Cego: imprime so' V-REPRO, V-BUDGET, V-NYQ e custo. Nenhum W/varE de braco.

  python3 run_zenv01.py --smoke      # V-REPRO + 3 replicas, D=0.01, pasta descartavel
  python3 run_zenv01.py --execute    # 20 replicas; Q1 em D=0.01 e 0.002; Q2 em 0.01

O toy e' o do autor (pde_dissipation_sweep.py): construtores de forcing, entropia,
WSRLI e integrador REPRODUZIDOS VERBATIM.  Alteracoes: (a) factor temporal
[1 + xi*Gamma(t)] no forcing (Q2; =1 em Q1); (b) E(t)=sum phi^2 gravado a cada
passo; (c) fraccao alto-k; (d) semente de IC separada da semente do forcing.
"""
import sys, json, csv, time, hashlib
import numpy as np
from pathlib import Path

HERE  = Path(__file__).resolve().parent
SMOKE = "--smoke" in sys.argv
OUT   = HERE / ("zenv01_smoke_descartado" if SMOKE else "zenv01_out")
PREREG = HERE / "PREREGISTRATION_ZENV_01.md"
CAT   = HERE.parent.parent / "Drafting" / "Paper_A_Arithmetic_Spectral" / "data" / "zeta_zeros_500.txt"

# ---- toy do autor, VERBATIM ----------------------------------------------------
Nx, Ny = 64, 64
Lx, Ly = 2*np.pi, 2*np.pi
dx = Lx/Nx
lambda_prime, T, dt, beta, n_modes = 1.2, 500, 0.01, 0.55, 25
kx = np.fft.fftfreq(Nx, d=dx/(2*np.pi)); ky = np.fft.fftfreq(Ny, d=dx/(2*np.pi))
KX, KY = np.meshgrid(kx, ky); K2 = KX**2 + KY**2
KMOD = np.sqrt(K2)


def primerange_list(n):
    P = []; x = 2
    while len(P) < n:
        if all(x % q for q in P if q*q <= x): P.append(x)
        x += 1
    return P


def build_harmonic_forcing(n_modes=25):
    fh = np.zeros((Ny, Nx), dtype=complex)
    for k in range(1, n_modes+1): fh[k % Ny, k % Nx] = 1.0
    return fh


def build_random_forcing(n_modes=25, seed=42):
    np.random.seed(seed)
    fh = np.zeros((Ny, Nx), dtype=complex)
    for _ in range(n_modes):
        i = np.random.randint(0, Nx); j = np.random.randint(0, Ny); fh[j, i] += 1.0
    return fh


def build_prime_forcing(n_modes=25):
    primes = primerange_list(n_modes)
    fh = np.zeros((Ny, Nx), dtype=complex)
    for idx, p in enumerate(primes):
        angle = (idx*0.618) % (2*np.pi)
        fh[int((p*1.618) % Ny), int(p % Nx)] += np.exp(1j*angle)
    return fh


def spectral_entropy(phi_hat):
    E = np.abs(phi_hat)**2; p = E/(np.sum(E) + 1e-12)
    return -np.sum(p*np.log(p + 1e-12))/np.log(len(p))


def compute_wsrl(phi_hat, delta=0.05, stable=True):
    E = np.abs(phi_hat)**2
    # EMENDA 0 (2026-09-02, ANTES de dados): o argsort por omissao nao e' estavel;
    # com EMPATES de energia (harmonico) o top-30 muda com a versao do numpy
    # (medido: W_harm 51.02 vs 50.59 do CSV do autor; S identico a 1e-16; W_prime
    # exacto). kind='stable' torna a definicao determinista; bracos adjudicadores
    # (PRIME/CASADO/PSHUF/ZERO...) sao livres de empates -> valor inalterado.
    # CORRECCAO 2026-09-02: os empates sao ESTRUTURAIS (simetria hermitiana E(k)=E(-k));
    # ate' o prime tem pares-espelho no bordo do top-30 (stable 49.41 vs default 50.06).
    flat_idx = np.argsort(E.flatten(), kind=("stable" if stable else "quicksort"))[-30:]
    k_list = [(i//Nx, i % Nx) for i in flat_idx]; count = 0
    for i in range(len(k_list)):
        for j in range(i+1, len(k_list)):
            ki, kj = k_list[i], k_list[j]; target = (ki[0]+kj[0], ki[1]+kj[1])
            for kk in k_list:
                if abs(target[0]-kk[0]) < delta*Nx and abs(target[1]-kk[1]) < delta*Ny: count += 1
    return count/30.0
# -------------------------------------------------------------------------------


def run_sim(D, forcing_hat, ic_seed, env=None, wsrl_stable=True):
    """Verbatim, com [1+xi*Gamma(t)] (env: array T) e E(t)."""
    np.random.seed(ic_seed)
    phi = 0.05*np.random.randn(Ny, Nx)
    L = -D*K2; Eop = np.exp(dt*L)
    Ls = L.copy(); Ls[Ls == 0] = 1e-10; f1 = (np.exp(dt*L) - 1)/Ls
    base = np.fft.ifft2(forcing_hat).real
    S_l, W_l, E_t = [], [], np.empty(T)
    for t in range(T):
        phi_hat = np.fft.fft2(phi)
        forcing = lambda_prime*(1.0 if env is None else env[t])*base
        N = np.fft.fft2(-beta*phi**3 + forcing)
        a = Eop*phi_hat + f1*N;  Na = np.fft.fft2(-beta*np.fft.ifft2(a).real**3 + forcing)
        b = Eop*phi_hat + f1*Na; Nb = np.fft.fft2(-beta*np.fft.ifft2(b).real**3 + forcing)
        c = Eop*a + f1*(2*Nb - N); Nc = np.fft.fft2(-beta*np.fft.ifft2(c).real**3 + forcing)
        phi_hat = Eop*phi_hat + f1*(N + 2*Na + 2*Nb + Nc)/6
        phi = np.fft.ifft2(phi_hat).real
        phi = np.tanh(phi/3)*3
        E_t[t] = float(np.sum(phi**2))
        if t % 20 == 0:
            S_l.append(spectral_entropy(phi_hat)); W_l.append(compute_wsrl(phi_hat, stable=wsrl_stable))
    ph = np.fft.fft2(phi); Ek = np.abs(ph)**2
    highk = float(Ek[KMOD > 16].sum()/Ek.sum())
    tail = E_t[int(0.6*T):]
    return dict(S=float(np.mean(S_l[-5:])), W=float(np.mean(W_l[-5:])),
                varE=float(tail.var(ddof=1)), meanE=float(tail.mean()), highk=highk)


def equaliza(fh, alvo=25.0):
    return fh*np.sqrt(alvo/np.sum(np.abs(fh)**2))


def casado_espacial(rng, ref_hat):
    """25 celulas com |k| sorteado da distribuicao radial de ref (bins), angulo e fase uniformes."""
    cells = np.argwhere(np.abs(ref_hat) > 0)
    kmods = KMOD[cells[:, 0], cells[:, 1]]
    fh = np.zeros((Ny, Nx), dtype=complex)
    for _ in range(n_modes):
        km = rng.choice(kmods) + rng.uniform(-0.5, 0.5); ang = rng.uniform(0, 2*np.pi)
        i = int(np.round(km*np.cos(ang))) % Nx; j = int(np.round(km*np.sin(ang))) % Ny
        fh[j, i] += np.exp(1j*rng.uniform(0, 2*np.pi))
    return fh


def pshuf(rng, ref_hat):
    cells = np.argwhere(np.abs(ref_hat) > 0); ph = np.angle(ref_hat[cells[:, 0], cells[:, 1]])
    rng.shuffle(ph); fh = np.zeros_like(ref_hat)
    for (j, i), a in zip(cells, ph): fh[j, i] = np.abs(ref_hat[j, i])*np.exp(1j*a)
    return fh


def theta_rs(t):
    return t/2*np.log(t/(2*np.pi)) - t/2 - np.pi/8 + 1/(48*t) + 7/(5760*t**3)


def nbar(t): return theta_rs(np.asarray(t, float))/np.pi + 1.0


def nbar_inv(y, lo=5.0, hi=1e4):
    a = np.full_like(np.asarray(y, float), lo); b = np.full_like(a, hi)
    for _ in range(100):
        m = 0.5*(a+b); up = nbar(m) > y; b = np.where(up, m, b); a = np.where(up, a, m)
    return 0.5*(a+b)


def envelopes(rng_env, gamma, xi=0.5):
    """Gamma(t) para os bracos temporais; devolve dict nome -> (env array, meta)."""
    tt = np.arange(T)*dt
    om = gamma*np.log(gamma); c = 0.25*np.pi/dt/om[-1]           # escala congelada (prereg §1)
    s = np.diff(nbar(gamma)); s = np.append(s, s[-1])            # espacamento desdobrado (Z14)
    w = np.maximum(1.0 - 0.5*s, 0.05); w1 = np.ones_like(w)
    def G(oms, ws, ph=None):
        ph = np.zeros_like(oms) if ph is None else ph
        return (ws[None, :]*np.sin(c*oms[None, :]*tt[:, None] + ph[None, :])).mean(axis=1)
    g_zero = G(om, w); var_ref = g_zero.var()
    # CASADO-T: Poisson com densidade lenta (receita N2 do PHI), mesmo c, mesmos w reordenados
    u = nbar(gamma); pts = np.sort(rng_env.uniform(u[0], u[-1], len(gamma)))
    gstar = nbar_inv(pts); om_c = gstar*np.log(gstar)
    g_cas = G(om_c, rng_env.permutation(w)); g_cas *= np.sqrt(var_ref/g_cas.var())
    g_ph  = G(om, w, rng_env.uniform(0, 2*np.pi, len(om))); g_ph *= np.sqrt(var_ref/g_ph.var())
    g_per = np.sin(c*om.mean()*tt); g_per *= np.sqrt(var_ref/g_per.var())
    g_w1 = G(om, w1); g_w1 *= np.sqrt(var_ref/g_w1.var())           # casado em variancia (correccao 2026-09-02)
    envs = {"NONE": np.ones(T), "ZERO": 1+xi*g_zero, "ZERO-w1": 1+xi*g_w1,
            "CASADO-T": 1+xi*g_cas, "PHASE": 1+xi*g_ph, "PER": 1+xi*g_per}
    return envs, dict(c=float(c), omega_max_frac_nyq=float(c*om[-1]/(np.pi/dt)),
                      var_gamma=float(var_ref), min_env=float(min(e.min() for e in envs.values())))


def main():
    if not PREREG.exists(): sys.exit("RECUSADO: pre-registo em falta.")
    if not (SMOKE or "--execute" in sys.argv): sys.exit(__doc__)
    OUT.mkdir(exist_ok=True); t0 = time.time()
    NREP = 3 if SMOKE else 20
    Ds = [0.01] if SMOKE else [0.01, 0.002]

    # ---- V-REPRO: o pipeline E' o do autor (D=0.01, seed 42, sem envelope) ----
    rep = {}
    for nome, fh in (("harmonic", build_harmonic_forcing()), ("random", build_random_forcing(seed=42)),
                     ("prime", build_prime_forcing())):
        r = run_sim(0.01, fh, 42, wsrl_stable=False); rep[f"{nome}_S"] = r["S"]; rep[f"{nome}_W"] = r["W"]
    print("   V-REPRO:", {k: round(v, 6) for k, v in rep.items()})

    gamma = np.loadtxt(CAT)[:30]
    sha_g = hashlib.sha256(",".join(f"{x:.6f}" for x in gamma).encode()).hexdigest()
    rng = np.random.default_rng(20260902)
    prime_hat = build_prime_forcing()
    linhas = [["q", "braco", "D", "orc", "replica", "S", "W", "varE", "meanE", "highk"]]
    budget_dev = 0.0; n = 0

    def grava(q, braco, D, orc, rep_i, r):
        nonlocal n
        linhas.append([q, braco, f"{D:g}", orc, rep_i] + [f"{r[k]:.8g}" for k in ("S", "W", "varE", "meanE", "highk")]); n += 1

    # ---- Q1 -------------------------------------------------------------------
    for D in Ds:
        for rep_i in range(NREP):
            ic = 1000 + rep_i
            arms = {"HARM": build_harmonic_forcing(), "RAND": build_random_forcing(seed=100+rep_i),
                    "PRIME": prime_hat, "CASADO": casado_espacial(rng, prime_hat), "PSHUF": pshuf(rng, prime_hat)}
            for b, fh in arms.items():
                grava("Q1", b, D, "raw", rep_i, run_sim(D, fh, ic))
                fe = equaliza(fh); budget_dev = max(budget_dev, abs(np.sum(np.abs(fe)**2) - 25.0))
                grava("Q1", b, D, "eq", rep_i, run_sim(D, fe, ic))
    # ---- Q2 (espacial PRIME equalizado, D=0.01) --------------------------------
    fe = equaliza(prime_hat); env_meta = None
    for rep_i in range(NREP):
        ic = 2000 + rep_i
        envs, env_meta = envelopes(np.random.default_rng(3000 + rep_i), gamma)
        for b, e in envs.items():
            grava("Q2", b, 0.01, "eq", rep_i, run_sim(0.01, fe, ic, env=e))
            grava("Q2", b, 0.01, "raw", rep_i, run_sim(0.01, prime_hat, ic, env=e))

    with open(OUT / "zenv01_trials.csv", "w", newline="") as f: csv.writer(f).writerows(linhas)
    meta = dict(repro=rep, budget_max_dev=float(budget_dev), sha_gamma=sha_g, nrep=NREP, Ds=Ds,
                xi=0.5, recalculos=0, smoke=SMOKE, **env_meta,
                l2_corridas=n, l2_segundos=round(time.time()-t0, 1), l2_s_por_corrida=round((time.time()-t0)/max(n, 1), 2))
    (OUT / "meta.json").write_text(json.dumps(meta, indent=2))
    print(f"   V-BUDGET dev {budget_dev:.1e}   V-NYQ {env_meta['omega_max_frac_nyq']:.3f} pi/dt   min(1+xiG)={env_meta['min_env']:.3f}")
    print(f"   corridas {n}   {meta['l2_segundos']} s   ({meta['l2_s_por_corrida']} s/corrida)   escrito: {OUT/'zenv01_trials.csv'}")
    print("   ADJUDICACAO: python3 analyse_zenv01.py  (runner nao adjudica)")


if __name__ == "__main__":
    main()
