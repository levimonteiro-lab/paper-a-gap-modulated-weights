#!/usr/bin/env python3
"""
rd_canais.py — biblioteca do rascunho de pré-registo «canais do resíduo de ordem do R_δ» (C1413): a decomposição exacta
rho = f_viz · f_par · f_E (C1411, parte 2) parametrizada em N_p e delta, com os nulos (i), (vi), (vii) e a opção «sem auto-acertos».
This module supplies numerical routines used in the pilot and the final comparison.
"""
import numpy as np
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "Drafting" / "Paper_A_Arithmetic_Spectral" / "scripts"))
import spectral_audit_skeleton as sk

FLOOR = 0.05
NFIX = 21                                   # os 21 primeiros primos (2 … 73) fixos em todos os nulos

def primos(NP): return sk.first_primes(NP).astype(float)

def gaps_prec(Q):
    g = np.empty_like(Q); g[0] = 1.0; g[1:] = Q[1:] - Q[:-1]; return g

def w_gap(Q, k): return np.maximum(1 + k * gaps_prec(Q) / np.log(Q), FLOOR)

def triades(Q, delta):
    om = np.log(Q); ii, jj = np.triu_indices(Q.size); tau = om[ii] + om[jj]
    idx = np.searchsorted(om, tau); i0 = np.clip(idx - 1, 0, Q.size - 1); i1 = np.clip(idx, 0, Q.size - 1)
    d0 = np.abs(om[i0] - tau); d1 = np.abs(om[i1] - tau); use1 = d1 < d0
    k = np.where(use1, i1, i0); d = np.where(use1, d1, d0); hit = d <= delta + 1e-16
    return ii[hit], jj[hit], k[hit], np.exp(-(d[hit] / delta) ** 2), d[hit]

def medidas(Q, k, delta, rng, nperm=500, sem_auto=False):
    """f_viz, f_par, f_E, rho_MC (nperm permutacoes), n_triades, massa dos auto-acertos; opcionalmente sem auto-acertos."""
    Q = np.asarray(Q, float); n = Q.size; c = 1 / (np.sqrt(Q) + 1); C = np.sum(c * c)
    ii, jj, kk, W, d = triades(Q, delta); w = w_gap(Q, k)
    auto = Q[ii] * Q[jj] == Q[kk]
    base_all = W * c[ii] * c[jj] * c[kk]
    massa_auto = float(np.sum(base_all[auto] * w[ii[auto]] * w[jj[auto]]) / np.sum(base_all * w[ii] * w[jj]))
    if sem_auto: keep = ~auto; ii, jj, kk, W = ii[keep], jj[keep], kk[keep], W[keep]
    base = W * c[ii] * c[jj] * c[kk]
    N = np.sum(base * w[ii] * w[jj] * w[kk]); E = np.sum(c * c * w * w); R = N / E ** 1.5
    S1, S2, S3 = w.sum(), (w ** 2).sum(), (w ** 3).sum()
    m3 = (S1 ** 3 - 3 * S1 * S2 + 2 * S3) / (n * (n - 1) * (n - 2)); m21 = (S2 * S1 - S3) / (n * (n - 1)); diag = ii == jj
    EN = m3 * base[~diag].sum() + m21 * base[diag].sum(); EE = (S2 / n) * C
    N_viz = np.sum(base * w[ii] * w[jj] * w.mean())
    Rp = np.array([(lambda wp: np.sum(base * wp[ii] * wp[jj] * wp[kk]) / np.sum(c * c * wp * wp) ** 1.5)(rng.permutation(w)) for _ in range(nperm)])
    return dict(f_viz=float(N / N_viz), f_par=float(N_viz / EN), f_E=float((EE / E) ** 1.5), rho=float(R / Rp.mean()), R=float(R),
                n_triades=int(ii.size), n_auto=int(auto.sum()), massa_auto=massa_auto, f_chao=float(np.mean(w <= FLOOR + 1e-12)))

def nulo_i(P, rng):
    """(i): 21 primeiros primos fixos; lacunas seguintes baralhadas em janelas de 20 consecutivas; acumuladas."""
    g = gaps_prec(P).copy(); NP = P.size
    for a in range(NFIX, NP, 20): b = min(a + 20, NP); g[a:b] = rng.permutation(g[a:b])
    return np.cumsum(np.concatenate([[2.0], g[1:]]))

def nulo_cramer(P, rng, mod6):
    """(vi) mod6=True: elementos >= 79 tirados dos n ≡ ±1 (mod 6) com prob. 3/ln n; (vii) mod6=False: dos impares com prob. 2/ln n."""
    NP = P.size; base = list(P[:NFIX]); n = np.arange(79, 20000)
    if mod6: cand = n[(n % 6 == 1) | (n % 6 == 5)]; pr = 3.0 / np.log(cand)
    else: cand = n[n % 2 == 1]; pr = 2.0 / np.log(cand)
    sel = cand[rng.random(cand.size) < pr]; assert sel.size >= NP - NFIX
    return np.array(base + list(sel[:NP - NFIX]), float)

FAMILIAS = (("(i) resto baralhado", lambda P, r: nulo_i(P, r), 30_000),
            ("(vi) Cramer mod 6", lambda P, r: nulo_cramer(P, r, True), 60_000),
            ("(vii) Cramer impar", lambda P, r: nulo_cramer(P, r, False), 50_000))

def corre_nulos(NP, delta, k, n_alf=100, nperm=500, seed_perm=1413):
    P = primos(NP); rng = np.random.default_rng(seed_perm); out = {}
    for nome, gen, seed0 in FAMILIAS:
        com, sem = [], []
        for s in range(n_alf):
            Q = gen(P, np.random.default_rng(seed0 + s)); assert Q.size == NP and np.all(np.diff(Q) > 0)
            com.append(medidas(Q, k, delta, rng, nperm)); sem.append(medidas(Q, k, delta, rng, nperm, sem_auto=True))
        out[nome] = dict(com=com, sem=sem)
    return out

def resumo(lst, key):
    v = np.array([d[key] for d in lst]); q = np.quantile(v, [0.05, 0.5, 0.95])
    return dict(media=float(v.mean()), sd=float(v.std()), q05=float(q[0]), q50=float(q[1]), q95=float(q[2]), min=float(v.min()), max=float(v.max()))
