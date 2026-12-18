#!/usr/bin/env python3
"""Piloto do controlador Chladni COM GRÃOS (C1452) — a superfície multi-tom da fase 0 (C1083) com a areia rugosa da bancada (C1081).
Uso: python piloto_graos.py K   (K ∈ {0, -1})  → piloto_k<K>_out.json, piloto_k<K>_log.txt. Previsões em RASCUNHO_PILOTO_GRAOS_2026-10-16.md (seladas antes)."""
import json, math, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE)
sys.path.insert(0, UP)
try:
    import scipy  # noqa: F401  (o contentor de hoje não tem scipy; a bancada C1081 só usa scipy.linalg.eigh(K, M) no Ritz e scipy.sparse na membrana — que aqui não corre)
except ModuleNotFoundError:
    import types
    def _eigh(K, M):
        """eigh generalizado simétrico (M definida positiva) por Cholesky — mesma ordem e normalização VᵀMV = I do scipy."""
        Lc = np.linalg.cholesky(M); Li = np.linalg.inv(Lc); A = Li @ K @ Li.T; A = 0.5 * (A + A.T); mu, Y = np.linalg.eigh(A); return mu, Li.T @ Y
    _sc = types.ModuleType("scipy"); _sp = types.ModuleType("scipy.sparse"); _spl = types.ModuleType("scipy.sparse.linalg"); _la = types.ModuleType("scipy.linalg"); _la.eigh = _eigh
    _sc.sparse = _sp; _sp.linalg = _spl; _sc.linalg = _la; sys.modules.update({"scipy": _sc, "scipy.sparse": _sp, "scipy.sparse.linalg": _spl, "scipy.linalg": _la})
import chladni_core as C
import fase0_controlador as F0      # modos, mapa, resposta, GAPS, PR, GMEAN, NG, BAND, ZETA, XD

class SuperficieMulti:
    """h(X,Y,t) = Re Σ_i Z_i(X,Y) e^{iω_i t}; Z_i complexo na grelha NG×NG (bilinear); gradientes por diferenças na grelha."""
    def __init__(s, x, Z, om):
        s.x = x; s.n = len(x); s.dx = x[1] - x[0]; s.om = om[:, None]
        s.Z = Z; s.Zx = np.gradient(Z, s.dx, axis=1); s.Zy = np.gradient(Z, s.dx, axis=2)
    def _idx(s, X, Y):
        fx = np.clip((X + 1) / s.dx, 0, s.n - 1.000001); fy = np.clip((Y + 1) / s.dx, 0, s.n - 1.000001)
        i = fx.astype(int); j = fy.astype(int); return i, j, fx - i, fy - j
    def _gather(s, F, i, j, a, b):
        return (1 - a) * (1 - b) * F[:, i, j] + a * (1 - b) * F[:, i + 1, j] + (1 - a) * b * F[:, i, j + 1] + a * b * F[:, i + 1, j + 1]
    def campos(s, X, Y, t):
        i, j, a, b = s._idx(X, Y); e = np.exp(1j * s.om * t)
        z = s._gather(s.Z, i, j, a, b); zx = s._gather(s.Zx, i, j, a, b); zy = s._gather(s.Zy, i, j, a, b)
        h = (z * e).real.sum(0); hx = (zx * e).real.sum(0); hy = (zy * e).real.sum(0); ht = (1j * s.om * z * e).real.sum(0)
        return h, hx, hy, ht

def superficie(k, gmean=None):
    if gmean is not None: F0.GMEAN = gmean
    lam, phis, phid = F0.modos(); om = F0.mapa(np.log(F0.PR))
    w = np.maximum(1 + k * np.array(F0.GAPS) / np.log(F0.PR), 0.05); a = w / np.sqrt((w ** 2).sum())
    W = F0.resposta(lam, phis, phid, om)                      # pts × M (deslocamento complexo por unidade de forçamento)
    c = a[None, :] * om[None, :] ** 2 * np.abs(W); bound = c.sum(1); gain = F0.GMEAN / bound.mean()
    Z = (gain * a[None, :] * W).T.reshape(len(om), F0.NG, F0.NG)   # deslocamento complexo por tom na grelha (x índice 0, y índice 1 como na fase 0)
    x = np.linspace(-1, 1, F0.NG)
    superficie.ultimo = (lam, phis, phid, om)
    return SuperficieMulti(x, Z, om), om, float(1 / gain)

def main():
    k = float(sys.argv[1]); t0 = time.time(); g = 1.0; n = 200; tmax = float(sys.argv[sys.argv.index("--tmax") + 1]) if "--tmax" in sys.argv else 120.0; seed = 2026
    gmean = float(sys.argv[sys.argv.index("--gmean") + 1]) if "--gmean" in sys.argv else None   # pós-hoc documental (fora das previsões seladas): ganho maior
    suf = "" if gmean is None else f"_g{gmean:g}"
    sup, om, ganho_bruto = superficie(k, gmean)
    if gmean is None:
        R = np.load(os.path.join(UP, "fase0_R.npz"))[f"A_{k}_0"]      # NG×NG bool, mesma orientação (reshape(NG, NG) do vector de pontos)
    else:
        lam, phis, phid = superficie.ultimo[:3]; F0.NT = 20000       # mapa R a este ganho, pela própria fase 0 (amostragem reduzida a 20000 instantes)
        R = F0.braço(lam, phis, phid, om, k, np.zeros(len(om)), np.random.default_rng(7))["R"].reshape(F0.NG, F0.NG); print(f"R a GMEAN = {gmean}: área {R.mean():.3f}", flush=True)
    wmax = float(om.max()); wc = 15 * wmax; Kc = wc ** 2; e = 0.5; zeta = -math.log(e) / math.sqrt(math.pi ** 2 + math.log(e) ** 2); Cc = 2 * zeta * wc
    dt = (2 * math.pi / wmax) / 480; ct = 0.5 / dt; gam = 0.02; mu = 0.5; sig = 0.2
    xg = sup.x
    def em_R(X, Y):
        i = np.clip(np.rint((X + 1) / sup.dx).astype(int), 0, F0.NG - 1); j = np.clip(np.rint((Y + 1) / sup.dx).astype(int), 0, F0.NG - 1); return R[i, j]
    # execução por fatias (o contentor dá ≈ 170 s por chamada): estado em estado_k<K>.npz; chamar até t ≥ tmax
    ckpt = os.path.join(HERE, f"estado_k{int(k)}{suf}.npz"); budget = float(sys.argv[sys.argv.index("--budget") + 1]) if "--budget" in sys.argv else 140.0
    if os.path.exists(ckpt):
        d = np.load(ckpt, allow_pickle=True); st = tuple(d["st"]); t = float(d["t"]); prev = d["prev"]; tilt = d["tilt"]; serie = list(d["serie"]); wall = float(d["wall"]); s = int(d["s"])
        rng = np.random.default_rng(seed); rng.bit_generator.state = json.loads(str(d["rng"]))
        print(f"retoma em t = {t:.2f} (passo {s}; parede acumulada {wall:.0f} s)", flush=True)
    else:
        rng = np.random.default_rng(seed)
        X = rng.uniform(-1, 1, n); Y = rng.uniform(-1, 1, n); h = sup.campos(X, Y, 0.0)[0]
        st = (X, Y, h - g / Kc, np.zeros(n), np.zeros(n), np.zeros(n)); t = 0.0; prev = np.ones(n, bool); tilt = np.zeros((2, n)); serie = []; wall = 0.0; s = 0
    nsteps = int(round(tmax / dt)); passo_amostra = int(round(10.0 / dt)); t_w = time.time()
    while s < nsteps:
        s += 1
        st, on = C.passo_penalidade_2d(st, t, dt, sup, g, Kc, Cc, mu, ct, gam, tilt); t += dt
        new = on & ~prev
        if new.any(): tilt[:, new] = sig * rng.standard_normal((2, new.sum()))
        prev = on
        if s % passo_amostra == 0:
            vxy = np.hypot(st[3], st[4]); fr = float(em_R(st[0], st[1]).mean()); frest = float((on & (vxy < 0.05)).mean())
            serie.append(dict(t=round(t, 2), f_R=fr, f_rest=frest, v_xy_med=float(np.median(vxy)), on=float(on.mean()))); print(f"t={t:6.1f}  f_R={fr:.3f}  f_rest={frest:.3f}  |v_xy| mediana {np.median(vxy):.3f}  em contacto {on.mean():.2f}  ({wall + time.time()-t_w:.0f} s)", flush=True)
        if time.time() - t_w > budget and s < nsteps:
            wall += time.time() - t_w
            np.savez(ckpt, st=np.array(st), t=t, prev=prev, tilt=tilt, serie=np.array(serie, dtype=object), wall=wall, s=s, rng=json.dumps(rng.bit_generator.state))
            print(f"fatia guardada em t = {t:.2f} (passo {s}/{nsteps}); voltar a chamar", flush=True); return
    wall += time.time() - t_w; on = prev
    # mapas 8×8
    edges = np.linspace(-1, 1, 9); dens, _, _ = np.histogram2d(st[0], st[1], bins=[edges, edges]); dens = dens / n
    Rg = np.zeros((8, 8))
    for a_ in range(8):
        for b_ in range(8):
            mx = (xg >= edges[a_]) & (xg <= edges[a_ + 1]); my = (xg >= edges[b_]) & (xg <= edges[b_ + 1]); Rg[a_, b_] = R[np.ix_(mx, my)].mean()
    def spear(u, v):
        ru = np.argsort(np.argsort(u.ravel())); rv = np.argsort(np.argsort(v.ravel())); return float(np.corrcoef(ru, rv)[0, 1])
    out = dict(k=k, n=n, tmax=tmax, dt=dt, seed=seed, omegas=[round(float(o), 3) for o in om], ganho_bruto=ganho_bruto, area_R=float(R.mean()), serie=serie,
               f_R_final=serie[-1]["f_R"], f_rest_final=serie[-1]["f_rest"], spearman_dens_vs_R=spear(dens, Rg), dens8=dens.tolist(), R8=Rg.tolist(), X=st[0].tolist(), Y=st[1].tolist(),
               wall_s=wall, grao_passos=n * nsteps, s_por_grao_passo=wall / (n * nsteps))
    extra = 4 * 10 * 3 * 1500 * 200 / dt * out["s_por_grao_passo"] / 3600
    out["extrapolacao_letra_horas_1_nucleo"] = extra
    print(f"k={k}: f_R final {out['f_R_final']:.3f} (área de R {out['area_R']:.3f}); f_rest {out['f_rest_final']:.3f}; Spearman(dens, R) {out['spearman_dens_vs_R']:.3f}; parede {wall:.0f} s para {n*nsteps:.2e} grão-passos ({out['s_por_grao_passo']*1e6:.2f} µs); letra 4×10×3×1500×200 t ≈ {extra:.0f} h num núcleo")
    out["gmean"] = F0.GMEAN; json.dump(out, open(os.path.join(HERE, f"piloto_k{int(k)}{suf}_out.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
