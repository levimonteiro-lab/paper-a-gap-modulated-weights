#!/usr/bin/env python3
"""Fase 0 aritmética do controlador Chladni (C1083). Ver RASCUNHO_CONTROLADOR_CHLADNI_2026-10-05.md (previsões escritas antes)."""
import json, math, time, sys
import numpy as np
import chladni_core as C
from numpy.polynomial import legendre as Lg

M = 8; BAND = (15.0, 75.0); ZETA = 0.02; XD = (0.31, 0.17); NG = 41; NT = 50000; TMAX = 5000.0; GMEAN = 1.5
PR = [2, 3, 5, 7, 11, 13, 17, 19]; GAPS = [1, 2, 2, 4, 2, 4, 2, 4]
KS = [0.0, -0.5, -1.0]

def modos(nmodes=43, N=16, ng=NG):
    lam, Cs = C.placa_livre_ritz(N, nmodes=nmodes)
    x = np.linspace(-1, 1, ng)
    def ev(Cm, pts):
        Nn = Cm.shape[0] - 1; P = np.zeros((Nn + 1, len(pts)))
        for i in range(Nn + 1):
            c = np.zeros(i + 1); c[i] = np.sqrt((2 * i + 1) / 2.0); P[i] = Lg.legval(pts, c)
        return P
    Px = ev(Cs[3], x)
    phis = []; phid = []
    for k in range(3, nmodes):
        Cm = Cs[k]; phis.append((Px.T @ Cm @ Px).ravel())
        phid.append((ev(Cm, np.array([XD[0]])).T @ Cm @ ev(Cm, np.array([XD[1]]))).item())
    return lam[3:nmodes], np.array(phis), np.array(phid)

def mapa(vals):
    v = np.array(vals, float); return BAND[0] + (v - v.min()) / (v.max() - v.min()) * (BAND[1] - BAND[0])

def cramer(seed):
    rng = np.random.default_rng(seed); s = [2, 3]; n = 4
    while len(s) < M:
        if rng.random() < 1 / math.log(n): s.append(n)
        n += 1
    return s

def resposta(lam, phis, phid, om):
    # w(x, ω_i) para cada tom: (n_pts × M) complexo
    den = lam[None, :] ** 2 - om[:, None] ** 2 + 2j * ZETA * lam[None, :] * om[:, None]   # M × nm
    return (phis.T @ (phid[:, None] / den.T))                                              # pts × M

def braço(lam, phis, phid, om, k, psi, rng_t):
    w = np.maximum(1 + k * np.array(GAPS) / np.log(PR), 0.05); a = w / np.sqrt((w ** 2).sum())
    W = resposta(lam, phis, phid, om); c = a[None, :] * om[None, :] ** 2 * np.abs(W); th = np.angle(W)
    bound = c.sum(1); gain = GMEAN / bound.mean(); c *= gain; bound *= gain
    t = rng_t.uniform(0, TMAX, NT); peak = np.zeros(c.shape[0])
    for t0 in np.array_split(t, 50):
        ph = om[None, None, :] * t0[None, :, None] + th[:, None, :] + psi[None, None, :]     # pts × nt × M
        peak = np.maximum(peak, np.abs((c[:, None, :] * np.cos(ph)).sum(2)).max(1))
    R = peak <= 1.0; Rinf = bound <= 1.0
    return dict(R=R, area=float(R.mean()), area_inf=float(Rinf.mean()), crista=float((peak / bound).mean()), ganho_bruto=float(1 / gain))

def main():
    t0 = time.time(); lam, phis, phid = modos()
    print("modos elásticos usados:", len(lam), "λ máx", round(float(lam.max()), 1), flush=True)
    arms = {"A": mapa(np.log(PR)), "G": mapa([0, 1, 4, 9, 15, 22, 32, 34]), "E": mapa(np.arange(M))}
    for s in range(10): arms[f"C{s}"] = mapa(np.log(cramer(2026 + s)))
    sch = -np.pi * np.arange(M) * (np.arange(M) - 1) / M; zero = np.zeros(M)
    out = {}
    for name, om in arms.items():
        for k in KS:
            for ph_name, psi in (("0", zero), ("sch", sch)) if name in ("G", "E") else (("0", zero),):
                r = braço(lam, phis, phid, om, k, psi, np.random.default_rng(7))
                out[(name, k, ph_name)] = r
        print(name, "ok", round(time.time() - t0), "s", flush=True)
    rows = {}
    for (name, k, ph), r in out.items():
        key = f"{name}|k={k}|psi={ph}"; rows[key] = {kk: v for kk, v in r.items() if kk != "R"}
    # P1 Jaccard
    jac = {}
    for name in arms:
        for ph in (("0", "sch") if name in ("G", "E") else ("0",)):
            R0 = out[(name, 0.0, ph)]["R"]; R1 = out[(name, -1.0, ph)]["R"]
            jac[f"{name}|psi={ph}"] = float((R0 & R1).sum() / max((R0 | R1).sum(), 1))
    res = dict(frequencias={k: [round(x, 3) for x in v] for k, v in arms.items()}, linhas=rows, jaccard_k0_vs_km1=jac, segundos=round(time.time() - t0))
    # avaliação das previsões
    P1 = all(v <= 0.9 for v in jac.values())
    P2 = {}
    for k in KS:
        cr = [out[(f"C{s}", k, "0")]["crista"] for s in range(10)]; ar = [out[(f"C{s}", k, "0")]["area"] for s in range(10)]
        a = out[("A", k, "0")]
        P2[str(k)] = dict(crista_A=a["crista"], crista_C_10_90=list(np.percentile(cr, [10, 90])), area_A=a["area"], area_C_10_90=list(np.percentile(ar, [10, 90])),
                          dentro=bool(np.percentile(cr, 10) <= a["crista"] <= np.percentile(cr, 90) and np.percentile(ar, 10) <= a["area"] <= np.percentile(ar, 90)))
    P3a = {f"{n}|k={k}": (out[(n, k, "sch")]["crista"], out[(n, k, "0")]["crista"]) for n in ("G", "E") for k in KS}
    P3b = {f"{n}|k={k}": out[(n, k, "0")]["crista"] for n in ["A"] + [f"C{s}" for s in range(10)] for k in KS}
    res["P1"] = dict(passa=P1); res["P2"] = P2; res["P3_grelha_sch_vs_0"] = P3a; res["P3_incomensuravel_crista"] = P3b
    res["P3"] = dict(grelha_sch_baixa=all(s < z for s, z in P3a.values()), incomens_ge_0p6=all(v >= 0.6 for v in P3b.values()))
    json.dump(res, open("fase0_controlador_out.json", "w"), indent=1, default=float)
    np.savez("fase0_R.npz", **{f"{n}_{k}_{p}": r["R"].reshape(NG, NG) for (n, k, p), r in out.items() if n in ("A", "G", "E", "C0")})
    print(json.dumps(dict(P1=res["P1"], jaccard=jac, P2=P2, P3=res["P3"]), indent=1, default=float))

if __name__ == "__main__":
    main()
