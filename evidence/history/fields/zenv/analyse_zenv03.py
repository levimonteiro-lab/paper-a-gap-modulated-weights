#!/usr/bin/env python3
"""
EXP-ZENV-03 -- ANALISADOR CEGO.  Escrito ANTES do runner (prereg §5).
Le' zenv03_out/{zenv03_trials.csv, meta.json, regime.json}; adjudica contra o §2, literal.

  python3 analyse_zenv03.py            # adjudica
  python3 analyse_zenv03.py --gates    # so' os gates

CSV: q, braco, orc, replica, S, W, varE, meanE, highk, wrms, cfl, nan
"""
import sys, json
import numpy as np
from pathlib import Path

HERE   = Path(__file__).resolve().parent
OUT    = HERE / "zenv03_out"
PREREG = HERE / "PREREGISTRATION_ZENV_03.md"
K, NREP = 3.0, 20
SHA_30 = "8c56185f573fe02ee696bf99391e7c317ae655b310d26baa65aa55b748d68f2f"


def col(dat, q, braco, orc, campo):
    m = (dat["q"] == q) & (dat["braco"] == braco) & (dat["orc"] == orc)
    return dat[m][campo].astype(float)


def z2(a, b):
    se = np.sqrt(a.var(ddof=1)/len(a) + b.var(ddof=1)/len(b))
    return float((a.mean() - b.mean())/se) if se > 0 else np.inf


def gates(dat, meta, reg):
    g = {}
    A = reg.get("A_star")
    g["V-A"]      = dict(medido=str(A), criterio="A* pela regra da fase 0", passou=A is not None)
    ch = reg.get("chaos_at_Astar", 0.0)
    g["V-CHAOS"]  = dict(medido=f"{ch:.3f}", criterio="||d omega||/omega_rms > 0.1", passou=bool(ch > 0.1))
    cfl = float(np.nanmax(dat["cfl"].astype(float))) if len(dat) else np.nan
    g["V-CFL"]    = dict(medido=f"{cfl:.3f}", criterio="max < 0.6 (todos os bracos)", passou=bool(cfl < 0.6))
    nn = int(np.sum(dat["nan"].astype(float) > 0)) if len(dat) else -1
    g["V-BOUND"]  = dict(medido=f"{nn} corridas com NaN", criterio="== 0", passou=nn == 0)
    dec = meta.get("decay_ratio", 9.0)
    g["V-DECAY"]  = dict(medido=f"{dec:.1e}", criterio="<E>(A=0)/<E>(A*) < 1e-3", passou=bool(dec < 1e-3))
    g["V-BUDGET"] = dict(medido=f"{meta.get('budget_max_dev', 9):.1e}", criterio="< 1e-9 (rms=1)", passou=meta.get("budget_max_dev", 9) < 1e-9)
    g["V-NYQ"]    = dict(medido=f"{meta.get('omega_max_frac_nyq', 9):.3f}", criterio="<= 0.5 pi/dt", passou=meta.get("omega_max_frac_nyq", 9) <= 0.5 + 1e-12)
    g["V-CAT"]    = dict(medido=str(meta.get("sha_gamma", ""))[:16], criterio="== 8c56185f...", passou=meta.get("sha_gamma") == SHA_30)
    ns = [len(col(dat, q, b, "eq", "W")) for q, b in (("Q1", "PRIME"), ("Q1", "CASADO"), ("Q2", "ZERO"), ("Q2", "CASADO-T"))]
    g["V-N"]      = dict(medido=str(ns), criterio=f"== {NREP} x4", passou=all(n == NREP for n in ns))
    g["V-RES"]    = dict(medido=int(meta.get("recalculos", -1)), criterio="== 0", passou=meta.get("recalculos", -1) == 0)
    return g


def main():
    if not PREREG.exists(): sys.exit("RECUSADO: pre-registo em falta.")
    so_gates = "--gates" in sys.argv
    csvp = OUT / "zenv03_trials.csv"
    if not csvp.exists(): sys.exit("FALTA zenv03_trials.csv. Correr run_zenv03.py --execute.")
    dat = np.genfromtxt(csvp, delimiter=",", names=True, dtype=None, encoding="utf-8")
    meta = json.loads((OUT / "meta.json").read_text())
    reg = json.loads((OUT / "regime.json").read_text()) if (OUT / "regime.json").exists() else {}
    G = gates(dat, meta, reg)
    print("=" * 76); print(f"EXP-ZENV-03 -- GATES   (A* = {reg.get('A_star')})")
    for k, v in G.items():
        print(f"   {k:9s} {str(v['medido'])[:30]:>32s}  {v['criterio']:<36s} {'OK' if v['passou'] else 'FALHA'}")
    ok = all(v["passou"] for v in G.values())
    (OUT / "gates.json").write_text(json.dumps(G, indent=2, default=str))
    if so_gates: return
    if not ok:
        print("\nDESFECHO  BLOQUEADO -- gates em falha (montagem, nao nulo).")
        (OUT / "adjudicacao.json").write_text(json.dumps(dict(desfecho="BLOQUEADO"), indent=2)); return

    print("\n" + "=" * 76); print(f"Q1 -- SUPORTE (W, equalizado, A*={reg.get('A_star')}); nuvens de {NREP}")
    print(f"   {'braco':8s} {'W mu':>8s} {'sd':>7s} {'S mu':>7s} {'<E>':>8s} {'highk':>8s} {'z vs CASADO':>12s}")
    Wc = col(dat, "Q1", "CASADO", "eq", "W"); zq1 = {}
    for b in ("HARM", "RAND", "PRIME", "CASADO", "PSHUF"):
        W = col(dat, "Q1", b, "eq", "W"); zq1[b] = z2(W, Wc) if b != "CASADO" else 0.0
        print(f"   {b:8s} {W.mean():8.3f} {W.std(ddof=1):7.3f} {col(dat,'Q1',b,'eq','S').mean():7.4f} "
              f"{col(dat,'Q1',b,'eq','meanE').mean():8.2f} {col(dat,'Q1',b,'eq','highk').mean():8.2e} {zq1[b]:+12.2f}")
    Wp = col(dat, "Q1", "PRIME", "eq", "W")
    print(f"   (L100: PRIME vs HARM z = {z2(Wp, col(dat,'Q1','HARM','eq','W')):+.2f}, vs RAND z = {z2(Wp, col(dat,'Q1','RAND','eq','W')):+.2f}; "
          f"cru PRIME vs CASADO z = {z2(col(dat,'Q1','PRIME','raw','W'), col(dat,'Q1','CASADO','raw','W')):+.2f})")

    print("\n" + "=" * 76); print("Q2 -- ENVELOPE (Var_t E, PRIME espacial eq)")
    print(f"   {'braco':9s} {'varE mu':>10s} {'sd':>9s} {'<E>':>8s} {'highk':>8s} {'z vs CASADO-T':>14s}")
    Vc = col(dat, "Q2", "CASADO-T", "eq", "varE"); zq2 = {}
    for b in ("NONE", "ZERO", "ZERO-w1", "CASADO-T", "PHASE", "PER"):
        V = col(dat, "Q2", b, "eq", "varE"); zq2[b] = z2(V, Vc) if b != "CASADO-T" else 0.0
        print(f"   {b:9s} {V.mean():10.4e} {V.std(ddof=1):9.2e} {col(dat,'Q2',b,'eq','meanE').mean():8.2f} "
              f"{col(dat,'Q2',b,'eq','highk').mean():8.2e} {zq2[b]:+14.2f}")
    print(f"   (ZERO vs ZERO-w1 z = {z2(col(dat,'Q2','ZERO','eq','varE'), col(dat,'Q2','ZERO-w1','eq','varE')):+.2f}; "
          f"ZERO vs NONE z = {z2(col(dat,'Q2','ZERO','eq','varE'), col(dat,'Q2','NONE','eq','varE')):+.2f})")

    q1_pass = zq1["PRIME"] <= -K; q2_pass = zq2["ZERO"] <= -K
    q1_pior = zq1["PRIME"] >= K;  q2_pior = zq2["ZERO"] >= K
    if q1_pior or q2_pior:
        cod, txt = "6.5", f"DESVANTAGEM medida vs nulo casado (Q1 z={zq1['PRIME']:+.2f}, Q2 z={zq2['ZERO']:+.2f}). Pesa mais que o empate."
    elif q1_pass and q2_pass: cod, txt = "6.1", "Both comparisons meet the prespecified improvement threshold."
    elif q1_pass: cod, txt = "6.2", "Prime support improves on its matched control. The envelope comparison is tied."
    elif q2_pass: cod, txt = "6.3", "The envelope improves on its matched control. The support comparison is tied."
    else: cod, txt = "6.4", "Both comparisons meet the tie rule against their matched controls."
    print("\n" + "=" * 76); print(f"DESFECHO  {cod}\n   {txt}\n\n   previsto no §2: 6.4")
    (OUT / "adjudicacao.json").write_text(json.dumps(dict(desfecho=cod, texto=txt, z_q1=zq1, z_q2=zq2, K=K, A_star=reg.get("A_star")), indent=2, default=str))


if __name__ == "__main__":
    main()
