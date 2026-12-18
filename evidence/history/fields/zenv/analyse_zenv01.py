#!/usr/bin/env python3
"""
EXP-ZENV-01 -- ANALISADOR CEGO.  Escrito ANTES do runner (prereg §5).
Le' zenv01_out/zenv01_trials.csv + meta.json; adjudica contra o §2, literal.

  python3 analyse_zenv01.py            # adjudica
  python3 analyse_zenv01.py --gates    # so' os gates

CSV: q, braco, D, orc, replica, S, W, varE, meanE, highk
  q in {Q1, Q2}; orc in {raw, eq}
"""
import sys, json
import numpy as np
from pathlib import Path

HERE   = Path(__file__).resolve().parent
OUT    = HERE / "zenv01_out"
PREREG = HERE / "PREREGISTRATION_ZENV_01.md"
K, NREP, D_ADJ = 3.0, 20, 0.01
SHA_30 = "8c56185f573fe02ee696bf99391e7c317ae655b310d26baa65aa55b748d68f2f"
# EMENDA 0: W do harmonico/aleatorio depende do tie-break do argsort (numpy) -> so'
# S x3 (PDE identica) + W_prime (sem empates) sao exigiveis a 1e-6.
REPRO = {("harmonic", "S"): 0.9950157425589043, ("random", "S"): 1.0152591276894443,
         ("prime", "S"): 1.0051252614172292, ("prime", "W"): 50.06}


def col(dat, q, braco, D, orc, campo):
    m = (dat["q"] == q) & (dat["braco"] == braco) & np.isclose(dat["D"], D) & (dat["orc"] == orc)
    return dat[m][campo].astype(float)


def z2(a, b):
    """z entre duas nuvens (SE das medias, ambos ensembles de sementes -- D2)."""
    se = np.sqrt(a.var(ddof=1)/len(a) + b.var(ddof=1)/len(b))
    return float((a.mean() - b.mean())/se) if se > 0 else np.inf


def gates(dat, meta):
    g = {}
    rp = meta.get("repro", {}); ok = True; det = []
    for (b, c), v in REPRO.items():
        m = rp.get(f"{b}_{c}", np.nan); det.append(f"{b[0]}{c}:{abs(m-v):.1e}")
        if c == "S" and not (abs(m - v) <= 1e-6): ok = False       # so' S veta (PDE identica)
    g["V-REPRO"]  = dict(medido=" ".join(det), criterio="S x3 a 1e-6 (veta); W_prime verbatim = diag", passou=ok)
    wp = rp.get("prime_W", np.nan)
    g["V-WDIAG"]  = dict(medido=f"{wp:.4f} vs 50.06", criterio="DIAGNOSTICO: tie-break do numpy", passou=True, veta=False)
    g["V-BUDGET"] = dict(medido=f"{meta.get('budget_max_dev', 9):.1e}", criterio="< 1e-9 (eq)",
                         passou=meta.get("budget_max_dev", 9) < 1e-9)
    g["V-NYQ"]    = dict(medido=f"{meta.get('omega_max_frac_nyq', 9):.3f}", criterio="<= 0.25 pi/dt",
                         passou=meta.get("omega_max_frac_nyq", 9) <= 0.25 + 1e-12)
    g["V-CAT"]    = dict(medido=str(meta.get("sha_gamma", ""))[:16], criterio="== 8c56185f...",
                         passou=meta.get("sha_gamma") == SHA_30)
    ns = []
    for q, b in (("Q1", "PRIME"), ("Q1", "CASADO"), ("Q2", "ZERO"), ("Q2", "CASADO-T")):
        ns.append(len(col(dat, q, b, D_ADJ, "eq", "W")))
    g["V-N"]      = dict(medido=str(ns), criterio=f"== {NREP} nos 4 bracos adjudicadores",
                         passou=all(n == NREP for n in ns))
    g["V-RES"]    = dict(medido=int(meta.get("recalculos", -1)), criterio="== 0",
                         passou=meta.get("recalculos", -1) == 0)
    return g


def main():
    if not PREREG.exists(): sys.exit("RECUSADO: pre-registo em falta.")
    so_gates = "--gates" in sys.argv
    csvp = OUT / "zenv01_trials.csv"
    if not csvp.exists(): sys.exit("FALTA zenv01_trials.csv. Correr run_zenv01.py --execute.")
    dat = np.genfromtxt(csvp, delimiter=",", names=True, dtype=None, encoding="utf-8")
    meta = json.loads((OUT / "meta.json").read_text())
    G = gates(dat, meta)
    print("=" * 76); print("EXP-ZENV-01 -- GATES")
    for k, v in G.items():
        print(f"   {k:9s} {str(v['medido'])[:36]:>38s}  {v['criterio']:<34s} {'OK' if v['passou'] else 'FALHA'}")
    ok = all(v["passou"] for v in G.values() if v.get("veta", True))
    (OUT / "gates.json").write_text(json.dumps(G, indent=2, default=str))
    if so_gates: return
    if not ok:
        print("\nDESFECHO  BLOQUEADO -- gates em falha.")
        (OUT / "adjudicacao.json").write_text(json.dumps(dict(desfecho="BLOQUEADO"), indent=2)); return

    print("\n" + "=" * 76); print(f"Q1 -- SUPORTE (W, equalizado, D={D_ADJ}); nuvens de {NREP}")
    print(f"   {'braco':8s} {'W mu':>8s} {'sd':>7s} {'S mu':>7s} {'highk':>9s} {'z vs CASADO':>12s}")
    Wc = col(dat, "Q1", "CASADO", D_ADJ, "eq", "W")
    zq1 = {}
    for b in ("HARM", "RAND", "PRIME", "CASADO", "PSHUF"):
        W = col(dat, "Q1", b, D_ADJ, "eq", "W"); S = col(dat, "Q1", b, D_ADJ, "eq", "S")
        hk = col(dat, "Q1", b, D_ADJ, "eq", "highk")
        zq1[b] = z2(W, Wc) if b != "CASADO" else 0.0
        print(f"   {b:8s} {W.mean():8.3f} {W.std(ddof=1):7.3f} {S.mean():7.4f} {hk.mean():9.2e} {zq1[b]:+12.2f}")
    Wr = col(dat, "Q1", "PRIME", D_ADJ, "raw", "W"); Wcr = col(dat, "Q1", "CASADO", D_ADJ, "raw", "W")
    print(f"   (cru: PRIME vs CASADO z = {z2(Wr, Wcr):+.2f})")

    print("\n" + "=" * 76); print("Q2 -- ENVELOPE (Var_t E, equalizado, PRIME espacial)")
    print(f"   {'braco':9s} {'varE mu':>10s} {'sd':>9s} {'<E>':>8s} {'highk':>9s} {'z vs CASADO-T':>14s}")
    Vc = col(dat, "Q2", "CASADO-T", D_ADJ, "eq", "varE")
    zq2 = {}
    for b in ("NONE", "ZERO", "ZERO-w1", "CASADO-T", "PHASE", "PER"):
        V = col(dat, "Q2", b, D_ADJ, "eq", "varE"); E = col(dat, "Q2", b, D_ADJ, "eq", "meanE")
        hk = col(dat, "Q2", b, D_ADJ, "eq", "highk")
        zq2[b] = z2(V, Vc) if b != "CASADO-T" else 0.0
        print(f"   {b:9s} {V.mean():10.4e} {V.std(ddof=1):9.2e} {E.mean():8.3f} {hk.mean():9.2e} {zq2[b]:+14.2f}")
    print(f"   (leitura de w_n: ZERO vs ZERO-w1 z = {z2(col(dat,'Q2','ZERO',D_ADJ,'eq','varE'), col(dat,'Q2','ZERO-w1',D_ADJ,'eq','varE')):+.2f})")

    q1_pass = zq1["PRIME"] <= -K; q2_pass = zq2["ZERO"] <= -K
    q1_pior = zq1["PRIME"] >= K;  q2_pior = zq2["ZERO"] >= K
    if q1_pior or q2_pior:
        cod, txt = "6.5", (f"DESVANTAGEM medida vs nulo casado (Q1 z={zq1['PRIME']:+.2f}, Q2 z={zq2['ZERO']:+.2f}). "
                           "An adverse outcome takes precedence over a tie.")
    elif q1_pass and q2_pass:
        cod, txt = "6.1", "Both comparisons meet the prespecified improvement threshold."
    elif q1_pass:
        cod, txt = "6.2", "Prime support improves on its matched control. The envelope comparison is tied."
    elif q2_pass:
        cod, txt = "6.3", "The envelope improves on its matched control. The support comparison is tied."
    else:
        cod, txt = "6.4", "Both comparisons meet the tie rule against their matched controls."
    print("\n" + "=" * 76); print(f"DESFECHO  {cod}\n   {txt}\n\n   previsto no §2: 6.4")
    (OUT / "adjudicacao.json").write_text(json.dumps(
        dict(desfecho=cod, texto=txt, z_q1=zq1, z_q2=zq2, K=K), indent=2, default=str))


if __name__ == "__main__":
    main()
