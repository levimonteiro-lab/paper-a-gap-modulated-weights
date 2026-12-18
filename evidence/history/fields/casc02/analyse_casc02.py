#!/usr/bin/env python3
"""
EXP-CASC-02 -- ANALISADOR CEGO.  Escrito ANTES do runner (prereg §4).
Le' casc02_out/{casc02_trials.csv, meta.json, regime.json}; adjudica contra o §2, literal.

  python3 analyse_casc02.py            # adjudica
  python3 analyse_casc02.py --gates    # so' os gates

CSV: braco, replica, seed, t_peak, t_relax, dF, F0, FT, I_peak, phi_T, nuc, kbar_run, nan_phi
"""
import sys, json
import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "casc02_out"
PREREG = HERE / "PREREGISTRATION_CASC_02.md"
K, NREP, NBOOT, NEFF_MIN = 3.0, 20, 4000, 10
ALVO = dict(t_peak=-21.0, t_relax=-35.0, dF=+75.0)          # % diagnostic references from a different model
DT = 0.05
DIR = dict(t_peak=-1, t_relax=-1, dF=+1)                      # direccao exigida (adapt - null)


def col(dat, b, c):
    return dat[dat["braco"] == b][c].astype(float)


def paired(a, b):
    m = np.isfinite(a) & np.isfinite(b); d = a[m] - b[m]; n = int(m.sum())
    if n < 2: return np.nan, n
    se = d.std(ddof=1)/np.sqrt(n)
    return (float(d.mean()/se) if se > 0 else np.inf), n


def cv_boot(a, b, rng):
    m = np.isfinite(a) & np.isfinite(b); a, b = a[m], b[m]; n = int(m.sum())
    if n < 2: return np.nan, np.nan, np.nan, n
    cv = lambda x: x.std(ddof=1)/abs(x.mean()) if abs(x.mean()) > 0 else np.nan
    d0 = cv(a) - cv(b); ds = []
    for _ in range(NBOOT):
        idx = rng.integers(0, n, n); ds.append(cv(a[idx]) - cv(b[idx]))
    ds = np.array(ds); lo, hi = np.nanpercentile(ds, [0.135, 99.865])
    return float(d0), float(lo), float(hi), n


def gates(dat, meta, reg):
    g = {}
    g["V-CTRL"] = dict(medido=f"{meta.get('ctrl_dev', 9):.1e}", criterio="<= 1e-12 (psi == classe verbatim do autor)", passou=bool(meta.get("ctrl_dev", 9) <= 1e-12))
    g["V-FASE0"] = dict(medido=f"eps={reg.get('eps_star')} A_p={reg.get('A_p_star')} k={reg.get('k_match')}", criterio="eps*, A_p*, k_match definidos",
                        passou=reg.get("eps_star") is not None and reg.get("A_p_star") is not None and reg.get("k_match") is not None)
    q = reg.get("quiet", {}).get(str(reg.get("eps_star")), [1])
    g["V-QUIET"] = dict(medido=f"nuc espontanea {q}", criterio="0/3 sem pulso a eps*", passou=sum(q) == 0)
    ok_pair = all(len(set(dat[dat["replica"] == i]["seed"])) == 1 for i in np.unique(dat["replica"]))
    g["V-PAIR"] = dict(medido="seed igual nos 3 bracos" if ok_pair else "DIVERGE", criterio="identico por replica", passou=ok_pair)
    nuc = {b: float(np.mean(col(dat, b, "nuc"))) for b in ("ADAPT", "FIX", "KMATCH")}
    g["V-NUC"] = dict(medido=" ".join(f"{b}:{v:.0%}" for b, v in nuc.items()), criterio=">= 90% em FIX e ADAPT", passou=nuc["FIX"] >= 0.9 and nuc["ADAPT"] >= 0.9)
    fr = {b: float(np.mean(np.isfinite(col(dat, b, "t_relax")))) for b in ("ADAPT", "FIX", "KMATCH")}
    g["V-NAN"] = dict(medido=" ".join(f"{b}:{v:.0%}" for b, v in fr.items()), criterio=">= 50% finito em FIX e ADAPT (VETA)",
                      passou=fr["FIX"] >= 0.5 and fr["ADAPT"] >= 0.5, relax_ok=all(v >= 0.5 for v in fr.values()))
    cl = []; okc = True
    for b in ("ADAPT", "FIX", "KMATCH"):
        tp, dF = col(dat, b, "t_peak"), col(dat, b, "dF")
        sdt = float(np.nanstd(tp, ddof=1)); rdf = float(np.nanstd(dF, ddof=1)/abs(np.nanmean(dF))) if np.nanmean(dF) != 0 else 0.0
        cl.append(f"{b}:sd(tp)={sdt:.2f},sd/m(dF)={rdf:.1e}"); okc &= (sdt >= DT) and (rdf >= 1e-4)
    g["V-CLOUD"] = dict(medido=" ".join(cl)[:60], criterio="sd(t_peak)>=dt e sd/m(dF)>=1e-4 nos 3", passou=bool(okc))
    g["V-STAB"] = dict(medido=f"{meta.get('stab', 9):.3f}", criterio="D dt/dx^2 < 0.25", passou=meta.get("stab", 9) < 0.25)
    ns = [len(col(dat, b, "t_peak")) for b in ("ADAPT", "FIX", "KMATCH")]
    g["V-N"] = dict(medido=str(ns), criterio=f"== {NREP} x3", passou=all(n == NREP for n in ns))
    nanphi = int(np.sum(dat["nan_phi"].astype(float) > 0))
    g["V-BOUND"] = dict(medido=f"{nanphi} corridas com NaN", criterio="== 0", passou=nanphi == 0)
    g["V-RES"] = dict(medido=int(meta.get("recalculos", -1)), criterio="== 0", passou=meta.get("recalculos", -1) == 0)
    return g


def main():
    if not PREREG.exists(): sys.exit("RECUSADO: pre-registo em falta.")
    so_gates = "--gates" in sys.argv
    p = OUT / "casc02_trials.csv"
    if not p.exists(): sys.exit("FALTA casc02_trials.csv. Correr run_casc02.py --execute.")
    dat = np.genfromtxt(p, delimiter=",", names=True, dtype=None, encoding="utf-8")
    meta = json.loads((OUT / "meta.json").read_text())
    reg = json.loads((OUT / "regime.json").read_text()) if (OUT / "regime.json").exists() else {}
    G = gates(dat, meta, reg)
    print("=" * 78); print(f"EXP-CASC-02 -- GATES   (eps*={reg.get('eps_star')} A_p*={reg.get('A_p_star')} k_match={reg.get('k_match')})")
    for k, v in G.items():
        print(f"   {k:8s} {str(v['medido'])[:44]:>46s}  {v['criterio'][:34]:<34s} {'OK' if v['passou'] else 'FALHA'}")
    ok = all(v["passou"] for v in G.values())
    (OUT / "gates.json").write_text(json.dumps(G, indent=2, default=str))
    if so_gates: return
    if not ok:
        print("\nDESFECHO  BLOQUEADO -- gates em falha (montagem, nao nulo).")
        (OUT / "adjudicacao.json").write_text(json.dumps(dict(desfecho="BLOQUEADO"), indent=2)); return

    rng = np.random.default_rng(20260902)
    print("\n" + "=" * 78); print("MEDIAS ± sd por braco (n=20)")
    print(f"   {'braco':7s} {'t_peak':>14s} {'t_relax':>14s} {'dF':>16s} {'CV(t_peak)':>11s} {'nuc':>5s} {'kbar_run':>9s}")
    for b in ("ADAPT", "FIX", "KMATCH"):
        tp, tr, dF = col(dat, b, "t_peak"), col(dat, b, "t_relax"), col(dat, b, "dF")
        cvp = np.nanstd(tp, ddof=1)/abs(np.nanmean(tp)) if np.nanmean(tp) != 0 else np.nan
        print(f"   {b:7s} {np.nanmean(tp):7.2f}±{np.nanstd(tp, ddof=1):5.2f} {np.nanmean(tr):7.2f}±{np.nanstd(tr, ddof=1):5.2f} "
              f"{np.nanmean(dF):9.3f}±{np.nanstd(dF, ddof=1):6.3f} {cvp:11.3f} {np.nanmean(col(dat, b, 'nuc')):5.0%} {np.nanmean(col(dat, b, 'kbar_run')):9.4f}")

    res = {}
    print("\n" + "=" * 78); print("EMPARELHADO (adapt - nulo): z, n_eff, %obs vs %texto   [K=3, direccao exigida]")
    for nulo in ("FIX", "KMATCH"):
        res[nulo] = {}
        for m in ("t_peak", "t_relax", "dF"):
            a, b = col(dat, "ADAPT", m), col(dat, nulo, m)
            z, n = paired(a, b)
            pct = 100*(np.nanmean(a) - np.nanmean(b))/abs(np.nanmean(b)) if np.nanmean(b) != 0 else np.nan
            bloq = (m == "t_relax" and not G["V-NAN"]["relax_ok"]) or n < NEFF_MIN
            passa = (not bloq) and np.isfinite(z) and (DIR[m]*z >= K)
            pior = (not bloq) and np.isfinite(z) and (DIR[m]*z <= -K)
            res[nulo][m] = dict(z=z, n_eff=n, pct=pct, passa=bool(passa), pior=bool(pior), bloq=bool(bloq))
            print(f"   vs {nulo:6s} {m:7s} z={z:+7.2f}  n_eff={n:2d}  obs {pct:+6.1f}%  (texto {ALVO[m]:+.0f}%)  "
                  f"{'BLOQ' if bloq else ('PASSA' if passa else ('PIOR' if pior else 'empate'))}")
        d0, lo, hi, n = cv_boot(col(dat, "ADAPT", "t_peak"), col(dat, nulo, "t_peak"), rng)
        passa = np.isfinite(hi) and hi < 0 and n >= NEFF_MIN; pior = np.isfinite(lo) and lo > 0 and n >= NEFF_MIN
        res[nulo]["CV"] = dict(d=d0, lo=lo, hi=hi, n_eff=n, passa=bool(passa), pior=bool(pior), bloq=bool(n < NEFF_MIN))
        print(f"   vs {nulo:6s} CV      dCV={d0:+.3f}  IC99.73%=[{lo:+.3f},{hi:+.3f}]  {'PASSA' if passa else ('PIOR' if pior else 'empate')}")

    ms = ("t_peak", "t_relax", "dF", "CV")
    pf = {m: res["FIX"][m]["passa"] for m in ms}; pk = {m: res["KMATCH"][m]["passa"] for m in ms}
    pior = any(res["FIX"][m]["pior"] for m in ms)
    todas_bloq = all(res["FIX"][m]["bloq"] for m in ms)
    if todas_bloq: cod, txt = "BLOQUEADO", "todas as metricas bloqueadas (NaN / n_eff)."
    elif pior: cod, txt = "6.5", "DESVANTAGEM medida vs k0 fixo nalguma metrica. Pesa mais que o empate."
    elif any(pf[m] and pk[m] for m in ms): cod, txt = "6.1", "At least one metric favors ADAPT against both FIX and KMATCH."
    elif any(pf.values()): cod, txt = "6.2", "At least one metric favors ADAPT against FIX only. A shift in the mean k remains a possible explanation."
    else: cod, txt = "6.4", "No qualifying gain over FIX was detected."
    print("\n" + "=" * 78); print(f"DESFECHO  {cod}\n   {txt}\n\n   previsto no §2: 6.4")
    (OUT / "adjudicacao.json").write_text(json.dumps(dict(desfecho=cod, texto=txt, res=res, K=K, eps=reg.get("eps_star"), A_p=reg.get("A_p_star"), k_match=reg.get("k_match")), indent=2, default=str))


if __name__ == "__main__":
    main()
