#!/usr/bin/env python3
"""EXP-CHL-01 — analisador (C1457). Lê chl01_out/cells/*.json (+ .npz para os Jaccard), calibracao.json, repro/V_REPRO.json, mapas/resumo_mapas.json.
Predicados do pré-registo §2 (P1 alfabeto típico na banda de Cramér; P2 o k move a areia; P3 grelhas com mais areia em repouso); gates §3. Código 57.10:P1P2P3.
Uso: python analyse_chl01.py [--out DIR]     |     python analyse_chl01.py --selftest"""
import json, sys, os, tempfile
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

def jaccard(rho_a, rho_b, n, minimo=2):
    a = rho_a * n >= minimo; b = rho_b * n >= minimo; u = (a | b).sum(); return float((a & b).sum() / u) if u else 1.0

def analisa(out: Path):
    cells = {p.stem: json.loads(p.read_text(encoding="utf-8")) for p in sorted((out / "cells").glob("*.json")) if not p.stem.startswith("CAL_")}
    cal = json.loads((out / "calibracao.json").read_text(encoding="utf-8")) if (out / "calibracao.json").exists() else None
    rep = json.loads((out / "repro" / "V_REPRO.json").read_text(encoding="utf-8")) if (out / "repro" / "V_REPRO.json").exists() else None
    def grupo(conj_pred, k): return [c for c in cells.values() if conj_pred(c["conj"]) and float(c["k"]) == k]
    res = dict(n_celulas=len(cells), gates=dict(V_MAPA=(cal or {}).get("V_MAPA"), t_max=(cal or {}).get("t_max"), V_REPRO=(rep or {}).get("V_REPRO")))
    # P1: Gini médio do A dentro de [p10, p90] dos 10 conjuntos de Cramér, nos dois k
    P1 = {}; ok1 = True; fora = []
    for k in (0.0, -1.0):
        A = [c["gini"] for c in grupo(lambda s: s == "A", k)]; Cs = [c["gini"] for c in grupo(lambda s: s.startswith("C"), k)]
        if len(A) < 5 or len(Cs) < 5: P1[str(k)] = dict(n_A=len(A), n_C=len(Cs), indecidido=True); ok1 = None; continue
        p10, p90 = np.percentile(Cs, [10, 90]); mA = float(np.mean(A)); dentro = bool(p10 <= mA <= p90)
        P1[str(k)] = dict(gini_A=mA, ep_A=float(np.std(A, ddof=1) / np.sqrt(len(A))), gini_C=[float(x) for x in Cs], p10=float(p10), p90=float(p90), dentro=dentro, lado=("acima" if mA > p90 else "abaixo" if mA < p10 else "dentro"))
        if not dentro: ok1 = False; fora.append(f"k={k:g}: {P1[str(k)]['lado']}")
    P1["verdict"] = (1 if ok1 else 0) if ok1 is not None else "?"; P1["fora"] = fora
    # P2: mediana do Jaccard(k0, k−1) nas 10 sementes do A ≤ 0.90 e nos 10 conjuntos de Cramér ≤ 0.90
    def jac_pares(pred):
        J = []
        for c0 in grupo(pred, 0.0):
            c1 = cells.get(c0["cel"].replace("_k0_", "_k-1_"))
            if c1 is None: continue
            with np.load(out / "cells" / f"{c0['cel']}.npz", allow_pickle=True) as z0: r0 = np.array(z0["rho16"])
            with np.load(out / "cells" / f"{c1['cel']}.npz", allow_pickle=True) as z1: r1 = np.array(z1["rho16"])      # fechar os ficheiros: em Windows a pasta temporária não se apaga com handles abertos
            J.append(dict(par=c0["cel"], jaccard=jaccard(r0, r1, c0["n"]), pearson=float(np.corrcoef(r0.ravel(), r1.ravel())[0, 1])))
        return J
    JA = jac_pares(lambda s: s == "A"); JC = jac_pares(lambda s: s.startswith("C"))
    mA = float(np.median([j["jaccard"] for j in JA])) if JA else None; mC = float(np.median([j["jaccard"] for j in JC])) if JC else None
    P2 = dict(pares_A=JA, pares_C=JC, mediana_A=mA, mediana_C=mC, verdict=("?" if (mA is None or mC is None) else (1 if (mA <= 0.90 and mC <= 0.90) else 0)))
    # P3: f_rest(G ∪ E, k = 0) − f_rest(A, k = 0) ≥ 2 EP combinados
    fg = [c["f_rest"] for c in grupo(lambda s: s in ("G", "E"), 0.0)]; fa = [c["f_rest"] for c in grupo(lambda s: s == "A", 0.0)]
    if len(fg) >= 4 and len(fa) >= 4:
        d = float(np.mean(fg) - np.mean(fa)); ep = float(np.sqrt(np.var(fg, ddof=1) / len(fg) + np.var(fa, ddof=1) / len(fa))); z = d / ep if ep > 0 else float("inf")
        P3 = dict(f_rest_GE=float(np.mean(fg)), f_rest_A=float(np.mean(fa)), diferenca=d, ep=ep, z=z, verdict=(1 if z >= 2 else ("?" if d > 0 else 0)))
    else: P3 = dict(verdict="?", n_GE=len(fg), n_A=len(fa))
    # documental
    doc = dict(spearman_dens_R_por_conj={}, f_rest_vs_area_R={}, gini_por_conj_k={})
    for c in cells.values():
        doc["spearman_dens_R_por_conj"].setdefault(f"{c['conj']}|k={c['k']:g}", []).append(c["spearman"]); doc["f_rest_vs_area_R"].setdefault(f"{c['conj']}|k={c['k']:g}", []).append((c["f_rest"], c["area_R"]))
        doc["gini_por_conj_k"].setdefault(f"{c['conj']}|k={c['k']:g}", []).append(c["gini"])
    gates_ok = bool(res["gates"]["V_MAPA"]) and bool(res["gates"]["V_REPRO"])
    codigo = "57.10:" + "".join(str(P[k]) for P, k in ((P1, "verdict"), (P2, "verdict"), (P3, "verdict"))) + ("" if gates_ok else " (GATES: documental)")
    res.update(P1=P1, P2=P2, P3=P3, documental=doc, codigo=codigo, letra=gates_ok)
    txt = [f"EXP-CHL-01 — análise · {len(cells)} células · {codigo}", f"gates: V-MAPA {res['gates']['V_MAPA']} (t_máx {res['gates']['t_max']}) · V-REPRO {res['gates']['V_REPRO']}",
           f"P1 alfabeto típico: " + "; ".join(f"k={k}: Gini A {v['gini_A']:.4f} ± {v['ep_A']:.4f} vs Cramér [{v['p10']:.4f}, {v['p90']:.4f}] → {v['lado']}" for k, v in P1.items() if isinstance(v, dict) and 'gini_A' in v) + f" → {P1['verdict']}",
           f"P2 k move a areia: mediana Jaccard A {mA} · Cramér {mC} (≤ 0.90) → {P2['verdict']}",
           f"P3 grelhas em repouso: f_rest G∪E {P3.get('f_rest_GE')} − A {P3.get('f_rest_A')} = {P3.get('diferenca')} (z {P3.get('z')}) → {P3['verdict']}", ""]
    txt += ["célula | conj | k | semente | f_rest | Gini | Spearman(ρ,R) | f_R | área R | parede s"] + [f"{c['cel']} | {c['conj']} | {c['k']:g} | {c['seed']} | {c['f_rest']:.3f} | {c['gini']:.4f} | {c['spearman']:+.3f} | {c['f_R']:.3f} | {c['area_R']:.4f} | {c['wall']:.0f}" for c in cells.values()]
    (out / "analise_chl01.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8"); (out / "analise_chl01.txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt[:5])); return res

def _mundo(out: Path, gini_A, gini_C, jac, frest_A, frest_GE, vmapa=True, vrepro=True, rng=None):
    rng = rng or np.random.default_rng(0); (out / "cells").mkdir(parents=True); (out / "repro").mkdir(); n = 1000
    def cel(cel, conj, k, seed, gini_v, frest, rho):
        np.savez(out / "cells" / f"{cel}.npz", rho16=rho); (out / "cells" / f"{cel}.json").write_text(json.dumps(dict(cel=cel, conj=conj, k=k, seed=seed, n=n, f_rest=frest, gini=gini_v, spearman=0.5, f_R=0.1, area_R=0.02, wall=1.0)))
    def rho_par(j):
        base = np.zeros(256); base[:100] = 1; r0 = base.copy(); r1 = base.copy(); troca = int(round(100 * (1 - j) / (1 + j) * 1.0)); r1[:troca] = 0; r1[100:100 + troca] = 1
        return (r0 / r0.sum()).reshape(16, 16), (r1 / r1.sum()).reshape(16, 16)
    for s in range(10):
        r0, r1 = rho_par(jac); cel(f"A_k0_s{7001+s}", "A", 0.0, 7001 + s, gini_A + 0.001 * rng.standard_normal(), frest_A + 0.01 * rng.standard_normal(), r0); cel(f"A_k-1_s{7001+s}", "A", -1.0, 7001 + s, gini_A, frest_A, r1)
        r0, r1 = rho_par(jac); cel(f"C{s}_k0_s7001", f"C{s}", 0.0, 7001, gini_C + 0.02 * rng.standard_normal(), 0.5, r0); cel(f"C{s}_k-1_s7001", f"C{s}", -1.0, 7001, gini_C, 0.5, r1)
    for conj in ("G", "E"):
        for s in range(5):
            r0, r1 = rho_par(jac); cel(f"{conj}_k0_s{7001+s}", conj, 0.0, 7001 + s, 0.3, frest_GE + 0.01 * rng.standard_normal(), r0); cel(f"{conj}_k-1_s{7001+s}", conj, -1.0, 7001 + s, 0.3, frest_GE, r1)
    (out / "calibracao.json").write_text(json.dumps(dict(V_MAPA=vmapa, t_max=600.0))); (out / "repro" / "V_REPRO.json").write_text(json.dumps(dict(V_REPRO=vrepro)))

def selftest():
    ok = True
    with tempfile.TemporaryDirectory() as td:
        # nomes de pasta sem «?», «*» ou «:» (ilegais em Windows — lição do primeiro lançamento, 22/10)
        casos = [("mundo1", "111", dict(gini_A=0.50, gini_C=0.50, jac=0.6, frest_A=0.40, frest_GE=0.60)), ("mundo2", "001 (A acima da banda; k não move)", dict(gini_A=0.80, gini_C=0.50, jac=0.95, frest_A=0.40, frest_GE=0.60)), ("mundo3", "100", dict(gini_A=0.50, gini_C=0.50, jac=0.95, frest_A=0.60, frest_GE=0.40))]
        esperado = ["111", "001", "100"]
        for (pasta, nome, kw), esp in zip(casos, esperado):
            d = Path(td) / pasta; _mundo(d, **kw); r = analisa(d); cod = r["codigo"].split(":")[1].split()[0]; c = cod == esp
            ok &= c; print(("OK   " if c else "FAIL ") + f"mundo {nome}: código {cod} (esperado {esp})")
        d = Path(td) / "gate"; _mundo(d, gini_A=0.5, gini_C=0.5, jac=0.6, frest_A=0.4, frest_GE=0.6, vmapa=False); r = analisa(d); c = (not r["letra"]) and "documental" in r["codigo"]; ok &= c; print(("OK   " if c else "FAIL ") + "gate V-MAPA falhado → documental")
    print("SELFTEST", "OK" if ok else "FALHOU"); return ok

if __name__ == "__main__":
    if "--selftest" in sys.argv: sys.exit(0 if selftest() else 1)
    out = Path(sys.argv[sys.argv.index("--out") + 1]) if "--out" in sys.argv else HERE / "chl01_out"; analisa(out)
