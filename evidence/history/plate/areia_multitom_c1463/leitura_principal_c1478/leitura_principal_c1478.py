#!/usr/bin/env python3
"""Independent reading of the multitone experiment, 29 October 2026. Historical script C1478. Reads the saved
cell and map files (areia_out/cells/*.npz and areia_out/mapas/*.npz) for S_R, S_acc, S_h, S_amp, Gini, f_rest, f_R
e das previsões A1–A5 com os critérios selados no RASCUNHO (7104e71fb4b0d08c). Não corre célula nenhuma; não importa o runner.
Acrescenta, como documental: Spearman pelo scipy (segunda implementação), permutações do R8/majorante8 (p-valor e p99 por célula),
a série temporal de S_R (25 t em 25 t) e a sensibilidade da agregação 8×8 às arestas partilhadas.
Uso: python3 -I leitura_principal_c1478.py <pasta areia_multitom_c1463>  → imprime a tabela e escreve leitura_principal_c1478.json ao lado deste script."""
import sys, json, math, hashlib, os
from pathlib import Path
import numpy as np
from scipy import stats

BASE = Path(sys.argv[1]).resolve(); OUT = BASE / "areia_out"; HERE = Path(__file__).resolve().parent
NG = 41

def sha16(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()[:16]

def ranks_media(z):
    """postos médios nos empates (implementação própria, sem argsort estável): posto = média das posições ordenadas dos iguais"""
    z = np.asarray(z, float); u, inv, cnt = np.unique(z, return_inverse=True, return_counts=True)
    primeiro = np.cumsum(np.concatenate([[0], cnt[:-1]])) + 1          # posição 1-based do primeiro de cada valor
    media = primeiro + (cnt - 1) / 2.0
    return media[inv]

def spearman_proprio(u, v):
    ru, rv = ranks_media(np.ravel(u)), ranks_media(np.ravel(v))
    if ru.std() == 0 or rv.std() == 0: return 0.0
    return float(np.corrcoef(ru, rv)[0, 1])

def densidade(X, Y, n):
    e = np.linspace(-1, 1, n + 1); d, _, _ = np.histogram2d(X, Y, bins=[e, e]); return d / len(X)

def agrega8(M41, arestas="partilhadas"):
    """41×41 → 8×8 pela coordenada. «partilhadas» = como o CHL-01 (um ponto exactamente na aresta conta nos dois blocos);
    «exclusivas» = cada ponto num só bloco (meio-aberto à direita)."""
    x = np.linspace(-1, 1, NG); e = np.linspace(-1, 1, 9); out = np.zeros((8, 8))
    for a in range(8):
        mx = (x >= e[a]) & ((x <= e[a + 1]) if arestas == "partilhadas" else (x < e[a + 1])) if a < 7 else (x >= e[a]) & (x <= e[a + 1])
        for b in range(8):
            my = (x >= e[b]) & ((x <= e[b + 1]) if arestas == "partilhadas" else (x < e[b + 1])) if b < 7 else (x >= e[b]) & (x <= e[b + 1])
            out[a, b] = M41[np.ix_(mx, my)].mean()
    return out

def gini(rho):
    r = np.sort(np.asarray(rho, float).ravel()); n = len(r); m = r.mean()
    return float(0.0 if m <= 0 else (2 * np.sum(np.arange(1, n + 1) * r) / (n * r.sum()) - (n + 1) / n))

CRIT = {  # critérios selados no RASCUNHO §2 (não se retocam)
    "A1": ("B1_um_tom", lambda sR, sA: sR >= 0.20 and sA <= -0.20),
    "A2": ("B2_dois_comensuraveis", lambda sR, sA: sR >= 0.20 and sA <= -0.20),
    "A3": ("B3_dois_incomensuraveis", lambda sR, sA: sR >= 0 and sA <= 0),
    "A4": ("B4_oito_alfabeto", lambda sR, sA: sR <= -0.20 and sA >= 0.20),
    "A5": ("B5_oito_espacamento_igual", lambda sR, sA: sR >= 0 and sA <= 0),
}
LAM2 = 19.5961

def main():
    res = {"ficheiros": {}, "celulas": {}, "previsoes": {}, "conferencia_desenho": {}}
    for p in sorted(list((OUT / "cells").glob("*")) + list((OUT / "mapas").glob("*")) + [OUT / "leitura_out.json", BASE / "areia_multitom_log.txt", BASE / "RASCUNHO_BANCADA_AREIA_MULTITOM_C1463.md", BASE / "bancada_areia_multitom.py"]):
        res["ficheiros"][str(p.relative_to(BASE))] = dict(sha16=sha16(p), bytes=p.stat().st_size)
    rng = np.random.default_rng(20261029); NPERM = 20000
    for nome in ("B1_um_tom", "B2_dois_comensuraveis", "B3_dois_incomensuraveis", "B4_oito_alfabeto", "B5_oito_espacamento_igual"):
        d = np.load(OUT / "cells" / f"{nome}.npz", allow_pickle=True); m = np.load(OUT / "mapas" / f"{nome}.npz"); j = json.loads((OUT / "cells" / f"{nome}.json").read_text(encoding="utf-8"))
        X, Y, VX, VY, on = d["X"], d["Y"], d["VX"], d["VY"], d["on"].astype(bool)
        rho8 = densidade(X, Y, 8); rho16 = densidade(X, Y, 16)
        assert np.allclose(rho16, d["rho16"]), "rho16 recomputada difere da gravada"
        M8 = {k: agrega8(m[k].astype(float)) for k in ("R", "majorante", "acc2", "amp2")}
        M8x = {k: agrega8(m[k].astype(float), "exclusivas") for k in ("R", "majorante")}
        S = {k: spearman_proprio(rho8, M8[k]) for k in M8}
        Ssc = {k: float(stats.spearmanr(rho8.ravel(), M8[k].ravel()).statistic) for k in M8}
        Sx = {k: spearman_proprio(rho8, M8x[k]) for k in M8x}
        # permutações: baralhar as 64 células do mapa; p-valor bilateral do |S| observado e p99 de |S| nulo
        perm = {}
        for k in ("R", "majorante"):
            base = M8[k].ravel(); nul = np.empty(NPERM)
            for i in range(NPERM): nul[i] = spearman_proprio(rho8.ravel(), rng.permutation(base))
            perm[k] = dict(p99_abs=float(np.quantile(np.abs(nul), 0.99)), p_bilateral=float((np.abs(nul) >= abs(S[k])).mean()), sd=float(nul.std()))
        # posições dos grãos na grelha 41×41 (como leituras() do CHL-01) → f_R
        i = np.clip(np.rint((X + 1) / (2 / (NG - 1))).astype(int), 0, NG - 1); jj = np.clip(np.rint((Y + 1) / (2 / (NG - 1))).astype(int), 0, NG - 1)
        f_R = float(m["R"][i, jj].mean()); f_rest = float((on & (np.hypot(VX, VY) < 0.05)).mean())
        serie = list(d["serie"]); ts = [float(p["t"]) for p in serie]
        sR_t = [float(p["spearman"]) for p in serie]; fr_t = [float(p["f_rest"]) for p in serie]; gi_t = [float(p["gini"]) for p in serie]
        om = d["omegas"]; am = d["amplitudes"]
        res["celulas"][nome] = dict(
            S_R=S["R"], S_acc=S["majorante"], S_h=S["acc2"], S_amp=S["amp2"], gini=gini(rho16), f_rest=f_rest, f_R=f_R, on=float(on.mean()),
            scipy=dict(S_R=Ssc["R"], S_acc=Ssc["majorante"], S_h=Ssc["acc2"], S_amp=Ssc["amp2"]),
            arestas_exclusivas=dict(S_R=Sx["R"], S_acc=Sx["majorante"]),
            permutacoes=perm, area_R=float(m["area"]), crista=float(m["crista"]), ganho_bruto=float(m["ganho_bruto"]),
            omegas=om.tolist(), amplitudes=am.tolist(), dt=float(d["dt"]), wall_s=float(d["wall"]), n=int(d["n"]), t_max=float(d["t_max"]), seed=int(d["seed"]), gmean=float(d["gmean"]),
            bancada=dict(S_R=j["spearman_R"], gini=j["gini"], f_rest=j["f_rest"], f_R=j["f_R"], area_R=j["area_R"]),
            serie=dict(t=ts, S_R=sR_t, f_rest=fr_t, gini=gi_t, n=len(ts), t_duplicado=bool(len(ts) != len(set(ts)))),
            S_R_300=float(sR_t[int(np.argmin(np.abs(np.array(ts) - 300.0)))]), t_300=float(ts[int(np.argmin(np.abs(np.array(ts) - 300.0)))]), S_R_serie_600=float(sR_t[-1]),
            f_rest_min=min(fr_t), f_rest_max=max(fr_t))
    # conferência do desenho (rascunho §1)
    c = res["celulas"]; cd = res["conferencia_desenho"]
    cd["B1 omega = lambda2"] = abs(c["B1_um_tom"]["omegas"][0] - LAM2) < 1e-3
    cd["B2 razao 2:1"] = abs(c["B2_dois_comensuraveis"]["omegas"][1] / c["B2_dois_comensuraveis"]["omegas"][0] - 2) < 1e-12
    cd["B3 razao sqrt2"] = abs(c["B3_dois_incomensuraveis"]["omegas"][1] / c["B3_dois_incomensuraveis"]["omegas"][0] - math.sqrt(2)) < 1e-12
    q = np.array(c["B5_oito_espacamento_igual"]["omegas"]) / (15 / 7); cd["B5 multiplos de 15/7"] = bool(np.allclose(q, np.round(q), atol=1e-9)); cd["B5 inteiros"] = np.round(q).astype(int).tolist()
    cd["B5 amplitudes 1/sqrt8"] = bool(np.allclose(c["B5_oito_espacamento_igual"]["amplitudes"], 1 / math.sqrt(8)))
    cd["B2/B3 amplitudes 1/sqrt2"] = bool(np.allclose(c["B2_dois_comensuraveis"]["amplitudes"], 1 / math.sqrt(2)) and np.allclose(c["B3_dois_incomensuraveis"]["amplitudes"], 1 / math.sqrt(2)))
    cd["B4 pesos w(k=0): soma dos quadrados = 1 e iguais aos de B5 (1/sqrt8)"] = bool(abs(sum(a * a for a in c["B4_oito_alfabeto"]["amplitudes"]) - 1) < 1e-9 and np.allclose(c["B4_oito_alfabeto"]["amplitudes"], c["B5_oito_espacamento_igual"]["amplitudes"]))
    for k in c: c[k]["f_R_sobre_area_R"] = c[k]["f_R"] / c[k]["area_R"]
    cd["n=1000 t=600 seed=9101 gmean=3 em todas"] = all(c[k]["n"] == 1000 and c[k]["t_max"] == 600 and c[k]["seed"] == 9101 and c[k]["gmean"] == 3 for k in c)
    cd["dt = T_min/480"] = {k: bool(abs(c[k]["dt"] - 2 * math.pi / max(c[k]["omegas"]) / 480) < 1e-12) for k in c}
    cd["area_R B4 = 0.0214 (CHL-01 A_k0)"] = abs(c["B4_oito_alfabeto"]["area_R"] - 0.0214) < 5e-4
    # previsões com os critérios selados
    for a, (cel, f) in CRIT.items():
        res["previsoes"][a] = int(f(c[cel]["S_R"], c[cel]["S_acc"]))
    res["codigo_bancada"] = "".join(str(res["previsoes"][a]) for a in ("A1", "A2", "A3", "A4", "A5"))
    res["aposta_selada"] = "11111"
    # tabela
    print(f"{'célula':28s} {'S_R':>7s} {'S_acc':>7s} {'S_h':>7s} {'S_amp':>7s} {'Gini':>6s} {'f_rest':>7s} {'f_R':>6s} {'áreaR':>7s} {'crista':>6s} {'S_R@300':>8s} {'p99|S|':>7s} {'p(S_R)':>8s}")
    for k, v in c.items():
        print(f"{k:28s} {v['S_R']:+7.3f} {v['S_acc']:+7.3f} {v['S_h']:+7.3f} {v['S_amp']:+7.3f} {v['gini']:6.3f} {v['f_rest']:7.3f} {v['f_R']:6.3f} {v['area_R']:7.4f} {v['crista']:6.3f} {v['S_R_300']:+8.3f} {v['permutacoes']['R']['p99_abs']:7.3f} {v['permutacoes']['R']['p_bilateral']:8.5f}")
    print("previsões:", res["previsoes"], "→ código", res["codigo_bancada"], "| aposta selada", res["aposta_selada"])
    print("conferência do desenho:", json.dumps(cd, ensure_ascii=False))
    json.dump(res, open(HERE / "leitura_principal_c1478.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)

if __name__ == "__main__": main()
