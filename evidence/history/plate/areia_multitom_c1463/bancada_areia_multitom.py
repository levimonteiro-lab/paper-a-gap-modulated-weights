#!/usr/bin/env python3
"""Bancada «areia multi-tom» (C1463) — onde a areia pára em função do forçamento (1 tom, 2 comensuráveis, 2 incomensuráveis, 8 do alfabeto, 8 em espaçamento igual).
Reutiliza a planta e os grãos do EXP-CHL-01 (chl01/run_chl01.py: placa livre Ritz, resposta linear, areia rugosa, fatias com estado em disco).
Previsões seladas em RASCUNHO_BANCADA_AREIA_MULTITOM_C1463.md. Uso (nesta pasta):
  python bancada_areia_multitom.py --selftest            superfície e mapa R do alfabeto (B4) iguais ao bit aos do CHL-01
  python bancada_areia_multitom.py --smoke               fumo (n = 50, 2 t) — sem valor
  python bancada_areia_multitom.py --all [--workers 5]   as 5 células (mapas R primeiro); retoma com o mesmo comando
  python bancada_areia_multitom.py --leitura             tabela S_R, S_acc, S_h, S_amp, Gini, f_rest por célula + previsões A1–A5 → leitura_out.json"""
import json, math, os, sys, time, argparse, traceback, datetime
from pathlib import Path
import numpy as np
try: sys.stdout.reconfigure(encoding="utf-8", errors="replace"); sys.stderr.reconfigure(encoding="utf-8", errors="replace")   # consola cp1252 do Windows não rebenta com λ, ≥, ⁻
except Exception: pass
HERE = Path(__file__).resolve().parent; CHL = HERE.parent / "chl01"; LOGF = HERE / "areia_multitom_log.txt"

class _Tee:
    """tudo o que o processo-pai imprime vai também para areia_multitom_log.txt (para a principal ler à distância)"""
    def __init__(s, f): s.f = f; s.o = sys.__stdout__
    def write(s, x):
        s.o.write(x); s.f.write(x); s.f.flush()
    def flush(s): s.o.flush(); s.f.flush()

def _pausa():
    if os.name == "nt" and sys.stdin is not None and sys.stdin.isatty():
        try: input("\n[Enter para fechar]")
        except Exception: pass
sys.path.insert(0, str(CHL))
import run_chl01 as R          # traz o shim do scipy, chladni_core, fase0_controlador (F0)
F0 = R.F0
OUT = HERE / "areia_out"
N_GRAOS, T_MAX, FATIA, AMOSTRA, SEED, GMEAN = 1000, 600.0, 50.0, 25.0, 9101, 3.0
LAM2 = None

def lam2():
    global LAM2
    if LAM2 is None: lam, _, _ = R.modos(); LAM2 = float(lam[1])      # λ₂ dos modos elásticos (o «×»)
    return LAM2

def celulas():
    l2 = lam2(); A = F0.mapa(np.log(F0.PR)); E = F0.mapa(np.arange(F0.M))
    return {
        "B1_um_tom": dict(om=np.array([l2]), a=np.array([1.0])),
        "B2_dois_comensuraveis": dict(om=np.array([l2, 2 * l2]), a=np.array([1, 1]) / math.sqrt(2)),
        "B3_dois_incomensuraveis": dict(om=np.array([l2, l2 * math.sqrt(2)]), a=np.array([1, 1]) / math.sqrt(2)),
        "B4_oito_alfabeto": dict(om=A, a=R.pesos(0.0)),
        "B5_oito_espacamento_igual": dict(om=E, a=np.ones(F0.M) / math.sqrt(F0.M)),
    }

def superficie(om, a, gmean=GMEAN):
    lam, phis, phid = R.modos(); W = F0.resposta(lam, phis, phid, om)
    c = a[None, :] * om[None, :] ** 2 * np.abs(W); bound = c.sum(1); gain = gmean / bound.mean()
    Z = (gain * a[None, :] * W).T.reshape(len(om), F0.NG, F0.NG); x = np.linspace(-1, 1, F0.NG)
    return R.SuperficieMulti(x, Z, om), float(1 / gain), gain

def mapa_R(om, a, gmean=GMEAN, nt=50000):
    """= F0.braço() com amplitudes dadas (a fase 0 usa w(k) do alfabeto); rng 7, NT instantes, pico ≤ g → R"""
    lam, phis, phid = R.modos(); W = F0.resposta(lam, phis, phid, om); c = a[None, :] * om[None, :] ** 2 * np.abs(W); th = np.angle(W)
    bound = c.sum(1); gain = gmean / bound.mean(); c = c * gain; bound = bound * gain
    rng = np.random.default_rng(7); t = rng.uniform(0, F0.TMAX, nt); peak = np.zeros(c.shape[0])
    for t0 in np.array_split(t, 50):
        ph = om[None, None, :] * t0[None, :, None] + th[:, None, :]
        peak = np.maximum(peak, np.abs((c[:, None, :] * np.cos(ph)).sum(2)).max(1))
    Rm = (peak <= 1.0).reshape(F0.NG, F0.NG); return Rm, float(Rm.mean()), float((peak / bound).mean())

def mapas_superficie(sup):
    Z = sup.Z; om = sup.om[:, 0]
    return dict(majorante=(np.abs(Z) * om[:, None, None] ** 2).sum(0), acc2=(np.abs(Z) ** 2 * om[:, None, None] ** 4).sum(0) / 2, amp2=(np.abs(Z) ** 2).sum(0) / 2)

def corre_celula(nome, n=N_GRAOS, tmax=T_MAX, fatia=FATIA, amostra=AMOSTRA, budget=None, seed=SEED):
    cel = celulas()[nome]; sup, gb, gain = superficie(cel["om"], cel["a"]); P = R.parametros_graos(cel["om"]); dt = P["dt"]
    (OUT / "cells").mkdir(parents=True, exist_ok=True); (OUT / "estado").mkdir(exist_ok=True); fin = OUT / "cells" / f"{nome}.npz"
    if fin.exists(): return dict(cel=nome, saltada=True)
    mp = np.load(OUT / "mapas" / f"{nome}.npz"); R41 = mp["R"]; R8 = R.agrega8(R41.astype(float))
    est = OUT / "estado" / f"{nome}.npz"; t0w = time.time()
    if est.exists():
        d = np.load(est, allow_pickle=True); st = list(d["st"]); prev = d["prev"]; tilt = d["tilt"]; t = float(d["t"]); serie = list(d["serie"]); wall = float(d["wall"])
        rng = np.random.default_rng(seed); rng.bit_generator.state = json.loads(str(d["rng"]))
    else:
        st, prev, tilt, rng = R.estado_inicial(sup, seed, n, P["Kc"]); t = 0.0; serie = []; wall = 0.0
    pa = int(round(amostra / dt)); pf = pa * max(1, int(round(fatia / amostra))); ntot = int(round(tmax / dt)); s = int(round(t / dt)); on = prev   # fatia = múltiplo exacto da amostra, senão o estado nunca se gravava
    while s < ntot:
        bloco = min(pa - (s % pa) if s % pa else pa, ntot - s)
        st, prev, tilt, t, on = R.integra(sup, st, prev, tilt, rng, t, bloco, dt, P); s += bloco
        if s % pa == 0 or s == ntot:
            L, _ = R.leituras(st, on, R41, R8); L["t"] = round(s * dt, 3); serie.append(L)
        if s % pf == 0 and s < ntot:
            wall += time.time() - t0w; t0w = time.time()
            np.savez(est, st=np.array(st), prev=prev, tilt=tilt, t=t, serie=np.array(serie, dtype=object), wall=wall, rng=json.dumps(rng.bit_generator.state))
            if budget is not None and wall > budget: return dict(cel=nome, fatia_em=t, wall=wall)
    wall += time.time() - t0w; L, rho16 = R.leituras(st, on, R41, R8)
    np.savez_compressed(fin, X=st[0], Y=st[1], VX=st[3], VY=st[4], on=on, rho16=rho16, serie=np.array(serie, dtype=object), t_max=tmax, n=n, seed=seed, omegas=cel["om"], amplitudes=cel["a"], gmean=GMEAN, ganho_bruto=gb, area_R=float(R41.mean()), wall=wall, dt=dt)
    (OUT / "cells" / f"{nome}.json").write_text(json.dumps(dict(cel=nome, omegas=cel["om"].tolist(), f_R=L["f_R"], f_rest=L["f_rest"], gini=L["gini"], spearman_R=L["spearman"], area_R=float(R41.mean()), ganho_bruto=gb, wall=wall, serie=serie), indent=1), encoding="utf-8")
    try: est.unlink()
    except OSError: pass
    return dict(cel=nome, f_rest=L["f_rest"], gini=L["gini"], spearman_R=L["spearman"], wall=wall)

def _job(nome): return corre_celula(nome)

def mapas():
    (OUT / "mapas").mkdir(parents=True, exist_ok=True)
    print("mapas R das 5 células (≈ 80 s cada; só os que faltam)…", flush=True)
    for nome, cel in celulas().items():
        f = OUT / "mapas" / f"{nome}.npz"
        if f.exists(): continue
        Rm, area, crista = mapa_R(cel["om"], cel["a"]); sup, gb, gain = superficie(cel["om"], cel["a"]); M = mapas_superficie(sup)
        np.savez_compressed(f, R=Rm, area=area, crista=crista, ganho_bruto=gb, omegas=cel["om"], amplitudes=cel["a"], majorante=M["majorante"], acc2=M["acc2"], amp2=M["amp2"])
        print(f"mapa {nome}: área R {area:.4f}, crista {crista:.3f}, ganho bruto {gb:.2f}, majorante mediano {np.median(M['majorante']):.2f} g", flush=True)

def leitura():
    rows = {}; pred = {}
    for nome in celulas():
        f = OUT / "cells" / f"{nome}.json"
        if not f.exists(): continue
        j = json.loads(f.read_text(encoding="utf-8")); d = np.load(OUT / "cells" / f"{nome}.npz", allow_pickle=True); m = np.load(OUT / "mapas" / f"{nome}.npz")
        rho8 = R.densidade8(d["X"], d["Y"]); S = {k: R.spearman(rho8, R.agrega8(m[k].astype(float))) for k in ("R", "majorante", "acc2", "amp2")}
        rows[nome] = dict(S_R=S["R"], S_acc=S["majorante"], S_h=S["acc2"], S_amp=S["amp2"], gini=j["gini"], f_rest=j["f_rest"], f_R=j["f_R"], area_R=j["area_R"], f_rest_min=min(p["f_rest"] for p in j["serie"]), f_rest_max=max(p["f_rest"] for p in j["serie"]), wall=j["wall"])
        print(f"{nome:28s} S_R {S['R']:+.3f}  S_acc {S['majorante']:+.3f}  S_h {S['acc2']:+.3f}  S_amp {S['amp2']:+.3f}  Gini {j['gini']:.3f}  f_rest {j['f_rest']:.3f} [{rows[nome]['f_rest_min']:.2f}, {rows[nome]['f_rest_max']:.2f}]  área R {j['area_R']:.4f}")
    g = lambda n, k: rows[n][k] if n in rows else None
    def pv(n, cR, cA):
        if n not in rows: return "—"
        return int(cR(rows[n]["S_R"]) and cA(rows[n]["S_acc"]))
    pred["A1"] = pv("B1_um_tom", lambda x: x >= 0.20, lambda x: x <= -0.20)
    pred["A2"] = pv("B2_dois_comensuraveis", lambda x: x >= 0.20, lambda x: x <= -0.20)
    pred["A3"] = pv("B3_dois_incomensuraveis", lambda x: x >= 0, lambda x: x <= 0)
    pred["A4"] = pv("B4_oito_alfabeto", lambda x: x <= -0.20, lambda x: x >= 0.20)
    pred["A5"] = pv("B5_oito_espacamento_igual", lambda x: x >= 0, lambda x: x <= 0)
    print("PREVISÕES:", pred, "| aposta 11111"); json.dump(dict(celulas=rows, previsoes=pred), open(OUT / "leitura_out.json", "w", encoding="utf-8"), indent=1)

def selftest():
    ok = True
    def chk(m, c):
        nonlocal ok; ok &= bool(c); print(("OK   " if c else "FAIL ") + m, flush=True)
    cel = celulas()["B4_oito_alfabeto"]; sup, gb, gain = superficie(cel["om"], cel["a"]); supC, gbC = R.superficie(R.conjuntos()["A"], 0.0, GMEAN)
    chk("superfície B4 (alfabeto, k = 0, 3 g) == CHL-01 ao bit", np.array_equal(sup.Z, supC.Z) and gb == gbC)
    f = CHL / "chl01_out" / "mapas" / "A_k0.npz"
    if f.exists():
        Rm, area, crista = mapa_R(cel["om"], cel["a"]); RC = np.load(f)["R"]; chk(f"mapa R de B4 == A_k0 do CHL-01 ao bit (área {area:.4f})", np.array_equal(Rm, RC))
    else: chk("mapa R do CHL-01 ausente (A_k0.npz) — não comparável", False)
    chk(f"λ₂ = {lam2():.4f} (bancada 19.5961)", abs(lam2() - 19.5961) < 1e-3)
    omE = np.array(celulas()["B5_oito_espacamento_igual"]["om"]); q = omE / (15 / 7)
    chk(f"B5 comensurável: os 8 tons são múltiplos inteiros de 15/7 = 2.1429 ({np.round(q).astype(int).tolist()}; período comum {2 * math.pi / (15 / 7):.3f})", np.allclose(q, np.round(q), atol=1e-9))
    chk("B2 razão 2:1 exacta; B3 razão √2", abs(celulas()["B2_dois_comensuraveis"]["om"][1] / celulas()["B2_dois_comensuraveis"]["om"][0] - 2) < 1e-12 and abs(celulas()["B3_dois_incomensuraveis"]["om"][1] / celulas()["B3_dois_incomensuraveis"]["om"][0] - math.sqrt(2)) < 1e-12)
    print("SELFTEST", "OK" if ok else "FALHOU"); return ok

def smoke():
    global OUT; OUT = HERE / "smoke"; (OUT / "mapas").mkdir(parents=True, exist_ok=True)
    cel = celulas()["B1_um_tom"]; Rm, area, crista = mapa_R(cel["om"], cel["a"], nt=2000); sup, gb, gain = superficie(cel["om"], cel["a"]); M = mapas_superficie(sup)
    np.savez_compressed(OUT / "mapas" / "B1_um_tom.npz", R=Rm, area=area, crista=crista, ganho_bruto=gb, omegas=cel["om"], amplitudes=cel["a"], **M)
    print("fumo:", corre_celula("B1_um_tom", n=50, tmax=2.0, fatia=1.0, amostra=0.5))

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--smoke", action="store_true"); ap.add_argument("--all", action="store_true"); ap.add_argument("--leitura", action="store_true"); ap.add_argument("--workers", type=int, default=5)
    a = ap.parse_args()
    if not (a.selftest or a.smoke or a.all or a.leitura): a.all = True        # duplo clique / sem argumentos = a corrida inteira
    rc = 0
    with open(LOGF, "a", encoding="utf-8") as lf:
        sys.stdout = _Tee(lf)
        print(f"\n===== {datetime.datetime.now():%Y-%m-%d %H:%M:%S} · bancada areia multi-tom (C1463) · args {sys.argv[1:] or ['(nenhum → --all)']} · Python {sys.version.split()[0]} · NumPy {np.__version__}", flush=True)
        try:
            if a.selftest: rc = 0 if selftest() else 1
            if a.smoke: smoke()
            if a.all:
                OUT.mkdir(exist_ok=True); mapas()
                import multiprocessing as mp
                print(f"5 células em {min(a.workers, 5)} processos (≈ 4–5.5 h; B4/B5 são as longas); retoma com o mesmo comando se parar", flush=True)
                with mp.get_context("spawn").Pool(min(a.workers, 5)) as pool:
                    for r in pool.imap_unordered(_job, list(celulas())): print(json.dumps(r), flush=True)
                leitura()
            if a.leitura: leitura()
            print(f"===== {datetime.datetime.now():%Y-%m-%d %H:%M:%S} · FIM (rc {rc})", flush=True)
        except Exception:
            traceback.print_exc(file=sys.stdout); rc = 2; print(f"===== {datetime.datetime.now():%Y-%m-%d %H:%M:%S} · FALHOU (ver areia_multitom_log.txt)", flush=True)
        sys.stdout = sys.__stdout__
    _pausa(); sys.exit(rc)
