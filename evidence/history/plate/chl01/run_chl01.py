#!/usr/bin/env python3
"""EXP-CHL-01 — runner («controlador Chladni com grãos», código 57.10 proposto; C1457). Pré-registo: PREREGISTRATION_CHL01.md (rascunho 1).
Planta = fase 0 do controlador (C1083: placa livre Ritz, 8 tons, pesos w(k), mapa R) + areia rugosa da bancada (C1081), n = 1000 grãos por célula.
Uso (pasta chl01/):
  python run_chl01.py --selftest                      selftests (λ do Ritz; mapa R da fase 0 bit a bit; superfície = piloto C1452; fatia-e-retoma; estatísticas)
  python run_chl01.py --mapas [--workers N]           mapas R por (conjunto, k) ao ganho da letra (GMEAN 3 g; 50 000 instantes; rng 7) → chl01_out/mapas/
  python run_chl01.py --calibracao [--workers N]      4 células de calibração (A, k = 0, sementes 9001–9004, 1200 t) → t_máx e gate V-MAPA → chl01_out/calibracao.json
  python run_chl01.py --repro                         V-REPRO: a célula A_k0_s7001, 50 t, duas vezes do zero, estados bit a bit iguais
  python run_chl01.py --all [--workers N]             as 60 células da letra (t_máx de calibracao.json); fatias de 50 t com estado em chl01_out/estado/
  python run_chl01.py --smoke                         fumo curto no contentor (n = 50, 2 t) — sem valor, não entra em lado nenhum
Interrupção: voltar a correr o mesmo comando — as células feitas saltam-se, as a meio retomam da última fatia."""
import json, math, os, sys, time, types, argparse
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path: sys.path.insert(0, str(HERE))
try:
    import scipy  # noqa: F401
except ModuleNotFoundError:   # o contentor da principal não tem scipy; a bancada só usa scipy.linalg.eigh(K, M) no Ritz (e scipy.sparse na membrana, que aqui não corre)
    def _eigh(K, M):
        Lc = np.linalg.cholesky(M); Li = np.linalg.inv(Lc); A = Li @ K @ Li.T; A = 0.5 * (A + A.T); mu, Y = np.linalg.eigh(A); return mu, Li.T @ Y
    _sc = types.ModuleType("scipy"); _sp = types.ModuleType("scipy.sparse"); _spl = types.ModuleType("scipy.sparse.linalg"); _la = types.ModuleType("scipy.linalg"); _la.eigh = _eigh
    _sc.sparse = _sp; _sp.linalg = _spl; _sc.linalg = _la; sys.modules.update({"scipy": _sc, "scipy.sparse": _sp, "scipy.sparse.linalg": _spl, "scipy.linalg": _la})
import chladni_core as C
import fase0_controlador as F0

OUT = HERE / "chl01_out"
GMEAN_LETRA = 3.0; N_GRAOS = 1000; T_CAL = 1200.0; FATIA = 50.0; AMOSTRA = 25.0; T_REPRO = 50.0
MU, SIG, E_REST, GAM, G = 0.5, 0.2, 0.5, 0.02, 1.0
NG16 = 16
SEM_A = list(range(7001, 7011)); SEM_C = [7001]; SEM_G = list(range(7001, 7006)); SEM_E = list(range(7001, 7006)); SEM_CAL = list(range(9001, 9005))
KS = [0.0, -1.0]
GOLOMB = [0, 1, 4, 9, 15, 22, 32, 34]


# ---------------------------------------------------------------- conjuntos de tons e superfície
def conjuntos():
    s = {"A": F0.mapa(np.log(F0.PR)), "G": F0.mapa(GOLOMB), "E": F0.mapa(np.arange(F0.M))}
    for i in range(10): s[f"C{i}"] = F0.mapa(np.log(F0.cramer(2026 + i)))
    return s


class SuperficieMulti:
    """h(X,Y,t) = Re Σ_i Z_i(X,Y) e^{iω_i t}; Z_i complexo na grelha NG×NG (bilinear); gradientes por diferenças na grelha (= piloto C1452)."""
    def __init__(s, x, Z, om):
        s.x = x; s.n = len(x); s.dx = x[1] - x[0]; s.om = om[:, None]; s.Z = Z; s.Zx = np.gradient(Z, s.dx, axis=1); s.Zy = np.gradient(Z, s.dx, axis=2)
    def _idx(s, X, Y):
        fx = np.clip((X + 1) / s.dx, 0, s.n - 1.000001); fy = np.clip((Y + 1) / s.dx, 0, s.n - 1.000001); i = fx.astype(int); j = fy.astype(int); return i, j, fx - i, fy - j
    def _gather(s, F, i, j, a, b):
        return (1 - a) * (1 - b) * F[:, i, j] + a * (1 - b) * F[:, i + 1, j] + (1 - a) * b * F[:, i, j + 1] + a * b * F[:, i + 1, j + 1]
    def campos(s, X, Y, t):
        i, j, a, b = s._idx(X, Y); e = np.exp(1j * s.om * t)
        z = s._gather(s.Z, i, j, a, b); zx = s._gather(s.Zx, i, j, a, b); zy = s._gather(s.Zy, i, j, a, b)
        return (z * e).real.sum(0), (zx * e).real.sum(0), (zy * e).real.sum(0), (1j * s.om * z * e).real.sum(0)


_MODOS = {}
def modos():
    if "m" not in _MODOS: _MODOS["m"] = F0.modos()
    return _MODOS["m"]


def pesos(k):
    w = np.maximum(1 + k * np.array(F0.GAPS) / np.log(F0.PR), 0.05); return w / np.sqrt((w ** 2).sum())


def superficie(om, k, gmean):
    lam, phis, phid = modos(); a = pesos(k); W = F0.resposta(lam, phis, phid, om)
    c = a[None, :] * om[None, :] ** 2 * np.abs(W); bound = c.sum(1); gain = gmean / bound.mean()
    Z = (gain * a[None, :] * W).T.reshape(len(om), F0.NG, F0.NG); x = np.linspace(-1, 1, F0.NG)
    return SuperficieMulti(x, Z, om), float(1 / gain)


def mapa_R(om, k, gmean, nt=None):
    """R = {pico da aceleração ≤ g} (fase 0, braço(); rng 7; NT = 50 000 por defeito). Devolve bool NG×NG na orientação da fase 0."""
    lam, phis, phid = modos(); g0, nt0 = F0.GMEAN, F0.NT; F0.GMEAN = gmean
    if nt: F0.NT = nt
    try: r = F0.braço(lam, phis, phid, om, k, np.zeros(F0.M), np.random.default_rng(7))
    finally: F0.GMEAN, F0.NT = g0, nt0
    return r["R"].reshape(F0.NG, F0.NG), float(r["area"]), float(r["crista"]), float(r["ganho_bruto"])


# ---------------------------------------------------------------- estatísticas
def densidade(X, Y, n=NG16):
    e = np.linspace(-1, 1, n + 1); d, _, _ = np.histogram2d(X, Y, bins=[e, e]); return d / len(X)

def gini(rho):
    r = np.sort(np.asarray(rho, float).ravel()); n = len(r); m = r.mean()
    return float(0.0 if m <= 0 else (2 * np.sum((np.arange(1, n + 1)) * r) / (n * r.sum()) - (n + 1) / n))

def agrega8(M41):
    """média de uma grelha 41×41 (x índice 0, y índice 1) em 8×8 blocos pelas coordenadas"""
    x = np.linspace(-1, 1, F0.NG); e = np.linspace(-1, 1, 9); out = np.zeros((8, 8))
    for a in range(8):
        mx = (x >= e[a]) & (x <= e[a + 1])
        for b in range(8):
            my = (x >= e[b]) & (x <= e[b + 1]); out[a, b] = M41[np.ix_(mx, my)].mean()
    return out

def densidade8(X, Y): return densidade(X, Y, 8)

def spearman(u, v):
    u = np.asarray(u, float).ravel(); v = np.asarray(v, float).ravel()
    def ranks(z):
        o = np.argsort(z, kind="mergesort"); r = np.empty(len(z)); r[o] = np.arange(1, len(z) + 1); zs = z[o]; i = 0
        while i < len(zs):
            k = i
            while k + 1 < len(zs) and zs[k + 1] == zs[i]: k += 1
            if k > i: r[o[i:k + 1]] = (i + 1 + k + 1) / 2.0
            i = k + 1
        return r
    ru, rv = ranks(u), ranks(v)
    if ru.std() == 0 or rv.std() == 0: return 0.0
    return float(np.corrcoef(ru, rv)[0, 1])

def jaccard_ocupadas(rho_a, rho_b, n_graos=N_GRAOS, minimo=2):
    a = rho_a * n_graos >= minimo; b = rho_b * n_graos >= minimo; u = (a | b).sum(); return float((a & b).sum() / u) if u else 1.0


# ---------------------------------------------------------------- células
def celulas():
    J = []
    for k in KS:
        for s in SEM_A: J.append(dict(cel=f"A_k{int(k)}_s{s}", conj="A", k=k, seed=s))
        for i in range(10):
            for s in SEM_C: J.append(dict(cel=f"C{i}_k{int(k)}_s{s}", conj=f"C{i}", k=k, seed=s))
        for s in SEM_G: J.append(dict(cel=f"G_k{int(k)}_s{s}", conj="G", k=k, seed=s))
        for s in SEM_E: J.append(dict(cel=f"E_k{int(k)}_s{s}", conj="E", k=k, seed=s))
    return J

def celulas_cal(): return [dict(cel=f"CAL_A_k0_s{s}", conj="A", k=0.0, seed=s) for s in SEM_CAL]


def parametros_graos(om):
    wmax = float(om.max()); wc = 15 * wmax; Kc = wc ** 2; zeta = -math.log(E_REST) / math.sqrt(math.pi ** 2 + math.log(E_REST) ** 2); Cc = 2 * zeta * wc
    dt = (2 * math.pi / wmax) / 480; return dict(Kc=Kc, Cc=Cc, dt=dt, ct=0.5 / dt)


def estado_inicial(sup, seed, n, Kc):
    rng = np.random.default_rng(seed); X = rng.uniform(-1, 1, n); Y = rng.uniform(-1, 1, n); h = sup.campos(X, Y, 0.0)[0]
    return [X, Y, h - G / Kc, np.zeros(n), np.zeros(n), np.zeros(n)], np.ones(n, bool), np.zeros((2, n)), rng


def integra(sup, st, prev, tilt, rng, t, n_passos, dt, P):
    """n_passos de Euler semi-implícito por penalidade (bancada C1081) com rugosidade por impacto; devolve estado, prev, tilt, t, on"""
    on = prev
    for _ in range(n_passos):
        st, on = C.passo_penalidade_2d(tuple(st), t, dt, sup, G, P["Kc"], P["Cc"], MU, P["ct"], GAM, tilt); st = list(st); t += dt
        new = on & ~prev
        if new.any(): tilt[:, new] = SIG * rng.standard_normal((2, new.sum()))
        prev = on
    return st, prev, tilt, t, on


def leituras(st, on, R41, R8):
    X, Y, VX, VY = st[0], st[1], st[3], st[4]; vxy = np.hypot(VX, VY)
    i = np.clip(np.rint((X + 1) / (2 / (F0.NG - 1))).astype(int), 0, F0.NG - 1); j = np.clip(np.rint((Y + 1) / (2 / (F0.NG - 1))).astype(int), 0, F0.NG - 1)
    rho16 = densidade(X, Y); rho8 = densidade8(X, Y)
    return dict(f_R=float(R41[i, j].mean()), f_rest=float((on & (vxy < 0.05)).mean()), gini=gini(rho16), spearman=spearman(rho8, R8), on=float(on.mean())), rho16


def corre_celula(job):
    """uma célula (letra ou calibração), em fatias de FATIA t com estado em chl01_out/estado/<cel>.npz; devolve o resumo"""
    cel = job["cel"]; t_max = float(job["t_max"]); n = int(job.get("n", N_GRAOS)); fatia = float(job.get("fatia", FATIA)); amostra = float(job.get("amostra", AMOSTRA))
    fin = OUT / "cells" / f"{cel}.npz"
    if fin.exists() and not job.get("forcar"): return dict(cel=cel, saltada=True)
    om = conjuntos()[job["conj"]]; sup, ganho_bruto = superficie(om, job["k"], job.get("gmean", GMEAN_LETRA)); P = parametros_graos(om); dt = P["dt"]
    mp = np.load(OUT / "mapas" / f"{job['conj']}_k{int(job['k'])}.npz"); R41 = mp["R"]; R8 = agrega8(R41.astype(float))
    est = OUT / "estado" / f"{cel}.npz"; t0w = time.time()
    if est.exists():
        d = np.load(est, allow_pickle=True); st = list(d["st"]); prev = d["prev"]; tilt = d["tilt"]; t = float(d["t"]); serie = list(d["serie"]); wall = float(d["wall"])
        rng = np.random.default_rng(job["seed"]); rng.bit_generator.state = json.loads(str(d["rng"]))
    else:
        st, prev, tilt, rng = estado_inicial(sup, job["seed"], n, P["Kc"]); t = 0.0; serie = []; wall = 0.0
    passos_amostra = int(round(amostra / dt)); passos_fatia = int(round(fatia / dt)); n_total = int(round(t_max / dt)); s = int(round(t / dt)); on = prev
    while s < n_total:
        bloco = min(passos_amostra - (s % passos_amostra) if s % passos_amostra else passos_amostra, n_total - s)
        st, prev, tilt, t, on = integra(sup, st, prev, tilt, rng, t, bloco, dt, P); s += bloco
        if s % passos_amostra == 0 or s == n_total:
            L, _ = leituras(st, on, R41, R8); L["t"] = round(s * dt, 3); serie.append(L)
        if s % passos_fatia == 0 and s < n_total:
            wall += time.time() - t0w; t0w = time.time()
            np.savez(est, st=np.array(st), prev=prev, tilt=tilt, t=t, serie=np.array(serie, dtype=object), wall=wall, rng=json.dumps(rng.bit_generator.state))
    wall += time.time() - t0w
    L, rho16 = leituras(st, on, R41, R8)
    np.savez_compressed(fin, X=st[0], Y=st[1], VX=st[3], VY=st[4], on=on, rho16=rho16, serie=np.array(serie, dtype=object), t_max=t_max, n=n, seed=job["seed"], conj=job["conj"], k=job["k"],
                        gmean=job.get("gmean", GMEAN_LETRA), ganho_bruto=ganho_bruto, area_R=float(R41.mean()), wall=wall, dt=dt)
    res = dict(cel=cel, conj=job["conj"], k=job["k"], seed=job["seed"], t_max=t_max, n=n, f_R=L["f_R"], f_rest=L["f_rest"], gini=L["gini"], spearman=L["spearman"], on=L["on"], area_R=float(R41.mean()), ganho_bruto=ganho_bruto, wall=wall, serie=serie)
    (OUT / "cells" / f"{cel}.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    if est.exists():
        try: est.unlink()
        except OSError: pass
    return dict(cel=cel, f_R=L["f_R"], f_rest=L["f_rest"], gini=L["gini"], spearman=L["spearman"], wall=wall)


def _pool(workers):
    import multiprocessing as mp
    return mp.get_context("spawn").Pool(workers)


def mapas(workers):
    (OUT / "mapas").mkdir(parents=True, exist_ok=True); cs = conjuntos(); jobs = [(nome, k) for nome in cs for k in KS]
    jobs = [j for j in jobs if not (OUT / "mapas" / f"{j[0]}_k{int(j[1])}.npz").exists()]
    with _pool(workers) as pool:
        for nome, k, R, area, crista, gb in pool.imap_unordered(_mapa_job, jobs):
            np.savez_compressed(OUT / "mapas" / f"{nome}_k{int(k)}.npz", R=R, area=area, crista=crista, ganho_bruto=gb, gmean=GMEAN_LETRA, omegas=cs[nome])
            print(f"mapa {nome} k={k:g}: área R {area:.4f}, crista {crista:.3f}, ganho bruto {gb:.2f}", flush=True)
    res = {f.stem: dict(area=float(np.load(f)["area"]), crista=float(np.load(f)["crista"])) for f in sorted((OUT / "mapas").glob("*.npz"))}
    (OUT / "mapas" / "resumo_mapas.json").write_text(json.dumps(res, indent=1), encoding="utf-8")

def _mapa_job(j):
    nome, k = j; R, area, crista, gb = mapa_R(conjuntos()[nome], k, GMEAN_LETRA); return nome, k, R, area, crista, gb


def calibracao(workers):
    for d in ("cells", "estado"): (OUT / d).mkdir(parents=True, exist_ok=True)
    jobs = [dict(j, t_max=T_CAL) for j in celulas_cal()]
    with _pool(min(workers, len(jobs))) as pool:
        for r in pool.imap_unordered(corre_celula, jobs): print("calibração", json.dumps(r), flush=True)
    # regra do pré-registo §3: t_máx e gate V-MAPA
    series = [json.loads((OUT / "cells" / f"{j['cel']}.json").read_text(encoding="utf-8"))["serie"] for j in jobs]
    ts = [p["t"] for p in series[0]]; S = np.median(np.array([[p["spearman"] for p in s] for s in series]), axis=0)
    Ss = np.convolve(S, np.ones(3) / 3, mode="same"); Ss[0] = S[0]; Ss[-1] = S[-1]; S_fim = float(S[-1])
    neg = sum(1 for s in series if s[-1]["spearman"] < 0)
    if neg >= 3: t_max = T_CAL; regra = "S(1200) < 0 em ≥ 3 células → t_máx = 1200"
    else:
        cand = [t for t, v in zip(ts, Ss) if t >= 200 and v >= 0.9 * S_fim]; t_max = float(min(cand)) if cand else T_CAL; regra = "primeiro t ≥ 200 com S suavizado ≥ 0.9·S(1200)"
    # V-MAPA: mediana S(1200) acima do p99 das 1000 permutações do R8 (por célula; mediana dos p99)
    rng = np.random.default_rng(99); p99s = []; S_cel = []
    for j in jobs:
        d = np.load(OUT / "cells" / f"{j['cel']}.npz", allow_pickle=True); rho8 = densidade8(d["X"], d["Y"]); R8 = agrega8(np.load(OUT / "mapas" / "A_k0.npz")["R"].astype(float))
        s0 = spearman(rho8, R8); S_cel.append(s0); flat = R8.ravel().copy()
        perm = np.array([spearman(rho8, rng.permutation(flat)) for _ in range(1000)]); p99s.append(float(np.percentile(perm, 99)))
    gate = bool(np.median(S_cel) > np.median(p99s))
    cal = dict(t_max=t_max, regra=regra, S_mediana_1200=S_fim, S_por_celula=S_cel, p99_permutacoes=p99s, V_MAPA=gate, ts=ts, S=S.tolist(), S_suavizado=Ss.tolist(),
               f_rest_fim=[s[-1]["f_rest"] for s in series], gini_fim=[s[-1]["gini"] for s in series], f_R_fim=[s[-1]["f_R"] for s in series], celulas=[j["cel"] for j in jobs])
    (OUT / "calibracao.json").write_text(json.dumps(cal, indent=1), encoding="utf-8")
    print(f"CALIBRAÇÃO: t_máx = {t_max:g} ({regra}); S(1200) mediana {S_fim:.3f} vs p99 permutações {np.median(p99s):.3f} → V-MAPA {'PASSA' if gate else 'FALHA (letra documental; as células não correm)'}", flush=True)
    return gate


def repro():
    (OUT / "repro").mkdir(parents=True, exist_ok=True); om = conjuntos()["A"]; sup, _ = superficie(om, 0.0, GMEAN_LETRA); P = parametros_graos(om)
    outs = []
    for tag in ("a", "b"):
        st, prev, tilt, rng = estado_inicial(sup, 7001, N_GRAOS, P["Kc"]); st, prev, tilt, t, on = integra(sup, st, prev, tilt, rng, 0.0, int(round(T_REPRO / P["dt"])), P["dt"], P)
        np.savez_compressed(OUT / "repro" / f"A_k0_s7001_t50_{tag}.npz", st=np.array(st), prev=prev, tilt=tilt, t=t); outs.append((np.array(st), prev, tilt))
    ok = all(np.array_equal(outs[0][i], outs[1][i]) for i in range(3)); (OUT / "repro" / "V_REPRO.json").write_text(json.dumps(dict(V_REPRO=ok, t=T_REPRO, n=N_GRAOS)), encoding="utf-8")
    print("V-REPRO", "OK (bit a bit)" if ok else "FALHA"); return ok


def todas(workers):
    cal = json.loads((OUT / "calibracao.json").read_text(encoding="utf-8")); assert cal["V_MAPA"], "V-MAPA falhou na calibração: as células da letra não correm (documental)."
    jobs = [dict(j, t_max=cal["t_max"]) for j in celulas()]; jobs = [j for j in jobs if not (OUT / "cells" / f"{j['cel']}.npz").exists()]
    print(f"{len(jobs)} células por correr (t_máx {cal['t_max']:g}); {workers} processos", flush=True)
    with _pool(workers) as pool:
        for r in pool.imap_unordered(corre_celula, jobs): print(json.dumps(r), flush=True)


# ---------------------------------------------------------------- selftest e fumo
def selftest():
    ok = True; n = [0, 0]
    def chk(m, c):
        nonlocal ok; ok &= bool(c); n[0] += 1; n[1] += bool(c); print(("OK   " if c else "FAIL ") + m, flush=True)
    lam, _ = C.placa_livre_ritz(16, nmodes=8); ref = [13.4682, 19.5961, 24.2702, 34.8009, 34.8009]
    chk(f"λ do Ritz = bancada C1081 a 10⁻⁴: {np.round(lam[3:8], 4).tolist()}", np.allclose(lam[3:8], ref, atol=1e-4))
    R15, area, crista, gb = mapa_R(conjuntos()["A"], 0.0, 1.5); R0 = np.load(HERE.parent / "fase0_R.npz")["A_0.0_0"]
    chk(f"mapa R do A (k = 0, GMEAN 1.5) == fase 0 C1083 bit a bit (área {area:.4f}, crista {crista:.3f})", np.array_equal(R15, R0))
    try:
        sys.path.insert(0, str(HERE.parent / "piloto_graos_c1452")); import piloto_graos as PG
        supP, omP, gbP = PG.superficie(0.0, GMEAN_LETRA); sup, gb2 = superficie(conjuntos()["A"], 0.0, GMEAN_LETRA)
        chk(f"superfície do A (k = 0, GMEAN 3) == piloto C1452 a 10⁻¹² (ganho bruto {gb2:.3f})", np.allclose(sup.Z, supP.Z, rtol=0, atol=1e-12) and abs(gb2 - gbP) < 1e-9)
    except Exception as e: chk(f"superfície vs piloto (não comparável: {e})", False)
    om = conjuntos()["A"]; sup, _ = superficie(om, 0.0, GMEAN_LETRA); P = parametros_graos(om)
    st, prev, tilt, rng = estado_inicial(sup, 123, 40, P["Kc"]); a = integra(sup, [x.copy() for x in st], prev.copy(), tilt.copy(), np.random.default_rng(123), 0.0, 300, P["dt"], P)
    rng2 = np.random.default_rng(123); b = integra(sup, [x.copy() for x in st], prev.copy(), tilt.copy(), rng2, 0.0, 150, P["dt"], P)
    stt = json.dumps(rng2.bit_generator.state); rng3 = np.random.default_rng(123); rng3.bit_generator.state = json.loads(stt)
    b2 = integra(sup, b[0], b[1], b[2], rng3, b[3], 150, P["dt"], P)
    chk("fatia e retoma: 300 passos == 150 + 150 (estado, contacto, rugosidade, t) bit a bit", all(np.array_equal(np.array(a[0]), np.array(b2[0])) and np.array_equal(a[1], b2[1]) and np.array_equal(a[2], b2[2]) for _ in [0]) and a[3] == b2[3])
    chk("estado inicial reprodutível pela semente", np.array_equal(np.array(estado_inicial(sup, 5, 20, P["Kc"])[0]), np.array(estado_inicial(sup, 5, 20, P["Kc"])[0])))
    u = np.zeros((16, 16)); u[0, 0] = 1; chk(f"Gini: uniforme 0, tudo numa célula {gini(u):.4f} (= 1 − 1/256)", abs(gini(np.ones((16, 16))) - 0) < 1e-12 and abs(gini(u) - (1 - 1 / 256)) < 1e-12)
    chk("Spearman: [1..5] vs [2,1,4,3,5] = 0.8; constante → 0", abs(spearman([1, 2, 3, 4, 5], [2, 1, 4, 3, 5]) - 0.8) < 1e-12 and spearman([1, 1, 1], [1, 2, 3]) == 0.0)
    ra = np.zeros((16, 16)); ra[:4] = 0.01; rb = np.zeros((16, 16)); rb[2:6] = 0.01
    chk(f"Jaccard de células ocupadas: {jaccard_ocupadas(ra, rb):.4f} (= 32/96)", abs(jaccard_ocupadas(ra, rb) - 32 / 96) < 1e-12)
    chk(f"células da letra: 60 ({len(celulas())}), nomes únicos; calibração 4", len(celulas()) == 60 and len({j['cel'] for j in celulas()}) == 60 and len(celulas_cal()) == 4)
    print(f"SELFTEST {n[1]}/{n[0]} {'OK' if ok else 'FALHOU'}"); return ok


def smoke():
    """fumo: n = 50 grãos, 2 t, mapa com 2000 instantes — só para o caminho correr ponta a ponta; sem valor"""
    d = HERE / "smoke"; d.mkdir(exist_ok=True); global OUT; OUT = d
    for sub in ("mapas", "cells", "estado"): (d / sub).mkdir(exist_ok=True)
    om = conjuntos()["A"]; R, area, crista, gb = mapa_R(om, 0.0, GMEAN_LETRA, nt=2000); np.savez_compressed(d / "mapas" / "A_k0.npz", R=R, area=area, crista=crista, ganho_bruto=gb, gmean=GMEAN_LETRA, omegas=om)
    r = corre_celula(dict(cel="SMOKE_A_k0_s1", conj="A", k=0.0, seed=1, t_max=2.0, n=50, fatia=1.0, amostra=0.5, forcar=True)); print("fumo:", json.dumps(r))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true"); ap.add_argument("--mapas", action="store_true"); ap.add_argument("--calibracao", action="store_true")
    ap.add_argument("--repro", action="store_true"); ap.add_argument("--all", action="store_true"); ap.add_argument("--smoke", action="store_true"); ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args(); OUT.mkdir(exist_ok=True)
    if a.selftest: sys.exit(0 if selftest() else 1)
    if a.smoke: smoke(); sys.exit(0)
    if a.mapas: mapas(a.workers)
    if a.calibracao: sys.exit(0 if calibracao(a.workers) else 3)
    if a.repro: sys.exit(0 if repro() else 1)
    if a.all: todas(a.workers)
