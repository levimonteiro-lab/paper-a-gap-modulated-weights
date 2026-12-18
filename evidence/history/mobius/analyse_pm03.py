#!/usr/bin/env python3
"""
EXP-PM-03 — adjudicacao.  §3-§5 do `PREREGISTRATION_PM03_ALPHA_K.md`.  Escrito ANTES do runner.

    python3 analyse_pm03.py --selftest
    python3 analyse_pm03.py               # UMA vez sobre pm03_out/

Toda a estatistica vive aqui (o runner so calcula campos).  Gates primeiro.
P1: em ambas as escalas p_max < 0.01 e R_max >= 0.05 (celulas alpha != 1).
P2 (so se P1): na celula vencedora, argmin_k med C(zeros) in [-0.60, -0.25] e C(-0.5) < C(0) com IC 95 % disjuntos.
Escada 38.xy.
"""
from __future__ import annotations

import argparse, csv, json, sys, tempfile
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "pm03_out"
SCALES = [(500, 100), (1229, 200)]
A_ADJ = [0.25, 0.5, 0.75, 1.5, 2.0, 4.0]
A_ALL = [0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 4.0]
K_GRID = np.round(np.arange(-1.00, 0.5001, 0.05), 3)
N_SEEDS = 20
THRESH_R, THRESH_P = 0.05, 0.01
PLATEAU = (-0.60, -0.25)
K_DESIGN, K_ZERO = -0.5, 0.0
REPRO_PM01 = {-0.5: 0.791194, 0.0: 0.784166}      # pm01_ksweep.csv, (500,100), S1, alpha = 1
GAMMA1 = 14.134725141734695
N_PERM = 2000
N_BOOT = 2000
SEED_STAT = 20260918


def carregar(out: Path):
    meta = json.load(open(out / "meta.json")) if (out / "meta.json").exists() else {}
    dados = {}
    for n_p, n_z in SCALES:
        f = out / f"pm03_fields_{n_p}_{n_z}.npz"
        if f.exists():
            z = np.load(f, allow_pickle=False)
            dados[(n_p, n_z)] = {k: z[k] for k in z.files}
    return meta, dados


def gates(meta, dados):
    f = []
    if not meta.get("completo", False) or meta.get("smoke", False):
        f.append("V4: completo=false ou smoke=true — NAO adjudica")
    if abs(float(meta.get("gamma1", 0.0)) - GAMMA1) > 1e-12:
        f.append(f"V0: gamma_1 = {meta.get('gamma1')} != {GAMMA1}")
    if float(meta.get("identity_err", 1.0)) >= 1e-10:
        f.append(f"V2: identidade T_p(w=1)+T_mu-T_comp = {meta.get('identity_err')} >= 1e-10")
    if float(meta.get("sign_diff", 0.0)) <= 1e-3:
        f.append(f"V-SIGN: |med C(mu) - med C(|mu|)| = {meta.get('sign_diff')} <= 1e-3 (metrica invariante ao sinal)")
    for sc in SCALES:
        if sc not in dados:
            f.append(f"V4: escala {sc} em falta"); continue
        d = dados[sc]; C = d["C"]; al = d["alpha"]; kk = d["k"]; lab = d["label"]
        if C.shape[0] != len(A_ALL) * len(K_GRID) or set(np.round(al, 6)) != set(A_ALL) or len(set(np.round(kk, 3))) != len(K_GRID):
            f.append(f"V4: grelha {sc} incompleta ({C.shape[0]} celulas)")
        if not np.all(np.isfinite(C)):
            f.append(f"V4: NaN/inf em {sc}")
        nz = int(np.sum(lab == "zeros")); nr = int(np.sum(lab == "rand_dens"))
        if nz != sc[1] or nr != N_SEEDS * sc[1]:
            f.append(f"V4: pontos {sc}: zeros {nz} (exigido {sc[1]}), rand_dens {nr} (exigido {N_SEEDS * sc[1]})")
        if np.max(np.abs(d["S1"] - float(d["S1_REF"]))) > 1e-9:
            f.append(f"V1: S1 != S1_REF em {sc} (max desvio {np.max(np.abs(d['S1'] - float(d['S1_REF']))):.2e})")
        if np.any(np.diff(d["t"][lab == "zeros"]) <= 0):
            f.append(f"V0: zeros nao ordinais/crescentes em {sc}")
        if sc == (500, 100):
            for k0, v in REPRO_PM01.items():
                i = np.flatnonzero((np.abs(al - 1.0) < 1e-9) & (np.abs(kk - k0) < 1e-9))
                if i.size != 1:
                    f.append(f"V3: celula alpha=1, k={k0} em falta"); continue
                m = float(np.median(C[i[0]][lab == "zeros"]))
                if abs(m - v) > 1e-5:
                    f.append(f"V3: reproducao PM-01 falha: med C(zeros; alpha=1, k={k0}) = {m:.6f} != {v}")
    return f


def estatistica(d, rng, n_perm=N_PERM, n_boot=N_BOOT):
    C, al, kk, lab = d["C"], d["alpha"], d["k"], d["label"]
    iz = np.flatnonzero(lab == "zeros"); ir = np.flatnonzero(lab == "rand_dens")
    adj = np.flatnonzero(np.array([any(abs(a - x) < 1e-9 for x in A_ADJ) for a in al]))
    pool = np.concatenate([iz, ir]); nz = iz.size
    Cp = C[:, pool]                                   # (cells, pool)
    med_z = np.median(C[:, iz], axis=1); med_r = np.median(C[:, ir], axis=1)
    R = 1.0 - med_z / med_r
    R_obs_max = float(np.max(R[adj])); win = int(adj[np.argmax(R[adj])])
    cnt_max = 0; cnt_cell = np.zeros(C.shape[0], dtype=int)
    for _ in range(n_perm):
        pr = rng.permutation(Cp.shape[1])
        mz = np.median(Cp[:, pr[:nz]], axis=1); mr = np.median(Cp[:, pr[nz:]], axis=1)
        Rp = 1.0 - mz / mr
        if np.max(Rp[adj]) >= R_obs_max - 1e-15:
            cnt_max += 1
        cnt_cell += (np.abs(Rp) >= np.abs(R) - 1e-15)
    p_max = (cnt_max + 1) / (n_perm + 1); p_cell = (cnt_cell + 1) / (n_perm + 1)

    def boot(i):
        x = C[i][iz]; idx = rng.integers(0, x.size, size=(n_boot, x.size)); m = np.median(x[idx], axis=1)
        return float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))
    a_star = float(al[win])
    curva = {float(kk[i]): float(med_z[i]) for i in np.flatnonzero(np.abs(al - a_star) < 1e-9)}
    ks = sorted(curva); k_min = float(ks[int(np.argmin([curva[k] for k in ks]))])
    i_d = int(np.flatnonzero((np.abs(al - a_star) < 1e-9) & (np.abs(kk - K_DESIGN) < 1e-9))[0])
    i_0 = int(np.flatnonzero((np.abs(al - a_star) < 1e-9) & (np.abs(kk - K_ZERO) < 1e-9))[0])
    ci_d, ci_0 = boot(i_d), boot(i_0)
    p2 = (PLATEAU[0] <= k_min <= PLATEAU[1]) and (med_z[i_d] < med_z[i_0]) and (ci_d[1] < ci_0[0])
    por_alpha = {str(a): float(np.max(R[np.abs(al - a) < 1e-9])) for a in A_ALL}
    return dict(R=R, med_z=med_z, med_r=med_r, p_cell=p_cell, p_max=float(p_max), R_max=R_obs_max, win=win,
                alpha_star=a_star, k_star=float(kk[win]), k_min=k_min, C_design=float(med_z[i_d]), C_zero=float(med_z[i_0]),
                ci_design=ci_d, ci_zero=ci_0, P2_escala=bool(p2), R_max_por_alpha=por_alpha)


def adjudicar(out: Path, quiet=False, n_perm=N_PERM, n_boot=N_BOOT):
    meta, dados = carregar(out)
    falhas = gates(meta, dados)
    res = {"exp": "EXP-PM-03", "gates_falhas": falhas}
    if falhas:
        res["desfecho"] = "invalido"
        if not quiet:
            print("  INVALIDO:"); [print("   -", x) for x in falhas]
        return res, None
    rng = np.random.default_rng(SEED_STAT)
    S = {sc: estatistica(dados[sc], rng, n_perm, n_boot) for sc in SCALES}
    P1 = all(S[sc]["p_max"] < THRESH_P and S[sc]["R_max"] >= THRESH_R for sc in SCALES)
    P2 = all(S[sc]["P2_escala"] for sc in SCALES) if P1 else None
    res["desfecho"] = f"38.{int(P1)}{int(bool(P2))}"
    res["P1"] = P1; res["P2"] = P2 if P1 else "nao adjudicado (¬P1)"
    res["escalas"] = {f"{sc[0]}x{sc[1]}": {k: v for k, v in S[sc].items() if k not in ("R", "med_z", "med_r", "p_cell")} for sc in SCALES}
    if not quiet:
        for sc in SCALES:
            s = S[sc]
            print(f"  [{sc}] R_max {s['R_max']:+.4f} em (alpha {s['alpha_star']}, k {s['k_star']:+.2f})  p_max {s['p_max']:.4g} | "
                  f"argmin_k {s['k_min']:+.2f}  C(-0.5) {s['C_design']:.4f} {s['ci_design']}  C(0) {s['C_zero']:.4f} {s['ci_zero']}  P2_escala {s['P2_escala']}")
        print(f"  P1 {P1}   P2 {res['P2']}   DESFECHO {res['desfecho']}")
    return res, S


def escrever_csv(out: Path, dados, S):
    with open(out / "pm03_cells.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["N_p", "N_z", "alpha", "k", "adjudica", "med_C_zeros", "med_C_rand_dens", "R", "p_cell"])
        for sc in SCALES:
            d, s = dados[sc], S[sc]
            for i in range(d["C"].shape[0]):
                w.writerow([sc[0], sc[1], float(d["alpha"][i]), float(d["k"][i]), int(any(abs(d["alpha"][i] - x) < 1e-9 for x in A_ADJ)),
                            f"{s['med_z'][i]:.6f}", f"{s['med_r'][i]:.6f}", f"{s['R'][i]:+.5f}", f"{s['p_cell'][i]:.4g}"])


# ------------------------------------------------------------------ selftest
def _sintetico(out: Path, efeito: dict | None, k_min=-0.5, s1_bad=False, repro_bad=False, completo=True):
    """efeito = {alpha: R} nas celulas adjudicadas; curva em k com minimo em k_min (largura gaussiana)."""
    rng = np.random.default_rng(1)
    for n_p, n_z in SCALES:
        labs, ts = [], []
        z = np.sort(GAMMA1 + np.cumsum(rng.uniform(1.0, 3.0, size=n_z))); z[0] = GAMMA1
        labs += ["zeros"] * n_z; ts += list(z)
        for tag in ("rand_dens", "zeros_shuffled", "gue", "rand_unif"):
            for s in range(N_SEEDS):
                labs += [tag] * n_z; ts += list(np.sort(rng.uniform(z[0], z[-1], size=n_z)))
        lab = np.array(labs); t = np.array(ts)
        cells = [(a, float(k)) for a in A_ALL for k in K_GRID]
        C = np.empty((len(cells), lab.size)); al = np.array([c[0] for c in cells]); kk = np.array([c[1] for c in cells])
        for i, (a, k) in enumerate(cells):
            base = rng.uniform(0.6, 1.0, size=lab.size)
            if abs(a - 1.0) < 1e-9 and abs(k - K_DESIGN) < 1e-9:
                base[lab == "zeros"] = REPRO_PM01[-0.5] + (1e-6 if repro_bad is False else 1e-3)
            elif abs(a - 1.0) < 1e-9 and abs(k - 0.0) < 1e-9:
                base[lab == "zeros"] = REPRO_PM01[0.0]
            elif efeito and a in efeito:
                fac = 1.0 - efeito[a] * np.exp(-((k - k_min) / 0.15) ** 2)
                base[lab == "zeros"] *= fac
            C[i] = base
        S1 = np.full(len(cells), 9.809115) + (1e-6 if s1_bad else 0.0)
        np.savez(out / f"pm03_fields_{n_p}_{n_z}.npz", C=C, alpha=al, k=kk, label=lab, t=t, S1=S1, S1_REF=9.809115)
    (out / "meta.json").write_text(json.dumps(dict(gamma1=GAMMA1, identity_err=1e-15, sign_diff=0.2, completo=completo, smoke=False)))


def selftest() -> int:
    ok = True
    casos = [("38.11 (alpha 0.5, R 0.15, min em -0.5)", dict(efeito={0.5: 0.15}, k_min=-0.5), "38.11"),
             ("38.10 (alpha 2.0, R 0.15, min em +0.2)", dict(efeito={2.0: 0.15}, k_min=0.2), "38.10"),
             ("38.00 (sem efeito)", dict(efeito=None), "38.00"),
             ("38.00 (efeito so' em alpha = 1: nao adjudica)", dict(efeito={1.0: 0.3}), "38.00"),
             ("38.00 (R 0.03 < 0.05)", dict(efeito={0.5: 0.03}), "38.00"),
             ("V1 S1 != S1_REF", dict(efeito=None, s1_bad=True), "invalido"),
             ("V3 reproducao PM-01 falha", dict(efeito=None, repro_bad=True), "invalido"),
             ("V4 completo=false", dict(efeito=None, completo=False), "invalido")]
    for nome, kw, esp in casos:
        with tempfile.TemporaryDirectory() as td:
            out = Path(td); _sintetico(out, **kw)
            r, _ = adjudicar(out, quiet=True, n_perm=200, n_boot=200)
            c = r["desfecho"] == esp; ok &= c
            print(("  ok   " if c else "  FALHA") + f" {nome}: esperado {esp}, obtido {r['desfecho']}" + ("" if c else f"  {r.get('gates_falhas')}"))
    print("\n  SELFTEST", "OK" if ok else "FALHOU")
    return 0 if ok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    res, S = adjudicar(OUT)
    if S is not None:
        _, dados = carregar(OUT); escrever_csv(OUT, dados, S)
    (OUT / "adjudicacao.json").write_text(json.dumps(res, indent=2, default=str))
    print(f"\n  escrito {OUT/'adjudicacao.json'}")
