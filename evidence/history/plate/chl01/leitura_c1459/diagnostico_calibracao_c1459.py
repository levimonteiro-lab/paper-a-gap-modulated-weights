#!/usr/bin/env python3
"""Leitura da principal (C1459, «ler CHL-01»): diagnósticos sobre as 4 células de calibração (só leitura dos outputs selados; zero corridas).
Correlações da densidade 8×8 dos grãos com: mapa R (pico ≤ g), majorante da aceleração Σ|Z_i|ω_i², ⟨ḧ²⟩, ⟨h²⟩, distância ao bordo; Gini de referência uniforme."""
import sys, json, numpy as np
from pathlib import Path
HERE = Path(__file__).resolve().parent; D = HERE.parent; sys.path.insert(0, str(D))
import run_chl01 as R
out = {}
rng = np.random.default_rng(0); g0 = [R.gini(R.densidade(rng.uniform(-1, 1, 1000), rng.uniform(-1, 1, 1000))) for _ in range(200)]
out["gini_uniforme_1000_16x16"] = dict(media=float(np.mean(g0)), dp=float(np.std(g0)))
om = R.conjuntos()["A"]; sup, gb = R.superficie(om, 0.0, 3.0); Z = sup.Z
acc2 = (np.abs(Z) ** 2 * (om[:, None, None] ** 4)).sum(0) / 2; amp2 = (np.abs(Z) ** 2).sum(0) / 2; bound = (np.abs(Z) * om[:, None, None] ** 2).sum(0)
Rm = np.load(D / "chl01_out/mapas/A_k0.npz")["R"]; R8 = R.agrega8(Rm.astype(float)); acc8 = R.agrega8(acc2); amp8 = R.agrega8(amp2); b8 = R.agrega8(bound)
x = np.linspace(-1, 1, 41); XX, YY = np.meshgrid(x, x, indexing="ij"); e8 = R.agrega8(np.minimum(1 - np.abs(XX), 1 - np.abs(YY)))
out["superficie_A_k0_g3"] = dict(ganho_bruto=gb, majorante_mediana=float(np.median(bound)), majorante_min=float(bound.min()), majorante_max=float(bound.max()), area_R=float(Rm.mean()))
out["celulas"] = {}
for s in (9001, 9002, 9003, 9004):
    j = json.load(open(D / f"chl01_out/cells/CAL_A_k0_s{s}.json")); d = np.load(D / f"chl01_out/cells/CAL_A_k0_s{s}.npz", allow_pickle=True); rho8 = R.densidade8(d["X"], d["Y"])
    out["celulas"][str(s)] = dict(gini_t25=j["serie"][0]["gini"], gini_fim=j["gini"], f_rest_fim=j["f_rest"], f_R_fim=j["f_R"], f_rest_min=min(p["f_rest"] for p in j["serie"]), f_rest_max=max(p["f_rest"] for p in j["serie"]),
        spearman_R8=R.spearman(rho8, R8), spearman_majorante=R.spearman(rho8, b8), spearman_acc2=R.spearman(rho8, acc8), spearman_amp2=R.spearman(rho8, amp8), spearman_bordo=R.spearman(rho8, e8),
        frac_bordo_0125=float(np.mean(np.minimum(1 - np.abs(d["X"]), 1 - np.abs(d["Y"])) < 0.125)), rho8=rho8.tolist(), wall_s=j["wall"])
out["mapas_8x8"] = dict(R8=R8.tolist(), majorante=b8.tolist(), acc2=acc8.tolist())
json.dump(out, open(HERE / "diagnostico_calibracao_c1459.json", "w"), indent=1)
for s, c in out["celulas"].items(): print(s, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in c.items() if k not in ("rho8",)})
print("gini uniforme", out["gini_uniforme_1000_16x16"], "| superfície", out["superficie_A_k0_g3"])
