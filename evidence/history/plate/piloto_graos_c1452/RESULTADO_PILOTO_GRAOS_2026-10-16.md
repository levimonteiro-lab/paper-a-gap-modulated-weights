# Chladni controller · Particle pilot · 16 October 2026

Public scientific extract · Original record SHA-256 ⟨365d1a81ba49afd415a351e629f1e6d7c3d54a733228537765136242e21ff878⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

**Previsões:** `RASCUNHO_PILOTO_GRAOS_2026-10-16.md` sha16 **3f6e3c674f50752d**, selado 16:20:35 UTC antes de correr (`sha_rascunho_pre_corrida.txt`). **Código:** `piloto_graos.py` (8c096552d05cb7e2; superfície multi-tom da fase 0 C1083 + areia rugosa da bancada C1081; o contentor de hoje não tem `scipy` — *shim* do `eigh` generalizado por Cholesky, que reproduz os λ do Ritz da bancada ao 4.º decimal: 13.4682 / 19.5961 / 24.2702 / 34.8009 ×2). **Corridas (contentor, em fatias de ≈ 140 s com estado em `estado_k*.npz`):** k = 0 → `piloto_k0_out.json` df5a627b4556de44 (617 s de parede); k = −1 → `piloto_k-1_out.json` 56083a82642c5976 (797 s). **Pós-hoc documental, fora das previsões:** ganho GMEAN = 3 (k = 0, 60 t) → `piloto_k0_g3_out.json` b94ff95ebcc6b566 (297 s). `bg_km1_log.txt`: arranque em segundo plano morto ao fim da chamada; sem valor.

**Código pela letra: Q1 0 · Q2 1 · Q3 0 · Q4 1 → `0101` (aposta 1111).** Os dois «1» são **vazios** (§2): a areia não se mexeu o suficiente para que f_R «crescer» e «k move a areia» signifiquem alguma coisa. O que o piloto mediu de útil está no §3: **o regime** (ao ganho da fase 0 a areia não anda; ao dobro do ganho a banda de repouso é 2 % da placa e a triagem demora ≫ 60 t) e **o custo** (4.3–5.8 µs por grão-passo; a letra como esboçada = 250–330 h de um núcleo).

## 1 — Medido (n = 200 grãos, t_máx = 120, semente 2026)
| | k = 0 | k = −1 |
|---|---|---|
| área de R (fase 0, pico ≤ g) | 0.301 | 0.322 |
| f_R(t): 10 → 120 t | 0.285 → 0.315 (0.285, 0.290, 0.290, 0.300, 0.305 ×4, 0.310, 0.315, 0.315) | 0.305 → 0.310 (oscila ± 0.005) |
| f_rest final (contacto e |v_xy| < 0.05) | **0.92** | **0.79** |
| Spearman(densidade 8×8, área de R 8×8) | **−0.25** | **−0.08** |
| ganho bruto (fase 0) | 4.91 | — |
| parede / grão-passo | 617 s / 4.49 µs | 797 s / 5.80 µs |
Entre k = 0 e k = −1: correlação dos mapas de densidade 8×8 = **0.48** (Spearman 0.49); Jaccard das células com ≥ 2 grãos = **0.825**. (Para comparação, os próprios mapas R a 8×8: Jaccard(R₀ > 0.5, R₋₁ > 0.5) = 0.76, correlação 0.96.)

| # | previsão | critério | medido | |
|---|---|---|---|---|
| **Q1** a areia pára onde R diz | f_R(120) ≥ 0.55 nos dois k | **0.315 / 0.310 = a área de R** (a areia ficou onde caiu) | **0** |
| **Q2** a areia pára e f_R cresce | f_rest ≥ 0.5; f_R não decresce (recuo ≤ 0.05) | f_rest 0.92 / 0.79; f_R +0.03 / +0.005 | **1** (vazio: o «crescimento» é 1–6 grãos) |
| **Q3** a densidade segue R | Spearman ≥ 0.5 | −0.25 / −0.08 | **0** |
| **Q4** k move a areia | correlação ≤ 0.9 e Jaccard ≤ 0.9 | 0.48 / 0.825 | **1** (vazio: a areia não andou — a diferença entre k é a diferença entre duas partidas quase uniformes; o Jaccard 0.825 ≈ o das partidas) |

## 2 — Pós-hoc documental: ganho a dobrar (GMEAN = 3 g; k = 0; 60 t; R recalculado pela fase 0 com 20 000 instantes)
Área de R = **0.023** (a banda de repouso encolhe de 30 % para 2 % da placa). f_rest 0.39 → 0.36 (≈ 64 % a saltar — a areia **anda**, ao contrário do caso 1.5 g); f_R 0.015 → 0.010 (≤ a área, sem triagem em 60 t; a bancada C1081 num modo só precisou de 600–800 t a Γ 3 para pôr 86–95 % na banda). Spearman(dens, R) 0.08. Custo 4.31 µs/grão-passo.

## 3 — Leitura
1. **Regime, não ruído.** Ao ganho da fase 0 (média do majorante da aceleração = 1.5 g) a maior parte da placa está entre 1 e 2 g de pico: a areia descola pouco e o atrito (μ 0.5) segura-a onde cai — 79–92 % em repouso no fim, **no sítio da partida**. A própria bancada C1081 já o dizia (Γ 1.5: factor de concentração ×0.9, «ainda a saltar»; a triagem começa a Γ ≈ 2–3) e eu não levei esse número para o desenho do piloto — **erro de desenho, declarado** (o terceiro do dia da mesma família: um parâmetro escolhido sem usar a distribuição que já estava medida).
2. **Ao ganho onde a areia anda (3 g), a banda de repouso do controlador multi-tom é 2 % da placa** — a figura seria muito mais fina do que a de um modo só (onde a banda |φ| ≤ 1/Γ é 55–64 % da área a Γ 3), e a triagem para lá demora ≫ 60 t (≥ 600 t pela bancada). O controlador «com grãos» é portanto **lento e caro**: cada corrida de uma semente a 600 t custa ≈ 1–1.5 h de contentor (ou ≈ 20–30 min no segundo ambiente com um núcleo), e **a letra como esboçada (4 braços × 10 sementes × 3 k × 1500 grãos × 200 t) custaria 250–330 h de um núcleo**.
3. The pilot suggested a sorting time of hundreds of time units near 3 g. The proposed longer diagnostic used one seed, k = 0, GMEAN = 3, duration 600 and 200 grains, with an estimated cost of 20–40 minutes. The later [CHL-01 calibration](../chl01/RESULT_CHL01_DOCUMENTAL_2026-10-25.md) failed the map criterion. The pilot therefore cannot be read as validation of the proposed map.

## 4 — Ficheiros
`bancada_toy/chladni/controlador/piloto_graos_c1452/`: `RASCUNHO_PILOTO_GRAOS_2026-10-16.md` (3f6e3c674f50752d), `sha_rascunho_pre_corrida.txt`, `piloto_graos.py` (8c096552d05cb7e2), `piloto_k0_out.json`, `piloto_k-1_out.json`, `piloto_k0_g3_out.json` (pós-hoc), `estado_k0.npz` / `estado_k-1.npz` / `estado_k0_g3.npz` (estados finais das fatias), `bg_km1_log.txt` (sem valor), este RESULTADO. Nada da C1081/C1083 foi alterado.
