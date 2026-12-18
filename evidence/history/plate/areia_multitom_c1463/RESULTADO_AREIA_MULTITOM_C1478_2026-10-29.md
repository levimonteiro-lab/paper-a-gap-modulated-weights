# Grain density under multiple tones · 29 October 2026

Public scientific extract · Original record SHA-256 ⟨0d5a6a9056b2602a9c77dc3c1e9b24e84e1f82e45b73d2ce98df574783e605d5⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

The 26 October calculation took 39 minutes. Recalculation from the archived outputs gave identical decisions, **11110** against a forecast of **11111**. The fifth cell, with eight commensurate tones, differed from the forecast. The two eight-tone cases resembled each other. Both two-tone cases resembled the single-tone case. Bandwidth and peak density remain confounded with the number of tones.

## 0. Historical source checks
| ficheiro | sha16 | nota |
|---|---|---|
| `RASCUNHO_BANCADA_AREIA_MULTITOM_C1463.md` (previsões e critérios selados) | **7104e71fb4b0d08c** | = `sha_rascunho_pre_corrida.txt` (25/10 02:28Z); intocado |
| `bancada_areia_multitom.py` (runner) | **b678ddd4d4d6c625** | = a versão emendada do LEIA (25/10, «it is not working»); critérios e previsões intocados |
| `areia_multitom_log.txt` | b44d81be6e2b2a5c | `--smoke` 2026-10-25 08:23 (hora local; Python 3.10.12; a célula de fumo já existia → «saltada»); **`--all` 26/10 07:34:16 → 08:12:55 CDT, Python 3.12.10, NumPy 2.5.1, «FIM (rc 0)»**; mapas R regenerados nessa máquina (B4: área 0.0214 = `A_k0` do CHL-01) |
| `areia_out/cells/B1…B5.npz` / `.json` | 248fd651ff2fe90e / 5cbe7a82e4de3e93 · 705cdfb3907e1b8c / a70ea7294bf762e0 · 6136e95b53d1dc63 / 41f024a18ef7103b · 2c5387c9ec644816 / 9d216769ebcec386 · 519de55b7ca963b3 / 5896739923af9b5e | estado final (X, Y, VX, VY, on), ρ₁₆, série a cada 25 t, dt, wall |
| `areia_out/mapas/B1…B5.npz` | c6c0ab3366841807 · 97b12f8152282af1 · b9062cde6a312c43 · 9c94684890029803 · f3e15be4684ee016 | R (41×41), majorante, ⟨ḧ²⟩, ⟨h²⟩, área, crista |
| `areia_out/leitura_out.json` (a leitura da própria bancada) | 2aa1021a1719db77 | escrita no fim do `--all` |
| `leitura_principal_c1478/leitura_principal_c1478.py` · `.json` (esta leitura) | c82ff1dd224e8718 · 65c98337dafffbe8 | recomputação própria; não importa o runner nem o `run_chl01.py` |

Desenho conferido contra o rascunho §1, a partir dos ficheiros: B1 ω = λ₂ = 19.5961; B2 razão 2:1 exacta; B3 razão √2; B5 = 8 tons múltiplos inteiros de 15/7 (7, 11, 15, 19, 23, 27, 31, 35); amplitudes 1/√2 (B2, B3) e 1/√8 (B5); **B4 com w(k = 0) = 1/√8 em todos os oito tons, iguais aos de B5** (os pesos do alfabeto a k = 0 são iguais; Σw² = 1) — B4 e B5 só diferem nas frequências; n = 1000, 600 t, semente 9101, GMEAN 3 g em todas; dt = T_mín/480 em todas (B4 e B5 têm o mesmo dt, 1.745·10⁻⁴). Tempo de parede: B1 157 s, B2 583 s, B3 415 s, B4 2293 s, B5 2297 s — **38 min para B4/B5, não 4–5.5 h** (a estimativa do rascunho §3, feita com o custo da máquina antiga, era 6–8× pessimista). O `--selftest` (superfície e mapa R de B4 iguais ao bit aos do CHL-01) correu só no contentor a 25/10 (`selftest_c1463.log`, 5/5), separadamente da execução original; lá, a igualdade é a da área (0.0214).

## 1 — Recomputação própria (do estado final e dos mapas; implementação própria dos postos com empates, da densidade 8×8 e 16×16, da agregação 41×41 → 8×8 e do Gini)
| célula | S_R | S_acc | S_h | S_amp | Gini | f_rest | f_R | área R | f_R/área | crista | S_R a 300 t |
|---|---|---|---|---|---|---|---|---|---|---|---|
| B1 um tom | **+0.755** | **−0.837** | −0.822 | −0.822 | 0.728 | 0.542 | 0.419 | 0.0500 | 8.4 | 1.000 | +0.744 |
| B2 dois comensuráveis (2:1) | **+0.405** | **−0.657** | −0.659 | −0.733 | 0.579 | 0.313 | 0.048 | 0.0470 | 1.0 | 0.972 | +0.423 |
| B3 dois incomensuráveis (√2) | **+0.723** | **−0.756** | −0.830 | −0.803 | 0.535 | 0.266 | 0.028 | 0.0440 | 0.64 | 1.000 | +0.617 |
| B4 oito do alfabeto (réplica, semente nova) | **−0.317** | **+0.488** | +0.486 | +0.359 | 0.381 | 0.438 | 0.014 | 0.0214 | 0.65 | 0.955 | −0.392 |
| B5 oito em espaçamento igual (comensuráveis) | **−0.396** | **+0.364** | +0.374 | +0.321 | 0.436 | 0.396 | 0.031 | 0.0446 | 0.69 | 0.786 | −0.367 |

Os cinco S_R, S_acc, S_h, S_amp, Gini, f_rest e f_R são **iguais ao bit** aos do `leitura_out.json` da bancada e aos `cells/*.json`; o Spearman pelo `scipy.stats.spearmanr` dá os mesmos valores. ρ₁₆ recomputada = a gravada. (S_R = Spearman(ρ₈, R₈); S_acc com o majorante Σ|Z_i|ω_i²; S_h com ⟨ḧ²⟩; S_amp com ⟨h²⟩; f_rest = em contacto e |v| < 0.05; f_R = fracção de grãos dentro de R.)

## 2 — Previsões contra os critérios selados (rascunho §2; nenhum limiar retocado)
| # | critério selado | medido | resultado |
|---|---|---|---|
| A1 um tom | S_R ≥ +0.20 e S_acc ≤ −0.20 | +0.755; −0.837 | **1** |
| A2 dois comensuráveis | S_R ≥ +0.20 e S_acc ≤ −0.20 | +0.405; −0.657 | **1** |
| A3 dois incomensuráveis | S_R ≥ 0 e S_acc ≤ 0 | +0.723; −0.756 | **1** |
| A4 oito do alfabeto | S_R ≤ −0.20 e S_acc ≥ +0.20 | −0.317; +0.488 | **1** |
| A5 oito em espaçamento igual | S_R ≥ 0 e S_acc ≤ 0 (a alternativa que falsifica: S_R ≤ −0.20) | −0.396; +0.364 | **0** — caiu pela alternativa escrita no selo |
**Código documental 11110.** Aposta selada 11111 (a minha, C1463): **perdida na A5** (declarado). Nada se re-adjudica; «0» regista-se como resultado.

## 3 — Leitura (dentro das cercas da §4)
1. **O que a A5 decide.** O rascunho escreveu antes da corrida: «se cair, a areia lê o *número* de tons (e a fase 0 de «crista» não é a variável)». Caiu, e no sentido escrito: os oito tons comensuráveis (período comum 2.93, ≈ 12 períodos do tom mais lento, superfície estritamente periódica) dão S_R −0.40 e S_acc +0.36 — o mesmo sentido, e a mesma ordem de grandeza, dos oito do alfabeto (−0.32; +0.49), com as mesmas amplitudes. A «crista» de B5 (0.786: os picos ficam a 79 % do majorante, porque os tons são comensuráveis) é a mais baixa das cinco, e a areia não o lê: a variável que a fase 0 C1083 viu no majorante (independência racional dos ln p → picos na crista) **não é o que a areia lê a 3 g**.
2. **Com dois tons a comensurabilidade não vira nada.** B2 (2:1) e B3 (√2) ficam no sentido do tom único; o par incomensurável até se parece mais com o tom único (S_R +0.72, S_acc −0.76) do que o par comensurável (+0.41, −0.66). Um e dois tons: areia para as regiões calmas; oito tons: areia para onde a superfície acelera mais — o que muda é o número de tons (e com ele a largura de banda e a densidade de picos por unidade de tempo; ver §4).
3. **Documental, além dos critérios — a banda calma R só recebe areia com um tom.** f_R: B1 0.419 (8.4× a área de R, 0.050); B2 0.048 (= a área, 0.047: uniforme); B3 0.028, B4 0.014, B5 0.031 — abaixo do uniforme (0.64–0.69× a área). O S_R positivo de B2/B3 é um efeito de postos sobre os 64 blocos (os blocos que contêm pontos de R são mais densos do que os outros), não areia parada dentro de R. O critério selado é o S_R/S_acc e fica; isto é leitura.
4. **Como a areia se distribui.** B1 concentra (Gini 0.73, ainda a subir a 600 t) e pára (f_rest sobe monótona de 0.13 a 0.54: os grãos em contacto estão todos parados); B2/B3 Gini 0.58/0.53; B4/B5 ficam difusos (0.38/0.44) e **nunca param** — f_rest oscila entre 0.17 e 0.68 de amostra para amostra (≈ 40–44 % dos grãos em contacto em cada instante), a superfície de oito tons não os deixa assentar.
5. **Estável no tempo.** O sinal de S_R está fixo desde t = 50 em todas as células (B2 a 25 t: −0.14); a 300 t vs 600 t: B1 +0.74/+0.76, B2 +0.42/+0.41, B3 +0.62/+0.72, B4 −0.39/−0.32, B5 −0.37/−0.40. As cinco previsões leriam o mesmo a 300 t. Gini ainda sobe em B1 e B5 a 600 t; em B4 está em patamar desde ≈ 300 t.
6. **Nulo por permutação (20 000 baralhamentos dos 64 blocos, computação própria; `rng 20261029`).** sd do S nulo 0.126 (= 1/√63); p99 de |S| 0.32 (o rascunho citava 0.26–0.29, das permutações do CHL-01). B1 e B3 (S_R) e todos os S_acc: p < 10⁻³. B2 S_R +0.405 (p 0.0008) e B5 S_R −0.396 (p 0.0012): acima do p99. **B4 S_R −0.317 fica abaixo do p99 das permutações (p 0.011)**, embora o seu S_acc +0.488 seja claro (p 0.00015): a réplica do alfabeto com a semente nova saiu mais fraca em S_R do que as quatro sementes do CHL-01 (−0.37 … −0.42) — mesmo sinal, ≤ −0.20, uma semente só.
7. **Sensibilidade à agregação.** Com arestas exclusivas (um ponto da grelha 41×41 num só bloco, em vez de contar nos dois blocos quando está exactamente na aresta, como no CHL-01), os S mudam ≤ 0.05 (B3 S_R 0.72 → 0.67) e nenhum sinal nem critério muda.

## 4 — Cercas (o que esta bancada não diz)
- **Uma semente por célula** (9101): sem barra de erro entre sementes; o «sd ≈ 0.02» do rascunho é o da réplica do CHL-01 (4 sementes, só a 8 tons). n = 1000, 600 t, GMEAN 3 g; grãos rugosos da C1081 (μ 0.5, σ 0.2, e 0.5 — ingrediente declarado); placa livre Ritz N = 16; Spearman sobre 64 blocos.
- **«Número de tons» é o nome do rascunho; a bancada não o separa da largura de banda nem da densidade de picos.** B1–B3 vivem entre 19.6 e 39.2 rad (razão ≤ 2); B4 e B5 entre 15 e 75 (razão 5). Com três níveis (1, 2, 8) e a comensurabilidade testada só a 2 e a 8 tons, o que está medido é: dois tons de qualquer aritmética → sentido do tom único; oito tons de qualquer aritmética → sentido do alfabeto. Separar «número» de «banda» pede uma célula nova (p. ex. oito tons comensuráveis dentro de 19.6–39.2, ou quatro tons).
The design lacks the controls and independent seeds for a comparison across alphabet ensembles. CHL-01 remains blocked. The fifth criterion failed under its original cutoff.
