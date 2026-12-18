# L1c · Sieve profile up to √q_max · 17 October 2026 · outcome 1111

Public scientific extract · Original record SHA-256 ⟨7b759128ddfb34216c3a6bdd8a25b2029df3a66c31586173df7e1bdd4cb9aa05⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

**Freeze (2026-10-17 06:49:20, `python RODAR_L1C.py`):** `FREEZE_MANIFEST.json` 48eee096c6e2380b — PREREGISTRATION_L1C.md 1d72d77b96682209 (após a correção E1, mantendo a previsão, L_meta 43/61, P2 como conferência), `l1b_model.py` 8fe8e8f2bd51aac9 (crivo primo a primo; selftest das contagens 832/816/795/779/770), l1b_calibra.py, run_l1c.py, analyse_l1c.py, calibra/TABELA_SD.md 29c6034b262a0868 + 30 JSON. Selftests OK. Execução 431 s (6 células × 12–21 níveis). `OUTPUT_MANIFEST.json` 93c501d7214507fa, `OUTPUT_MANIFEST_2.json` d74e4a373d84b883, `l1c_out/analise_l1c.json` e6da76d43663a79f, `RODAR_L1C.log` d0fdb09fb1a7efa4. **check LIMPO.** Nenhum limiar tocado.

## 1. Predicados (classes seladas; z corrigido do viés calibrado)
| | predicado | resultado | classe |
|---|---|---|---|
| **P4** | gate: \|⟨D⟩_L\| ≤ sd_L em ≥ 25/30 | 26/30 (fora: os níveis quase exactos 73 a N 800 e 113 a N 1600, onde sd ≈ 0.003–0.005) | **1** |
| **P1** | fecho antes da primalidade, forma A: L_fecho ≤ 43 (N 800) / ≤ 61 (N 1600) | **6/6** — L_fecho = 43, 29, 29 (N 800); 43, 61, 61 (N 1600) | **1** |
| **P2** | tendência (conferência): declive do resto em ln L > 0, t ≥ 2 (29…53 / 29…79) | **6/6** — t +3.7 a +11.3 | **1** |
| **P3** | fecho, forma P: L_fecho ≤ L_meta | **6/6** — 29, 29, 29; 43, 43, 43 | **1** |

## 2. Números (forma A): resto(L) = ρ_primos − ρ_M0′(L) nos níveis calibrados, e z(L)
```
célula       resto 29 / 43 / 61 / (73|79) / (97) / (113)        z 29 / 43 / 61 / 73|79 / 97 / 113       L_fecho
N  800 δ0.02  −0.020 −0.000 +0.009 +0.008                       −2.13 −0.45 +0.55 +0.57                  43
N  800 δ0.05  −0.012 +0.002 +0.008 +0.006                       −1.59 −0.19 +0.34 +0.05                  29
N  800 δ0.1   −0.004 +0.005 +0.008 +0.006                       −0.71 −0.12 +0.50 +0.16                  29
N 1600 δ0.02  −0.030 −0.008 +0.001 +0.003 +0.002 +0.006         −3.64 −1.87 −0.67 −0.27 −0.57 +0.45      43
N 1600 δ0.05  −0.025 −0.009 −0.002 −0.001 −0.001 +0.005         −2.91 −2.08 −1.00 −0.80 −1.25 +0.49      61
N 1600 δ0.1   −0.024 −0.010 −0.005 −0.005 −0.006 +0.005         −2.83 −2.10 −1.45 −1.40 −1.87 +0.12      61
```
Perfil completo (todos os níveis primos) no log e em `analise_l1c.json`. Forma P: z(29) −2.4 a −0.4; z(43) −1.6 a +0.1; fecho em 29 (N 800) e 43 (N 1600).

## 3. Leitura (R13 (o), (s))
1. **O resto que o L1b deixava a L = 23 (−0.02 a −0.03 a N ≥ 800) é crivo de ordem média: fecha a L = 43 em todas as células de N 800 e em 4/6 das de N 1600, e a L = 61 nas restantes.** Entre 23 e 43 o resto cai a metade por cada passo de nível (N 1600 δ 0.02: −0.030 → −0.008 → +0.001). Não há «quase primalidade»: o índice não lê, a estas escalas, nada que um crivo até ≈ 43–61 não reproduza — com a densidade dos primos dada por bloco.
2. **A N 1600 a forma A fecha a 43 só a δ 0.02; a δ 0.05/0.1 fecha a 61** (z(43) −2.08 e −2.10, à beira). Os níveis 61–97 ficam dentro da régua mas **ligeiramente negativos** (−0.001 a −0.006; z −0.3 a −1.9) e o resto só passa a positivo no último nível (113, quase exacto). É compatível com um resto residual de ≈ −0.005 a N 1600, abaixo da régua (sd 0.003–0.005) — documental; a letra não o decide.
3. **P2 confirma a tendência** (t 3.7 a 11.3), como conferência: o resto tende a 0 com L. **P3:** a forma P fecha ainda mais cedo (29 a N 800).
4. **A estrutura nível a nível do L1b mantém-se:** entre 29 e 47 o resto oscila (ex.: N 800 δ 0.02: −0.020, −0.013, −0.016, −0.012, −0.000, −0.000) — fixar cada primo novo como elemento e excluir os seus múltiplos move ρ_M0′ para cima e para baixo; só a tendência é monótona (R13 (s)).
5. The two forecasts ?1?1 anticipated P2 and P4. P1 and P3 also passed.
6. Under density matching by dyadic block and the stated conditioning on semiprime residues, the sieve up to 43 at N = 800 and 61 at N = 1,600 brought the residual within the calibrated resolution. This accounts for the discrepancy observed at level 23 under the recorded model.

## 4. O que não prova
Nada sobre «primos especiais», zeros, RH, GUE; nada fora das 6 células e da lei do A / forma P; o modelo tem as contagens dos primos (dados); «fecho dentro da régua» a N 1600 deixa espaço para um resto ≈ −0.005 abaixo da dispersão de 60 mundos (documental).

## 5. Ficheiros
`03.Spectral_Number_Theory/l1c_perfil_sqrt_c1341/`: manifestos e log acima; `l1c_out/primos_<N>_<δ>.json` (6) e `analise_l1c.json`; `calibra/` (30 JSON + TABELA_SD.md; `smoke_overflow_primorial/` com as seis calibrações anteriores à E1, fora do freeze).
