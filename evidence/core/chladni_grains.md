# CHL-01 · Grain calibration and the failed map gate · 25 October 2026

Public scientific extract · Original record SHA-256 ⟨d7cf40b71c06f5d6426aa508e5c4b115246861074feba7f704a7245937e68452⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

**Veredicto:** a letra **não adjudicou** — o gate de calibração **V-MAPA falhou** pela regra escrita antes (pré-registo §3), as 60 células **não correram** (o lançador parou com código 3, como desenhado) e o código 57.10 fica **sem dígitos** (documental). **O que a calibração mediu é um resultado em si:** sob os 8 tons do alfabeto a 3 g, a areia **não pára onde o mapa aritmético R diz** (pico da aceleração ≤ g); concentra-se (Gini 0.42–0.44 contra 0.28 uniforme) num padrão **anti-correlacionado com R** (Spearman −0.37 … −0.42 nas 4 células) e **correlacionado positivamente com a aceleração** da superfície (majorante Σ|Z_i|ω_i²: +0.54 … +0.59; ⟨ḧ²⟩: +0.53 … +0.59). O leitor «mapa R» da fase 0 (C1083) **não é o leitor físico** do controlador com grãos.

## 0 — Cadeia de custódia
- Pré-registo congelado `PREREGISTRATION_CHL01.md` **60dfc376012b18b3** (= rascunho 1, C1457); **«freeze»** = `RODAR_CHL01.py` executado (Windows, 4 processos), **2026-10-22 11:28:14** (hora da máquina), `FREEZE_MANIFEST.json` **9a2f1359b99b89bf** (run dd23680e23bb70d6; analyse 83fe795278b73778; chladni_core 122e553659c9991c; fase0_controlador 431e90aeb140403c; fase0_R 5d61f515e8754220; RODAR bd5cf30e0d2509c2; hashlock 2e326bba8c5739c8). Um lançamento anterior (10:37:55) abortou no selftest do analisador (pasta temporária com «?», ilegal em Windows): manifesto em `smoke_abortado_c1457_20261022/`, nada correu além dos selftests.
- Selftests 9/9 (runner) e 4/4 (analisador) na execução original; **mapas R** 13 conjuntos × 2 k (50 000 instantes; 7 min a 4 processos) → `OUTPUT_MANIFEST.json` **bb91ad47768d0e32** (27 ficheiros); **calibração** 4 células (A, k = 0, sementes 9001–9004, 1200 t, n = 1000; 14 510–14 637 s cada, em paralelo) → `calibracao.json` 2a7fba39a46a2203, `cells/CAL_*.{npz,json}` — selados nesta leitura pela principal (`hashlock.py outputs`, 2026-10-25 01:4x UTC) em `OUTPUT_MANIFEST_2.json` **dc5834a8e147d1fd** (36 ficheiros); **check LIMPO**. Log `RODAR_CHL01.log` (4a7c44052c445459 à hora desta leitura).
- Leitura: `leitura_c1459/diagnostico_calibracao_c1459.py` (e627010848c92e2f) e `.json` (a1d22369c5b2e7ae) — só leitura dos outputs selados; nenhuma corrida nova; nenhum limiar tocado.

## 1 — Gates e regra (pré-registo §3)
| | regra | medido | |
|---|---|---|---|
| t_máx | primeiro t ≥ 200 com S suavizado ≥ 0.9·S(1200); se S(1200) < 0 em ≥ 3 células → 1200 | S(1200) < 0 nas **4** células → t_máx = 1200 (regra de fecho) | — |
| **V-MAPA** | mediana de S(1200) = Spearman(ρ₈, R₈) acima do p99 de 1000 permutações do R₈ (medido na própria calibração) | **S = −0.421 / −0.401 / −0.420 / −0.369 (mediana −0.410)** vs **p99 = +0.289 / +0.269 / +0.258 / +0.284** | **FALHA → documental; as 60 células não correm** |
| V-REPRO | (não chegou a correr: fica depois do gate) | — | — |
A série S(t) desce de −0.09 (t = 25) para ≈ −0.40 a t ≈ 300 e fica aí até 1200: a anti-correlação instala-se cedo e é estável — não é falta de tempo.

## 2 — O que a calibração mediu (A, k = 0, GMEAN 3 g; mapa R com área 2.14 % da placa; majorante mediano 2.7 g, mín 0.77, máx 13.8)
| semente | Gini t = 25 → 1200 | f_rest fim (mín–máx na série) | f_R fim | Spearman(ρ₈, R₈) | (ρ₈, majorante) | (ρ₈, ⟨ḧ²⟩) | (ρ₈, ⟨h²⟩) | (ρ₈, dist. bordo) | grãos a < 0.125 do bordo |
|---|---|---|---|---|---|---|---|---|---|
| 9001 | 0.304 → **0.440** | 0.239 (0.19–0.52) | 0.020 | **−0.421** | **+0.581** | +0.578 | +0.320 | −0.30 | 0.29 |
| 9002 | 0.278 → 0.439 | 0.209 | 0.014 | −0.401 | +0.588 | +0.593 | +0.409 | −0.09 | 0.28 |
| 9003 | 0.280 → 0.438 | 0.214 (0.15–0.69) | 0.010 | −0.420 | +0.539 | +0.537 | +0.417 | +0.05 | 0.26 |
| 9004 | 0.279 → 0.422 | 0.221 (0.15–0.68) | 0.019 | −0.369 | +0.553 | +0.534 | +0.342 | −0.10 | 0.26 |
Gini de 1000 grãos uniformes em 16×16: 0.280 ± 0.012 (200 sorteios) — a areia **concentra-se** (0.42–0.44), mas não onde R diz: a fracção dentro de R (1–2 %) fica **abaixo da área de R** (2.1 %). A fracção em repouso **oscila entre 0.15 e 0.69 ao longo da corrida** (os 8 tons incomensuráveis batem: há fases «quietas» em que metade da areia pára e fases «altas» em que quase tudo salta) — a areia nunca assenta num mapa fixo. O excesso junto ao bordo é pequeno (0.26–0.29 contra 0.23 uniforme): as paredes reflectoras não explicam a figura.

## 3 — Leitura
1. **A fase 0 (C1083) prevê onde a areia *pode* parar (pico ≤ g); a física mostra que ela *não* vai para lá.** Com 8 tons a 3 g a região R é 2 % da placa e a areia passa a maior parte do tempo a saltar; o padrão que fica é o de uma areia **transportada**, que se acumula onde a superfície mais acelera (correlação +0.55 com o majorante e com ⟨ḧ²⟩) — o sentido oposto ao da bancada de um modo só (C1081: areia rugosa a Γ 3 vai à banda nodal |φ| ≤ 1/Γ). Não escrevo aqui o mecanismo (seria pós-hoc); o que está medido é que o **leitor do controlador** não pode ser o mapa R aritmético. Candidatos a leitor físico, a testar em bancada: o próprio padrão da areia (densidade 16×16) como receptor, e a sua relação com o majorante/⟨ḧ²⟩ (as duas correlações +0.55 são a pista).
2. **Para o trio (controlador + k + alfabeto):** nada se decide sobre o alfabeto (as 60 células não correram, por regra); a pergunta P1 («o alfabeto endereça a areia melhor do que «só a rede»?») continua aberta e **só pode ser posta com um leitor físico** — a fase 0 aritmética (alfabeto ≈ Cramér na crista; grelhas inteiras com mais área R) fica como aritmética, não como previsão do que a areia faz. A aposta por defeito do alfabeto (0) não muda.
3. **O que o desenho fez bem:** o gate medido na calibração (permutações) poupou ≈ 80–160 h de máquina a uma letra cuja premissa (a areia lê R) era falsa; o custo real da calibração foi 4 × 4 h na configuração original.
4. **Erro de desenho meu, declarado:** o pré-registo assentou numa extrapolação da bancada de um modo só (areia → banda nodal) para 8 tons, sem um piloto físico ao ganho da letra que medisse *onde* a areia vai — o piloto C1452 (a 1.5 g, e 60 t a 3 g) só tinha mostrado que ela anda, não para onde. A lição R13 é a de sempre: o leitor mede-se antes de se pré-registar a letra.

## 4. Scope and proposed diagnostics
The failed map test stopped the comparison before the 60 planned cells. Grain density was negatively correlated with the proposed map R and positively correlated with acceleration. These observations leave the physical mechanism unresolved.
The proposed follow-up compared a single tone, two commensurate tones, two incommensurate tones and eight tones, using R, an upper bound and mean squared acceleration and displacement. The original cost estimate was four surfaces, one seed and duration 600 each, approximately four runs of two hours.
The control ensembles were never run. These data do not settle the role of the frequency alphabet or establish a transport mechanism.

## 5. Original record identifiers
`chl01/`: `PREREGISTRATION_CHL01.md`, `FREEZE_MANIFEST.json`, `OUTPUT_MANIFEST.json`, `OUTPUT_MANIFEST_2.json`, `chl01_out/{mapas,cells,calibracao.json}`, `leitura_c1459/` (diagnóstico), `smoke_abortado_c1457_20261022/`, `LEIA_CHL01.md`, este RESULT; `../RODAR_CHL01.log`.
