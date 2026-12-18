# Chladni controller · Preliminary comparison · 5 October 2026

Public scientific extract · Original record SHA-256 ⟨b4a13c096ef1514c7be2ce4b4e6f16bc7399ba004343be02b2c3c0bc405d0050⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

**Estatuto:** aritmética e resposta linear. Documental: não há grãos nem letra.

**Ficheiros em `bancada_toy/chladni/controlador/`:**
- `fase0_controlador.py`, `chladni_core.py` (cópia da C1081);
- `fase0_controlador_out.json`, `fase0_R.npz`, `fase0_log.txt`;
- `fig_fase0_R.png`.

**Previsões:**
- Estão em `RASCUNHO_CONTROLADOR_CHLADNI_2026-10-05.md`.
- O sha 6e56c742cfc73acc foi registado **antes** da corrida (`sha_rascunho_pre_corrida.txt`).
- A corrida demorou 1259 s, no contentor.

## Resultado das previsões

| previsão | resultado | medido |
|---|---|---|
| P1 — o k desloca o mapa da areia (Jaccard de R(0) e R(−1) ≤ 0.9 em todos os braços) | **NÃO, por pouco** | 14 de 15 abaixo de 0.9, num intervalo de 0.62 a 0.88; uma semente de Cramér ficou em 0.901. O alfabeto deu 0.82, a régua de Golomb 0.79 e o espaçamento igual 0.68. |
| P2 — o alfabeto fica dentro da banda 10–90 % de Cramér (crista e área) | **2 em 3 valores de k** | A k = 0, a crista do alfabeto é 0.955, contra a banda de Cramér [0.911, 0.949], ou seja, ligeiramente acima. A k = −0.5 e a k = −1 fica dentro. |
| P3a — as fases de Schroeder baixam a crista em grelha inteira | **NÃO** | A diferença é de ±0.01, com sinal misto. A resposta da placa acrescenta uma fase θ_i(x) que muda com a posição, e uma fase de forçamento fixa não consegue achatar o pico em todos os pontos. |
| P3b — em conjuntos incomensuráveis, a crista a 5000 t é ≥ 0.6 | **SIM** | De 0.875 a 0.973 |

## O que a fase 0 encontrou
1. **As grelhas inteiras dão mais área de areia do que os conjuntos incomensuráveis, mesmo sem desenhar fases.**
   - A crista média é 0.79–0.84 no espaçamento igual e 0.84–0.91 na régua de Golomb. No alfabeto e em Cramér é 0.93–0.97.
   - A área onde a areia pode parar sobe em conformidade: 0.42–0.45 no espaçamento igual e 0.34–0.36 na régua de Golomb, contra 0.30–0.32 no alfabeto e 0.26–0.36 em Cramér.
   - **O mecanismo é aritmético.** Numa grelha inteira o sinal é periódico, e os picos nunca juntam todas as componentes ao mesmo tempo. Com ln p (racionalmente independentes) as fases acabam por se alinhar (Kronecker), e o pico aproxima-se do majorante Σc.
   - **Para pôr areia em repouso, a independência dos ln p é uma desvantagem.** É o sentido oposto ao da intermodulação (FWM), onde a independência evita colisões.
2. **O k mexe no mapa, mas moderadamente.** Com Jaccard de 0.62 a 0.90, o k é um botão real de forma, mas não um botão grande. Uma parte do efeito vem de as amplitudes dos tons mudarem a forma da resposta da placa.
3. **O ganho bruto é uma covariável forte.** É a aceleração por unidade de potência e depende de quão perto os tons caem das ressonâncias da placa.
   - O alfabeto deu 4.4–5.0. Em Cramér a mediana é 3.5–4.5 e o máximo 5.75. A régua de Golomb deu 1.8–2.1 e o espaçamento igual 3.0–3.6.
   - Estes números saem do mapa afim de cada conjunto para a banda, não da aritmética. Num controlador real são a primeira coisa a escolher: a **colocação face às ressonâncias do meio**, que é o «placement» do Paper C.

## Leitura para o sistema (controlador + k + alfabeto)
- **O controlador** (colocação face às ressonâncias do meio) é a peça que mais pesa no ganho.
- **O k** dá forma ao mapa, moderadamente.
- **O alfabeto** empata com Cramér, ficando no lado alto da crista.
  - Como critério de pico, as grelhas inteiras ganham-lhe.
  - **O alfabeto só tem a ganhar onde a independência é a virtude** (evitar colisões de produtos, como na FWM), não onde o pico importa.
- A previsão por defeito para o alfabeto (0) mantém-se. Há agora um resultado aritmético com sinal contrário para os critérios de pico.

## Próximo (só com palavra)
- **«controlador Chladni com grãos»:** escolher o k e a colocação para pôr R num alvo, com os quatro braços e os grãos 2D da C1081.
- **Ou «contagem FWM» (§F-2):** é o critério em que a independência dos ln p pode ser vantagem. É o teste justo do outro lado.
