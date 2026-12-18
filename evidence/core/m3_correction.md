# M3 · Correction to the within-gap diagnostic · 14 October 2026

Public scientific extract · Original record SHA-256 ⟨34e08b4f4f95935564e3ff3425ba888b3fa3bd479377e87f35133f557d35526d⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

Não se reedita a ADENDA2 nem a Adenda 3 do FECHO; esta errata corrige-as por adenda.

## 1 — A previsão da C1326 falhou na segunda condição
O cabeçalho de `composicao_rho.py` declarou **duas** condições para «composição é o mecanismo»: (i) rank dos primos ≥ 5/21 contra CG-210 (N 800, δ 0.02) e (ii) |ρ_P − mediana_CG| ≤ 0.03. Resultado: rank 15/21 **✓**, Δ = **+0.055 ✗**. A ADENDA2 §2.1 marcou «Previsão ✓» — **errado**: é ✓/✗. O que se pode dizer: restrito a pares de elementos > 7, os primos deixam de estar no fundo da distribuição dos CG (rank 11–15/21) e ficam, contra o CG-210, **acima** da mediana por 0.055 — o que não é «típico» no sentido declarado.

## 2 — A localização «pares com factor ≤ 7» é pós-dados
A parte (b) estava «sem previsão» no cabeçalho. A leitura «todo o resíduo dos primos vs CG está nos produtos 3p/5p/7p» (ADENDA2 §2.2) é uma localização feita depois de ver os dados e com uma previsão parcialmente falhada. Fica **hipótese declarada**, não contada.

## 3 — As parcelas não foram somadas
A «decomposição final ρ ≈ 0.60 = integralidade + congruências + factores pequenos» (ADENDA2 §2.3; Adenda 3 do FECHO) é narrativa: nenhuma bancada mediu as três parcelas no mesmo índice, no mesmo nulo e no mesmo δ, nem verificou que somam. Integralidade (C1320) foi medida em ρ contra classes reais; congruências (C1324/C1325) em contagens de posições; factores pequenos (C1326) em ρ contra CG com índice restrito. Não há soma. Onde se leu «não há resto sem mecanismo», lê-se **«três componentes identificadas em bancadas separadas; a soma não foi medida; o resto contra o CG-210 com pares > 7 é +0.055, não zero»**.

## 4 — «Not a property of the prime ordering» contradiz o B1
C1304 B1: baralhar os gaps dos primos em janelas de 5 já apaga o resíduo — a sequência exacta importa. A frase do veredito M3 («it is not a property of the prime ordering») está errada como está. O correcto: *o resíduo depende das posições inteiras exactas (que a sequência exacta dos gaps determina); não foi encontrada estatística de espaçamentos que o reproduza; as componentes aritméticas identificadas são hipóteses parcialmente testadas.*

## 5 — Estado do fio depois desta errata
The M3 interpretation was withdrawn. The mechanism was only partially identified. Position congruences modulo 3 and 5 were counted, integrality was measured and the small-factor hypothesis had mixed outcomes. The separate conditions must be assessed individually.
