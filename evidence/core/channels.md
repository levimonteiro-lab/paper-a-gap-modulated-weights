# Order residuals at 200 primes · 15 October 2026

Public scientific extract · Original record SHA-256 ⟨2487379f0170355ac6e6f03202a344ef201439f3d19b38168dadd8c05817eba6⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

**Observed code 1?01, forecast 11?1.** **Freeze** registado em `FREEZE_C1415_sha.txt` (4e78db1323b56124) às 08:17:46Z: rascunho 1 `PREREGISTO_RASCUNHO_1_CANAIS_RDELTA_C1413.md` d8eeb4fb23e72b69, `ADENDA_1_RASCUNHO_1_C1413.md` 5ae4eee86db4ebcd, `rd_canais.py` 24ee2983a8868ba7, `piloto_nulos_out.json` 9e9ecef401279293, `corre_letra.py` d450e53d537d3431, `piloto_nulos.py` b7941fc4a201ef9b. **Letra** corrida a seguir, na execução original: `python3 -I corre_letra.py --letra "letra canais R_δ"` (08:17:48Z; 9 s); `letra.log` ba091372be5a847f; `letra_out.json` 75fce58e833af53e. O código conferiu os sha de `rd_canais.py` e do piloto antes de calcular; os nulos saíram iguais ao piloto (mesmas sementes); os primos a N_p = 200/δ = 0.05 foram calculados pela primeira vez aqui.

## 1. Os primos a N_p = 200, δ = 0.05, k = −0.5 (primeira vez)
f_viz **0.7717**, f_par **0.7245**, f_E 1.4945, ρ_MC **0.8414** (2000 permutações), R_δ 0.2073, 364 tríades, 0 auto-acertos, f_chão 0.085. (O ρ bate com os «0.84–0.85 for the primes» do M1, medidos em C1304 nestas condições — conferência cruzada de implementações independentes.) O descritivo «f_viz com k = 0» é 1 por construção (pesos uniformes) — não informa; fica anotado como erro de desenho do descritivo, sem efeito nos predicados.

## 2. Predicados (classes pelos limiares do rascunho §4, no código antes dos dados)
| | nulo | rank dos primos em f_viz | classe | previsto |
|---|---|---|---|---|
| **P1** | (i) lacunas rebaralhadas a partir do 79, com auto-acertos | **1/101** | **1** | 1 ✓ |
| **P2** | (vi) Cramér mod 6, sem auto-acertos | **13/101** | **«?»** (zona 11–25) | 1 ✗ |
| **P3** | (vii) Cramér ímpar, sem auto-acertos | **57/101** | **0** (≥ 26) | «?» ✗ |
| **P4** | f_par dos primos em [q05, q95] do nulo (i) com auto-acertos = [0.713, 0.737] | 0.7245 → dentro (rank 44/101) | **1** | 1 ✓ |

Descritivos (ranks dos primos de 101; sem adjudicar): f_viz — (i) sem auto-acertos 3; (vi) com 3; (vii) com 9. f_par — (i) sem 97; (vi) com 93 / sem 92; (vii) com 94 / sem 100 (os primos têm o canal do par **alto** contra os Cramér: é o M1, as lacunas pequenas nos primos pequenos). ρ — (i) com 1 / sem 12; (vi) com 3 / sem 12; (vii) com 5 / sem 59.

## 3. Leitura (condição a condição, R13 (o))
- **O que bateu:** contra alfabetos feitos das próprias lacunas dos primos a partir do 79 (o tipo de nulo do M1), os primos têm o **menor f_viz de 101** (P1) e o canal do par igual ao deles (P4) — o excesso de resíduo no canal do vizinho que a C1411 viu a N_p = 100/δ = 0.1 **persiste nas condições do M1**, e persiste tirando os auto-acertos (rank 3/101). O mecanismo da C1414 (a vizinhança de a·p sabe que p é primo) é a explicação disponível; a letra não o testa.
- **O que não bateu:** contra os Cramér, tirando os auto-acertos, os primos ficam na zona «?» (mod 6: 13/101) ou **típicos** (ímpar: 57/101). Ou seja: o excesso é robusto contra alfabetos **com as lacunas dos primos**, não contra alfabetos aleatórios de densidade 1/ln n sem auto-acertos — os Cramér ímpares têm, eles próprios, um f_viz baixo (0.771 ± 0.043 no piloto, igual ao dos primos, 0.772) por razões que esta letra não identifica (os seus elementos incluem múltiplos de 3, 5, 7; a C1414 só explica o lado dos primos). A previsão P3 «?» falhou para o lado do 0; a P2 «1» falhou para «?».
- **Frase máxima:** «nas condições do M1, o resíduo de ordem do R_δ dos primos tem dois canais: o do par, onde os primos ficam acima dos Cramér e iguais aos nulos que preservam os 21 primeiros primos (é o M1: as lacunas pequenas nos primos pequenos), e o do vizinho, onde os primos ficam abaixo de todos os 100 alfabetos com as suas lacunas rebaralhadas (rank 1/101; 3/101 sem auto-acertos) mas dentro da distribuição dos Cramér ímpares sem auto-acertos (57/101).» O «not a property of the primes» do M1 é verdadeiro **relativamente aos alfabetos de lacunas rebaralhadas no canal do par**, e falso **no canal do vizinho contra esses mesmos alfabetos**; contra Cramér ímpar sem auto-acertos não há nada a dizer dos primos.
- **O que não prova:** nada sobre «primos especiais» em geral; nada fora de N_p = 200, δ = 0.05, k = −0.5, lei do A, modo log; a origem do f_viz baixo dos Cramér ímpares fica por explicar; nenhum limiar se retocou; «0» e «?» instalam-se como resultado.

## 4. Scope of the two comparisons
The pair channel corresponds to M1. At N = 200 and δ = 0.05, the neighbor channel ranked 1/101 against reassigned gaps and 57/101 against odd Cramér controls without self-hits. The observed ranking depends on the comparison ensemble.

## 5. Original record identifiers
rascunho d8eeb4fb23e72b69 · adenda 1 5ae4eee86db4ebcd · `rd_canais.py` 24ee2983a8868ba7 · `piloto_nulos.py` b7941fc4a201ef9b (log 0f7c1a13476fb989; JSON 9e9ecef401279293) · `corre_letra.py` d450e53d537d3431 (selftest log 47905523a1ee7be1) · `FREEZE_C1415_sha.txt` 4e78db1323b56124 · `letra.log` ba091372be5a847f · `letra_out.json` 75fce58e833af53e. Sem `hashlock.py`: a cadeia R9 mínima (sha conferidos no arranque, nulos reproduzidos ao bit) está no próprio `corre_letra.py`, como a Adenda 1 dizia.
