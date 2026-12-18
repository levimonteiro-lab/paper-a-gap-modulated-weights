# WEIL-02 · 11 September 2026 · forecast and recorded outcome 12.1, rank 1

Public scientific extract · Original record SHA-256 ⟨6551f174289dff5625f6faa48a30a87f0a88ddc09842516a8308c3f888c1b95e⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

**Corrida:** Gates **6/6** (V-ALF 200 alfabetos distintos de 100 inteiros em [2, 541]; V-SEED 20260912 regenerado ao bit pelo gerador do S3-01; V-ZEROS 69cbcdf8f37f6818; **V-IDENT max |LHS−RHS|/RHS = 2.6·10⁻¹¹ nos 201**; V-S1 5·10⁻¹⁵; V-RES 0). sha_prereg `439bfa7669d43b57` (congelado após selftest 10/10, antes do sorteio).

## Pela letra
| predição | limiar | medido | |
|---|---|---|---|
| P1 rank_P(primos) em \|P\|/LHS crescente | ≤ 5 / 201 | **1 / 201** (4.13; 2.º S013 5.34; mediana 13.0; máx 27.0) | ✓ |
| P2 (documental) rank em LHS@S1 | entre os 10 maiores | **1 / 201** (73.9 vs mediana 25.1; 2.º 43.5) | ✓ |
| P2 (documental) Ψ/LHS primos vs mediana | abaixo | 0.919 vs 0.779 — **acima** | ✗ (documental) |
| P3 (documental) colisões exactas | primos 0; nuvem ≥ 10 | 0; nuvem 42–115 (mediana 78) | ✓ |

⇒ **12.1: os primos são extremos no lado dos zeros** — o alfabeto com menor termo aritmético |P| e maior energia nos zeros a S1 igual, em 201, com a identidade verificada a 10⁻¹¹ em cada um. É o primeiro observável do corpus em que os primos **não** são típicos face a alfabetos de Cramér (S3-01: rank 133/200 em R_δ).

## Leitura (não adjudica)
1. **A razão prevista (colisões exactas) é parte da história, não toda.** Dentro da nuvem, corr(n.º de colisões, |P|/LHS) = **0.25** apenas: o que pesa não é o número de colisões mas *quais* (Λ(n)/√n privilegia n = 2, 3, 4, 5: pares (m, 2m) valem 0.49, (m, 3m) 0.63, (m, 4m) 0.35) e as quase-coincidências. Os primos ficam a 1.3 do 2.º (5.34) — extremos, mas o alfabeto S013 com 42+ colisões chega perto. **Ψ/LHS dos primos é maior (0.92 vs 0.78), não menor** como escrevi documentalmente: o termo PNT (densidade) também depende do alfabeto e para os primos é maior; a minha intuição sobre Ψ estava errada, a sobre P certa.
2. **O que ainda não se sabe, e é a pergunta certa:** «primos» ou «qualquer conjunto multiplicativamente independente»? Um alfabeto de Cramér **condicionado a não ter pares m | m′** (ou, mais forte, sem relações m·m′ = m″·p^k) teria colisões exactas = 0 como os primos. Se ficar ao lado dos primos, o 12.1 diz «independência multiplicativa», não «primalidade»; se os primos continuarem extremos, há algo nas quase-coincidências dos primos (a distribuição de ln p − ln q perto de ln n) que um conjunto independente aleatório não tem. **Candidato WEIL-03** (minutos): 200 alfabetos de Cramér livres de divisibilidade, mesma seed-família, mesmo observável; predição a escrever antes — a minha aposta, hoje: os primos deixam de ser extremos (rank na banda típica), porque o P dos primos é só quase-coincidência e um conjunto independente aleatório tem as mesmas.
3. A σ = 0.02 as quase-coincidências contam a 2.8 % relativos; o rank pode depender de σ (documental futuro), e o resultado é a N_p = 100 (p ≤ 541).

## O que fica
The original hypothesis was tested against the following finite ensemble. On the zero side the prime alphabet is not typical: among 200 Cramér alphabets of the same density and budget it has the smallest arithmetic term (rank 1/201) and the largest zero-side energy, because the sampling points ln p − ln q = ln n are never exact for primes; whether this singles out primality or only multiplicative independence is an open control (WEIL-03).

## Calibração
Ganha (7/14). Aposta com mecanismo escrito antes; a leitura 1 mostra que o mecanismo explica o extremo mas não a ordem dentro da nuvem — declarado.
