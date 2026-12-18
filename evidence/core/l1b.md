# L1b · Calibrated sieve comparisons · 16 October 2026

Public scientific extract · Original record SHA-256 ⟨34c2dd8f28df7b14f7678127d6c47ca91584492bd646841ada0c8ec0125d5f93⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

Ratifico o código **?0?1** contra o pré-registo selado (PREREGISTRATION_L1B.md 809fac3e893841ef no FREEZE_MANIFEST 245e492e9b2ba024):
- P4: |⟨D⟩_L| ≤ sd_L em 48/48 células-níveis → **1**; nenhuma célula-nível trivial (sd ≥ 0.002 em todas; as três de N 100/L 23 saíram com sd 0.014–0.021 e sem mundo coincidente com os primos).
- P1: 7/12 com |z(7)| ≤ 2; k = 12 → limiares ⌈10⌉ / ⌈6⌉ → **?**.
- P2: 1/12 com |z| não-crescente em L ∈ {2, 7, 13, 23} → **0**.
- P3: 9/12 com |z(23)| ≤ 2 na forma P → **?** (limiar de 1 era 10).
z corrigido do viés calibrado, como o pré-registo §2 declara. Nenhum limiar foi alterado; nenhuma célula excluída. O resultado é reprodutível a partir do manifesto (check LIMPO).

The three forecasts before the run were 0??1, 01?1 and 0??1. All matched P3 and P4 and missed P1 and P2.

The results show why a stepwise monotonicity test can miss a trend. Adding 11 moved away from the target and adding 13 moved closer. A slope or a final value would answer a separate question.
