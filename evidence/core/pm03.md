# PM-03 · Möbius contributions away from the degenerate point · 18 September 2026

Public scientific extract · Original record SHA-256 ⟨260a94d0e35979bf6d19e01cb4c9b2d3e2011c2cd1632d008722bf40ab1b11f0⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

**Data:** 2026-09-18 · **Desfecho: 38.10 pela letra** (P1 verdadeiro: em ambas as escalas p_max = 5·10⁻⁴ < 0.01 e R_max = 0.68 ≥ 0.05, em α = 0.25; P2 falso: argmin_k = 0.00 / +0.05 ∉ [−0.60, −0.25] e C(−0.5) > C(0) em ambas) · gates V0–V4 + V-SIGN ✓ · pré-registo `PREREGISTRATION_PM03_ALPHA_K.md` sha `568177c9561f69d3` · analisador `analyse_pm03.py` `4cf8d00da10dba5c` · runner `run_pm03.py` `7160a4f563f48be0`. The forecast of a failed P1 did not hold.
The original checks passed 10/10 and 8/8 self-tests. The field calculation took 97 s and the analysis about 100 s. Original file checksums and repeated analysis — `meta.json` 066c444c4ef73754, `adjudicacao.json` b39cd48e108841f7, `pm03_cells.csv` 15084603c95382bb, campos e65a4ff8d563d182 / f5715a034ce128fe; meta: prereg/analisador/motor = declarados, completo, smoke = false, γ₁ = 14.134725141734695; analisador re-corrido sobre cópia (2000 permutações, 2000 bootstrap, SEED_STAT fixo) — `adjudicacao.json` idêntico, `pm03_cells.csv` byte a byte. 

## 1 — Gates
V0 zeros reais e ordinais ✓ · V1 S1(w(k)) = S1_REF a 10⁻⁹ (9.809115 na escala 500; 14.716926 na 1229) ✓ · V2 identidade T_p(w≡1) + T_μ = T_composite: 2.4·10⁻¹⁵ / 3.2·10⁻¹⁵ ✓ · **V3 reprodução do PM-01:** med C(zeros; α = 1, S1, k = −0.5) = 0.791194, k = 0: 0.784166 ✓ · V4 2 escalas × 7 α × 31 k, 20 seeds, sem NaN ✓ · V-SIGN 0.227 / 0.263 (a métrica vê o sinal de μ) ✓.

## 2 — Predicados (letra)
| escala | α\* | k\* | R_max | p_max | argmin_k | med C(α\*, −0.5) [IC 95 %] | med C(α\*, 0) [IC 95 %] | P2 |
|---|---|---|---|---|---|---|---|---|
| 500 × 100 | 0.25 | 0.00 | **+0.681** | 5.0·10⁻⁴ | 0.00 | 0.306 [0.271, 0.355] | 0.235 [0.225, 0.255] | falso |
| 1229 × 200 | 0.25 | +0.05 | **+0.685** | 5.0·10⁻⁴ | +0.05 | 0.323 [0.299, 0.356] | 0.243 [0.223, 0.258] | falso |

R_max por α (500 × 100 / 1229 × 200): 0.25 → 0.681 / 0.685 · 0.5 → 0.216 / 0.245 · 0.75 → 0.086 / 0.097 · **1.0 (documental) → 0.046 / 0.053** (= o ≈ 4 % do PM-01) · 1.5 → 0.024 / 0.024 · 2 → 0.014 / 0.015 · 4 → 0.005 / 0.006. Monótono em α; máximo na borda inferior da grelha.

## 3 — O que os dados dizem (documental; nada aqui adjudica)
Independent inspection using the same engine at 500 × 100 and k = 0 (S1) gave the following diagnostics.
| | zeros | rand_dens |
|---|---|---|
| med \|T_p\| | 0.94 | 0.64 |
| med \|T_μ\| | **4.26** | 1.17 |
| med cos Δθ(T_p, T_μ) | −0.97 | −0.77 |
| med C, α = 0.25 | 0.235 | 0.737 |

**O mecanismo do P1 é o polo de 1/ζ, não uma cancelação nova.** Nos zeros |T_μ| é 3.6× maior do que em t genérico (é o que o PM-01 já tinha medido como «H4 invertido»: o resíduo *cresce* nos zeros; OPEN_DIRECTIONS §4: perto de γ_n o campo de Möbius explode). A anti-fase T_p ↔ T_μ é estrutural (−0.77 já em t genérico; PM-01). A métrica C = |T_p + αT_μ| / √(|T_p|² + α²|T_μ|²) é mínima quando as duas amplitudes se **equilibram** em anti-fase — e α = 0.25 é precisamente |T_p|/|T_μ| nos zeros (0.94/4.26 = 0.22): nos zeros α|T_μ| ≈ |T_p| e C cai a 0.24; em t genérico α|T_μ| = 0.29 ≪ 0.64 e C fica em 0.74. O R = 0.68 é o polo lido através de um ratio afinado (pela grelha, não por mão) à amplitude do polo. É localizado (offsets, documental: C 0.235 → 0.335 a Δ = 0.25 → 0.69 a Δ = 0.5, acompanhando |T_μ| 4.26 → 3.14 → 1.17) — porque o polo o é.
**Por isso P2 é falso e tinha de ser:** k mexe em |T_p| nos zeros de 0.936 (k = 0) para 0.935 (k = −0.5) sob S1 — nada; a curva em k é a curva do PM-01 (plana), deslocada em bloco por α. C(−0.5) > C(0) porque a S1 a k = −0.5 tem floor a 10 % e desloca fase, não amplitude.

## 4 — Leitura
1. **Pela letra: 38.10** — *o canal μ responde a α, não aos gaps.* Existe destaque dos zeros fora de α = 1 (P1), e é robusto (duas escalas, p_max 5·10⁻⁴, R 0.68); **não há estrutura em k** (P2): o k ≈ −0.5 do A não reaparece em nenhum α. O §3 do OPEN_DIRECTIONS fecha na parte que importava («decide se k ≈ −0.5 tem a ver com Möbius»: **não tem**).
2. **O que o P1 é e o que não é:** é a assinatura truncada do polo de 1/ζ em γ_n (|T_μ| ↑) tornada visível por um α que iguala as amplitudes — conteúdo já conhecido (fórmula explícita; PM-01 H4) e, tal como o ≈ 4 % a α = 1, **não é evidência de que μ leia gaps ou zeros de maneira nova**. Não licencia frase no A nem no L2; o epitáfio do PM-02b (μ não é peso, drive nem preditor de R_E/R_δ) **mantém-se** — o PM-03 mediu o polo, não um peso.
3. **O que fica em aberto, com nome:** a reformulação Mangoldt/polo (OPEN_DIRECTIONS §4) — *a taxa de crescimento de |T_μ| perto de γ_n depende da modulação de gaps no canal de primos?* — é a única pergunta que o PM-03 deixa mais bem posta (agora com o número: 3.6× a X = 3571, e a curva em k plana sob S1 diz «provavelmente não»). Só com pré-registo próprio e palavra; sem PM-04 na grelha de α (§6.1 — α < 0.25 daria R maior e não diria nada de novo: é o mesmo polo).
4. **Proibidas:** «os zeros de ζ cancelam o campo de primos» (é o polo de 1/ζ em anti-fase estrutural); «Möbius funciona no framework»; «k ≈ −0.5 ↔ Möbius» (negado: P2 falso); «prime»; misturar com PAR-02/planta C (cerca Z11: μ é sinal do input; β₂ é paridade do operador — o PAR-02 36.11 e o PM-03 38.10 são resultados sobre objectos diferentes, obtidos no mesmo dia, e não se somam).

## 5. Retrospective interpretation
The initial expectation overlooked the effect of the pole on this ratio. The proposed mechanism check α* ≈ |T_p|/|T_μ|(γ_n) was identified after the observations and had no role in the registered decision.
