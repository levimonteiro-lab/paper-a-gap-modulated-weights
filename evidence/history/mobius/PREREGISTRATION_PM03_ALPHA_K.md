# PM-03 · Historical α and k comparison under a fixed budget · 18 September 2026

Public scientific extract · Original record SHA-256 ⟨568177c9561f69d3389c5300f7f51120234dc3c86d7d7330b91d669eaffc9932⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

The original protocol preceded the numerical runs.
**Origem:** `OPEN_DIRECTIONS_MOBIUS.md` §3 — a única direcção do canal μ ainda não tocada que decide algo: *«um sweep em α × k, com S1 fixo, diz se existe um par (α, k) onde os zeros se destacam — e, crucialmente, se o k ≈ −0.5 reaparece fora do ponto degenerado»*. PM-01 (H1–H5 FAIL; identidade T_p + T_μ = T_composite a 2.5·10⁻¹⁵) e PM-02 A/B (T_composite = artefacto de banda; truncagem assimétrica = truncagem) fecharam α = 1. O PM-02b fechou Mertens/I₃ (epitáfio: μ não é peso, drive nem preditor de R_E/R_δ). **Este EXP não reabre nenhum deles**: α = 1 corre só como referência documental (é o PM-01 outra vez) e **não entra na adjudicação**.
**Condição de abertura (OPEN_DIRECTIONS: «nenhum destes antes do paper canónico fechar»):** o A está congelado (13f `0c0e50fba645d9ec`); o C em 13p. Cumprida.
**Cerca (Z11, CLAUDE_85 §2.3):** μ(n) é o sinal aritmético de um canal espectral (Paper A; PM-01/02) — vive nos pesos do lado do input. β₂ é a paridade da não-linearidade da planta (PAR-01/02) — vive no operador. Objectos separados; nenhum é «ordem» do outro. **Nada deste EXP toca a planta C, PAR-02 nem LYAP-01.**
**Execução:** só com «segue execute» (≈ 2–4 min, um processo). Analisador às cegas com `--selftest` antes do runner. Runner calcula campos; **toda a estatística é do analisador**.
Expectativa declarada: **P1 falso** — o braço S1 do PM-01 era plano a 3 casas (0.790–0.815 em k) e o efeito residual nos zeros era ≈ 4 % (post-hoc, abaixo de 5 %); abrir α deixa sobreviver o campo de primos, mas não vejo mecanismo para o ratio C nos zeros descer de mais 5 % contra o nulo casado. Se P1 for verdadeiro, é achado; se falso, o §3 do OPEN_DIRECTIONS fecha e o canal μ fica onde o PM-02b o deixou.

---

## 1. O objecto
Campo com o botão α (Paper A parametriza `T = T_primes + α·T_mobius`):

    T(t; α, k) = Σ_{p ≤ X} w_p(k) p^(−1/2) e^(−it ln p)  +  α · Σ_{n ≤ X, μ(n) ≠ 0} μ(n) n^(−1/2) e^(−it ln n)

com `w_p(k) = max(1 + k·g_p/ln p, 0.05)`, g_p = p_n − p_{n−1}, g_2 = 1 (convenção do A, bit-idêntica; auditoria do PM-01), e **braço S1**: w escalado a S1_REF = S1(w(k = −0.5)) em cada k (C2 do A: comparar k a orçamento fixo; o braço raw do PM-01 inflaciona amplitude e não se repete). Truncagem simétrica X_μ = X_p (a assimétrica é truncagem — PM-02 B). t = γ_n **ordinal** (convenção 1 do PM-01; γ_mapped não é substituto).
Com pesos raw w ≡ 1 e α = 1, T = T_composite (identidade) — o ponto degenerado. **α ≠ 1 é o que o abre:** `T = Σ_p (w_p − α) p^(−1/2) e^(−it ln p) + α·T_composite` — α controla quanto do campo de primos sobrevive.

**Observável (o do PM-01, com α):**

    C(t; α, k) = |T_p + α T_μ| / sqrt(|T_p|² + α² |T_μ|²)        ∈ [0, √2]

    R(α, k) = 1 − med_t∈zeros C / med_t∈rand_dens C              (efeito relativo; > 0 = cancelamento maior nos zeros)

**Z7 (regra do ARQUIVO do OPEN_DIRECTIONS — nenhuma métrica sem prova de não-invariância sob a → |a|):** C depende do sinal de μ termo a termo (T_μ com |μ| é outro campo). O selftest do runner mede med C(zeros) com μ e com |μ| na célula de desenho e exige diferença > 10⁻³ (gate V-SIGN, registada no meta).

## 2. Congelados
```
zeros        Drafting/Paper_A_Arithmetic_Spectral/data/zeta_zeros_500.txt (gamma_1 = 14.134725141734695), ordinais
escalas      (N_p, N_z) = (500, 100)  [= escala do PM-01; X_p = X_mu = 3571; S1_REF = 9.809115]
             (1229, 200) [X_p = X_mu = 9973 ~ 10^4; S1_REF calculado e registado no meta]
alpha        A_ADJ = {0.25, 0.5, 0.75, 1.5, 2.0, 4.0}   (adjudicacao)      alpha = 1.0: documental (PM-01)
k            K_GRID = -1.00 .. +0.50 passo 0.05 (31 valores; = PM-01)   braco S1; floor 0.05; k_design = -0.5
controlos    rand_dens (adjudica; uniforme na coordenada desdobrada N(t), PM-01 build_probes), 20 seeds
             (SEED_BASE 20260808 + 1000 s + N_p — as mesmas do PM-01); zeros_shuffled, gue, rand_unif: documentais
estatistica  (analisador) p_max: permutacao de rotulos zeros/rand_dens (pool = 100 zeros + 20x100 controlo)
             com estatistica max_{(alpha,k) in A_ADJ x K_GRID} R  — 2000 permutacoes (uma permutacao de rotulos
             serve todas as celulas: os pontos t sao comuns); p_celula documental das mesmas permutacoes;
             IC 95 % bootstrap (2000) da mediana para P2
limiares     R >= 0.05 e p_max < 0.01 (os do PM-01, H1); plateau do A [-0.60, -0.25] (H2)
```

## 3. Predicados (letra)
- **P1 (existe par fora do ponto degenerado):** em **ambas** as escalas, `p_max < 0.01` **e** `R_max = max_{A_ADJ × K_GRID} R ≥ 0.05`.
- **P2 (o k ≈ −0.5 reaparece):** **só se P1**; na célula vencedora de cada escala seja α\* o seu α: `argmin_k med C(zeros; α\*, k) ∈ [−0.60, −0.25]` **e** `med C(α\*, −0.5) < med C(α\*, 0)` com IC 95 % bootstrap disjuntos — em ambas as escalas. Se ¬P1, P2 **não se adjudica** (o mínimo em k de uma curva plana não é estrutura — lição do PM-01).

## 4. Gates (analisador; falha ⇒ inválido)
V0 zeros reais (γ₁ = 14.134725141734695 a 10⁻¹²) e ordinais · V1 orçamento: S1(w(k)) = S1_REF a 10⁻⁹ em todos os k, ambas as escalas · V2 identidade reproduzida no runner: max_t |T_p(w≡1) + T_μ − T_composite| < 10⁻¹⁰ (meta) · **V3 reprodução do PM-01:** na escala (500, 100), α = 1, k = −0.5, med C(zeros) = **0.791194** (pm01_ksweep.csv, S1) a 10⁻⁵; e k = 0: 0.784166 · V4 grelha completa: 2 escalas × 7 α × 31 k, 20 seeds, sem NaN; V-SIGN > 10⁻³ no meta.

## 5. Desfechos — gates primeiro; escada **38.xy**
- **inválido** — V0–V4.
- **38.11** — P1 ∧ P2: *há um α ≠ 1 onde os zeros se destacam do nulo casado, e aí o mínimo em k cai no plateau do A.* A proposed confirmation would require a larger cutoff (X ≫ 10⁴) and fresh seeds.
- **38.10** — P1 ∧ ¬P2: existe destaque, mas sem estrutura em k — o canal μ responde a α, não aos gaps; reporta-se; **não** se afirma «Möbius ↔ gaps».
- **38.00** — ¬P1 (P2 não adjudicado): o §3 do OPEN_DIRECTIONS **fecha**; o canal μ fica onde o PM-02b o deixou. Documental: curva R(α) máxima por α; o ≈ 4 % do PM-01 se reaparecer.

## 6. Regras anti-afinação
1. A_ADJ, K_GRID, S1_REF (k_design −0.5), os 20 seeds e os limiares ficam fixos; **não há PM-04 com outra grelha de α, outro floor ou outro controlo**. 2. Adjudica `rand_dens`; os outros três controlos são documentais mesmo que dêem p menor. 3. Braço raw não corre (PM-01 mostrou a inflação). 4. Truncagem simétrica. 5. α = 1 não adjudica. 6. Sem «prime»; sem «Möbius funciona no framework»; sem misturar com PAR/LYAP/planta C.

## 7. Ficheiros
`run_pm03.py` (`--selftest`; `--execute`): importa de `run_prime_mobius_cancellation.py` (crivo, μ, pesos, S1, campos, build_probes, load_zeros) → `pm03_out/pm03_fields_<Np>_<Nz>.npz` (matriz C[célula, ponto] + rótulos + α, k), `pm03_out/meta.json` · `analyse_pm03.py` (`--selftest`): estatística e adjudicação → `pm03_out/pm03_cells.csv`, `adjudicacao.json` · `RESULT_PM03.md`.
