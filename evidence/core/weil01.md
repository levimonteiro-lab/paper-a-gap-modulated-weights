# WEIL-01 · Hermitian explicit formula with weighted test functions · 11 September 2026

Public scientific extract · Original record SHA-256 ⟨cad1c0892f343e3ed898c21ff924ec691c312f2be26c31ac8f2a2fd071a7e515⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

**Estatuto:** validação de identidade (como o EXP-POW-01), não descoberta; sem pré-registo porque o resultado é um teorema — o gate testa a *convenção*, não a física. Opção nomeada em `NOTA_WEIL_HERMITIANA_2026-09-05.md` §4. Script `weil01.py`; saída `weil01_out.json`; zeros `zeta_zeros_500.txt` (sha 69cbcdf8f37f6818).

## 1 — O que se calculou
`f(u) = Σ_p a_p φ_σ(u − ln p)`, `a_p = w_p p^{−1/2}`, `φ_σ` gaussiana (caudas < e⁻⁷² a 12σ; declarado como desvio de C_c), `N_p = 100` (`p_max = 541`), `σ ∈ {0.02, 0.05}`, `L = 2(ln p_max + 12σ)`, `X = e^L` (4.7·10⁵ / 9.7·10⁵), `Λ(n)` até `X`.
Convenções verbatim de arXiv:2608.13637 (2.4)–(2.7): `ν_X = μ + Π_X + P_X`, `μ = (1/2π)Re[ψ(¼+iτ/2) − ln π]`, `Π_X = 1/(2π(¼+τ²)) + (1/π)Re[(X^s−1)/s]`, `P_X = −(1/π)Σ_{n≤X}Λ(n)n^{−1/2}cos(τ ln n)`, `s = ½+iτ`.
LHS `= Σ_ρ |f̂(γ_ρ)|²` sobre os 500 zeros (±γ; `|φ̂_σ(811)|² < e⁻²⁶⁰`). RHS: `μ`, `Π_X` por quadratura em τ (passo 0.01, |τ| ≤ √80/σ); `P_X` **em u, exacto**: `∫|f̂|²P_X dτ = −2Σ_n Λ(n)n^{−1/2} g(ln n)`, `g = f⋆f = Σ_{p,q} a_pa_q N(u − (ln p − ln q); σ√2)` — só os `n` com `ln n ≤ ln p_max + 10σ√2` contribuem (n ≤ ~800).

## 2 — Gate
`|LHS − RHS|/RHS`: **4.7·10⁻¹² (σ = 0.02), 2.0·10⁻¹¹ (σ = 0.05)** para `k = 0`; idem (10⁻¹²–10⁻¹¹) nos cinco casos. As convenções (2.4)–(2.7) estão certas tal como usadas; o caveat «verificar Π_X» da NOTA de 09-05 fecha.

## 3 — Decomposição (documental; fracções do total, σ = 0.02 / 0.05)
| caso (S1 igualado ao braço gap, excepto k=0) | LHS (0.02) | μ | Π₀ (polo) | **Ψ = PNT + P** | PNT | P |
|---|---|---|---|---|---|---|
| k = 0 (primos, w ≡ 1) | 73.89 | −0.574 / −4.30 | +0.655 / +3.04 | **+0.919 / +2.26** | +5.05 / +23.5 | −4.13 / −21.2 |
| k = −0.5 (gap) | 18.15 | −0.510 / −3.53 | +0.577 / +2.47 | **+0.933 / +2.05** | +4.10 / +17.6 | −3.17 / −15.6 |
| uniforme @S1 | 15.49 | = k=0 | = k=0 | = k=0 | | |
| shuffle(k = −0.5) | 17.26 | −0.443 / −3.34 | +0.590 / +2.38 | **+0.853 / +1.95** | +4.63 / +18.7 | −3.77 / −16.7 |
| Cramér(k = −0.5), um sorteio | 8.87 | −1.091 / −11.0 | +1.224 / +7.82 | **+0.867 / +4.17** | +7.13 / +45.6 | −6.26 / −41.4 |

**A minha previsão de 09-05 («parcela P_X < 5 %») estava errada** na divisão ingénua: `P_X` sozinha é −4× o total e `(1/π)Re[(X^s−1)/s]` é +5×; cancelam-se. A divisão com sentido é `Π_X = Π₀ + PNT` e **Ψ := PNT + P_X** = o que a soma de Λ faz *além* da sua densidade, amostrado por `g`. Em u: `Ψ = 2[∫g(u)e^{u/2}du − Σ_n Λ(n)n^{−1/2}g(ln n)]`.

## 4 — O que isto fixa (nível de teorema, não de medição)
1. **O lado dos zeros lê o alfabeto só através de `g(ln n)`** — a autocorrelação `Σ a_pa_q N(ln n − (ln p − ln q); σ√2)` avaliada nos `ln n`, pesada por `Λ(n)/√n`. Para primos, `p/q` nunca é inteiro (factorização única): o termo é feito de **quase-coincidências** `p ≈ nq` (541/271 = 1.996, 541/181 = 2.989, …) dentro de `σ√2`. É o `C₀ = 0` do S3 com prova, e a razão de a sonda nos zeros ser «típica» face a alfabetos de igual densidade: só a distribuição de `ln p − ln q` perto dos `ln n` conta.
2. **Alfabeto de Cramér ≠ primos no lado dos zeros, e sabe-se porquê:** um alfabeto aleatório com densidade 1/ln x contém pares `(m, 2m)`, `(m, 3m)` (16 e 6 neste sorteio) — colisões **exactas** `ln m − ln m′ = ln n`, cada uma a contribuir `Λ(n)/√n · a_ma_{m′}/(σ√2·√2π)`. A `S1` igual, o LHS de Cramér é metade do dos primos (8.87 vs 18.15) e o seu `P` é o dobro. Um sorteio não é uma nuvem; é a direcção que a régua indica.
3. **`k` e shuffle:** a mesma `Ψ` fraccional (0.92 / 0.93 / 0.85): os pesos entram só por `a_pa_q` no núcleo — o que o Z10 diz para a 1.ª ordem e o TRANSF/E2-DEN para a 2.ª, aqui é identidade.
4. **σ = ½ é onde a identidade vive** (não há análogo noutro σ) — `par:half-as-gauge` em forma teorémica.

## 5 — Consequências e candidato
- **Historical interpretation.** *outside the linear identity, inside the hermitian one: with the weights in the test function and the primes in `ν_X`, `Σ_ρ|f̂(γ_ρ)|² = ∫|f̂|²ν_X` holds exactly (verified to 10⁻¹¹ at N_p = 100); the zero side reads the alphabet only through the autocorrelation `Σa_pa_q` at the points `ln p − ln q = ln n`, which for primes are never exact.*
- **DICIONÁRIO:** `E_zeros(k)` / `probe_ordinates` → quantidade exacta do lado primo (`∫|f̂|²ν_X`); nova entrada `Psi_weil` (flutuação de Λ além do PNT amostrada por g).
- **MAPA:** célula «colisões (C₀) → S» passa de «?» a **+ (teorema)**: as colisões exactas são o único canal pelo qual um alfabeto entra na sonda nos zeros além da densidade.
- **Forecast for WEIL-02.** nuvem de 200 alfabetos de Cramér (N_p = 100, σ = 0.02, S1 igualado), observável = `|P|/LHS` ou `LHS` a S1 fixo; **predição: os primos são extremos (rank ≤ 3/201 em |P| mínimo)** — porque só eles não têm colisões exactas — em contraste com o S3-01 (R_δ acima de δ_C: rank 133/200). Seria o primeiro observável do corpus onde os primos **não** são típicos, e a razão é factorização única, escrita antes. Custo: minutos.
