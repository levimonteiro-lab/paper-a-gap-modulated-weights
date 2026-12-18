# CG-02 · Gap-matched controls · 13 September 2026

Public scientific extract · Original record SHA-256 ⟨fcbd24ed027109f26781cd3b8540e5404bf116072a1ffc51ad87dafed5247b16⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

Outcome 26.11, with all ten gates passed and no forecast declared. Hash prefixes of the original plan, analysis and alphabets were 53fbdc8dcb9857b6, fd1a7da081627ecb and 534a44cc153474f4. The run used seeds 20260921 and 2000+i and took 326 s. All 200 Cramér alphabets and all 200 H alphabets were regenerated. The decision was identical, with a difference in the sixteenth digit of the correlations.

## 1 — Gates
V-LOCK OK (primos 0 / 255 / 4276 / 49 242 / 508 869) · V-ALF OK (200 C + 200 H, 200 distintos) · V-SEED OK · V-REF OK (512 558 / 50 563 / 4527) · V-DENS OK (⟨ln m⟩_H 5.064) · **V-N19 OK (KS 0.040)** · **V-SD OK (1.198 vs 1.195)** · **V-GAP OK (d_q mediana 0.0071, máx 0.0278; limiares 0.02 / 0.05)** · V-MONO OK · V-RES OK. **H cumpre N18, N19 e N22.**

## 2 — Predicados
| δ | N_acc^>(primos) | rank em H /201 | z_H | mediana H | mediana CG (CG-01) | mediana Cramér |
|---|---|---|---|---|---|---|
| 0.1 | 508 869 | 123 | +0.04 | 506 626 | 535 690 | 512 558 |
| 0.03 | 151 357 | 125 | +0.06 | 150 545 | 159 365 | 153 671 |
| 0.01 | 49 242 | 124 | +0.08 | 49 007 | 51 963 | 50 563 |
| 0.003 | 13 992 | 104 | −0.09 | 13 967 | 14 790 | 14 498 |
| **0.001** | 4276 | **29** | −1.01 | 4379 | 4668 | 4527 |
| **0.0003** | 1087 | **29** | −0.99 | 1128 | 1223 | 1223 |
| 0.0001 | 255 | 43 (4 empates) | −0.79 | 269 | 303 | 333 |

- **P1 (C39 puro) VERDADEIRO:** rank ∈ [29, 125] ⊂ [11, 191] e |z| < 1.1 nos sete δ. Os primos **não são extremos** na nuvem H.
- **P2 VERDADEIRO:** a δ = 0.001 e 0.0003 a mediana H fica a 103 e 41 dos primos (CG: 392 e 136).

⇒ **26.11**. C₀: primos 0, H mediana 182, Cramér 313.

## 3 — O que os dados dizem (documental, calculado depois — não adjudica)
1. **A δ grosso (≥ 0.003) os primos estão ao centro de H** (rank 104–125, |z| < 0.1): com perfil, largura e decis dos gaps casados, a contagem grossa dos primos é a de um membro qualquer de H.
2. **A δ fino resta uma cauda baixa, não extrema:** rank 29/201 (z ≈ −1.0) a 0.001 e 0.0003; a mediana H fica 2.4 % acima dos primos (CG-01: 9 %; Cramér: 6 %). O casamento dos decis explica **~¾ da distância** do CG-01 (392 → 103 a δ = 0.001; 136 → 41 a 0.0003) — o resto está acima dos decis (ordem dos gaps, compostos) e **não foi testado**.
3. **Dentro de H:** corr(sd(ln m), N^>_{0.001}) = **−0.70** (largura continua a mandar, como em Cramér −0.80 e CG −0.65); **corr(d_q, N^>) = +0.59** — quanto mais perto os decis de um H ficam dos primos, menos quase-coincidências tem (a direcção dos primos), o que é o mecanismo do P2 visto de dentro; corr(C₀, N^>) = −0.36 (mais colisões exactas, menos quase-coincidências não exactas — contabilidade do N_acc − C₀, não aritmética).
4. **Sem aposta, sem emenda.** Nada a retocar (N17).

## 4 — Leitura
1. **A extremidade do CG-01 era, na maior parte, a distribuição marginal dos gaps consecutivos.** Casando os decis dos gaps em ln m (além de perfil e largura), os primos são um membro não extremo da nuvem a todo o δ (C39). Isto **não** licencia «os primos são típicos» como propriedade aritmética — licencia a frase de que o nulo N22 os coloca dentro da nuvem — e **não** licencia nenhuma frase «prime». A hierarquia de nulos densidade → largura → gaps chega para esta contagem; o degrau seguinte (ordem dos gaps / compostos) fica nomeado e por testar, e a cauda baixa a δ fino (rank 29) é o que lhe sobra.
2. With consecutive-gap deciles also matched (KS 0.04, SD 1.198, decile distance 0.7%), the prime count ranked between 29 and 125 among 201 at every δ, with |z| < 1.1. The median exceeded the prime count by 2.4% at δ = 10⁻³, compared with 9% in [CG-01](RESULT_CG01.md).
3. **N22 confirmada como norma útil:** o primeiro nulo que passa N18/N19 e separava os primos deixa de os separar quando casa os gaps. Sem esta célula, a frase «rank 5–7» do A ficava a ler espaçamento como se fosse aritmética.
4. The interpretation is conditional on this ensemble. The comparison does not identify primality.

## 5. Residual question
Matching the marginal spacings removed roughly three quarters of the earlier discrepancy. A residual lower-tail pattern at fine resolution was not tested for an effect of gap order or composites.
