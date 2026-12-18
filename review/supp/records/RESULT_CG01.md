# CG-01 · Cramér–Granville controls · 13 September 2026

Public scientific extract · Original record SHA-256 ⟨78b3e4a2a40d4fa1e7a3b2725a1402de04dc1277a63ee7cde7581612f0d8b885⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

The registered outcome was 25.001 (only P3), against a forecast of 25.111. All nine gates passed. Hash prefixes of the original plan, analysis and alphabets were aeebb7b239f60774, 81a168a3ec34b3a4 and 3316bad70c7a38ef. Seeds were 20260921 and 20260924. A second analysis agreed except in the sixteenth digit of the correlations.

## 1 — Gates
V-LOCK OK (primos 0 / 255 / 4276 / 49 242 / 508 869) · V-ALF OK · V-SEED OK · **V-REF OK** (Cramér reproduz o SIDON-RELAX: 512 558 / 50 563 / 4527) · V-DENS OK (⟨ln m⟩ CG 5.121) · **V-N19 OK** (KS 0.060) · **V-SD OK** (1.183 vs 1.195) · V-MONO OK · V-RES OK. **A família CG cumpre N18 e N19** — este RESULT não é um n.d.

## 2 — Predicados
| δ | N_acc^>(primos) | rank na nuvem CG /201 | z | mediana CG | mediana Cramér |
|---|---|---|---|---|---|
| 0.1 | 508 869 | 19 | −1.24 | 535 690 | 512 558 |
| 0.03 | 151 357 | 19 | −1.26 | 159 365 | 153 671 |
| 0.01 | 49 242 | 19 | −1.25 | 51 963 | 50 563 |
| 0.003 | 13 992 | 17 | −1.27 | 14 790 | 14 498 |
| **0.001** | 4276 | **5** | −1.68 | 4668 | 4527 |
| **0.0003** | 1087 | **7** (2 empates) | −1.67 | 1223 | 1223 |
| 0.0001 | 255 | 11 (2 empates) | −1.47 | 303 | 333 |

- **P1 (típicos) FALSO:** rank 5 e 7 de 201 a δ = 0.001 e 0.0003 (limiar [11, 191]); |z| < 3 em todos (z −1.2 a −1.7). Pela letra: extremos **por rank** à escala fina, não por z.
- **P2 (CG mais perto) FALSO:** a δ = 0.1 e 0.01 o Cramér puro fica mais perto dos primos (3689 e 1321) do que o CG (26 821 e 2721). A série singular **afasta** a contagem dos primos.
- **P3 (largura) VERDADEIRO:** corr(sd(ln m), N_acc^>) = −0.65 na nuvem CG (Cramér −0.80).

⇒ **25.001**: *«só largura»*. C₀: primos 0, CG mediana 162, Cramér 313.

## 3 — O que os dados dizem (documental, calculado depois — não adjudica)
1. **A nuvem CG tem sistematicamente mais quase-coincidências do que os primos a todo o δ** (medianas 5 % acima a δ = 0.1, 9 % a 0.001), com o mesmo perfil (KS 0.060) e a mesma largura (0.01 em sd). N18 e N19 satisfeitas e o rank é extremo à escala fina: **a contagem lê mais do que perfil e largura.**
2. **Não são os compostos:** o número de compostos por alfabeto CG (mediana 30 de 100) correlaciona 0.07 com N_acc^> a δ = 0.001; os 20 alfabetos com menos compostos dão 4581, os 20 com mais 4661 — ambos acima dos 4276 dos primos.
3. **É o espaçamento local:** corr(gap mediano em ln entre membros consecutivos, N_acc^>) = **−0.53** dentro da nuvem; gap mediano dos primos 0.0235 vs CG 0.0221. Os candidatos CG são os 144 inteiros ≤ 541 coprimos com 30 (97 primos + 47 compostos); a nuvem tira 97 deles — quase o conjunto inteiro — e o subconjunto «primos» tem os membros consecutivos mais afastados do que um subconjunto aleatório do mesmo tamanho. É a **correlação de pares** do alfabeto (estrutura de gaps), a mesma coisa a que o RDELTA-SCAN atribuiu os ranks 195/182 contra antichains («a difference in the gap structure … not pursued»).
4. **Aposta perdida (5.ª):** o default «primos típicos» (C289) falhou — pela primeira vez num nulo que cumpre N18 e N19. Não se emenda nada (N17).

## 4 — Leitura
1. **O controlo que o A dizia «not reported» está reportado, e não diz o que a aposta dizia.** Na nuvem Cramér–Granville os primos têm **menos** quase-coincidências de produto do que 194–196 dos 200 alfabetos à escala fina (δ ≤ 10⁻³), com perfil e largura casados. Isto **não** licencia «os primos são extremos» como propriedade aritmética: a razão candidata é nomeada (espaçamento local / correlação de pares, −0.53) e não foi testada com nulo próprio.
2. **Norma (candidata N22, prateleira com a N21):** as contagens de quase-coincidência a δ fino lêem a **correlação de pares** do alfabeto, não só a densidade (N19) e a largura (N18); um nulo para uma frase «prime» sobre N_acc(δ) teria de casar também a distribuição de gaps consecutivos em ln (e.g., CG condicionado ao histograma de gaps dos primos, ou permutação de gaps). Sem isso, o rank 5/201 é uma leitura de espaçamento.
3. The singular-series controls matched the log-density profile and width (KS 0.06, SD 1.183 versus 1.195). The prime count ranked 5–7 of 201 for δ ≤ 10⁻³, with z around −1.7. The median of the cloud exceeded the prime count at every δ. The count correlated at −0.53 with the median consecutive gap in log m. This motivates a control for local spacing.
4. **O que o EXP acrescentou:** o primeiro nulo que passa N18 e N19 e ainda assim separa os primos — o que mostra que a hierarquia de nulos (densidade → largura → correlação de pares) tem pelo menos um degrau acima do que a norma exigia.

## 5. Follow-up
[CG-02](RESULT_CG02.md) also matched consecutive-gap deciles.
