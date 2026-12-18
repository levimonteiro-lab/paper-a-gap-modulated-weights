# Description length of arithmetic weights · 3 September 2026

Public scientific extract · Original record SHA-256 ⟨174a92654c754495a6874376e75b7555622670095a0b2e2c221552df4ccaf6e8⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

The comparison with the uniform vector uses the specified amplitude equalization. Any test of compression needs an explicit target response and a coding rule.

**Status:** estudo operacional (2026-08-27). **Não** abrir Paper C/D só para isto.  
**Índice:** `STUDY_ARMS_INDEX.md` · **Pendentes:** `CHECKLIST_STUDY_ARMS.md`  
**Paper:** parágrafo `par:mdl-weights` no A (custo de representação).

**Uma linha:**  
Entre geradores com \(B\) fixo e \(Y\) pelo menos tão bom como o design, qual tem menor comprimento de descrição \(L\)?  
Medir como **MDL com restrição de desempenho** — não como “a aritmética comprime o universo”.

---

## Veredicto

| | |
|--|--|
| Várias vezes o ganho do projecto foi **representação curta**, não dinâmica melhor | **Sim** |
| Isso aproxima MDL / descrição mínima | **Sim** |
| Substitui o Paper A | **Não** |
| Paper novo só para isto | **Não** — um parágrafo no A |
| Experimento novo | Só se comparares **mais geradores** com o mesmo \(L\)-budget |

---

## O que já é compressão (facto, não metáfora)

**Vector livre:**
\[
w=(w_2,w_3,\dots,w_{p_{N}})\in\mathbb{R}^{N_p}
\quad\text{(\(\approx N_p\) números a guardar).}
\]

**Lei de gaps:**
\[
w_p=\max\bigl(1+k\,g_p/\ln p,\;w_{\min}\bigr).
\]

**Descrição:**
\[
(k,\,w_{\min})
\;+\;
\text{o crivo até }P.
\]

O crivo é um programa de tamanho \(O(1)\) em \(N_p\). Os primos não são uma LUT inventada; são um objecto canónico.

| Arquitectura | Comprimento \(L\) | \(Y\) típico no A |
|--------------|-------------------|-------------------|
| uniforme | mínimo (\(k=0\)) | \(R_\delta^{S1}\) pior (0.391) |
| gap +\(k\) | \(O(1)\) + crivo | \(R_\delta^{S1}\) melhor (0.225) |
| shuffle | lei + **permutação** (\(\sim N_p\log N_p\) bits) | no canónico log+density, \(R_\delta\) ainda menor |
| vector livre / \(\psi\) / Fiedler | \(O(N_p)\) ou mais | sem ganho operacional no A |

O shuffle **descomprime**: precisas da permutação além da lei.  
O uniforme é ainda mais curto — e o A já mostrou que **perde** em \(R_\delta\).

**Pergunta certa** (não “a aritmética comprime”):
\[
\text{qual o gerador de menor }L\text{ entre os que atingem um }Y^\star\text{ fixo sob o mesmo }B\text{?}
\]

Sem o \(Y^\star\), o uniforme ganha sempre em \(L\).

---

## Endereços com significado vs LUT

| | |
|--|--|
| **LUT** | índice \(i\) não quer dizer nada; \(w_i\) é um float |
| **Endereço aritmético** | modo = primo \(p\); fase = \(t\ln p\); produto \(pq\) = composto |

A tabela de intermodulação do Braço A2 **não** precisa de dicionário extra: o nome do endereço é o inteiro.

Isto é **compressão de chave**, não de sinal.

- chave curta \(\{p\}\leftrightarrow\{\ln p\}\leftrightarrow\{pq\}\) — **sim**, canónica;  
- sinal curto (menos potência, menos BER, menos \(R_\delta\)) — **só** se o gerador ganhar em \(Y\).

“Endereços com significado” vale para a **chave**. Não autoriza “portanto 5G / IA / RH”.

---

## Ligação aos outros braços

| Braço | Papel |
|-------|--------|
| **A** (orçamento) | \(B=\lVert a\rVert_1=S1\) = gasto. \(L\) = texto que descreve *como* gastas. **Eixos independentes.** |
| **A2** (endereços) | Chave curta = semigrupo \((\mathbb{N},\times)\). Decodificar = outro problema. |
| **B** (RF exemplo) | \(L\) curto da máscara gap-like ≠ ganho PAPR/BER até medires. |
| **3** (este) | Menor \(L\) na classe \(\{Y\le Y^\star,\,B=B^\star\}\)? |

**Shuffle = teste de compressão:** se precisares da permutação para bater o \(Y\), a descrição não era a lei de gaps — era a lei + um seed.

---

## O que isto **não** é

- Teorema de Shannon / taxa-distorção (\(I(X;Y)\), bits por modo).  
- Kolmogorov dos primos (problema aberto; no paper contas o crivo como \(O(1)\) e **dizes isso**).  
- Prova de que gaps são o código óptimo (só comparaste três geradores).  
- Desculpa para meter \(\psi\), Graph A ou zeros como “compressão do espectro”.

---

## Número ilustrativo (não vender como ganho de canal)

\[
L_{\mathrm{gap}}
\approx
\lceil\log_2(\text{níveis de }k)\rceil
+
\lceil\log_2(\text{níveis de floor})\rceil
\quad\text{vs}\quad
L_{\mathrm{free}}=N_p\cdot b.
\]

Ex.: \(N_p=100\), \(b=16\) → \(1600\) bits vs \(\sim 16\). O factor é **real**. Não o vendas como ganho de canal.

---

## Frase canónica (Paper A)

```latex
\paragraph{Arithmetic as a short generator.}
\label{par:mdl-weights}
An unconstrained weight vector has description length
\(\Theta(N_p)\).
The gap law
\(w_p=\max(1+k g_p/\ln p,\,w_{\min})\)
has description length \(O(1)\) plus a prime sieve, which is
canonical rather than stored.
Uniform weights are shorter still (\(k=0\)) but lose on
\(R_\delta^{S1}\) at the audited truncations.
A shuffle of the same gaps restores or alters \(R_\delta\)
only after a permutation is appended, i.e.\ after the
description is no longer the gap law alone.
We do not claim a Shannon coding theorem.
We record that, under a fixed budget \(S1\), the gap generator
is a compact parametric architecture whose operational score
is \(R_E\) and \(R_\delta\), not its bit length.
```

---

## Resposta operacional hoje

- Gap é **mais curto** que o vector livre.  
- Gap é **melhor** que o uniforme em \(R_\delta^{S1}\).  
- Shuffle **complica** \(L\) e, no protocolo canónico, **não** justifica “o emparelhamento ordenado é o código mais curto que funciona”.

---

## Potential extensions, untested

- [ ] **C3-P1** (opcional) Tabela \(L\) vs \(Y\) no supplement (gap / uni / shuffle / free) com \(L\) explícito em bits  
- [ ] **C3-P2** Experimento novo: mais geradores com mesmo \(L\)-budget (ex. \(w_p=p^{k}\) vs gap vs 2 parâmetros aprendidos) → quem ganha em \(R_\delta\) **por bit**  

---
