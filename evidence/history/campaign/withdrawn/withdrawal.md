# Bloco 2D "φ_late" — RETIRADO do Paper A em 2026-08-09

**Nada aqui foi apagado.** Este arquivo contém o texto integral das oito seções
removidas do corpo de `A_Unified_Arithmetic-Spectral_Framework.txt`
(linhas 3158–3854 da versão `.pre_2d_quarantine_20260809`, 697 linhas), preservado
verbatim em `_bloco2d_raw.tex` e reproduzido na §4 abaixo.

Motivo da retirada: **não é falta de proveniência — é proveniência encontrada que
refuta o controlo principal do bloco.**

---

## 1. O ancestral foi localizado

`Original DRAFT/para verificar/NovaPrimeSpectral_v7.py` é o modelo descrito no
§Overview do bloco: ETDRK4 2D (Cox–Matthews 4ª ordem), dois campos acoplados
`φ(x,y,t)` e `ψ(x,y,t)`, difusão, saturação `0.5(1+tanh ψ)`, dealiasing em todos
os termos, remoção de drift DC.

Os dois outros candidatos — `prime_forcing_comparison_v4.py` e `_rev5.py` — **não
são o modelo**: são síntese direta em Fourier (`field_ft = amplitude * noise`)
seguida de ajuste de inclinação espectral. Não têm evolução temporal, logo não
podem produzir nenhuma quantidade "late-time".

### O que existe e o que não existe

| no texto do bloco | em `NovaPrimeSpectral_v7.py` |
|---|---|
| `σ_n` | ✅ `sigma_p = 0.08 * (p ** -self.gamma)` (linha 82) |
| `F(k) = Σ Aₙ exp(−(k−kₙ)²/2σₙ²)` | ✅ linha 84, literalmente |
| `φ_late` | ✅ campo `self.phi`, `history['phi_mean']` |
| `‖F‖ = 1` (normalização de potência) | ~ `gaussian_filter(forcing, sigma=0.75)`, não normalização |
| **`kₙ = α pₙ/(1+0.1 gₙ)`** | ❌ `k_target = (alpha*p*scale)/N * k_max` |
| **`Aₙ = pₙ^{−β}/(gₙ+c)`** | ❌ `amp = (p ** -beta)` |

Correção a uma auditoria anterior deste projeto: a nota `%% [PENDENTE 2026-08-09]`
no corpo do paper afirmava que `k_n`, `A_n`, `σ_n`, `F(k)` e `φ_late` "NAO existem
em nenhum script". **Três dos cinco existem.** Só os dois termos de gap não.

## 2. Por que isso invalida o bloco — o nulo estrutural

No `NovaPrimeSpectral_v7`, o forçamento depende **apenas de `p_n`**. Os gaps não
entram em nenhum lugar do cálculo de `F(k)`:

    k_target = (alpha * p * scale) / N * k_max      # só p
    sigma_p  = 0.08 * (p ** -gamma)                 # só p
    amp      = (p ** -beta)                         # só p

Consequência imediata: o experimento central do bloco — pareamento natural
`(pₙ, gₙ)` contra pareamento embaralhado `(pₙ, g_{π(n)})` — **é impossível nesse
código**. Não há `g` para permutar. Para qualquer permutação π, `F(k)` é
bit-idêntico, logo

    φ_P ≡ φ_S      exatamente, em toda realização, para todo π.

O código prediz **diferença zero**. O bloco reporta

    ⟨φ_P⟩ = 0.01515,  ⟨φ_S⟩ = 0.01937,  p ∼ 10⁻⁹,  d ≈ 1.17

sobre 40 realizações. **Esses números não podem ter saído deste código.**

Pela mesma razão, os controlos de ordenação (D/I/C — gaps ordenados crescente,
decrescente, deslocados circularmente) e toda a §Correlation-Length Analysis via
Circular Shifts são igualmente nulos por construção: todos operam sobre a
sequência de gaps, que o forçamento não lê.

Os controlos de **distribuição** (S/R/G/E/Un/Z) sobrevivem melhor apenas na
aparência: eles alteram gaps, que o forçamento também ignora. Um resultado como
`φ_late(Un) ≈ φ_late(P)` é o esperado sob o nulo, não evidência.

## 2b. Pior: no `v7` o forçamento aritmético é **identicamente zero**

O `v7` constrói a grade de números de onda com

    kx = np.fft.fftfreq(N)        # SEM o argumento d=

o que devolve ciclos por amostra, `|k| ≤ √2/2 = 0.7071`. Mas os alvos são
calculados na convenção da outra família de scripts:

    k_max    = N/2 = 64
    k_target = (alpha * p)/N * k_max = 1.6 * p        # alpha = 3.2, N = 128

Para os 45 primos usados (2 … 197), `k_target` vai de **3.20 a 315.20** — todos
fora de uma grade que termina em **0.7071**. As larguras são `σ_p = 0.08·p^{−0.35}`
∈ [0.013, 0.063], e a máscara é `|K − k_target| < 4σ_p`.

Reprodução exata de `_compute_prime_force_base()`:

| p | `k_target` | `σ_p` | `4σ_p` | `min\|K−k_target\|` | células atingidas |
|---|---|---|---|---|---|
| 2 | 3.200 | 0.06277 | 0.25107 | 2.493 | **0** |
| 3 | 4.800 | 0.05446 | 0.21785 | 4.093 | **0** |
| 5 | 8.000 | 0.04555 | 0.18218 | 7.293 | **0** |
| 197 | 315.200 | 0.01259 | 0.05036 | 314.493 | **0** |

**Células atingidas somando os 45 primos: 0.** Logo `prime_force_base ≡ 0`, e
`gaussian_filter` de um array nulo permanece nulo. Em `_nonlinear_terms`, o termo
`self.lambda_prime * force_hat` é identicamente zero.

**O modelo integra, mas sem nenhum forçamento aritmético.** Todos os canais
(P, S, R, G, E, Un, Z) são o mesmo sistema não-forçado, diferindo apenas pela
semente do gerador.

Nenhum valor admissível de α o salva: para `p = 197` cair na grade seria preciso
`α ≤ 0.0072`, contra o canónico `3.2` e o intervalo declarado `[2.5, 4.0]` — um
fator de 350 a 550.

### A família dividida

O bug é **exclusivo do `v7`**. Os outros três scripts usam
`fftfreq(N, d=1.0/N)`, que dá `|K| ≤ 362` para `N = 512`, e aí `k_target ∈
[3.2, 315.2]` cai **dentro** da grade. Diferença de exatamente um fator `N`.

| script | grade `K` | forçamento | evolução temporal | pode dar `φ_late`? |
|---|---|---|---|---|
| `prime_forcing_comparison_v4.py` | `[0, 362]` ✅ | funciona | ❌ síntese de Fourier | **não** |
| `prime_forcing_comparison_rev5.py` | `[0, 362]` ✅ | funciona | ❌ síntese de Fourier | **não** |
| `compare_lambda_prime_refined_v3.py` | `[0, 362]` ✅ | funciona | ❌ síntese de Fourier | **não** |
| `NovaPrimeSpectral_v7.py` | `[0, 0.707]` ❌ | **≡ 0** | ✅ ETDRK4 | **não** |

Os três que forçam corretamente não têm tempo. O único que tem tempo não força.
**Nenhum membro da família pode produzir o bloco** — e a conclusão não depende do
argumento dos gaps da §2, que a reforça mas já não é necessária.

## 3. Classificação

Isto é a mesma classe de erro já catalogada neste projeto com a função de
Möbius: **um funcional provadamente invariante sob a transformação que se
pretende detectar.**

| caso | transformação | funcional | veredicto |
|---|---|---|---|
| μ em `⟨\|T\|^(2k)⟩` | `a ↦ \|a\|` | momentos pares | cego (razão 1.0000) |
| μ em `⟨(Re T)^k⟩` | `a ↦ \|a\|` | momentos ímpares | cego (razão 1.0000) |
| **gaps em `F(k)` do v7** | **`gₙ ↦ g_{π(n)}`** | **`φ_late`** | **cego (idêntico)** |

A regra **Z7** — prova de não-invariância obrigatória antes de pré-registrar uma
métrica — existe por causa dos dois primeiros. Este é o terceiro, e é anterior
a ela.

## 4. Estado e destino

| item | estado |
|---|---|
| as oito seções | **RETIRADO** (visível, com motivo — nunca apagado) |
| `⟨φ_P⟩`, `⟨φ_S⟩`, `p ∼ 10⁻⁹`, `d ≈ 1.17` | **não citáveis** em nenhum paper |
| controlos P/S/R/G/E/Un/Z, D/I/C, shift scan | **não citáveis** |
| o modelo 2D em si (ETDRK4 φ–ψ) | **válido como planta**, reutilizável |
| a pergunta ("o pareamento importa?") | **em aberto** — ver pré-registro |

O bloco **não é recuperável por edição**. Qualquer versão futura tem de vir de uma
campanha nova com um forçamento em que os gaps efetivamente entrem. O desenho
dessa campanha está em
`03.Spectral_Number_Theory/PREREGISTRATION_2D_GAP_FORCING.md`. Ela produzirá
números novos e **não valida retroativamente nenhuma frase abaixo**.

## 5. Núcleo do Paper A: não afetado

C1–C4 (arquitetura de peso por gap, orçamento `S1`, `R_E`/`R_δ`, janela de `k`)
são construídos sobre `T(s) = Σ wₙ pₙ^{−s}` em `{ln p}`, com código travado e
reprodução bit-a-bit verificada. Não têm dependência alguma deste bloco. Idem
T1–T5 e T4′.

---

# Texto integral removido (verbatim)

Abaixo, sem edição, as 697 linhas como estavam no corpo do paper. Já continham os
avisos `%% [PENDENTE]` e `%% [FORMULA NAO REPRODUZIVEL]` inseridos em 2026-08-08/09.

```latex
\section{Local Prime--Gap Structure in a Spectrally Forced Dynamical Model}

\subsection{Overview}

We investigate a two-dimensional nonlinear spectral forcing framework in which
forcing channels are constructed from arithmetic sequences and their associated
gap structures.

The goal is to determine whether distinct arithmetic organizations
produce measurable differences in the dynamics of a forced nonlinear field,
not to establish properties of prime numbers outside the model.

The model evolves two coupled fields, $\phi(x,y,t)$ and $\psi(x,y,t)$,
under diffusion, nonlinear saturation, and an externally imposed spectral
forcing derived from arithmetic sequences.

Throughout this work we focus on the late-time amplitude

\[
\phi_{\mathrm{late}},
\]

which serves as a proxy for residual growth and dynamical instability.

Smaller values of $\phi_{\mathrm{late}}$ correspond to a more controlled
and less amplified evolution.



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% [PENDENTE 2026-08-09] O forcamento 2D descrito abaixo, e TODO o bloco de
%% secoes que dele depende (Initial Gap-Distribution Controls; Prime--Gap Pairing
%% Experiments; Order-Structure Controls; Correlation-Length Analysis; Robustness
%% Analysis; Conclusions from the Dynamical Pairing Experiments), usa
%%     k_n = alpha p_n/(1+0.1 g_n),   A_n = p_n^-beta/(g_n+c),   sigma_n,
%% que NAO existem em nenhum script do repositorio. O codigo arquivado
%% (Original DRAFT/para verificar/{prime_forcing_comparison_v4,rev5}.py,
%%  NovaPrimeSpectral_v7.py) implementa
%%     k_target = alpha*p/N*k_max,  sigma_p = sigma0*p^-gamma,  amp = p^-beta
%% -- SEM termo de gap. Os resultados de phi_late deste bloco nao sao
%% reproduziveis a partir do codigo disponivel.
%% ACAO NECESSARIA: reconciliar com o codigo ou remover o bloco inteiro.
%% Nao e o mesmo objeto da secao \ref{sec:arithmetic-spectral-forcing}, que foi
%% reescrita e verificada.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

\subsection{Two-dimensional forcing model (UNVERIFIED --- see note above)}
\label{sec:2d-forcing-unverified}

Each arithmetic element $p_n$ is associated with its \emph{preceding} gap

\[
g_n = p_n - p_{n-1}\quad (n\ge2),\qquad g_2 = 1,
\]

in the same convention used throughout the paper (Section~\ref{sec:def-T-v1}).

%% [REVISAO 2026-08-08] Convencao unificada aqui: este paragrafo dizia
%% g_n = p_{n+1} - p_n (gap SEGUINTE), unica ocorrencia divergente das sete
%% declaracoes de gap precedente no resto do texto. A troca nao e cosmetica:
%% no ponto de design muda max|dw| = 0.79, S1 4.654 -> 4.184, floor 10% -> 12%.
%% ATENCAO SEPARADA: as formulas k_n e A_n abaixo NAO foram localizadas em
%% nenhum script do repositorio. O codigo arquivado do forcamento 2D
%% (Original DRAFT/para verificar/{prime_forcing_comparison_v4,rev5}.py,
%% NovaPrimeSpectral_v7.py) implementa
%%     k_target = alpha*p/N * k_max,  sigma_p = sigma0*p^-gamma,  amp = p^-beta
%% ou seja SEM qualquer termo de gap. Reconciliar formulas e numeros
%% (phi_late, controles P/S/R/G/E/Un/Z) antes de submeter esta secao.

The spectral forcing is generated through target wavenumbers

\[
k_n
=
%% [FORMULA NAO REPRODUZIVEL 2026-08-09] k_n / A_n abaixo nao existem em
%% nenhum script; ver nota em \ref{sec:2d-forcing-unverified}. NAO CITAR.

\frac{\alpha p_n}{1+0.1g_n},
\]

together with amplitudes

\[
A_n
=
\frac{p_n^{-\beta}}{g_n+c},
\]

where $c>0$ is an amplitude regularization parameter.

The total forcing field is then obtained by superposition of localized
spectral bands,

\[
F(k)
=
\sum_n A_n
\exp\left(
-\frac{(k-k_n)^2}{2\sigma_n^2}
\right).
\]

The forcing is normalized so that

\[
\|F\|=1,
\]

ensuring that all channels inject the same total spectral energy.

Consequently, observed differences originate from the internal organization
of the arithmetic data rather than simple energy imbalance.

\section{Initial Gap-Distribution Controls}

\subsection{Motivation}

A natural first question is whether any apparent advantage of prime-based
forcing can be explained solely by the distribution of the gaps.

To test this, we constructed several control channels:

\begin{itemize}
\item Prime gaps (P)
\item Shuffled prime gaps (S)
\item Resampled prime gaps (R)
\item Constant gaps (G)
\item Exponential gaps (E)
\item Uniform gaps with the same mean (Un)
\item Zeta-like spacings scaled to the same mean (Z)
\end{itemize}

All channels were normalized to identical forcing power.

\subsection{Results}

The experiments show that the gap distribution alone does not explain
the observed stability differences.

Uniform gaps with the same mean as the prime gaps performed nearly
as well as the prime channel,

\[
\phi_{\mathrm{late}}(\mathrm{Un})
\approx
\phi_{\mathrm{late}}(\mathrm{P}),
\]

while constant-gap forcing produced substantially larger late-time growth.

Similarly, exponential gap distributions generated increased amplification.

These observations suggest that moderate variability in the gap sequence
is beneficial, whereas both highly ordered and highly dispersed gap
structures degrade performance.

However, these controls did not isolate a unique dynamical advantage of
the natural pairing over all shuffles; later density$+$log $R_\delta^{S1}$
audits treat shuffle as an order control (not a claim that gap beats
shuffle on triad leakage).

\section{Prime--Gap Pairing Experiments}

\subsection{Hypothesis}

The next hypothesis was that the dynamics depend not only on the gaps
themselves, but also on how each gap is paired with its corresponding prime.

To test this idea, we compared:

\begin{enumerate}
\item Natural pairing:
\[
(p_n,g_n)
\]
\item Shuffled pairing:
\[
(p_n,g_{\pi(n)})
\]
where $\pi$ is a random permutation.
\end{enumerate}

Importantly, both channels contain exactly the same gap values.

Only the pairing is changed.

\subsection{Results}

Across 40 independent realizations, the natural prime-gap pairing
consistently produced lower late-time amplitudes than the shuffled version.

Typical values were

\[
\langle \phi_P \rangle
=
0.01515,
\]

and

\[
\langle \phi_S \rangle
=
0.01937.
\]

Statistical analysis yielded

\[
p \sim 10^{-9},
\]

with

\[
d \approx 1.17,
\]

indicating a robust and repeatable effect.

This result demonstrates that preserving the natural association between
primes and their corresponding gaps provides information not captured by
the marginal gap distribution alone.

\section{Order-Structure Controls}

\subsection{Artificial Correlation Tests}

To determine whether the effect was merely due to increasing correlation
or mutual information between primes and gaps, additional channels were
constructed:

\begin{itemize}
\item Increasingly sorted gaps (D)
\item Decreasingly sorted gaps (I)
\item Circularly shifted gaps (C)
\end{itemize}

These channels artificially modify the ordering structure without changing
the underlying set of gap values.

\subsection{Results}

Sorted channels generated large values of

\[
\mathrm{corr}(\log p,g)
\]

and mutual information,

yet they failed to improve stability.

In particular, the anti-aligned channel (I) yielded the worst dynamical
performance despite having very large information-theoretic measures.

Thus,

\[
\text{stability}
\neq
f\left(\mathrm{MI}(p,g)\right)
\]

in any simple sense.

The model appears to respond to the natural arithmetic organization rather
than to maximized correlation produced by artificial sorting.

\section{Correlation-Length Analysis via Circular Shifts}

\subsection{Method}

To identify the spatial scale of the effect, the gap sequence was
circularly shifted by increasing amounts.

For each shift $s$, we measured

\[
\phi_{\mathrm{late}}(s).
\]

The shift operation preserves:

\begin{itemize}
\item Gap distribution
\item Mean
\item Variance
\item Higher moments
\item Spectral energy
\end{itemize}

while disrupting local prime-gap organization.

\subsection{Results}

The natural sequence ($s=0$) consistently produced the lowest amplitude.

A displacement of only one or two positions caused a large degradation:

\[
\phi_0
<
\phi_1
<
\phi_2.
\]

The strongest degradation occurred near

\[
s=2.
\]

Multi-seed experiments showed extremely small $p$-values and effect sizes
far exceeding conventional significance thresholds.

These results indicate that the model is sensitive to short-range
organizational features of the prime-gap sequence.

\subsection{Effective Correlation Length}

Using

\[
D(s)=\phi(s)-\phi(0),
\]

and

\[
C(s)=\frac{D(s)}{\max D},
\]

we estimate an effective correlation scale of approximately

\[
\xi \approx 1\text{--}2
\]

gap units.

Most of the advantage of the natural ordering is lost after only one or
two displacements.

This is consistent with a short-memory operator acting on local arithmetic
structures.

\section{Robustness Analysis}

To verify that the phenomenon was not a parameter artifact,
the experiment was repeated across variations of

\[
\alpha,\beta,\gamma,N,M,
\]

as well as the amplitude regularizer

\[
%% [FORMULA NAO REPRODUZIVEL 2026-08-09] k_n / A_n abaixo nao existem em
%% nenhum script; ver nota em \ref{sec:2d-forcing-unverified}. NAO CITAR.

A_n=\frac{1}{g_n+c}.
\]

In all tested configurations:

\[
\phi_0
<
\phi_1
<
\phi_2.
\]

The effect remained statistically significant and qualitatively unchanged.

Furthermore, increasing the prime count from

\[
M=40
\]

to

\[
M=320
\]

did not eliminate the effect.

The observed difference remained approximately constant.

This behavior is consistent with a local mechanism rather than an
asymptotically growing artifact.

\section{Conclusions from the Dynamical Pairing Experiments}
\label{sec:dyn-pairing-conclusions}

The experiments support the following statement:

\begin{quote}
The model exhibits a robust sensitivity to the natural local pairing between consecutive primes and their associated gaps. Small perturbations of this ordering systematically increase the late-time field amplitude, even when the marginal gap distribution remains unchanged.
\end{quote}

The effect:

\begin{itemize}
\item survives parameter sweeps,
\item survives amplitude regularization changes,
\item survives scaling of the prime set,
\item cannot be explained by mean gap,
\item cannot be explained by gap variance,
\item cannot be explained by mutual information alone,
\item cannot be explained by simple correlation measures.
\end{itemize}

The evidence suggests that the forcing operator responds to local
organizational properties of the ordered prime-gap sequence.

A concise phenomenological description is

\[
\phi
\approx
f(
g_{n-1},
g_n,
g_{n+1},
p_n,
p_{n+1}
),
\]

rather than

\[
\phi \approx f(g_n)
\]

or

\[
\phi \approx f(p_n)
\]

in isolation.

The present results establish a stable property of the proposed spectral
forcing framework only; no claims are made about physical prime-number
effects outside the model itself.

\section{Local Prime--Gap Ordering and Spectral Sensitivity}

\subsection{Motivation}

Previous experiments indicated that the dynamical behavior of the proposed
spectral forcing framework depends not only on the distribution of prime gaps,
but also on the manner in which those gaps are associated with individual
primes.

Initial controls based on shuffled, resampled, uniform, exponential and
zeta-like spacing distributions suggested that marginal statistics such as
the mean gap, variance, skewness or kurtosis were insufficient to explain
the observed differences in stability.

This motivated a systematic investigation of the role played by the
ordered prime-gap sequence

\[
\{(p_n,g_n)\},
\]

where

\[
g_n = p_n - p_{n-1}\quad (n\ge2),\qquad g_2 = 1
\]

is the preceding gap, as elsewhere in the paper.

%% [REVISAO 2026-08-08] convencao unificada (era p_{n+1}-p_n). O multiset de
%% gaps e o mesmo a menos de um deslocamento de indice, logo os controles de
%% distribuicao (R/G/E/Un/Z) sao praticamente insensiveis; o que muda e o
%% PAREAMENTO (p_n, g_n) -- exatamente o objeto do controle de shuffle (S).

The central question is whether the forcing operator is sensitive only to
gap statistics or whether it responds to the local arithmetic organization
of the sequence itself.

\subsection{Prime--Gap Pairing}

The forcing operator assigns to each prime-gap pair a target spectral mode

\[
k_n
=
\frac{\alpha p_n}
%% [FORMULA NAO REPRODUZIVEL 2026-08-09] k_n / A_n nao existem em nenhum
%% script; ver \ref{sec:2d-forcing-unverified}. NAO CITAR.
     {1+0.1g_n},
\]

and a corresponding amplitude

\[
A_n
=
\frac{p_n^{-\beta}}
     {g_n+c}.
\]

The total forcing is normalized to satisfy

\[
\Vert F\Vert =1,
\]

ensuring that all comparisons are performed under equal spectral energy.

To isolate the role of ordering, multiple controls were constructed in which
the gap values themselves were preserved while their association with primes
was altered.

The most important controls were:

\begin{itemize}
\item Natural pairing:
\[
(p_n,g_n)
\]
\item Shuffled pairing:
\[
(p_n,g_{\pi(n)})
\]
\item Circular shifts:
\[
(p_n,g_{n+s})
\]
\item Sorted gap sequences.
\end{itemize}

These transformations preserve the gap distribution itself and therefore
remove explanations based solely on marginal statistics.

\subsection{Robust Pairing Effect}

Across multiple realizations and parameter sweeps, the natural pairing
systematically produced lower late-time field amplitudes than shuffled or
shifted variants.

The observed effect survived variations in

\[
\alpha,\;
\beta,\;
\gamma,\;
N,\;
M,
\]

as well as changes in the amplitude regularization parameter \(c\).

For all tested configurations,

\[
\phi_0
<
\phi_1
<
\phi_2,
\]

where

\[
\phi_s
=
\phi_{\mathrm{late}}(\text{shift}=s).
\]

The persistence of this ordering across all tested parameter sets indicates
that the phenomenon is a stable property of the forcing framework rather
than an artifact of a particular numerical configuration.

Furthermore, the effect does not disappear when the number of included
primes increases from

\[
M=40
\]

to

\[
M=320.
\]

The degradation

\[
D_1
=
\phi_1-\phi_0
\]

remains approximately constant over this range, suggesting a local
mechanism rather than a finite-size truncation artifact.

\section{Correlation-Length Analysis}

\subsection{Shift Scan}

To determine the spatial scale of the effect, a fine circular-shift scan
was performed.

The gap sequence was displaced by an integer shift \(s\), and the
corresponding late-time field amplitude was measured.

The resulting curve shows a clear minimum at

\[
s=0,
\]

corresponding to the natural ordering.

Small displacements produce an immediate degradation of the dynamics.

In particular,

\[
\phi(1)>\phi(0),
\]

and

\[
\phi(2)>\phi(1).
\]

The strongest degradation occurs near

\[
s \approx 2.
\]

This behavior is reproducible across seeds and parameter choices.

\subsection{Effective Correlation Scale}

Defining

\[
D(s)=\phi(s)-\phi(0),
\]

and normalizing according to

\[
C(s)
=
\frac{D(s)}
     {\max D},
\]

the largest degradation is observed near

\[
s=2.
\]

The normalized degradation falls rapidly with displacement and reaches
the characteristic scale

\[
C(\xi)=e^{-1}
\]

at approximately

\[
\xi \sim 1\text{--}2
\]

gap units.

This indicates that any local ordering sensitivity of the forcing channel
associated with the natural prime-gap sequence is encoded primarily within
a very short-range structure (an exploratory dynamical observation, not a
claim of arithmetic confinement).

The forcing operator therefore appears to possess an effective memory
length of only a few neighboring gaps.

```
