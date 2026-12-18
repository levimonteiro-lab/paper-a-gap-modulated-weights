# Two-dimensional gap forcing · Historical protocol · 9 August 2026

Public scientific extract · Original record SHA-256 ⟨80dacd3d266b2d11219b6ae728a517b2790bea740d8fd3fe846a8ce17e84c1a4⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

The planned comparison required raw CSV data, metadata, frequency-band checks and recorded seeds. It was diagnostic, independent of the spectral evidence for C1. The primary outcome and the forcing construction were fixed before the comparison.

# CAMPAIGN-2D — o pareamento primo–gap tem consequência dinâmica?

**Status: `RUN COMPLETE` 2026-08-13 · EXP-2D-0 GREEN · full n=40 P1+P2 · H1 FAIL+FAIL → nulo limpo.**  
Congelado 2026-08-09. Live: `03.Spectral_Number_Theory/campaign_2d/`. Result: `campaign_2d/out/RESULT_CAMPAIGN_2D.md`.

## Plantas

| | planta | ficheiro | papel | status |
|---|---|---|---|---|
| **P1** | Plasma Onsager de vórtices pontuais | `SCRIPT Testado e organizado/ZetaFlow Engine/ZetaRadiant_Plasma_Onsager_Engine_V2/` | **primária** | `READY` |
| **P2** | Campo 2D ETDRK4, `φ`/`ψ` | live: `campaign_2d/nova_prime_spectral_p2.py` (orig. `Original DRAFT/.../NovaPrimeSpectral_v7.py`) | **réplica** | **`READY`** (EXP-2D-0 GREEN 2026-08-13) |

`BLOCKED` não é «quase réplica». Enquanto o `EXP-2D-0` não ficar verde nas
asserções de suporte **e** de não-invariância, **P2 não conta como réplica** e a
campanha corre com uma planta só — caso em que a matriz de veredictos não se
aplica e o resultado é de P1, rotulado como tal.

**Update 2026-08-13:** `EXP-2D-0` GREEN em P1 e P2 (`campaign_2d/out/EXP_2D_0_*`).
P2 conta como réplica. P1 partial (n=8) em `out/RESULT_CAMPAIGN_2D_P1_partial.md`.
Full P1+P2 n=40 ainda por correr.

**Porquê P1 como primária.** RK4 explícito, paredes inelásticas, três sementes
já cabladas, e sobretudo o padrão `mode_flags` — os braços novos entram como
extensão do desenho existente, não como reescrita. E **não tem o bug do
forçamento identicamente nulo** que o P2 tem.

**P2 exige correcção antes de correr.** `fftfreq(N)` sem `d=` dá `|K| ≤ 0.707`
contra alvos em `[3.2, 315.2]`: zero células atingidas nos 45 primos. Enquanto
não passar a asserção de suporte da §2, **P2 não corre**.

### As duas plantas não partilham forçamento — partilham o vector de pesos

P1 força no **tempo** (multi-tom na aceleração); P2 força no **espaço**
(espectral em Fourier). Não é o mesmo código nem a mesma equação.
O que é comum é `w_n(k)` aplicado ao conjunto de modos natural de cada planta.

**Cada planta mantém o seu mapa de frequências e declara-o:**

| planta | frequência | banda | razão |
|---|---|---|---|
| P1 | `p·ln p` (como está) | `[1.39, 55.94]` | 40× |
| P2 | afim de `ln p` para a banda de `K` | ver §1 | — |

Z8 fica satisfeito **dentro** de cada planta: os braços partilham o conjunto de
frequências por construção. **Nunca se compara um escalar de P1 com um de P2.**
O que se compara entre plantas é a **ordenação dos braços**.

**Z8 aqui não exige a mesma banda física entre P1 e P2** — exige a mesma
*lógica* que o Paper C já usou ao não igualar Thomson a N-corpos em valor
absoluto: as duas plantas partilham a estrutura do drive, não a escala.
A concordância que interessa é `gap ≷ unif ≷ shuf` dar a mesma ordem nas duas,
por Spearman sobre a ordenação — não os valores coincidirem.

## Regra de decisão entre plantas — fixada antes de correr

| P1 | P2 | veredicto | o que se escreve |
|---|---|---|---|
| passa | passa | **replicado** | efeito de ordenação em dois sistemas físicos sem nada em comum além da estrutura do drive |
| falha | falha | **nulo limpo** | uma linha no suplemento; fecha a pergunta |
| passa | falha | **discordância** | reporta-se a discordância **como resultado** |
| falha | passa | **discordância** | idem |

**A discordância não se resolve escolhendo.** É informação: diz que o efeito é
específico da planta e não da arquitectura do forçamento — que é o contrário do
que a campanha quer estabelecer. Texto obrigatório, fixado agora:

> *The effect depends on the dynamical plant and does not transfer; no design
> rule is derived.*

Nenhuma das duas plantas pode ser corrida, vista, e depois declarada
«a que interessa». Ambas entram no relatório, com os seus números, qualquer
que seja a célula da matriz.

## O que a campanha **não** toca — separação fixada antes de correr

| resultado | o que **não** autoriza |
|---|---|
| **PASS** | não promove wells; não promove Möbius; **não altera `w_n(k)` no Paper A** |
| **nulo** | não enfraquece `R_E` / `R_δ` canónicos — são *toys* |
| **discordância** | idem; e não permite eleger a planta que passou |

`C1`–`C4` assentam no audit espectral canónico e **não se movem** com esta
campanha, em nenhuma direcção. O 2D não promove o núcleo nem o desmente:
mede outra coisa, num sistema não-linear, porque o **Z10** garante que a
ordenação é invisível a qualquer observável linear sob `S1` com `w > 0`.

**P2 só conta como réplica** depois do desbloqueio **e** do `EXP-2D-0` verde.
Antes disso não entra na matriz.

---

# EXP-2D-NEW — desenho comum às duas plantas

**Status: `PRE-REGISTERED, NOT RUN`.** Data de congelamento: 2026-08-09.

| campo | valor |
|---|---|
| **Objectivo** | decidir se a associação `(pₙ, gₙ)` — e não apenas a distribuição marginal dos gaps — tem consequência no comportamento tardio de um sistema não-linear sob orçamento fixo, em duas plantas independentes |
| **Forcing** | `wₙ(k) = max(1 + k·gₙ/ln pₙ, 0.05)`, `g` **precedente**, `g₁ = 1`, `k = −0.5` |
| **Budget** | **`S1`** — `S1(w) = Σ\|wₙ\|pₙ^{−1/2}` reescalado ao `S1_REF` do braço gap. Escolha única, não comparativo *(justificação abaixo)* |
| **Planta P1** | Plasma Onsager, `ZetaRadiant_Plasma_Onsager_Engine_V2.py`, com `p^{−0.5}` **substituído** por `w_n(k)`; `N = 50` iões, `t_max = 25`, RK4 |
| **Planta P2** | ETDRK4 `NovaPrimeSpectral_v7.py`, campos `φ`/`ψ`, forçamento **substituído**; `N = 128`, `dt = 0.04`, `n_steps = 4000`; **só depois do fix de `fftfreq`** |
| **seeds** | `20260809 + s`, as mesmas em ambas as plantas |
| **Braços** | `gap` \| `uniform` \| `shuffle-gaps` \| `random-band` *(controlo de posição, Z3)* — idênticos nas duas plantas |
| **M1 (P1)** | `E_kin` tardia, mediana sobre realizações |
| **M1 (P2)** | `φ_late = ⟨\|φ\|⟩` sobre os últimos 20% dos passos, mediana |
| **M2** | `max\|φ\|` (P2) / raio máximo e colisões de parede (P1) — gate de estabilidade, **não** observável de claim |
| **Controlos** | `uniform` + `shuffle`, **N_shuf ≥ 20 smoke / ≥ 50 figura**; floor ≤ 20% |
| **P1-hip** | `mediana(M1(gap)) < percentil-5(M1(shuffle))`, permutação unicaudal, `p < 0.01` — **avaliada separadamente em cada planta** |
| **Falha em ambas** | ⇒ o 2D **não promove C1**; `EXCLUDE`/`DIAGNOSTIC`, uma linha no suplemento |
| **Discordância** | ⇒ reportada como resultado; ver a regra entre plantas acima |

| **Não-claims** | RH; wells ops; Möbius como drive; *"o 2D confirma o Paper A"* sem linha PASS |

### Ganho colateral em P1, independente do resultado

Trocar `p^{−0.5}` por `w_n(k)` sobe a participação espectral de
**`m_eff` 2.54 → 4.60** nos mesmos 8 primos. É o botão 1 da regra de projecto
aplicado, e vale por si mesmo — mas **não conta como resultado desta campanha**,
que é sobre ordenação, não sobre participação.

### Escolha de orçamento — porquê `S1` e não native

`P` e `shuffle` **não têm o mesmo `S1`**: sob permutação dos gaps, cada `pₙ`
recebe outro `gₙ`, logo `wₙ` muda e `Σ|wₙ|pₙ^{−1/2}` muda com ele. Sem
equalização, um efeito de arquitectura fica indistinguível de um efeito de
amplitude — que é exactamente o que C2 existe para separar. Native fica de fora;
se o primário mostrar algo, corre-se native como braço secundário **rotulado**,
nunca na mesma tabela sem etiqueta.

### Invariância — o teste que o bloco retirado falhou

A métrica tem de ser não-invariante sob a transformação que se quer detectar.
Aqui a transformação é `gₙ ↦ g_{π(n)}`, e `wₙ` depende de `gₙ` explicitamente,
logo `F(k)` muda. **Isto é asseverado antes de correr** (§2 abaixo), não assumido.
O claim não é sobre sinal, portanto a cegueira de `⟨|T|^{2k}⟩` a `a ↦ |a|` não
se aplica.

### Reconciliação com a versão de 2026-08-09 (deltas registados)

| item | versão anterior | agora | motivo |
|---|---|---|---|
| orçamento | `Σaₙ² = ref` (potência injectada) | **`S1`** | alinhamento a C2; ver acima |
| ensemble | 40 realizações fixas | **≥ 20 smoke / ≥ 50 figura** | regra histórica |
| nomes dos braços | `P` / `S` / `Un` / `R` | `gap` / `shuffle-gaps` / `uniform` / `random-band` | nomenclatura do template |
| `H2`, `H3` | hipóteses secundárias | mantidas como **secundárias**, sem poder de decisão | `P1` é o único critério de paragem |

Nada foi retirado do desenho abaixo; os deltas acima têm precedência onde
divergirem.

---

# Detalhe do desenho — o pareamento (pₙ, gₙ) importa num campo 2D forçado?

**Estado: escrito, não corrido.** Data de congelamento do desenho: 2026-08-09.
Nada aqui foi medido. Os únicos números presentes são parâmetros de configuração
e limiares de decisão, ambos fixados antes de qualquer execução.

**Este experimento não recupera o bloco retirado.** Ele faz a mesma *pergunta*
com um forçamento diferente, e produzirá números novos. Ver
`Drafting/Paper_A_Arithmetic_Spectral/quarentena/BLOCO_2D_RETIRADO.md`.

---

## 0. Por que existe

A pergunta — *a associação entre um primo e o seu próprio gap carrega informação
dinâmica, para além da distribuição marginal dos gaps?* — nunca foi testada.

O bloco 2D que dizia respondê-la foi retirado por duas razões independentes:
no código ancestral os gaps não entram no forçamento (nulo estrutural), e nesse
mesmo código o forçamento é identicamente zero (alvos fora da grade). A pergunta
sobrevive intacta à retirada. O que faltava era um forçamento em que `gₙ`
efetivamente apareça.

Ele já existe e está travado: os pesos C1.

## 1. Objeto

**Duas plantas. Em ambas: a planta é reutilizada, o forçamento é substituído.**

**P1 — Plasma Onsager** (`ZetaRadiant_Plasma_Onsager_Engine_V2.py`): vórtices
pontuais, Coulomb, Lorentz, arrasto, paredes inelásticas com 50% de dissipação,
RK4. O forçamento aritmético entra como aceleração multi-tom no tempo. Hoje usa
`w = p^{−0.5}` e `amp = F/p`; **é isso que sai**.

**P2 — Campo 2D ETDRK4** (`NovaPrimeSpectral_v7.py`): dois campos acoplados
`φ(x,y,t)`, `ψ(x,y,t)`, difusão, saturação de Landau, termo cúbico, dealiasing
2/3, remoção de drift DC. O forçamento entra em Fourier espacial. **Só corre
depois do fix de `fftfreq` e de passar as asserções da §2.**

Forçamento novo, com os pesos canónicos do Paper A:

```
w_n(k) = max(1 + k·g_n/ln p_n,  0.05)          # C1, floor 0.05
g_n    = p_n − p_{n−1}  (n ≥ 2),   g_2 = 1     # gap PRECEDENTE
k      = −0.5                                   # K_DESIGN
a_n    = w_n / sqrt(p_n)
```

Os `gₙ` entram por `wₙ`, que é o único lugar onde entram — e entram de forma
verificável.

**Mapeamento para a grade.** As frequências vão para a banda por
`as_band_grid`-equivalente, com a banda ancorada em `{ln pₙ}` reescalada ao
suporte real de `K`:

```
k_n = band_lo + (ln p_n − min ln p)/(max ln p − min ln p) · (band_hi − band_lo)
band_lo = 0.15·K_max,   band_hi = 0.55·K_max
```

Escolha de banda declarada antes de correr, não ajustada depois. `0.55·K_max`
fica abaixo do corte de dealiasing (`1/3` em cada eixo ⇒ `|K| ≤ 0.471·K_max`
seguro em diagonal) — **verificar isto no arranque** e reduzir `band_hi` para
`0.45·K_max` se a asserção falhar. Regra: a banda é a mesma para **todos** os
braços (Z8).

Larguras: `σ_n = σ₀ = 0.02·K_max`, **iguais para todos os modos**. O `σ_p ∝ p^{−γ}`
do código legado acopla largura a `p` e contamina o controlo; fora.

Orçamento: `Σ aₙ² = ref` idêntico entre braços via `equalize_power` (Z2).

## 2. Pré-voo — `EXP-2D-0`, go/no-go em **cada** planta

Três asserções, antes de qualquer dinâmica. **Falha uma ⇒ a planta não corre.**
Sem ajustar parâmetros para as fazer passar.

```
# suporte -- o forcamento existe de facto
assert n_celulas_atingidas > 0,        "suporte vazio"
assert norm(F_gap) > 0,                "forcamento identicamente nulo"

# nao-invariancia (Z7) -- o controlo nao e nulo por construcao
assert not allclose(F_gap, F_shuffle), "controlo nulo por construcao"
report  max|F_gap - F_shuffle| / ||F_gap||   sobre 20 sementes
```

A terceira é a que faltava em 2026 e matou o bloco 2D legado: o forçamento não
lia os gaps que o controlo permutava. A segunda é a que apanha o bug do
`fftfreq` do P2. **P2 falha as duas hoje** — por isso não corre antes do fix.

**Nota sobre a natureza do teste.** Aqui a transformação é `g_n ↦ g_{π(n)}` e
`w_n` depende de `g_n` explicitamente, logo `F` muda. O claim **não** é sobre
sinal, portanto a cegueira de `⟨|T|^{2k}⟩` a `a ↦ |a|` não se aplica.
Mas aplica-se o **Z10**: sob `S1` com `w_n > 0`, qualquer observável **linear**
é cego à ordenação por identidade. É por isso que ambas as plantas são
**não-lineares** — é a única classe onde o efeito pode existir.

## 2b. Prova de não-invariância — detalhe (Z7)

O bloco retirado falhou porque a variável permutada não estava no cálculo.
Portanto, **primeiro** teste, sem dinâmica nenhuma:

```
F_P = build_forcing(primes, gaps_natural)
F_S = build_forcing(primes, gaps_shuffled(seed))
assert not np.allclose(F_P, F_S),  "controlo nulo por construcao — ABORTAR"
report  max|F_P − F_S| / ||F_P||,   para 20 sementes
```

Também obrigatório, o teste de suporte da §1b do `ZEROS_CLAIM_CHECKLIST`:

```
assert n_celulas_atingidas > 0
assert np.linalg.norm(F_P) > 0
assert band_lo >= K.min() and band_hi <= K.max()
```

**Se qualquer asserção falhar, o run não acontece.** Sem exceção, sem ajuste de
parâmetros para a fazer passar.

## 3. Braços

Todos na mesma banda, mesmo `Σa²`, mesma planta, mesmas sementes.

| braço | construção | papel |
|---|---|---|
| **P** | `(pₙ, gₙ)` natural | tratamento |
| **S** | `(pₙ, g_{π(n)})`, π aleatória | controlo de **pareamento** — mesmo multiconjunto de gaps |
| **Un** | `wₙ ≡ 1` (i.e. `k = 0`) | controlo de **peso** — gaps não entram |
| **R** | `k_n` aleatórios na banda, `aₙ` de P | controlo de **posição** (Z3) |

`S` é o braço que importa: contém exatamente os mesmos valores de gap que `P`,
só o pareamento muda. `Un` calibra a magnitude — dá o tamanho do efeito de
*haver* modulação por gap, contra o de ela estar *corretamente pareada*.

Ensemble: **40 realizações** por braço (sementes `20260809 + s`, `s = 0…39`),
para paridade com o `n` do bloco retirado. `S` usa 40 permutações distintas.

## 4. Observável

Cada planta tem o seu observável tardio. **Nunca se compara o valor de uma com
o da outra** — só a ordenação dos braços.

| | M1 (claim) | M2 (gate) | config |
|---|---|---|---|
| **P1** | `E_kin` tardia, mediana | raio máximo, colisões de parede | `N = 50`, `t_max = 25`, RK4 |
| **P2** | `φ_late = ⟨\|φ\|⟩` nos últimos 20%, mediana | `max\|φ\|` | `N = 128`, `dt = 0.04`, `n_steps = 4000`, `λ_prime = 0.22` |

**Gate de estabilidade:** realização com `NaN`, ou `max|φ| > 10³` (P2), ou raio
além da parede (P1), é marcada `BLOW` e reportada; braços com >5% de `BLOW` não
entram na comparação.

## 5. Predições e regras de decisão — fixadas agora

**H1 (principal).** O pareamento natural produz `φ_late` menor que o embaralhado:

> `mediana(φ_late(P)) < percentil-5(φ_late(S))` sobre as 40 permutações.

Teste: permutação, unicaudal, `p < 0.01`. Tamanho de efeito `d` de Cohen
reportado, sem limiar.

**H2 (magnitude relativa).** O efeito do pareamento é comparável ao efeito de
haver modulação:

> `|φ_late(P) − φ_late(S)| / |φ_late(P) − φ_late(Un)| > 0.25`

Se `H1` passar mas `H2` falhar, o pareamento é real mas marginal face à
modulação — e é assim que tem de ser escrito.

**H3 (posição).** `φ_late(P) < φ_late(R)`, confirmando que a estrutura importa e
não apenas a ocupação da banda.

## 6. Regra de paragem

**Se `H1` falhar, o resultado é publicável e o assunto fecha.** A escrita
obrigatória, decidida agora:

> *Sob forçamento espectral com pesos modulados por gap e orçamento de potência
> fixo, o pareamento entre cada primo e o seu gap não produz diferença detectável
> no comportamento tardio de um campo 2D não-linear (n = 40, p > 0.01). O efeito
> da modulação por gap é [magnitude de `Un`]; o do pareamento é indistinguível
> de zero.*

Nada de segundo braço, nada de reparametrizar, nada de aumentar `n` até passar.

## 7. Escopo — o que um sucesso autoriza

- ✅ "o pareamento `(pₙ, gₙ)` tem consequência dinâmica num campo 2D não-linear,
  sob orçamento fixo, contra o embaralhamento do mesmo multiconjunto de gaps"
- ✅ um **terceiro sistema físico** para a regra de projeto, ao lado da armadilha
  de Coulomb e do N-corpos
- ❌ **não** valida nenhuma frase do bloco retirado, nem os valores `0.01515`,
  `0.01937`, `p ∼ 10⁻⁹`, `d ≈ 1.17`
- ❌ **não** é afirmação sobre primos fora do modelo
- ❌ **não** toca ζ, os zeros, ou a RH
- ❌ **não** altera C1–C4, que não dependem disto

## 8. Risco declarado, antes de correr

Em espaço de Thomson a diferença entre peso por gap e uniforme é real mas
modesta: `R_δ^S1` 0.22461 (gap) contra 0.39082 (uniforme). O `wₙ(k)` do C1 é
uma modulação multiplicativa limitada — floor 0.05, `max|dw| ≈ 0.79`. Num campo
2D com saturação de Landau, que comprime amplitudes, **o efeito pode muito bem
ser nulo.**

Isso é aceitável. O valor deste experimento está em ter uma resposta com
controlo, não em ter uma resposta positiva. `H1` falhar fecha uma pergunta que
está aberta desde o início do projeto.

## 9. Saídas

`campaign2d_P1.csv` e `campaign2d_P2.csv` — um por planta, nunca fundidos.
Por (braço, semente): `M1`, `M2`, status, `S1`, `Σa²`, `band_lo`, `band_hi`,
`n_celulas_atingidas`, `m_eff`, `plant`.

`campaign2d_{P1,P2}_meta.json` — `catalog_info()`, sementes, `k`, floor,
mapa de frequências declarado, banda, `norma_do_forcamento` por braço, hash da
lista de primos, e o resultado das três asserções da §2 **antes** do run (Z5).
Campos do gate de proveniência: `claim_id`, `status`, `protocol`,
`feeds_frozen_text`.

`RESULT_CAMPAIGN_2D.md` — **um relatório para as duas plantas**, escrito contra
as regras da §5/§6 e contra a matriz de decisão entre plantas. As duas entram,
qualquer que seja o resultado. Sem reescrever predições.

## 10. Procedência das regras

Z2 (orçamento), Z3 (controlo aleatório), Z5 (proveniência), Z7 (não-invariância),
Z8 (banda casada) em `METHOD_RULES.md`. A verificação de suporte da §2 é nova e
foi acrescentada ao `ZEROS_CLAIM_CHECKLIST` §1b em 2026-08-09, originada
precisamente pelo forçamento nulo do `v7`.
