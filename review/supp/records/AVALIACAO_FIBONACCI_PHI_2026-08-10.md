# Avaliação — §*Primes versus geometric (Fibonacci / φⁿ) order*

**Veredicto: duas partes sobrevivem e uma delas fica mais forte; a claim de
sumário não sobrevive aos nulos.** O confundidor principal — banda e
cardinalidade — **não tem conserto dentro deste desenho**, por razão
estrutural, não por descuido.

Reproduzido e controlado em 2026-08-10. Código: `run_fib_phi_controls.py`
(blocos a/b/c, exit 0, ~40 s).

---

## 0. Declaração de objecto (Z11), antes de qualquer número

| | |
|---|---|
| campo | `Φ_N[A](x) = Σ_{k≤N} A_k^{−1/2} cos(A_k x)` |
| frequências | **os próprios `A_k`** — *não* `log A_k` |
| banda (primos, N=24) | `[2, 89]` |
| banda do Paper A | `[0.693, 3.367]` — `{ln p}` |
| σ da amplitude | 1/2 |
| orçamento | nenhum no texto original; `Σa²` nos controlos |

**Este objecto não é o `T(s)` do Paper A.** Mesmo expoente de amplitude, eixo
de frequência diferente. É o mesmo padrão de `p·ln p` (plasma ZetaFlow) e
`γ·ln γ` (pipeline L-functions) já registado em
`AVALIACAO_L_FUNCTIONS_2026-08-09.md §4`. **Nenhum número atravessa sem mapa
declarado.**

---

## 1. O que sobrevive — e reforçado

### 1a. Fibonacci ≡ φⁿ — a recorrência é suficiente mas não necessária

Sob banda casada, potência igual e cardinalidade igual, as duas famílias
**colapsam**:

| | `env_cv` | `H` | `std(s)` | `resid` |
|---|---|---|---|---|
| fibonacci | 0.750 | 0.216 | **2.105** | **1.559** |
| φⁿ | 0.749 | 0.217 | **2.105** | **1.559** |

Distância no plano `(env_cv, H)`: **`0.024`**, contra `1.941` para primos.

Descritores de espaçamento **idênticos a três casas**. A afirmação da secção —
*«the controlling structure is `A_{k+1}/A_k ~ φ`»* — está certa, e o run
controlado di-lo com mais força que o run cru.

**Esta é a comparação legítima da secção**, porque as duas famílias *são*
comparáveis: mesma lei de crescimento, mesma banda, mesma cardinalidade.

### 1b. Domínio de validade de `w_k` — o melhor resultado do texto

Que `w_k = 1 + k·g_k/log A_k` deixe de funcionar para catálogos geométricos é
**estruturalmente correcto**: para Fibonacci `g_k ~ F_k/φ` e `log A_k ~ k·log φ`,
logo `g/log A` cresce exponencialmente; `k < 0` satura o piso e `k > 0` deixa
alguns modos dominar.

É a primeira declaração explícita de **escopo do `C1`** no corpus: os pesos de
gap são um instrumento adaptado a gaps de primo, e há razão estrutural para
isso. **Deve entrar no Paper A** como limitação declarada.

---

## 2. O confundidor de raiz — e por que não tem conserto

### 2a. O run cru viola `Z8` e `Z3` simultaneamente

| família | banda | modos resolvidos |
|---|---|---|
| primos | `[2, 89]` | **24/24** |
| fibonacci | `[1, 46368]` | **20/24** |
| φⁿ | `[1.6, 103682]` | **18/24** |

Três ordens de grandeza na banda (`Z8`), e cardinalidade efectiva diferente
(`Z3`). A «Numerical caveat» do texto regista o segundo mas trata-o como
incómodo. **É o confundidor:** `H` cresce para primos e satura para Fib porque
Fib **deixa de acrescentar modos resolvidos**, não porque a ordem geométrica
seja mais coerente.

### 2b. As duas correcções possíveis excluem-se

| correcção | o que destrói |
|---|---|
| **mapa afim** para banda comum | a razão constante: `1.6180` → `[1.0004, 1.596]`. Deixa de ser geométrica |
| **truncar** ambas à mesma banda | a cardinalidade: `24 vs 9` em `[2,89]`; `400 vs 19` em `[2,10⁴]` |

E a segunda diverge: `π(x) ~ x/log x` contra `log_φ(x)`. A razão de
cardinalidades **cresce sem limite** com a banda.

| banda | `n` primos | `n` φⁿ | razão |
|---|---|---|---|
| `[2, 89]` | 24 | 9 | 2.7× |
| `[2, 10³]` | 168 | 14 | 12.0× |
| `[2, 10⁴]` | 400 | 19 | 21.1× |

**Primos e famílias geométricas não podem ocupar a mesma banda com a mesma
cardinalidade preservando ambas as estruturas.** A comparação
primo-vs-geométrico é incomensurável por construção, não por escolha de
protocolo.

---

## 3. O run controlado — o que os nulos dizem

Banda `[2, 89]`, `N = 24`, potência equalizada, **com os controlos que
faltavam**:

| família | `env_cv` | `H` | `std(s)` | `resid` |
|---|---|---|---|---|
| primos | 1.190 | 0.302 | 0.454 | 0.395 |
| **aleatório (Z3)** | 0.751 | **0.322** | 0.883 | 0.880 |
| **equiespaçado** | **2.166** | **0.321** | 0.000 | 0.000 |
| fibonacci | 0.750 | 0.216 | 2.105 | 1.559 |
| φⁿ | 0.749 | 0.217 | 2.105 | 1.559 |

Dois resultados contradizem a claim de sumário:

1. **O equiespaçado — regularidade máxima — tem `H = 0.321`**, praticamente
   igual ao aleatório e **acima** dos primos. Logo *«complexidade acompanha a
   irregularidade do espaçamento»* é **falso** sob protocolo controlado.
2. **Os primos são mais regulares que o aleatório**: `std(s) = 0.454` contra
   `0.883`. O enquadramento «primos = ordem irregular» **inverte-se** assim que
   há um nulo aleatório na mesma banda.

**O que de facto separa é o agrupamento / ocupação da banda**, não o eixo
regular↔irregular. Fib e φⁿ têm `std(s) = 2.105` porque, após normalização,
quase todos os modos ficam amontoados numa ponta. `H` baixo é isso.

### Leitura corrigida

| família | o que os dados dizem |
|---|---|
| aleatório | **mais** irregular que os primos; `H` sozinho não prova irregularidade |
| equiespaçado | regularidade máxima **≠** `H` mínimo neste protocolo |
| primos | mais regulares que o aleatório na banda — **não** o extremo irregular |
| Fib / φⁿ | `H` baixo ligado a **modos empilhados numa ponta**, não a «ordem limpa» |

> **A complexidade espectral não se reduz à irregularidade do espaçamento.**

---

## 4. A ablação do modo `2` — negativa, com o controlo correcto

Controlo aplicado: em cada família, remover o modo de **maior `A^{−1/2}`** e
comparar com remover um modo **mediano**.

| família | base | `−maxamp` | `Δ_max` | `−mediano` | `Δ_med` | razão |
|---|---|---|---|---|---|---|
| primos | 0.848 | 1.135 | **0.287** | 0.824 | 0.023 | **12.3×** |
| fibonacci | 0.816 | 0.801 | 0.015 | 0.815 | 0.001 | **19.8×** |
| φⁿ | 0.797 | 0.796 | 0.000 | 0.797 | 0.000 | 2.5× |

Nos primos `i_max` **é** o modo `2` (amplitude `0.707`).

**A razão dos primos (12.3×) não excede a do Fibonacci (19.8×).** O domínio do
modo de maior amplitude é **universal**, não uma âncora aritmética. Só o valor
**absoluto** difere (`0.287` vs `0.015`), e isso segue da planura da
distribuição de amplitudes — `max/min` é `6.7×` nos primos contra `215×` no
Fibonacci — que por sua vez segue da taxa de crescimento de `A_k`.

**Conclusão:** *«ablation of 2 proves an arithmetic anchor»* não se sustenta.
Fica registado como negativo.

*(Nota de definição: o catálogo Fibonacci colapsa `F₁ = F₂ = 1` num único modo.
Sem isso haveria dois termos na mesma frequência.)*

---

## 5. Três reparos de conformidade

### 5a. Gap forward vs precedente

A secção escreve `g_k = A_{k+1} − A_k` (**forward**). O lock fixa o gap
**precedente**. Texto seguro, a colar na secção:

> Unless otherwise stated, gap weights use the preceding gap
> `g_k = A_k − A_{k−1}` (with the paper's convention at the first mode). The
> forward difference `A_{k+1} − A_k` is not the canonical law and is not used
> for locked claims.

### 5b. Quinto `k` — `−1/φ`

| `k` | papel |
|---|---|
| `−0.5` | design (Pareto) |
| `≈ −0.498` | tuning `⟨w⟩ = 1/2` |
| `≈ −0.30` | `argmax W₁` / ZetaFlow |
| **`−1/φ ≈ −0.618`** | **teste áureo — não estabiliza (piso). Testado; rejeitado como ponto de operação** |

A acrescentar à tabela do `Z11`.

### 5c. Frases a evitar / preferir

| evitar | preferir |
|---|---|
| «gap `A_{k+1} − A_k`» sem nota | gap precedente, ou nota de convenção local |
| «`k = −1/φ` estabiliza» | testado; **não** operacional |
| «ablation of 2 proves arithmetic anchor» | a ablação de `2` confunde amplitude; controlo = max-amp por família |
| «primes: irregular order → complexity» | primos são **mais** regulares que o aleatório na banda |

---

## 6. O que fazer

**Não descartar.** Há aqui dois resultados bons e um script de controlo que
agora existe.

**Dividir em duas secções:**

1. **`Fib ≡ φⁿ`** — comparação legítima, controlada, e o resultado mais forte
   do texto. A recorrência é suficiente mas não necessária; o que controla é a
   razão.
2. **Escopo do `w_k`** — vai para o **Paper A** como domínio de validade do
   `C1`: os pesos de gap são adaptados a gaps de primo, com razão estrutural.

**Retirar** a comparação primo-vs-geométrico como está. Não passa o `Z8`, e a
§2b mostra que não passa por uma razão sem conserto dentro deste desenho.

---

## 7. Nota sobre o padrão — sexta ocorrência

| caso | o objecto aritmético… |
|---|---|
| Achado-1 | entrava com banda 13.6× desajustada |
| bloco 2D retirado | não entrava de todo |
| plasma ZetaFlow | `w = p^{−0.5}`, sem gaps; `k` era outro objecto |
| `L-functions` | entrava só pelo sinal `χ`, e o sinal era substituível |
| `EXP-LAMBDA-01` | o veredicto dependia do descritor de reparametrização |
| **Fib vs primos** | **banda e cardinalidade incomensuráveis; o nulo aleatório inverte a leitura** |

Em nenhum foi erro de cálculo. **O controlo que falta é sempre o mesmo:**
trocar o objecto aritmético por um substituto de mesma forma, na mesma banda,
com a mesma cardinalidade — e ver se o resultado muda.

---

## Reproduzir

```
python run_fib_phi_controls.py
```
