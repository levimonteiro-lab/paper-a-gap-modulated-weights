# `Z11-PLANTAS` — **retracto a extensão que registei há uma hora**

Public scientific extract · Original record SHA-256 ⟨ec701ae47406ffe7ffd8aaa9fac588dce5df1cc34f10623cc42a2e8d013177b7⟩.

**Data:** 2026-08-22 · **Script:** `run_z11_plantas.py` · **`49 s`**
**`V0`: reproduz `0.8735` / `0.8783` / `0.5180` do `SMOKE_RESULT.md`, exacto.**

---

## 0. O que se retracta

Registei hoje, no `INDICE_NORMAS §1b`, a **extensão `4` do `Z11`**: *«`Z11` de
plantas»*, a partir da queda `corr 0.87 → 0.52` ao trocar o operador linear `0D`.

Marquei-a `🔶 smoke, n = 1` e escrevi a ambiguidade que ficava por resolver:

> *«isto não distingue «a planta muda o contraste» de «a predição estava
> incompleta». Separa-se refazendo a predição com `H(ω)`.»*

**Refiz. Era a predição.**

---

## 1. A re-pontuação — zero integração nova

A predição em uso (`run_triad03.predicted_logratio`) é
`potência ∝ (a_i a_j)²` e **não contém a planta**. A forma perturbativa correcta
de 2.ª ordem é

$$|x_2(\omega_i{+}\omega_j)|^2 \;\propto\; (a_i a_j)^2\,\bigl|H(\omega_i)\,H(\omega_j)\,H(\omega_i{+}\omega_j)\bigr|^2$$

| planta | `H(ω)` | amplitude sobre `[1.386, 5.130]` |
|---|---|---|
| `TRIAD` | `1/\|ω₀²−ω²+2iγω\|`, `ω₀ = 8.0` | **`1.65×`** — quase plano |
| `FIELD 0D` | `1/\|−L₀+iω\|`, `L₀ = 0.19` | **`3.67×`** |

### O resultado, com cada planta pontuada por **cada** `H`

| arm | `v1` | `v2(H_T)` | `v2(H_F)` | | `v1` | `v2(H_T)` | `v2(H_F)` |
|---|---:|---:|---:|---|---:|---:|---:|
| | *Pearson* | | | | *Spearman* | | |
| `TRIAD_live` | `0.8735` | **`0.8884`** | `0.2934` | | `0.8273` | **`0.8870`** | `0.1753` |
| `TRIAD_ref` | `0.8783` | **`0.8993`** | `0.2791` | | `0.8247` | **`0.8870`** | `0.1558` |
| `FIELD_1D` | `0.5180` | `0.2753` | **`0.9699`** | | `0.3299` | `0.1247` | **`0.9442`** |

> ### A matriz é **diagonal**. Cada planta é bem predita pelo **seu** `H`, e mal
> predita pelo do outro.

**`FIELD` sobe de `0.33` para `0.944` (Spearman) com a sua própria função de
transferência** — e passa a ser **melhor** predito que o `TRIAD`.

⚠️ **Cautela verificada, não assumida.** A correlação de Pearson beneficia de
maior dispersão do preditor, e `v2(H_F)` tem `sd = 2.38` contra `1.35` do `v1`.
**Por isso a leitura assenta no Spearman**, imune a escala e dispersão — e o
Spearman dá o mesmo: `0.33 → 0.944`.

---

## 2. 🔴 A consequência — a forma forte estava errada

| forma da extensão | veredicto |
|---|---|
| *«os números não portam entre plantas»* | 🔴 **REFUTADA.** Portam, e bem — `0.944` |
| *«a planta destrói a hierarquia»* | 🔴 **REFUTADA.** A hierarquia está lá; a predição é que não a via |
| *«`H(ω)` é parte da identidade do objecto e tem de ser declarada»* | ✅ **É a forma correcta, e é `Z11` a funcionar** |

O `Z11` no lock exige `(amplitude, suporte, σ efectivo, orçamento)`.
**Isto acrescenta um quinto campo: a função de transferência da planta.**

> Não é um `Z11` novo — é o `Z11` a apanhar exactamente o que foi desenhado
> para apanhar. **A queda `0.87 → 0.52` era a assinatura de um campo em falta,
> não de um objecto não-portável.**

### E devolve algo ao claim da elegância

Escrevi há uma hora que só o **horário de amplitudes** envolve o meio, e que
isso «escopava» a elegância. **Escopa menos do que eu disse:** o horário é
`(a_i a_j)² × |H|²` — o **factor aritmético é o mesmo em ambas as plantas**, e o
factor da planta é uma função de transferência **linear, conhecida e
calculável**. A parte aritmética porta; a parte do meio é ruído de instrumento
que se divide fora.

---

## 3. O braço linear `B₂ = B₃ = 0` — e apanhou um endereço fraco

Piso de fuga de janela: **quanto do pico no alvo existiria sem não-linearidade
nenhuma.**

| janela | mediana `NL/LINEAR` | mínimo | alvos `< 10×` |
|---|---:|---:|---|
| `T = 3000` (a do smoke) | `819.7×` | **`1.0×`** | **`2/21`** — `14` (`1.0×`) · `15` (`8.3×`) |
| `T = 6000` (a do `TRIAD`) | `7607.4×` | **`4.1×`** | **`1/21`** — `14` (`4.1×`) |

### O alvo `14 = 2·7` é o elo fraco

`ln 14 = 2.6391`, e a frequência de drive mais próxima é `ln 13 = 2.5649` —
**`Δ = 0.0741`, `71` bins a `T = 6000`**. A resposta de 2.ª ordem ali é fraca
**e** senta-se na cauda de Hann da linha de drive mais alta.

> 🔴 **O `SMOKE_RESULT` dizia «endereços `21/21` mantêm-se».** A `T = 3000`,
> **dois desses `21` eram fuga**, não sinal — o `14` inteiramente (`1.0×`).
> **O `21/21` era optimista**, e só o braço linear o mostra.

✅ **A `T = 6000` a situação é sã**: mediana `7607×`, e só o `14` fica com
margem fina (`4.1×`). **Nenhum número travado usa `T = 3000`.**

---

## 4. Como aconselho o ensemble de plantas — **adiar**

**A pergunta que o ensemble ia responder já está respondida**, e por `49 s` de
máquina em vez de uma campanha.

| | |
|---|---|
| 🔴 **não fazer** | um ensemble descritivo *«quanto varia o contraste entre plantas»* — mede a variação de `H`, que é **calculável sem integrar** |
| ✅ **se se fizer**, a pergunta é outra | *«existe uma planta em que `v2` **também** falha?»* Isso sim seria `Z11` forte — a planta a entrar por uma via que a transferência linear não captura |
| ⚠️ **e nessa forma precisa de pré-registo** | com o limiar em Spearman declarado antes, e o eixo variado **um de cada vez** (operador linear · ordem da não-linearidade · amortecimento) |

**Ordem recomendada:** `v2` entra no pipeline como predição por omissão →
correm-se os `EXP` normais → **se algum `v2` falhar, aí há ensemble com
pergunta.** Construir o ensemble antes é procurar variação que já se sabe
explicar.

---

## 4-bis. 🔴 O teste de compatibilidade — e **adoptar `v2` teria partido o `TRIAD-03`**

Antes de adoptar, verifiquei contra as âncoras travadas. **Ainda bem.**

O `P-pattern` do `TRIAD-03` não compara amplitudes absolutas — compara um
**rácio entre braços no mesmo alvo**:

$$\text{meas}(n) \;=\; \log\frac{\text{pico}_{k}(n)}{\text{pico}_{k=0}(n)}$$

> ### Nesse rácio o `H(ω)` **cancela exactamente**. Verificado:
> `max |pred_v2 − pred_v1| = 1.8×10⁻¹⁵` sobre os `21` alvos.

`H` depende só da frequência, e o alvo é o mesmo nos dois braços — logo entra
igual no numerador e no denominador.

| braço | `corr` travada | `v1` (rácio) | `v2` **mal aplicado** |
|---|---:|---:|---:|
| `k = −0.5` | `0.9998` | **`0.9998`** ✅ | `0.9592` 🔴 |
| `k = −0.25` | `0.9999` | **`0.9999`** ✅ | `0.6841` 🔴 |

**Somar `H` só ao numerador — que é o que «adoptar `v2`» ingenuamente faria —
degrada `0.9999` para `0.6841`.** As âncoras estão seguras porque o `v1` **já
é** a predição em rácio: a `k = 0` os pesos são todos `1`, logo
`v1(a₀) ≡ 0` e `v1(a)` já é `v1(a) − v1(a₀)`.

### A regra que sai daqui — e é `Z11` outra vez

> ### `v2` aplica-se a comparações **ABSOLUTAS**.
> Em **rácios entre braços na mesma planta**, o `H` cancela e o `v1` já está
> correcto. **Declarar qual dos dois é o objecto.**

E isto explica a discrepância que estava à vista sem ninguém a nomear:

| | métrica | valor |
|---|---|---|
| `TRIAD-03` | corr em **rácio** (`H` cancela) | **`0.9998`** |
| `SMOKE` | corr em **absoluto** com predição sem `H` | **`0.8735`** |

**Dois números com o mesmo nome — *«corr vs prediction»* — e objectos
diferentes.** É o `Z11` no seu caso canónico, e passou despercebido porque
ambos eram «altos».

---

## 5. Correction to the historical interpretation

The [original bridge diagnostic](SMOKE_RESULT.md) overcounted identified targets because two lines showed leakage at T = 3,000. The margin of 4.1 for target 14 also limits the inference.

A flat transfer magnitude is unnecessary for the within-plant comparison at fixed target. The common terms canceled to about 1.8 × 10⁻¹⁵. Inserting a transfer factor on just one side would lower the recorded 0.9999 to 0.6841. The absolute-correlation drop from 0.87 to 0.52 was originally attributed to leaving the regime as the transfer magnitude varied by a factor 2.2 more. The revised prediction using the actual linear response gives a Spearman correlation of about 0.944. The raw drop alone does not establish such a regime change. The recorded TRIAD-03 ratio correlations remain 0.9998 and 0.9999.
