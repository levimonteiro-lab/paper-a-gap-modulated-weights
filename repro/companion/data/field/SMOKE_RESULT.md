# SMOKE-REV2-BRIDGE-01 — result

**Overall (gates soft): `AMBIGUOUS`** · 1D=`AMBIGUOUS` · 2D=`AMBIGUOUS` · 295s  

Gates locked in script header before run. Not a formal EXP.

| arm | n_clear | corr vs prediction | corr vs TRIAD live |
|---|---:|---:|---:|
| `TRIAD_live` | 20 | +0.8735 | +1.0000 |
| `TRIAD_ref` | -1 | +0.8783 | +0.9855 |
| `FIELD_1D` | 21 | +0.5180 | +0.3811 |
| `FIELD_2D` | 21 | +0.5180 | +0.3811 |

---

## 🔴 Correcção de leitura (pós-run)

**Este smoke não testou um campo espacial.**

Com `D=0.01`, `r=0.2`, `L=2π`, `nx=64`:

\[
\mathcal{L}(k)=r-D(1+k^2)^2
\]

- \(\mathcal{L}(0)=+0.19\) (único modo com \(\mathcal{L}>0\))
- modo espacial menos amortecido: \(\mathcal{L}\approx-16.19\)
- em `T_trans=500`: amortecimento \(\sim e^{-8090}\) → zero em float64

Após o burn-in o estado é **uniforme**. Drive temporal uniforme + NL local em campo uniforme → FFT só `k=0`. A NL **não** regenera estrutura espacial.

> ### 🔴 `BUG-02`, encontrado 2026-08-22 — o `L ≈ −16.19` está **errado**
>
> `sh_L_hat_1d` (e `_2d`) calculam `k = fftfreq(nx, d=dx/(2π))·2π`, que dá
> `k = 2π m`. **O correcto é `k = 2π m/L = m`** para `L = 2π` — os números de
> onda estão **`2π` vezes** grandes demais.
>
> | `m` | `L(k)` usado | `L(k)` correcto |
> |---:|---:|---:|
> | `1` | `−16.185` | **`+0.160`** ⇒ **INSTÁVEL** |
> | `2` | `−252.336` | `−0.050` |
>
> **O modo `m = 1` cresceria.** A descrição acima («o estado é uniforme») é
> correcta quanto ao que aconteceu, mas a atribuição à física não: a frase
> *«a NL não regenera estrutura espacial»* fica **sem suporte**.
>
> ⚠️ **E há um obstáculo separado, estrutural:** um drive espacialmente
> **uniforme** sobre um estado uniforme não cria estrutura, por teorema —
> qualquer que seja a dispersão. Ver `NOTA_PONTE_0D_CAMPO_2026-08-22.md §2`.
> **Relançar este smoke corrigido não responderia à pergunta.**

**Prova empírica:** IC diferentes (`SEED_IC` vs `+1`) e métricas **bit-idênticas** (`corr_pred=0.5180381769761451` em ambos). Isso não é “modo zero dominante”; é **oscilador 0D** com \(\mathcal{L}_0=r-D=0.19\).

| claim precoce (errado) | claim corrigido |
|------------------------|-----------------|
| «colocação sobrevive à extensão espacial» | **sem suporte** — não houve campo na janela |
| «redução 0D→campo não é vazia» | **sem suporte** |
| 1D ≡ 2D «esperado / probe central» | esperado porque **ambos são o mesmo escalar** |

### O que o smoke *sim* mediu (real e útil)

Trocar o operador linear **0D** (oscilador `W0,γ` → modo zero SH `L=0.19`):

- endereços `{log n}`: **21/21** mantêm-se  
- hierarquia `k` / `(a_i a_j)²`: corr **0.87 → 0.52**

Isto é **Z11 de plantas**, 0D→0D — não ponte REV2 espacial.

> ### ⚠️ Releitura 2026-08-22 — **metade disto não é evidência**
>
> **Os `21/21` são esperados por construção.** Em
> `ẍ + 2γẋ + ω₀²x + B₂x² + … = drive`, a resposta de 2.ª ordem aparece em
> `ωᵢ + ωⱼ` sempre que `B₂ ≠ 0`. **O operador linear fixa a amplitude, não a
> posição.** Trocar a planta **não podia** mover os endereços — é a **9.ª
> instância do `P0.2(7)`**, mecanismo *«a transformação não toca no que o
> observável mede»*.
>
> **O achado é a queda `0.87 → 0.52`.** A predição `(aᵢaⱼ)²` **não contém**
> `H(ω)`, e os dois operadores têm `H` muito diferente sobre a banda
> `[0.69, 6.0]` — o modo zero SH dá `H ~ 1/(L₀ − iω)` com `L₀ = 0.19`.
> Mede-se **a planta a entrar onde a predição não a punha**.
>
> ⚠️ **Ambiguidade que fica por resolver:** isto não distingue *«a planta muda
> o contraste»* de *«a predição estava incompleta»*. Separa-se refazendo a
> predição **com `H(ω)`** — e é a primeira das três coisas que faltam para isto
> virar `EXP`.
>
> **Registado em** `INDICE_NORMAS §1b`, extensão `4` do `Z11`.

> ### 🔴 E RESOLVIDA no mesmo dia — `RESULT_Z11_PLANTAS.md`
>
> **Era a predição.** Refazendo `v2 = (aᵢaⱼ)²·|H(ωᵢ)H(ωⱼ)H(ωₛ)|²`, com `V0` a
> reproduzir `0.8735`/`0.8783`/`0.5180`:
>
> | Spearman | `v1` | `v2(H_TRIAD)` | `v2(H_FIELD)` |
> |---|---:|---:|---:|
> | `TRIAD_live` | `0.8273` | **`0.8870`** | `0.1753` |
> | `FIELD_1D` | `0.3299` | `0.1247` | **`0.9442`** |
>
> **A hierarquia nunca foi destruída** — a predição é que não tinha `H(ω)`.
> A linha *«contraste `k` é planta-específico»* na `§Implicação` abaixo fica
> **corrigida**: é **predição**-específico. Com o `H` da própria planta, porta.
>
> ### E o `21/21` era optimista
>
> Braço linear `B₂ = B₃ = 0` (o piso de fuga de janela): a **`T = 3000` desta
> corrida**, `2` dos `21` alvos eram fuga e não sinal — o **`14` inteiramente**
> (`NL/LINEAR = 1.0×`) e o `15` a `8.3×`. A `T = 6000` (a do `TRIAD`) sobra o
> `14` a `4.1×`; mediana `7607×`. **Nenhum número travado usa `T = 3000`.**

Quarto caso do padrão «DOF estendidos não participam» (com CHAIN-01 evanescence, CHAIN-02 participação/eixo `L`).

### Implicação

- **Não** escrever proveniência como continuidade 0D→campo.  
- **Sim** anotar: contraste `k` é planta-específico; ordem de defesa `Z10 → síntese → k → economia` (não `k` em #2).  
- Smoke espacial a sério exigiria participação modal pré-registada (+ braço linear `B2=B3=0`).

TRIAD live (`T_anal=3000`): `corr_pred=+0.87`, `20/21` — sanity OK.

## Non-claims

- Not RH / zeros / BK / Connes.  
- Not a spatial-field test.  
- Absolute energies across plants are not comparable (Z11).  
- `AMBIGUOUS` ≠ license to rewrite gates after the fact.  
