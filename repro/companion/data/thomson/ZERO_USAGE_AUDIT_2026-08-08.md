# Thomson receivers · Audit of ordinate and drive conventions · 8 August 2026

Public scientific extract · Original record SHA-256 ⟨08242a19487e6861aca98c019ba763b459ed309afda042eba376a6d8dc53f010⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

This audit distinguishes spectral probing at zero ordinates from the use of those ordinates as drive frequencies. It records successive corrections. Later control results and corrections below supersede the early interpretations.

Referência de método: `notes/Spectral_Zeros_Ops_Curvature.tex` (mestre),
`notes/filter_zeros_band_matched_ANC.txt`, `notes/SOURCE_OF_TRUTH.txt`.

---

## O que as notas prescrevem

| Regra | Fonte |
|---|---|
| Zeros = **poços moles / grade de sondagem**, não nós automáticos | §Roles of the layers |
| Zeros devem ser **mapeados na mesma banda de frequência** dos picos {ω_n} | §Three spectral operations |
| **Controle random band-matched de mesma cardinalidade é obrigatório** sempre que se afirmar vantagem dos zeros | §Limits (explícito) |
| `k` por **Pareto (W, D_ζ, −R, −floor)** com floor ≤ 20%; `D_ζ` cru ou `min J` **não** podem selecionar `k` sozinhos (vão para a fronteira) | §Limits, §Cross-cal |
| Platô medido `k ∈ [−0.60, −0.25]`, mediana ≈ −0.48 | §Numerical outcome |

---

## Achado 1 — CRÍTICO: os drives de zeros não estão band-matched nem em orçamento comum

Em **10 scripts** (`run_thomson_*.py` × 9 e `run_n3_three_drives.py`) os drives são:

```python
omega_d = np.log(PRIMES)   # ln p   ∈ [0.693, 3.367]
omega_z = ZEROS.copy()     # gamma  ∈ [14.135, 43.327]   <-- ordinal CRU
```

A banda dos zeros está **13.6× acima** da banda dos primos. As notas exigem
mapeamento afim para a banda `{ln p}`; nenhum script o faz.

A "equalização S1" compartilhada é:

```python
def s1_equalize(amp, omega, ref):
    scale = np.exp(np.clip(omega, 0.0, 25.0) / 2.0)
    budget = np.sum(np.abs(amp) / scale)
    return amp * (ref / budget)
```

Três defeitos, cumulativos:

1. **Não é o S1 do C2.** Para primos, `amp/scale = (w_p/√p)/√p = w_p/p`, logo o
   funcional equalizado é `Σ w_p/p = 0.5997`, não `S1 = Σ|w_p|p^(−1/2) = 1.4025`.
2. **O clip em 25 só atinge os zeros.** 6 dos 8 ordinais saturam no mesmo valor
   (γ ≥ 25 → `scale = e^12.5`); nenhum dos 10 primos chega perto (ln p ≤ 3.37).
   O orçamento dos zeros é fixado por um clip arbitrário.
3. **O resultado não é um orçamento comum.** Depois da "equalização":

| Canal | Σ a² (potência) | max \|a\| | Σ (a·ω)² (aceleração) |
|---|---|---|---|
| primos (Dirichlet gap) | 2.66×10⁻¹ | 0.31 | 8.44×10⁻¹ |
| zeros (γ cru) | **1.86×10⁶** | **674** | **1.50×10⁹** |
| **razão zeros/primos** | **7.0×10⁶** | 2144× | **1.8×10⁹** |

### Consequência direta sobre um claim travado

O lock Thomson em `CANONICAL_CLAIMS_FROZEN.md` afirma:

| Drive | N | T | F | Status |
|---|---|---|---|---|
| Dirichlet / von Mangoldt | 8 | 40 | 0.10 | STABLE |
| Zeros | 8 | 40 | 0.10 | **HOT** |
| Zeros (cool) | 8 | 40 | ≈0.04 | WARM |

e atribui o modo de falha `BLOW_KE` a *"mainly strong zero drive"*.

**Isto é um artefato de normalização.** O canal de zeros injeta ~7×10⁶ vezes mais
potência com o mesmo rótulo `F = 0.10`; o "cool" em `F ≈ 0.04` reduz por 2.5×,
sete ordens de grandeza aquém de compensar. O drive de zeros ser mais quente não
é um achado aritmético — é a consequência de dividir por `exp(γ/2)` com clip.

**Nenhuma conclusão comparativa entre drives sobrevive como está.** Isso inclui a
seção Thomson do texto, a tabela de operating point, os dois modos de falha, o
suplemento `table_zeros_F_x_N_T160.*` e a Figura O1.

## Achado 2 — nenhum controle random band-matched nos drives

As notas dizem, textualmente: *"Band-matched random controls remain mandatory
whenever zero advantage is claimed."* Os 10 scripts de drive não têm nenhum.
O controle random existe no `spectral_audit_skeleton` (canal T(s)) e no n-body,
mas não onde os zeros são comparados aos primos como drive.

## Achado 3 — catálogo de zeros hardcoded, 8 ordinais, 7 dígitos

13 dos 15 scripts repetem literalmente o mesmo array de 8 zeros. Só o
`spectral_audit_skeleton.py` carrega a tabela real (500 zeros) — e **cai
silenciosamente num proxy `linspace(14.13, 100, n)`** se o arquivo não for achado,
porque o caminho é `C:\...` hardcoded. Rodar o skeleton fora do Windows produz
números de paper a partir de zeros falsos, com apenas um WARNING no stdout.

N_z = 8 pode ser deliberado no Thomson (catálogo curto é listado como limitação),
mas precisa ser declarado como escolha, não herdado por cópia.

## Achado 4 — convenção de gap (resolvido em 2026-08-08)

Três ocorrências de gap seguinte (`p_{n+1} − p_n`) contra sete de gap precedente.
Corrigidas para precedente `g_2 = 1`. Impacto no ponto de design: max|Δw| = 0.79,
S1 4.654 → 4.184, floor 10% → 12%. Detalhe no histórico da conversa.

## Achado 5 — fórmulas da §Arithmetic Spectral Forcing sem código correspondente

`k_n = α p_n/(1+0.1 g_n)` e `A_n = p_n^(−β)/(g_n+c)` não existem em nenhum script.
O código arquivado implementa `k_target = α·p/N·k_max`, `σ_p = σ₀p^(−γ)`,
`amp = p^(−β)` — **sem termo de gap**. Marcado com `%% [REVISAO]` no texto.

---

## O que NÃO está afetado

- **C1** (arquitetura de pesos + floor): não usa zeros. Intacto.
- **C2** (orçamento S1): intacto — e é o que expôs o defeito do Achado 1.
- **C3** (R_E, R_δ): usa zeros só como **pontos de sondagem** de |T(s)|, via
  `spectral_audit_skeleton`, que carrega a tabela real e tem controles
  uniform/shuffle. Conforme, **desde que verificado que não rodou no proxy**.
- **C4** (escala e janela de k): a janela `k ∈ [−0.63, 0]` vem de floor, não de zeros.

O dano está concentrado na **camada Thomson / drives**, não no núcleo aritmético.

---

## Tensão a resolver antes de reescrever

`notes/SOURCE_OF_TRUTH.txt` diz, textualmente:

> Main Paper A numerical lock remains: CANONICAL_CLAIMS_FROZEN.md (C1–C4)
> — this track is complementary (ops/wells), **not a replacement of C1–C4**.


---

## Plano de correção proposto

**Fase 1 — parar a hemorragia (não requer re-simulação)**
1. Marcar a seção Thomson do texto e o lock Thomson como SUSPENSOS por artefato de
   normalização, com este documento como referência. Não apagar números.
2. Corrigir o fallback silencioso de `load_zeta_zeros` para **falhar em vez de
   usar proxy**, e centralizar o catálogo num único módulo.
3. Verificar quais CSVs em `validation_out/` foram gerados com o proxy (checar
   `validation_meta.json` e datas contra a presença do arquivo de zeros).

**Fase 2 — refazer a comparação de drives corretamente**
4. Implementar `build_drives` conforme as notas: γ mapeado afim para a banda
   `{ln p}`, orçamento comum = C2 (`Σ|a|·ω^... ` a definir explicitamente), e
   controle random band-matched de mesma cardinalidade.
5. Re-rodar os 10 scripts. Reportar o que sobrevive: pode ser que zeros continuem
   distintos, pode ser que não. **O resultado é desconhecido até rodar.**

**Fase 3 — reconciliar texto e locks**
6. Reescrever a seção Thomson com os números novos.
7. Decidir a questão normativa acima e atualizar `SOURCE_OF_TRUTH.txt` e
   `CANONICAL_CLAIMS_FROZEN.md` de acordo.
8. Reconciliar a §Arithmetic Spectral Forcing (Achado 5) com o código, ou removê-la.

---

# EXECUÇÃO — resultados

## Fase 1 — concluída

- `data/zeta_zeros_500.txt` agora vive no repositório. Verificada contra valores
  conhecidos: **erro 0.00e+00** nos 10 primeiros, 500 ordinais, monotônica,
  sha256 `69cbcdf8f37f6818…`.
- `scripts/zeros_catalog.py` — fonte única. **Sem proxy**: levanta `ZeroCatalogError`
  em vez de inventar zeros. Expõe os dois papéis com nomes distintos
  (`as_ordinates` = altura; `as_band_grid` = frequência, com mapeamento afim
  obrigatório) e o controle `random_band_control`.
- `spectral_audit_skeleton.py` migrado (backup em `.pre_zerofix_20260808`).
  O path absoluto do Windows deixou de ser a única âncora.
- **Contaminação por proxy: NÃO detectada.** `spectral_audit_protocol.json`
  registra `zeros_range = [14.134725141734695, 101.31785100573138]` — ordinais
  reais (o proxy daria `[14.13, 100.0]`). Os números do paper estão limpos; só a
  reprodutibilidade estava frágil.

### Residual (2026-08-09) — Achado 3 fechado de ponta a ponta

Os 10 Thomson + `spectral_audit_skeleton` já usavam `zeros_catalog`. Restavam
listas embutidas e um skeleton legado com proxy:

| alvo | acção |
|---|---|
| `run_paper_diag_pipeline.py` | `as_ordinates(Nz)` + `catalog_info()` em `run_meta.json` |
| `run_stoch_origin_followup.py` | `as_ordinates(30)` + provenance em `meta.json` |
| `run_theta_psi_compare.py` | idem |
| `Drafting/temp/00_arithmetic/spectral_audit_skeleton.py` | **proxy `linspace` removido**; path Windows hardcoded removido; `FileNotFoundError` se tabela ausente |

Scan em `scripts/*.py` (live, sem `.pre_*`): **zero** ocorrências do array de 8 zeros.

## Fase 2 — a conclusão travada inverte de sinal

`scripts/run_thomson_drives_bandmatched.py`, dinâmica copiada verbatim de
`run_thomson_three_drives.py` para que a única diferença seja a construção do drive.

**Braço LEGACY** (γ cru + orçamento `exp(clip(ω,0,25)/2)`):

| drive | banda | Σa² | KE_late |
|---|---|---|---|
| dirichlet | [0.693, 3.367] | 2.66e−1 | 9.76e−2 |
| von Mangoldt | [0.693, 3.367] | 2.66e−1 | 8.55e−2 |
| **riemann_zeros** | **[14.135, 43.327]** | **1.86e+6** | **2.09e+2** |

zeros/primos = **2144×** → é daí que sai o rótulo "HOT".

**Braço CORRIGIDO** (γ mapeado na banda {ln p}, potência injetada igual),
12 seeds de fase pareados por canal, controle random band-matched obrigatório:

| canal | KE_late mediana | [min, max] | p_perm vs random |
|---|---|---|---|
| dirichlet | 9.84e−2 | [8.92e−2, 1.12e−1] | 0.196 |
| von Mangoldt | 8.23e−2 | [7.50e−2, 8.94e−2] | 0.121 |
| **riemann_zeros** | **7.82e−2** | [7.41e−2, 8.08e−2] | **0.0063** |
| random_band | 8.81e−2 | [7.16e−2, 1.41e−1] | — |

**zeros/primos = 0.795** (p_perm = 0.0004). Era 2144×.

### Leitura honesta

1. **"Zeros = HOT" está refutado.** Era normalização, 100%. Sob banda e potência
   casadas o drive de zeros é o **mais frio** dos três.
2. **Primos e von Mangoldt não se distinguem** de uma grade random band-matched
   (p = 0.20 e 0.12). No lock antigo eles eram "STABLE" por contraste com um
   canal de zeros artificialmente inflado — contraste que não existe.
3. **Sobra um efeito real, de sinal oposto ao antigo:** o canal de zeros é o único
   distinguível do controle (p = 0.0063), e é o de **menor dispersão** entre
   realizações de fase ([7.41, 8.08]e−2 contra [7.16, 14.13]e−2 do random).
   Interpretação plausível — repulsão de níveis nos espaçamentos dos γ reduz
   agrupamento acidental e portanto amplificação ressonante. **É hipótese**, não
   claim: um só ponto de operação (N=8, T=40, F=0.10, N_z=8), sem varredura.

### O que isso invalida

- A tabela de operating point do lock Thomson (Zeros HOT / Zeros cool WARM).
- `BLOW_KE` atribuído a *"mainly strong zero drive"*.
- Fig. O1 e o suplemento `table_zeros_F_x_N_T160.*` (mesma construção de drive).
- Qualquer ordenação entre drives no texto.

### O que NÃO invalida

C1–C4 seguem intactos: nenhum usa `build_drives`. O defeito é da camada Thomson.

---

## Nine migrated scripts · 9 August 2026

Todos re-rodados sob a construção band-matched. `KE_late`, N=8, F=0.10, T=40:

| script | dirichlet | von Mangoldt | **zeros** |
|---|---|---|---|
| `three_drives` | 0.0914 | 0.0729 | **0.0693** |
| `radiation` | 0.0837 | 0.0700 | **0.0648** |
| `hybrid` | 0.0837 | 0.0700 | **0.0648** |

Três medições independentes, mesma ordenação: **zeros é o canal mais frio**.
T2 confirmado fora da varredura que o produziu.

`stability_scan`, mediana sobre os runs STABLE: zeros 0.1059 < zeros_cool 0.1323
< von Mangoldt 0.1558 < dirichlet 0.1609. Mesma ordem.

### O mecanismo aparece na entropia espectral do drive

`thomson_fourier` mede diretamente as duas quantidades do botão 1:

| drive | H_drive (entropia) | drive_frac_lo (potência em baixa freq.) | KE_late |
|---|---|---|---|
| dirichlet | 2.373 | **0.946** | 0.0914 |
| von Mangoldt | 2.406 | 0.806 | 0.0729 |
| **zeros** | **2.560** | **0.690** | **0.0693** |

Ordenação perfeita e nos dois sentidos: maior entropia espectral ⇒ mais frio;
maior concentração em baixa frequência ⇒ mais quente. É o **botão 1
(participação espectral)** medido por um script que não foi escrito para testá-lo.

### Exceção: N = 3 inverte a ordenação

`run_n3_three_drives.py` (N=3, mesmo protocolo band-matched):

| drive | n_modes | KE_late |
|---|---|---|
| dirichlet | 12 | **0.0916** (o mais frio) |
| **von Mangoldt** | 19 | **0.2035** (o mais quente) |
| zeros | 8 | 0.1297 |

A ordenação de T2 **não vale em N = 3**. Com três corpos não há reservatório de
modos internos para distribuir energia, então o acoplamento drive→sistema muda
de caráter. **T2 deve declarar N ≥ 8 como escopo.**

---

## Varredura F × N × T sob a construção corrigida — 864 runs

Historical run of run_thomson_FNT_sweep_bandmatched.py on 8 August 2026.
Grid: F ∈ {0.02, 0.05, 0.10, 0.20, 0.40, 0.80} × N ∈ {8, 16, 30} × T ∈ {40, 160},
4 canais × 6 seeds = 864 runs. Meta verificado: zeros reais
(sha256 `69cbcdf8f37f6818…`, `is_proxy: false`), numpy 2.5.1.

### Resultado 1 — `BLOW_KE` **não observado**; `BLOW_WALL` existe e é geométrico

> **14 August correction.** The pooled historical count was zero kinetic blow-ups in 1,239 integrations. The record quoted 0.30% as a rounded two-sided 95% binomial upper limit. Such a limit requires common-risk independent trials. These runs include different designs, so the observed count is the primary description and does not establish impossibility.

> **[CORRIGIDO 2026-08-09]** A versão original desta seção dizia "os dois modos
> de falha não existem, 864/864 STABLE". **Errado, e o erro foi meu:** usei
> `WALL_FRAC = 0.95` como limiar de empacotamento, ~4× mais estrito que o
> critério estabelecido do repositório (`FRAC_LEAK_BLOW = 0.25` em
> `run_thomson_stability_scan.py`). Isso escondeu o empacotamento. Reanalisados
> os mesmos 864 runs com o critério correto; `drives_bandmatched.py` corrigido.

| modo | ocorre? | evidência |
|---|---|---|
| **`BLOW_KE`** | **NÃO** | 0/864 aqui, 0/60 no `stability_scan` |
| **`BLOW_WALL`** | **SIM** | 158/864 sob `frac_wall ≥ 0.25` |

`BLOW_WALL` é função de **N**, não do drive:

| N | BLOW_WALL | | drive | BLOW_WALL |
|---|---|---|---|---|
| 8 | 0/288 | | dirichlet | 45/216 |
| 16 | 10/288 | | von Mangoldt | 36/216 |
| 30 | 148/288 | | riemann_zeros | 36/216 |
| | | | random_band | 41/216 |

Confirmado por `run_thomson_stability_scan.py` (60 runs):
fronteira monótona em (N,T) — N ≤ 16 tudo STABLE, N = 48 tudo BLOW_WALL —
**idêntica nos quatro braços**, e nenhum `BLOW_KE` em lugar nenhum.

**Consequência para o lock:** a descrição de julho de `BLOW_WALL` como limite
geométrico de N/T grande **estava certa e é restabelecida**. Só a atribuição de
`BLOW_KE` ao drive de zeros era artefato.

**Lição de método:** eu escolhi um limiar novo em vez de usar o já estabelecido
no repositório, e isso produziu uma afirmação forte e falsa — exatamente o tipo
de erro que esta auditoria existe para pegar.

### Resultado 2 — a ordenação inverte, e é monótona

`KE_ratio` = KE_late / baseline sem drive. Medianas:

| F | Dirichlet (gap) | von Mangoldt | **Riemann zeros** | Random band-matched |
|---|---|---|---|---|
| 0.02 | 1.024 | 1.012 | **1.004** | 1.001 |
| 0.05 | 1.167 | 1.051 | **0.999** | 1.066 |
| 0.10 | 1.646 | 1.271 | **1.087** | 1.338 |
| 0.20 | 3.558 | 2.084 | **1.346** | 2.220 |
| 0.40 | 10.265 | 5.153 | **2.466** | 6.233 |
| 0.80 | 27.498 | 15.726 | **7.077** | 14.537 |

Ordenação `dirichlet > random ≈ von Mangoldt > zeros`, idêntica em todo F, N e T.
O drive de zeros é o **mais frio** em todas as 36 células. O drive de primos
gap-modulado é o **mais quente** — inclusive acima do controle aleatório.

> **⚠️ CORRIGIDO 2026-08-14 (auditoria `A1-B`).** As duas frases acima são
> demasiado largas e **a própria tabela desta secção mostra-o**: em `F = 0.02`,
> `random = 1.001` é mais frio que `zeros = 1.004`. Medido célula a célula sobre
> a mediana das 6 sementes: a ordenação cumpre-se em **29/36** células, e as 7
> falhas estão **todas** em `F ∈ {0.02, 0.05}`, onde a razão entre o drive mais
> quente e o mais frio é `1.02×`–`1.14×` — regime em que os quatro drives são
> **indistinguíveis**. Em `F ≥ 0.10`: **24/24**.
>
> Leia-se, portanto: *«idêntica nas células com `N ≥ 8` e no regime em que os
> drives se separam (`hot/cold ≥ 1.5×`)»*. Não é um desmentido do mecanismo —
> é o regime nulo a ser lido como nulo, coerente com o Resultado 3 abaixo, que
> já reporta `F = 0.02` sem efeito (`p = 0.75`).
>
> **E as 7 falhas não têm a mesma causa.** Comparando `T = 40` com `T = 160`
> (4× de horizonte, já nesta varredura): em `F = 0.02` o `SNR` fica em `≈ 1`
> nos dois horizontes — **nulo genuíno, mais `T` não resolve**. Em `F = 0.05`,
> `T = 40` dá 1/3 e `T = 160` dá **3/3**, com `SNR` de `0.7` para `17`–`40` —
> ali a causa era **horizonte curto**, não drive fraco. A frase original também
> excedia por isto: parte do que parecia regime nulo era só integração curta.
> Ver `CANONICAL_CLAIMS_FROZEN.md §T2` e `A1_POWER_AUDIT_B.md §B2.5`.

Por N (todos F): zeros 1.267 / 1.089 / 1.086 para N = 8 / 16 / 30, contra
dirichlet 2.697 / 1.796 / 1.484. Por T: zeros 1.024 (T=40) e 1.430 (T=160),
contra dirichlet 1.236 e 3.824.

### Resultado 3 — dose-resposta, na comparação limpa

Só `riemann_zeros` vs `random_band` têm **cardinalidade idêntica (8 modos)** e
potência idêntica — é a única comparação sem confound (dirichlet tem 10 modos,
von Mangoldt 16). Razão das medianas e permutação por célula:

| F | T = 40 | p | T = 160 | p |
|---|---|---|---|---|
| 0.02 | 1.004 | 0.70 | 1.015 | 0.75 |
| 0.05 | 0.982 | 0.48 | 0.867 | 0.010 |
| 0.10 | 0.924 | 0.23 | 0.739 | <1e−4 |
| 0.20 | 0.770 | 0.0030 | 0.498 | <1e−4 |
| 0.40 | 0.553 | 0.0007 | 0.430 | <1e−4 |
| 0.80 | 0.409 | 0.0007 | 0.459 | 0.0003 |

**Ausente em drive fraco (F = 0.02: razão 1.00, p ≈ 0.7), cresce monotonicamente
até ~2.4× de supressão em F = 0.80.** É curva dose-resposta — a assinatura que
distingue efeito real de flutuação.

### Mecanismo — REPULSÃO REFUTADA, ver T4 abaixo

> **A explicação que segue nesta subseção estava ERRADA.** Foi proposta em
> 2026-08-08 e refutada no mesmo dia pelo teste T4 (próxima seção). Mantida como
> registro do raciocínio, não como conclusão. A leitura correta é a de T4.

### Mecanismo (proposta original, refutada) — repulsão de níveis

Espaçamentos na banda `{ln p}`, 8 modos:

| grade | menor espaçamento | cv | **menor batimento \|ω_i − ω_j\|** |
|---|---|---|---|
| zeros mapeados | 0.2206 | 0.360 | **0.2206** |
| random (6 seeds) | 0.0480 (mín. 0.0049) | 0.758 | 0.0480 (mín. **0.0049**, 45× menor) |

Grades aleatórias produzem pares quase-coincidentes; a diferença `|ω_i − ω_j|`
é um batimento lento que bombeia energia ressonantemente. Os γ, tendo repulsão
de níveis, não produzem esses pares. Isso explica a dose-resposta: em drive
fraco o bombeamento é irrelevante; em drive forte ele domina, e é exatamente aí
que a grade de zeros se separa.

**A propriedade que importa é a estatística de espaçamento, não a aritmética dos
γ em si.** Qualquer grade com repulsão comparável deve reproduzir o efeito —
teste de falsificação óbvio e ainda não feito (grade GUE sintética, grade
equiespaçada). Sem ele, o achado é sobre *repulsão*, não sobre *zeta*.

### Claim novo proposto (substitui o lock Thomson)

> Sob banda casada e potência injetada igual, uma grade de frequências dada pelos
> ordinais de Riemann mapeados suprime a energia cinética tardia relativamente a
> uma grade aleatória de mesma cardinalidade e banda. O efeito é nulo em drive
> fraco e cresce monotonicamente com a amplitude, atingindo ~2.4× em F = 0.80
> (p < 1e−3). Nenhum modo de falha ocorre em todo o grid testado. O mecanismo
> proposto é repulsão de níveis suprimindo batimentos lentos; **não está
> estabelecido que a propriedade seja específica dos zeros de ζ** — falta o
> controle de grade com repulsão sintética.

---

## T4 — SUPERADO 2026-08-09 (ver T4′ no lock)

> **Esta seção está superada.** Ela conclui que "o efeito é específico dos
> ordinais de Riemann". `run_grid_class_vs_instance.py` (100 realizações × 10
> seeds) mostrou que **zeta está no percentil 18–23** de GUE/aleatório — 1 em 5
> grades aleatórias é mais fria. E **GUE é a família fria** (mediana 8.418 contra
> 12.335 da aleatória); o número antigo vinha de regerar a grade a cada seed.
> A leitura correta está em `CANONICAL_CLAIMS_FROZEN.md`, **T4′**.
> Mantida como registro do raciocínio.

## T4 — o controle de repulsão foi rodado, e refuta a hipótese

`run_thomson_repulsion_T4.py` (2026-08-09), N=8, T=160, 8 seeds,
mesma banda e mesma potência. Grades: γ mapeados, random, **GUE sintética**,
**equiespaçada**. Meta registra `verdict_supported_repulsion: false`.

**KE_late relativo ao controle random:**

| F | 0.02 | 0.05 | 0.10 | 0.20 | 0.40 | 0.80 |
|---|---|---|---|---|---|---|
| **riemann_zeros** | 0.978 | 0.875 | **0.686** | **0.462** | **0.351** | **0.485** |
| gue_synthetic | 1.004 | 0.965 | 0.942 | 0.906 | 0.899 | 1.395 |
| equispaced | 0.992 | 0.999 | 1.044 | 1.064 | 1.099 | 1.684 |

**A grade equiespaçada tem repulsão máxima — espaçamento perfeitamente regular,
nenhum par próximo — e não suprime nada: fica MAIS QUENTE que a aleatória.**
A GUE, que tem repulsão genuína, mal se move (0.90–0.94) e inverte em F = 0.80.
Só os ordinais reais produzem a supressão. **A hipótese de repulsão está morta.**

### O que sobrevive: ressonância triádica

Recalculando o proxy de tríade do próprio paper, `Σ ω_i + ω_j ≈ ω_k` (δ = 0.15):

| grade | **triad** | min_sep | KE/random (F=0.80) |
|---|---|---|---|
| riemann_zeros | **0.2444** | 0.2206 | **0.485** |
| gue_synthetic | 0.3577 | 0.1637 | 1.395 |
| random_band | 0.3636 | 0.0457 | 1.000 |
| equispaced | **0.4242** | 0.3820 | **1.684** |

Spearman(triad, KE) = **+0.80**; Spearman(min_sep, KE) = +0.40 — e com o sinal
*errado* para a hipótese de repulsão: mais repulsão associa-se a mais quente.

A leitura correta: **uma grade equiespaçada é uma progressão aritmética, portanto
satisfaz `ω_i + ω_j = ω_k` exatamente para muitos triplos** — ressonância de três
ondas máxima, cascata de energia máxima, o canal mais quente. Os γ mapeados são
irregulares *sem* serem aleatórios, de um modo que minimiza essas coincidências.
Não é o espaçamento mínimo que importa; é a estrutura aditiva.

### T5-limite (migração de scripts, 2026-08-08)

O proxy de tríade **não** ordena canais de **cardinalidade diferente**. Dirichlet
(n=10) tem Rδ̃ **mínimo** (~0.1825, amp real) e é o **mais quente**; von Mangoldt
(n=16) tem tríade alta e fica no meio; zeros (n=8) têm tríade intermédia e KE
mínimo. Correlação some / inverte fora do conjunto de 4 grades com **n=8 e amp=1**.

Consequência: a ligação T5 ↔ `R_δ` (C3) é **especulativa** — não “plausivelmente a
mesma coisa” — até existir proxy de tríade **normalizado por cardinalidade**.
T5 vale só *dentro* de {aleatória, GUE, equiespaçada, zeros mapeados} sob n=8
unitário. Ver `CANONICAL_CLAIMS_FROZEN.md` T5-limite e DO NOT associados.

Estrutura adicional, ainda não testada: os γ mapeados têm **gradiente de densidade**
(espaçamentos 0.631 → 0.221, razão 2.86), que nem GUE nem equiespaçada possuem.
Candidato natural a próximo controle: grade com o mesmo gradiente mas fases
aritméticas embaralhadas, para separar gradiente de estrutura aditiva.

### Status do claim

~~O efeito zeros≪random é **específico dos ordinais de Riemann**~~ **[SUPERADO
2026-08-09: zeta está no percentil 18–23; ver T4′]** *dentro* do
conjunto de controles n=8 testado (aleatória, GUE, equiespaçada). **Não** é
explicado por repulsão de níveis (T4). O mecanismo triádico sobrevive *só* nesse
escopo; **não** explica a ordenação dirichlet / vM / zeros. n = 4 grades, um
único (N,T), δ único; ligação a C3 pendente de proxy normalizado.
