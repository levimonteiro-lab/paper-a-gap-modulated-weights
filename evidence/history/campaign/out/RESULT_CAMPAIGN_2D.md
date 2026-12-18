# RESULT — CAMPAIGN-2D (full n=40, ambas as plantas)

**Pré-registo:** `PREREGISTRATION_2D_GAP_FORCING.md` (congelado 2026-08-09)  
**EXP-2D-0:** GREEN (P1+P2) — suporte e não-invariância OK; **não** é “P2 partido”.  
**Framing:** falsificação de **H1**, não caça a efeito positivo.  
**Paper A / C1–C4:** **não dependem**; `feeds_frozen_text = false`.  
**Parâmetros:** `k`, banda e S1 **não** foram ajustados a meio do run.

---

## Veredicto entre plantas (matriz pré-registada)

| P1 H1 | P2 H1 | célula |
|---|---|---|
| **FAIL** | **FAIL** | **nulo limpo** (para a predição H1) |

**Frase máxima (suplemento, uma linha):**

> Under 2D plants with C1+S1, gap pairing did not reduce late energy vs shuffle/random-band; diagnostic only.

Isto **fecha a pergunta H1** sob o prereg. Não promove wells, Möbius, nem altera `w_n(k)` no Paper A.

---

## H1 (principal) — falha em ambas

Critério pré-registado: `mediana(M1(gap)) < p5(M1(shuffle))`, p empírica &lt; 0.01.

| planta | gap med | shuf p5 | gap &lt; shuf p5? | p emp (shuf ≤ gap med) | Δmed (gap−shuf) |
|---|---:|---:|---|---:|---:|
| **P1** | 9.115 | 8.093 | **não** | **0.85** | **+0.542** (gap mais quente) |
| **P2** | 0.025597 | 0.022755 | **não** | **0.975** | **+0.00175** (gap mais quente) |

0 BLOW em todos os braços (P1 e P2). Nenhuma seed descartada por máscara vazia.

---

## Tabelas M1 (n=40)

### P1 — Plasma Onsager (`E_kin` late)

| arm | n_ok | n_blow | M1 median | M1 std |
|---|---:|---:|---:|---:|
| gap | 40 | 0 | 9.115 | 0.657 |
| uniform | 40 | 0 | 9.793 | 0.878 |
| shuffle-gaps | 40 | 0 | 8.573 | 0.517 |
| random-band | 40 | 0 | 8.468 | 0.207 |

**Ordem frio→quente:** `random-band < shuffle-gaps < gap < uniform`

### P2 — ETDRK4 φ (`φ_late`)

| arm | n_ok | n_blow | M1 median | M1 std |
|---|---:|---:|---:|---:|
| gap | 40 | 0 | 0.025597 | **0** (atractor fixo) |
| uniform | 40 | 0 | 0.026207 | **~0** (atractor fixo) |
| shuffle-gaps | 40 | 0 | 0.023846 | 0.000755 |
| random-band | 40 | 0 | 0.029164 | 0.00173 |

**Ordem frio→quente:** `shuffle-gaps < gap < uniform < random-band`

---

## Cheques de fecho (watch list)

### 1. gap vs uniform

| planta | \|med_g − med_u\| / mid | dispersão | leitura |
|---|---:|---|---|
| P1 | **7.2%** | ambas com std &gt; 0.6 | distinguíveis: gap mais frio que uni, mas **ambos mais quentes que shuffle/random-band** |
| P2 | **2.4%** | std≡0 nos dois | dois atractores **pontuais** distintos (IC esquecida); diferença pequena face ao contraste shuffle |

→ Em P2, o contraste dominante **não** é gap vs uni (quase vizinhos); é **shuffle vs (gap/uni)** e random-band à parte.  
→ H secundária “gap ≠ uni em magnitude grande” **não** é o eixo H1; H1 já falha independentemente.

### 2. shuffle

- Em **ambas** as plantas: mediana shuffle **abaixo** de gap; fracção `shuf < gap_med` = 0.85 (P1) / 0.975 (P2).
- Variância de shuffle **não** é nula (P2: std≈7.5e-4 vs gap std=0).
- Leitura sob prereg: há **efeito de ordem dos gaps** no sentido *oposto* a H1 (embaralhar arrefece, não o pareamento natural).  
- **Não** se declara “shuffle é o sinal de design” nem se reabre forçamento — só se regista que H1 (gap mais frio) falha de forma limpa.

### 3. random-band (posição final)

| planta | posição |
|---|---|
| P1 | **mais frio** da ordem |
| P2 | **mais quente** da ordem |

→ Controlo de posição (Z3) **não** replica ordenação entre plantas.

### 4. Spearman P1×P2 (só no fecho)

Sobre as 4 medianas de braço (M1):

| | |
|---|---|
| Spearman ρ | **−0.20** |
| p (approx.) | **0.80** |

Ordenações **não** concordam (sobretudo random-band). A matriz de veredictos para **H1** é nulo limpo (FAIL+FAIL); a **ordenação completa** dos quatro braços **não** se replica entre plantas — coerente com “diagnostic only”, sem regra de projecto.

### 5. Sensibilidade P2 e ΔF/‖F‖ ~1%

- EXP-2D-0: `max|ΔF|/‖F‖` shuffle ≈ 0.6–1.1% — forcing ≠ 0 e não-invariante.
- Full: M1 **separa** braços (spread_rel ≈ 21%); não é planta cega.
- gap/uniform com std=0: dinâmica esquece IC e cai no atractor do forçamento; o ensemble de H1 para shuffle continua válido (40 permutações).
- Cohen d P2 gap−shuf ≈ 3.2 está **inflacionado** pela variância nula de gap — usar medianas/p_emp, não d como headline.

---

## O que isto **não** autoriza

- ❌ Promover C1 / alterar `w_n(k)` no audit canónico  
- ❌ “O 2D confirma o Paper A”  
- ❌ Reabrir o bloco 2D retirado (`p ∼ 10⁻⁹`, d≈1.17)  
- ❌ Declarar “gap inútil” como claim físico fora do toy; a frase é a do suplemento, diagnostic only  

## Paper A

**Independente.** Não se esperou nem se bloqueou texto canónico por esta campanha.

---

## Artefactos

| ficheiro | conteúdo |
|---|---|
| `EXP_2D_0_meta.json` / `EXP_2D_0_RESULT.md` | pré-voo |
| `campaign2d_P1_full.csv` + `_meta.json` | P1 n=40 |
| `campaign2d_P2_full.csv` + `_meta.json` | P2 n=40 |
| `campaign2d_joint_meta.json` | veredicto + frase |
| `NOTE_P1_PARTIAL_INTERPRETATION.md` | indício n=8 (pré-full) |
| `WATCH_FULL_P2.md` | critérios de vigia (cumpridos no fecho) |
| `SUPPLEMENT_NOTE_2D.md` | linha de suplemento |

CSV por (braço, semente): M1, M2, status, S1, Σa², banda, n_cells, m_eff, plant.
