# Finite-prefix energy and slope ratios · 22 October 2026

Public scientific extract · Original record SHA-256 ⟨6d5603f2b81c0b094e5bb1c0ed6a8cd229e6b8985db08e8d6b17c78d907c9b0b⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

This is a retrospective numerical cross-check of three archived scans. Its original calculations were not subject to an independent verification at that time.
- **A reprodução:** `confere_curva_u_c1196.py` (821be534bc703954), sobre os zeros do estudo: `_common/data/zeta_zeros_500.txt` (69cbcdf8f37f6818) e `_common/data/user_zeros_list.txt` (7e7552a59d3158a1). A saída é `confere_curva_u_c1196_out.json` (731400522ae96824), com o log.
  - Os pesos e os gaps são os do estudo (`_common/weights.py`): w_p = 1 + k·g_p/log p, com k = −0.5, g_p o gap antes de p e g(2) = 1, e o piso 0.05; os uniformes são w_p = 1.
  - Os primeiros 10 zeros dos dois ficheiros dão os mesmos números, às casas mostradas.
- **As tabelas do estudo** leu-as `le_tabelas_curva_u_c1196.py` (de3ac1a2e0061936), sem refazer as contas do estudo. São três, em `reports/`, conferidas pelo sha:
  - o relatório do item 0.2b, `02b_ratio_vs_Np_z10_max100000.txt` (95e906aef78a8522), de 26/07;
  - o CSV com piso e 10 zeros, `u_curve_RE_vs_Np_z10_floor0.05.csv` (f56b7c3cf69e11a7), de 30/07;
  - o CSV denso, `u_curve_every_prime_pmax999983_z1000_floor0.05.csv` (98ea1ca5e3705bf2), de 30/07.
  - A saída é `le_tabelas_curva_u_c1196_out.json` (3a7b5f553a3a97c0), com o log. Leu cópias das três, feitas no contentor a 22/10 e conferidas pelo sha.

## 1. O que o parecer diz, e se confere
| o que o parecer diz | a conta | |
|---|---|---|
| R_E sem piso, 10 zeros: o mínimo, 2.6243, em N_p = 5 000; 3.0901 em 10⁵ | 2.6243 e 3.0901; o relatório do item 0.2b (`reports/02b_ratio_vs_Np_z10_max100000.txt`, 95e906aef78a8522) diz «w_floor=None» e dá os mesmos dois números | ✓ |
| R_E com piso, 10 zeros: o mínimo, 2.9972, em 2·10⁴; 3.0808 em 10⁵; a subida, cerca de 2.8 % | 2.9972 e 3.0808 (o CSV `u_curve_RE_vs_Np_z10_floor0.05.csv`, f56b7c3cf69e11a7, e a conta); 2.79 % | ✓ |
| a razão das derivadas, com piso: o mínimo, 2.4516, em 5 000; 2.9851 em 10⁵; a subida, cerca de 21.8 % | do mesmo CSV: 2.4516 e 2.9851; 21.76 % | ✓ |
| o «gradiente» é \|∂_σ E\|, e não a norma nas duas direcções | nos dois scripts, dE/dσ = 2 Re(T̄·∂_s T), com ∂_s T = Σ w (−log p) p^(−s) | ✓ |
| no denso, com 1000 zeros: o mínimo, 3.281645, em N_p = 72 089; no fim, 3.282819 | 3.2816449 em 72 089 e 3.2828192 em 78 498 (o CSV denso, 98ea1ca5e3705bf2); nos N_p de 5 000 e 2·10⁴, os R_E do CSV (3.7710 e 3.4873) são os da minha conta | ✓ |
| a identidade, sem piso: E(k) = A + 2kB + k²C, exacta | a diferença relativa entre os dois lados fica abaixo de 1.1·10⁻¹⁵ em todos os conjuntos e N_p da conta | ✓ |
| k_min = −B/C: 10 zeros, −1.079 (5 000) e −1.069 (10⁵); 1000 zeros, −0.851 e −0.947 | −1.079, −1.069; −0.851, −0.947 | ✓ |
| R̃_E = (E_U/D_U)/(E_G/D_G), com D_w = Σ w²/p, com piso: 10 zeros, 0.8866, 0.7157, 0.7289, 0.7688 (N_p = 50, 5 000, 2·10⁴, 10⁵) | os mesmos | ✓ |
| … e 1000 zeros: 1.0030, 0.8920, 0.8481, 0.8120 | os mesmos (o R_E com 1000 zeros em 10⁵, para lá do denso, é 3.2542) | ✓ |
| os blocos de 10 zeros, R_E com piso em 5 000, 2·10⁴ e 10⁵: zeros 1–10, 3.0258, 2.9972, 3.0808 | os mesmos | ✓ |
| … zeros 491–500 (t ≈ 800–811): 3.7839, 3.5972, 3.3392 | os mesmos | ✓ |
| … zeros 991–1000 (t ≈ 1409–1419): 4.3894, 4.3519, 4.3366 | os mesmos | ✓ |
| o −0.5 vem da construção dos pesos (a média perto de 1/2), e não de uma lei dos zeros | o item 0.0 do STATUS: «k* ≈ −0.498 em 10k primos para ⟨w⟩ = 1/2» (aí em LaTeX) | ✓ |

**A correcção a duas frases minhas:**
- An earlier synopsis had described both ratios as decreasing to the end of the scan without a minimum. This statement was too strong.
- Como o parecer diz, há pequenas oscilações. O mínimo do R_E está em 72 089, e o fim é 0.0012 mais alto. O do R_∇ é o último primo, mas também não desce sempre. De primo a primo, o R_E sobe em 47 % dos passos e o R_∇ em 48 %.
- A descrição certa é «tendência decrescente, sem U pronunciado no intervalo examinado». A versão 1 das notas di-lo.

## 2. O que acrescento
- **O R̃_E também muda de lado com o bloco de zeros.** Fica entre 0.72 e 0.89 nos zeros 1–10 e entre 0.83 e 0.90 nos 491–500, mas entre 1.04 e 1.09 nos 991–1000, nos quatro N_p da conta. Normalizado pela diagonal, o esquema que tem a energia relativamente menor depende do bloco. Daqui não se separa a altura do acaso de um bloco.
- **O k_min não é uma constante:** vai de −0.77 a −1.11 nos cinco conjuntos e quatro N_p da conta.
- **Uma consequência da leitura de quadratura do parecer** (o seu §5), que é uma hipótese:
  - V_N = Σ g_j p_j^(−s)/log p_j aproxima ∫₂^(p_N) x^(−s)/log x dx. Esse integral é a parte suave de U_N = Σ p^(−s), pelo teorema dos números primos.
  - Então k = −1 cancelaria essa parte, e T = U_N − V_N ficaria a flutuação da soma dos primos em torno do seu integral. Um k_min perto de −1 nos zeros baixos (de −1.07 a −1.11 nos 10 primeiros, com N_p de 5 000 a 10⁵) é o que essa leitura espera.
  - Mais acima, a quadratura piora, porque a fase muda cerca de t·g_p/p dentro de um gap. Isso afastaria o k_min de −1, e com 1000 zeros (até t ≈ 1419) ele fica entre −0.85 e −0.95, nos mesmos N_p.
  - Não a provei. Para a testar, comparam-se V_N e o integral, à mesma altura e ao mesmo corte.

## 3. O que se pode fazer com o estudo
- **O que o parecer propõe** é um experimento limitado:
  - blocos de zeros de igual tamanho, a várias alturas;
  - controles fora dos zeros;
  - os pesos baralhados dentro de faixas estreitas de log p;
  - um corte abrupto contra um suave.
  - As medidas são a energia bruta, a normalizada pela diagonal e a parte cruzada, com o mínimo e a subida definidos antes de medir.
- **Para ser um teste**, falta:
  - um plano selado antes das contas novas, com as alturas e os blocos fixados;
  - alturas fora do ajuste, para qualquer k ajustado;
  - a medida (bruta ou normalizada) escolhida antes.
