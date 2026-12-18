# Neighbor channel at N = 100 with sieving through 11 · 14 October 2026

Public scientific extract · Original record SHA-256 ⟨af512a175b8f302e8dad73f2b3d1749150919526ff5592c014de5193560c9857⟩.

The following historical evidence is reproduced in Portuguese with public editorial notes in English. The original digest identifies the source before extraction. Historical filenames and hashes refer to the archived versions.

Teste do mecanismo da Adenda 1 com o nulo que ela pedia, a N_p = 100, δ = 0.1, k = −0.5 (`teste_crivo11.py` 51c53a157c7b6397; log 53ed7e2cd4407e3d; JSON d80506c13bd6f9dc; previsão declarada no cabeçalho antes de correr: rank dos primos em f_viz entre 10 e 90 de 101, com e sem auto-acertos).
- Nulo: 21 primeiros primos fixos; os 79 elementos seguintes são um subconjunto uniforme dos 96 primeiros inteiros ≥ 79 coprimos com 2·3·5·7·11 (os primos > 11 e 17 compostos 13², 13·17, …, 23²). **Aviso:** nesta gama os «ásperos» são quase os primos — cada alfabeto partilha ≥ 60 dos 79 elementos com os primos; é um nulo apertado por natureza, não uma amostra larga.
- Resultado (100 alfabetos; 500 permutações cada): **com auto-acertos** f_viz 0.770 ± 0.032, primos 0.745 → rank **25/101**; ρ 0.862 ± 0.035, primos 0.822 → rank 16/101. **Sem auto-acertos** f_viz 0.740 ± 0.035 → primos rank **53/101**; ρ 0.818 ± 0.039 → rank 52/101. Previsão: **OK nas duas condições.**
- Leitura: com os elementos crivados pelos mesmos ℓ pequenos (e tirando os auto-acertos, que são a outra diferença trivial), os primos deixam de ser outlier no canal do vizinho — consistente com o mecanismo do crivo da Adenda 1 (o produto sobre ℓ ≥ 13 contribui pouco: 0.677 contra 0.660 para a = 2, h = ±1). Contra o nulo (i) (lacunas rebaralhadas) e os Cramér ímpar/mod 6 os primos eram outlier (ranks 1, 2, 7, 24 de 101) porque esses alfabetos não têm elementos crivados.
- The sieve is sufficient to account for this observation. Other explanations remain possible. The proposed extension to N = 200 and δ = 0.05 was outside this check. Up to 1,300 the candidates coprime to primes through 11 include more composites.
