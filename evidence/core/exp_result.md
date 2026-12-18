# Hard floor and exponential weights · historical measurements

Public scientific extract · Original record SHA-256 ⟨00bf8feaa2a2157613b742fc4660e241fc7729a15553dec903e7665a8410babb⟩.

The [forecasts](exp_prediction.md) preceded the exploratory sweep on 13 October 2026. The log-frequency calculation used a Gaussian window, δ = 0.1, amplitudes proportional to w/(√m + 1), squared sum one and g₂ = 1. The independent implementation reproduced 0.224611 and 0.390823 at k = −0.5 and 0, and the five tabulated scores 0.143154, 0.102122, 0.056845, 0.344115 and 0.407287 at 100 primes.

## Measured ratios

Each hard or exponential column gives Rδ(k)/Rδ(0). At the three prefix sizes of 100, 200 and 1,000 primes, the denominators were 0.3908, 0.4348 and 0.5171. The middle columns show floor occupancy and coefficients of variation (CV) of the weights.

| k | Hard, 100 | Floor, 100 | Exp, 100 | CV hard, 100 | CV exp, 100 | Hard, 200 | Exp, 200 | Hard, 1,000 | Exp, 1,000 |
|---|---|---|---|---|---|---|---|---|---|
| −1.10 | **0.123 (min.)** | 59 % | 0.583 | 1.10 | 0.52 | 0.110 | 0.592 | 0.120 | 0.546 |
| −0.75 | 0.261 | 33 % | 0.730 | 0.81 | 0.37 | 0.266 | 0.741 | 0.257 | 0.699 |
| −0.65 | 0.334 | 21 % | 0.772 | 0.69 | 0.33 | 0.349 | 0.783 | 0.336 | 0.745 |
| −0.60 | 0.413 | 19 % | 0.793 | 0.63 | 0.30 | 0.430 | 0.804 | 0.409 | 0.767 |
| −0.50 | 0.575 | 10 % | 0.834 | 0.51 | 0.26 | 0.594 | 0.844 | 0.559 | 0.812 |
| −0.25 | 0.880 | 0 % | 0.927 | 0.20 | 0.14 | 0.894 | 0.934 | 0.865 | 0.916 |
| 0 | 1 | 0 % | 1 | 0 | 0 | 1 | 1 | 1 | 1 |
| +0.50 | 1.042 | 0 % | 1.044 | 0.19 | 0.34 | 1.030 | 1.015 | 1.044 | 1.018 |

## Comparison with the forecasts

1. The hard-floor score decreased as k decreased on the sampled portion from 0 to −0.63. Global monotonicity failed. Deep in saturation the sampled minima occurred near −1.10, −1.15 and −1.25 with 59%, 64% and 53% of weights at 0.05. The corresponding ratios were around 0.11–0.12 and rose to about 0.17, 0.14 and 0.12 at −1.5. These minima exceed the allowable floor occupancy.
2. Exponential weights never hit a floor. In the sampled nonpositive range the score decreased toward the endpoint −1.5 for each size. At 100 primes and k = −0.5 its score was 0.3259, or 0.834 of the uniform score, above the forecast of 0.25–0.30.
3. At matched weight CV the two normalized curves differed by at most 0.006 up to CV about 0.45, and by at most 0.04 up to CV about 0.58. The difference reached 0.08–0.10 around CV 0.66–0.69, where about 21% of the linear weights were clipped. At the same k = −0.5 the 100-prime ratios were 0.575 and 0.834. Floor occupancy in the three prefixes was 10%, 8.5% and 11.3% at −0.5 and 21%, 21% and 21.3% at −0.65.
4. These measurements support using CV to compare the laws at modest tilt. The choice of k also depends on the law and the permitted occupancy. This finite sweep establishes neither continuous minimization nor a result for randomized alphabets.
