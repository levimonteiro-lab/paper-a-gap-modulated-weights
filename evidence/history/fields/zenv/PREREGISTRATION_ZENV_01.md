# ZENV-01 · Spatial and temporal forcing against matched controls

Scientific extract of the historical protocol of 2 September 2026, including the amendment made before comparison runs. The final section identifies the subsequent record.

Original protocol SHA-256 `f0b5728a93e0ceb1cbd3fe74eaf4b2fbd76f29792a44bc96328f02a87c893019`

## Questions and model

Q1 asks whether the PRIME spatial pattern reduces the measured incidence of near-triads relative to a radially matched randomized pattern. Q2 asks whether a time envelope derived from ordinates of zeta zeros reduces the temporal variance of the field energy relative to a matched stochastic envelope. Earlier comparisons used unequal forcing budgets or showed no separation. The primary contrasts here use equalized budgets.

The [runner](run_zenv01.py) uses a periodic 64 × 64 grid on a square of side 2π, diffusion D, cubic term −0.55φ³, forcing multiplier 1.2 and exponential RK4 for 500 steps of size 0.01. An initial Gaussian field of SD 0.05 evolves with a clamp `φ ← 3 tanh(φ/3)` each step. D = 0.01 determines the decision. D = 0.002 is a spatial diagnostic.

- **Q1.** Every 20 steps, sort the squared Fourier magnitudes and take the highest 30 modes. For each unordered pair of distinct modes count each retained target whose two grid indices differ from the componentwise index sum by strictly less than 0.05 × 64 in each coordinate. The historical score W divides this count by 30. Average the final five samples.
- **Q2.** Record `E(t) = Σφ²` every step. Use the sample variance of E over the final 40% of the trajectory.
- The secondary quantities are spectral entropy S averaged over the last five samples, final spectral energy fraction above radius 16 and mean tail energy. The original S divides by log 64 on the two-dimensional array. ZENV-03 uses a different denominator.

## Arms and budgets

Each arm uses 20 initial-condition seeds. The runner uses seeds 1000–1019 for Q1 and 2000–2019 for Q2. Spatial forcing is the real inverse transform of a 25-term array. The primary Q1 comparison sets `Σ|f̂|² = 25` with a constant time multiplier. The unscaled arrays are diagnostic.

| Arm | Spatial construction |
|---|---|
| HARM | Unit coefficients at diagonal indices 1 through 25. |
| RAND | Random grid cells with unit coefficients and a separate seed per replicate. |
| PRIME | For the first 25 primes p, row ⌊1.618p mod 64⌋, column p mod 64, phase 0.618 times the zero-based position. |
| CASADO | Draw from the occupied PRIME radii with half-bin jitter, uniform angle and uniform phase. Round to grid cells and add unit phasors. The radial distribution is matched by sampling. |
| PSHUF | Keep PRIME cells and magnitudes and permute phases. |

Q2 uses spatial PRIME at D = 0.01. Each temporal multiplier is `1 + 0.5Γ(t)`. For ZERO take the first 30 ordinates γₙ and use

`Γ(t) = (1/30) Σ wₙ sin(c γₙ log(γₙ) t)`, with `c γ₃₀ log(γ₃₀) = 0.25π/dt`.

The weights are `wₙ = max(1 − 0.5 sₙ, 0.05)`. The runner uses forward differences of the smooth counting function `N̄ = 1 + θ/π` and repeats the last difference to obtain 30 spacings. It uses the same c for all temporal arms.

- CASADO-T draws 30 uniform points in the unfolded interval, the conditional Poisson construction at fixed count. It sorts and maps them back through the inverse smooth counting function and permutes the weights.
- ZERO-w1 uses unit weights. PHASE retains the ZERO frequencies and randomizes phases. PER uses the mean angular frequency. All four nonconstant controls match the variance of Γ for ZERO.
- NONE sets Γ to zero. The runner records both raw and equalized versions. The equalized comparison determines the outcome.

## Pre-comparison amendment and checks

The original reproduction check targeted three S values and three W values at D = 0.01 and seed 42 to 10⁻⁶. The preliminary comparison reproduced S to about 10⁻¹⁶ but gave W values of 51.02 versus 50.59 for HARM and 45.67 versus 45.27 for RAND. Real fields have equal-energy mirror modes. Ordering tied cells at the top-30 boundary affected PRIME too, with 49.41 versus 50.06 across sorting conventions.

The amendment specified stable sorting for all comparison arms. Only the three S checks retained veto power in the reproduction check. PRIME W under the earlier sorting convention remained diagnostic. The amendment also matched ZERO-w1 variance because its unadjusted amplitude was about 3.6 times larger.

Other mandatory checks require an equalized power discrepancy below 10⁻⁹, envelope frequency at most 0.25π/dt, the expected 30-ordinate digest, 20 replicates per primary arm and zero recalculations. The digest of the first 30 ordinates, formatted to six decimals and joined with commas, is `8c56185f573fe02ee696bf99391e7c317ae655b310d26baa65aa55b748d68f2f`.

## Decision rule

The [analysis](analyse_zenv01.py) uses `z = (mean A − mean B) / √(sd(A)²/20 + sd(B)²/20)` with sample SDs. Q1 compares PRIME with CASADO on W. Q2 compares ZERO with CASADO-T on energy variance. Each improvement requires z ≤ −3. A value ≥ 3 on either comparison takes priority as a disadvantage (6.5). Otherwise the codes are 6.1 for both improvements, 6.2 for Q1 alone, 6.3 for Q2 alone and 6.4 for both scores strictly between −3 and 3. A failed mandatory check blocks the decision. The prediction was 6.4.

## Subsequent record

The [checks](zenv01_out/gates.json) passed. The [recorded decision](zenv01_out/adjudicacao.json) was 6.4, with z = −0.04513 for Q1 and +0.000707 for Q2. Neither contrast reached the threshold. The [trial rows](zenv01_out/zenv01_trials.csv) cover 640 runs, including diagnostics. The decision concerns these observables and this model only.
