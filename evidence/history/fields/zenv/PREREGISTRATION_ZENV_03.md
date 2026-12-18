# ZENV-03 · Matched forcing in a two-dimensional vorticity model

Scientific extract of the historical protocol of 2 September 2026. The design preceded the comparison runs. The final section identifies the subsequent record.

Original protocol SHA-256 `01ab211053d3904866216f1d146aba575b06a78d0345fcb2998f0cdec9bfddd8`

## Questions and model

[ZENV-01](PREREGISTRATION_ZENV_01.md) found no threshold crossing in a nearly linear regime. A subsequent calibration, ZENV-02, could not establish the required nonlinear regime in that field model. ZENV-03 uses forced two-dimensional Navier–Stokes dynamics with quadratic interactions, friction and viscosity. The comparisons concern this specified model.

The [runner](run_zenv03.py) evolves the vorticity ω according to

`∂ₜω + u·∇ω = ν∇²ω − αω + A b(x)[1 + 0.5Γ(t)]`,

where velocity is recovered from the streamfunction by `u = ∇⊥ψ`, `∇²ψ = ω`. The square [0, 2π]² is periodic, the grid is 64 × 64, ν = 0.002, α = 0.1 and dt = 0.02. The method is ETDRK4 with 32 contour points, two-thirds dealiasing of the nonlinear term and zero mean vorticity. Initial values are independent Gaussian draws with SD 0.1 before removing their mean. The first 3,000 steps are discarded. Only the next 3,000 steps, covering times 60 to 120, enter the endpoints.

## Preliminary information and amplitude selection

Before the comparison, PRIME at A = 1 and 4 gave mean squared vorticities near 1.7 and 21 in integrator checks. At A = 4 an initial perturbation of scale 10⁻⁶ reached order one in about 25 time units and the recorded Courant number was 0.43. A preliminary two-dimensional Kuramoto–Sivashinsky solver diverged near time 320 and was excluded. A short PRIME plus ZERO diagnostic, 40 burn-in steps and 60 sampling steps, gave W = 5.51 and S = 0.54 during the initial transient. These samples lie outside the comparison window.

For equalized PRIME, consider A in {1, 2, 4, 8} and seeds 900, 901 and 902. Perturb each initial field by Gaussian noise of scale 10⁻⁶. After the burn-in, measure the RMS separation divided by the reference RMS vorticity. Record the maximum velocity component in absolute value times dt/dx for the Courant number (CFL). Average each diagnostic over the three seeds. Choose the smallest A with relative separation > 0.1 and CFL < 0.6. An empty selection blocks the experiment. The predicted amplitude was 4, with 2 also considered possible.

## Measurements and matched controls

**Q1, spatial support.** With a constant time multiplier, compare PRIME against CASADO on W, the mean triad score sampled every 20 steps in the measurement window. Stable sorting selects the 30 largest squared Fourier magnitudes of ω. For each unordered pair of distinct selected modes count retained targets within 0.05 × 64 of the sum of the pair's indices in both coordinates, using strict inequalities. Divide by 30.

PRIME uses the first 25 primes p at row ⌊1.618p mod 64⌋ and column p mod 64 with phase 0.618 times the zero-based position. CASADO draws 25 radii from the PRIME distribution with half-bin jitter and uniform angles and phases. HARM uses the diagonal harmonics, RAND random grid cells and PSHUF the PRIME cells with permuted phases. Equalization scales the real inverse transform b to unit spatial standard deviation, the RMS convention used for the fluctuating field. Q1 also records a diagnostic power scaling relative to PRIME.

**Q2, time envelope.** On equalized spatial PRIME compare ZERO against CASADO-T on the sample variance over time of `E(t) = Σω²`, recorded at every measurement step. With the first 30 zeta-zero ordinates γₙ, define

`Γ(t) = (1/30) Σ wₙ sin(c γₙ log(γₙ) t)`, where `wₙ = max(1 − 0.5 sₙ, 0.05)`.

The spacings sₙ are forward differences of the smooth zero count with the final difference repeated. The common scale sets `c γ₃₀ log(γ₃₀) = 2π ω_rms(A*)` from the selected calibration. CASADO-T samples 30 uniform points on the unfolded interval, maps them back through the inverse smooth count and permutes the weights. ZERO-w1 uses unit weights, PHASE random phases and PER the mean angular frequency. These four controls match the variance of Γ for ZERO. NONE sets Γ to zero.

Secondary measures are spectral entropy normalized by log(64²), final spectral energy fraction above radius 16, mean E and RMS vorticity. Q1 and Q2 each use 20 seeds per arm. The archived runner uses 1000–1019 and 2000–2019 respectively.

## Checks and decision rule

The [analysis](analyse_zenv03.py) requires successful amplitude selection and relative separation > 0.1. The maximum CFL **over all production arms** must be < 0.6. The remaining checks require finite energy, mean E at zero forcing below 10⁻³ of the value at the selected amplitude, normalization error < 10⁻⁹, maximum envelope angular frequency ≤ 0.5π/dt, a verified 30-ordinate catalogue, 20 runs per primary arm and zero recalculations. The catalogue digest uses the first 30 ordinates to six decimals joined with commas, SHA-256 `8c56185f573fe02ee696bf99391e7c317ae655b310d26baa65aa55b748d68f2f`.

Failure of a mandatory check blocks both decisions. Otherwise the index for each contrast is `z = (mean A − mean B) / √(sd(A)²/20 + sd(B)²/20)`, using sample SDs with the matched control second. Improvement requires z ≤ −3. A disadvantage at z ≥ 3 on either contrast takes priority (6.5). Otherwise 6.1 denotes both improvements, 6.2 Q1 alone, 6.3 Q2 alone and 6.4 both indices strictly between −3 and 3. The prediction was 6.4, followed by 6.5.

## Subsequent record

[Calibration](zenv03_out/regime.json) selected A = 2. The [production checks](zenv03_out/gates.json) recorded relative separation 0.617 and maximum CFL 1.013, above the 0.6 limit. The [decision](zenv03_out/adjudicacao.json) was **blocked**. The 320 [trial rows](zenv03_out/zenv03_trials.csv) support no formal comparison under this protocol.
