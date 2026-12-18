# CASC-01 · Adaptive forcing in the original field model

Scientific extract of the historical protocol of 2 September 2026. The design preceded the comparison runs. The final section identifies the subsequent record.

Original protocol SHA-256 `52c9aaca856999db1271b9c33665cefe67393c24eb63c895678e8769dd280345`

## Question and design

Does changing the forcing locally through a feedback field improve at least one of four transition measures? Two controls separate the comparison with a fixed baseline from the comparison at the adaptive arm's mean value of k.

The original simulation lacked fixed seeds, paired initial conditions, a dispersion report and a direct comparison of energy changes. The protocol introduced all four. Earlier percentages of 21, 58, 35 and 75 had no reproducible numerical basis in that simulation and served only as historical diagnostic targets.

The [runner](run_casc01.py) implements the following model on a 200 × 200 square grid of side 100 with reflecting boundaries, grid spacing 0.5, time step 0.05 and final time 500. The starting field is 0.15 plus independent Gaussian noise of standard deviation 0.08.

- The evolution is `∂ₜφ = 0.9φ − φ³ + 0.8∇²φ + f(1 + 0.25k)`. The six terms of f use the first six primes p, with spatial pattern `sin(2πpx/L) cos(2πpy/L)` and amplitude `exp(−0.45 gap/8)`. The first gap is 2 and subsequent gaps use the preceding prime.
- At time 180 a centered Gaussian of width 5.5 and amplitude 1.30 enters the time derivative for one step. This gives a nominal peak increment of 0.065.
- In ADAPT, ψ starts at zero and follows `∂ₜψ = 0.35∇²ψ − 0.10ψ + 0.65R − 0.35E`, with `R = |∇φ| + 0.05|φ|` and `E = φ²/2 + φ⁴/4`. Each update clips ψ to [−2.5, 2.5] and sets `k = −0.5 + 0.85ψ`.
- FIX sets k to −0.5. KMATCH uses a constant k equal to the space-time mean from three full ADAPT calibration trajectories with seeds 900, 901 and 902, averaged and rounded to four decimal places. Calibration reports the mean and clipping fraction only.

A preliminary 400-step check on one ADAPT seed found mean k ≈ −0.67 and 0.5% clipping. The Laplacian agreed with a direct reflecting implementation to 2 × 10⁻¹⁶. No comparison endpoint entered that check.

## Measurements and decision rule

Twenty paired replicates use seeds 1000–1019, identical starting fields and the same pulse in all arms. Define interface size `I(t) = Σ|∇φ|`. The endpoints are time from the pulse to the maximum of I, time from that peak to the first subsequent value at most 25% of the peak, energy change `ΔF = F(180⁻) − F(500)`, and the coefficient of variation (CV) of peak time. The protocol defines `F = Σ(φ²/2 + φ⁴/4 + |∇φ|²/2) dx²`. The original speed statistic telescopes and remains diagnostic, as does its CV.

For each control the [analysis](analyse_casc01.py) forms within-replicate differences d = ADAPT minus control. It uses `z = mean(d) √n / sd(d)` for the first three endpoints, with sample SD and n finite pairs. Improvement requires z ≤ −3 for a time or z ≥ 3 for ΔF. The CV comparison uses 4,000 paired bootstrap draws. Its 99.73% percentile interval must lie strictly below zero. The reverse directions indicate disadvantage. Fewer than ten finite pairs block an endpoint.

The protocol requires agreement with the original v4 implementation to 10⁻¹⁰ for φ after 200 steps with identical seeds in both adaptive and fixed modes. The Laplacian must agree with SciPy to 10⁻¹². Additional checks require matching initial-field hashes, 20 runs per arm, finite final fields and zero recalculations. If fewer than half of any arm's relaxation times are finite, relaxation alone is excluded. Failure of a mandatory check or loss of all endpoints blocks the comparison.

| Code | Prespecified interpretation |
|---|---|
| 6.1 | The same endpoint improves against FIX and KMATCH. |
| 6.2 | At least one endpoint improves against FIX and none improves against KMATCH. A shift in mean k remains a possible explanation. |
| 6.4 | All available contrasts against FIX fall inside the thresholds or their CV interval contains zero. |
| 6.5 | At least one endpoint is worse against FIX. This takes priority over a favorable endpoint. |

The prediction was 6.2, followed by 6.4. The original v4 source cited in the protocol has SHA-256 `aa610ed1c8402bfb53d67be702425ffe7cb7bbefa20d6a9edab10a65741567e1` with LF line endings. The [distributed source](cascade_v4_verbatim.py) replaces a sentence in the opening description. The numerical code is unchanged.

## Subsequent record

[Calibration](casc01_out/regime.json) gave k = −0.8939. [Checks](casc01_out/gates.json) excluded relaxation in all three arms. The [recorded code](casc01_out/adjudicacao.json) was 6.5. Peak times were effectively constant within each arm, 0 for FIX and KMATCH and 5.85 for ADAPT. The zero baseline makes its peak-time CV undefined. The pulse produced no resolved cascade, so the large standardized differences cannot establish a transition effect. The [trial rows](casc01_out/casc01_trials.csv) retain the original measurements.
