# CASC-02 · Adaptive forcing in a metastable field

Scientific extract of the historical protocol of 2 September 2026. The design preceded the comparison runs. The final section identifies the subsequent record.

Original protocol SHA-256 `03c1f72d26deec97b4188735f1fd6cec8573e2a635f672704dd1f8228d0c1db8`

## Question and design

The pulse in [CASC-01](../casc01/PREREGISTRATION_CASC_01.md) produced almost no relative energy change. The fixed arms peaked at the pulse and never reached the relaxation threshold. CASC-02 asks whether the same feedback rule improves a transition in a different field model with an initially metastable state, thermal noise and a nucleating pulse. The conclusions apply only to this specified system.

The [runner](run_casc02.py) evolves a tilted double well on a 200 × 200 square grid of side 100 with reflecting boundaries, spacing 0.5, time step 0.05 and final time 700.

- The equation is `∂ₜφ = D∇²φ + φ − φ³ + h + εf(1 + 0.25k) + √(2Θ) ξ` with D = 1, h = 0.15 and Θ = 0.001. The initial field is −1 plus independent Gaussian noise of standard deviation 0.05. Euler–Maruyama adds independent normal increments of variance 2Θ dt per cell.
- The forcing sums `sin(2πpx/L) cos(2πpy/L) exp(−0.45 gap/8)` over the first six primes. The first gap is 2, followed by preceding gaps. The spatial field is normalized to unit RMS before scaling by ε. At time 50 the field receives the increment `Aₚ exp(−d²/(2σ²))` at distance d from the center, with σ = 5.5.
- ADAPT uses `k = −0.5 + 0.85ψ`. Starting at zero, ψ follows `∂ₜψ = 0.35∇²ψ − 0.10ψ + 0.65R − 0.35E` and is clipped to [−2.5, 2.5] after each update. Here `R = |∇φ| + 0.05|φ|` and `E = φ²/2 + φ⁴/4`. FIX uses k = −0.5 and KMATCH uses the calibrated constant given below.

A 60-time-unit preliminary check on one FIX seed at ε = 0.10 found no nucleation without a pulse or at amplitude 0.5. At amplitude 1.0 a droplet grew and mean φ rose from −0.91 to −0.78. A front speed of roughly 0.2–0.3 motivated the choice of 650 time units after the pulse. Full comparison endpoints were unavailable at this stage.

## Calibration and endpoints

Use seeds 900, 901 and 902. Define nucleation by positive spatial mean φ at the final time. Define `F = Σ(φ⁴/4 − φ²/2 − hφ + D|∇φ|²/2) dx²` and `ΔF = F(50⁻) − F(700)`.

1. Choose the largest ε in {0.02, 0.05, 0.10} with zero spontaneous nucleations in three unpulsed FIX trials.
2. At that ε choose the smallest amplitude in {0.5, 1.0, 1.5, 2.0} that produces nucleation in all three FIX trials with mean `ΔF/|F(50⁻)| > 0.01`. Failure of either selection blocks the experiment.
3. Set KMATCH to the mean space-time k across three ADAPT calibration runs at those settings. The runner rounds it to four decimal places. The predicted settings were ε = 0.10 and amplitude 1.0.

Twenty paired replicates use seeds 1000–1019 and the same initial field, thermal noise and pulse across arms. With `I(t) = Σ|∇φ|`, measure time from pulse to peak I, delay from peak to the first subsequent I at most one quarter of the peak, ΔF and the coefficient of variation (CV) of peak time.

## Checks and decisions

- In every arm require peak-time sample SD ≥ 0.05 and SD of ΔF divided by its absolute mean ≥ 10⁻⁴. In FIX and ADAPT at least 90% must nucleate and at least 50% must have finite relaxation times. Failure of these conditions blocks the entire comparison.
- Require the no-pulse check, paired inputs, the original controller, 20 replicates per arm, finite final fields, zero recalculations and `D dt/dx² < 0.25` (here 0.2). The protocol specified hashes of paired inputs and controller code. The [implemented checks](analyse_casc02.py) use common replicate seeds for the matched draws and compare one ψ update with the v4 reference to 10⁻¹². The distributed v4 source has a revised introductory description.
- For each control form paired differences d = ADAPT minus control. With n finite pairs, `z = mean(d) √n / sd(d)` uses sample SD. A time must have z ≤ −3 or ΔF must have z ≥ 3 to count as improved. For the CV difference, a 99.73% percentile interval from 4,000 paired bootstrap draws must lie strictly below zero. Reverse directions indicate disadvantage. Fewer than ten finite pairs block a metric.
- Code 6.1 requires improvement on the same metric against both controls. Code 6.2 requires improvement against FIX on some metric and none against KMATCH. Code 6.4 indicates no threshold crossing against FIX. Code 6.5 takes priority for a disadvantage against FIX on any metric. The predicted outcome was 6.4, followed by 6.2.

## Subsequent record

[Calibration](casc02_out/regime.json) selected ε = 0.10, amplitude 1.0 and matched k = −2.2943. The [checks](casc02_out/gates.json) show nucleation in all arms. Relaxation times were finite in 100% of ADAPT and 0% of both controls. The relative SD of ΔF in ADAPT was 2 × 10⁻⁵. Both the relaxation and dispersion requirements failed. The [decision](casc02_out/adjudicacao.json) was **blocked**. The [trial rows](casc02_out/casc02_trials.csv) remain descriptive.
