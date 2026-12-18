# CASC-01 · Peak delay in a saturated field

Public scientific extract · Original record SHA-256 ⟨eea412888f0e005200b74fdcbcffbce18a07b9cefb327dab0e9771e35ce8932f⟩.

On 2 September 2026 calibration gave a matched k of −0.8939. The trajectory reproduction check gave 1.2 × 10⁻¹⁵. There were 60 runs, averaging 71.5 s, with 20 initial conditions per arm. All veto gates passed. No relaxation time was finite, so the protocol blocked that metric alone.

The [formal outcome](../../../../evidence/history/fields/casc01/casc01_out/adjudicacao.json) was **6.5**, an adverse peak delay against FIX, which took precedence over gains in another metric. The expected outcome had been 6.2.

| Arm | Peak time, mean ± SD | SD of peak I | SD of initial F | ΔF | ΔF/F |
|---|---:|---:|---:|---:|---:|
| FIX | 0.00 ± 0 | 2 × 10⁻¹² | 2 × 10⁻¹² | 5.4 × 10⁻⁵ | 5 × 10⁻⁹ |
| KMATCH | 0.00 ± 0 | 2 × 10⁻¹² | 0 | 8.3 × 10⁻⁵ | 8 × 10⁻⁹ |
| ADAPT | 5.85 ± 9 × 10⁻¹⁶ | 55 | 0.7 | 1.8 × 10⁻³ | 2 × 10⁻⁷ |

At r = 0.9 the Allen–Cahn field approached saturation near ±1 well before the pulse at t = 180. The effective jump of 0.065 failed to produce an observable nucleation cascade. Both fixed groups peaked immediately. The adaptive delay was essentially identical across the 20 initial conditions and was consistent with a deterministic transient of ψ.

The original summary represented the peak-time statistic as infinite. The stored score against FIX is approximately 2.87 × 10¹⁶. This extreme value reflects negligible dispersion. The positive ΔF score of 197.49 and relative change of about 3,232% also have a nearly zero reference scale. They cannot quantify an improvement in a cascade. In particular, a percentage reduction in peak time from zero is undefined.

The follow-up design called for a metastable system, a pulse producing a baseline relative change above 1%, finite relaxation times in at least half the replicates and a check for variation across initial conditions. See [CASC-02](RESULT_CASC_02.md) for the actual gates and outcome.
