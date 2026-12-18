# CASC-02 · Relaxation and variability gates in a metastable field

Public scientific extract · Original record SHA-256 ⟨074422f32757169f4fe4e41409643e4d04a332a89ff7bef3b11ba7e8e8b89e45⟩.

On 3 September 2026 calibration selected ε* = 0.10, pulse amplitude 1.0 and matched k = −2.2943, as anticipated. The controller check gave 0.0. The 60 runs took about 54 s each.

**Two gates blocked adjudication.** V-NAN found finite relaxation times in 100% of ADAPT and 0% of both FIX and KMATCH. V-CLOUD found a relative standard deviation of 2 × 10⁻⁵ for ΔF, below the required 10⁻⁴. V-CTRL, V-FASE0, V-QUIET, V-PAIR, V-NUC, V-STAB, V-N, V-BOUND and V-RES passed. Nucleation reached 100% in each group. See the [gate record](../../../../evidence/history/fields/casc02/casc02_out/gates.json).

## Descriptive values after the block

The means had been inspected. There were 20 runs per arm.

| Arm | Peak time | Relaxation time | ΔF | Peak I | Mean k |
|---|---:|---:|---:|---:|---:|
| ADAPT | 150.6 ± 0.44 | 108.0 ± 0.69 | 2996.84 ± 0.06 | 3284 | −2.294 |
| FIX | 145.6 ± 0.28 | No finite values | 2998.45 ± 0.11 | 3300 | −0.500 |
| KMATCH | 162.6 ± 0.87 | No finite values | 2992.50 ± 0.06 | 2883 | −2.294 |

The peak in ADAPT came later than in FIX and earlier than in KMATCH. The 25%-of-peak criterion depended on the residual forced texture. The forcing factor 1 + 0.25k was 0.875 in FIX and about 0.43 on average in ADAPT, with further reductions where energy was high. A smaller residual could therefore count as earlier relaxation. The leading contribution to ΔF, twice the tilt h times the switched area, was nearly constant across replicates. These limitations prevent a quantitative comparison of the proposed benefits using this test.
