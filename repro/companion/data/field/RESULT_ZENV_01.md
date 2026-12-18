# ZENV-01 · Matched spatial and temporal controls

Public scientific extract · Original record SHA-256 ⟨d42728fdee88c8ec005b1530bfd535c6b74e8c1f30b998944de33c409d043ba0⟩.

On 2 September 2026, 640 runs took 1,171 s. The preliminary reproduction check matched S to within 10⁻¹⁵. All gates passed. The prespecified decision was **6.4, a tie against each matched control**, as anticipated. The cutoff was K = 3. A tie leaves smaller effects unresolved.

| Q1 support compared with CASADO | z |
|---|---:|
| HARM | +0.79324 |
| RAND | +0.16309 |
| PRIME | −0.04513 |
| PSHUF | +0.05321 |

| Q2 envelope compared with CASADO-T | z |
|---|---:|
| NONE | −0.000949 |
| ZERO | +0.000707 |
| ZERO-w1 | +0.000770 |
| PHASE | −0.000940 |
| PER | −0.001008 |

The energy variance varied by about 10⁻⁴ in relative terms at ξ = 0.5, with modulation of ±3.4%. The unmodulated case and ZERO were indistinguishable at that resolution. See the [recorded scores](../../../../evidence/history/fields/zenv/zenv01_out/adjudicacao.json) for full precision.

## Scale and correction

The inverse Fourier transform divided the 25-mode input by 4,096. The applied forcing had RMS 10⁻³, and the final field had RMS 5 × 10⁻³ for energy about 0.102 on 4,096 cells. The linear scale f/(Dk²) was about 10⁻³ for D = 0.01 and k near 10. The ratio of the cubic term βφ³ to the forcing was about 6.6 × 10⁻⁵. Across initial seeds, the standard deviation of W was 5.7–6.2 compared with mean differences of at most 1.6. The WSRLI calculation also depends on how ties are handled.

**Correction of 2 September.** Dividing the spectral entropy by log 64 gives a maximum of 2.0, with about 1.90 for white noise. The earlier description of S ≈ 1.01 as almost maximal was incorrect. At A = 1 the follow-up reported mean energies of 0.0915 without forcing and 0.0924 with forcing, attributing about 98.9% to the decaying initial condition, initially at energy 10.2. The evidence for this interpretation comes from switching off the drive.

The results constrain this weakly driven regime. They leave open what would happen if the nonlinear term were comparable to the forcing. An earlier dissipation sweep had differences of order 1–10%. Much larger factors of 10–10⁵ reported elsewhere cannot be inferred from this experiment.
