# REV2 · Audit of the archived Fourier-grid eigenvalues

Public scientific extract · Original record SHA-256 ⟨05642b4a3e88a9baf531878433d41b5da9f1a787c4e74f5ac4a4361530a1b9c5⟩.

The audit of 29 August 2026 examined a June 2026 archive. The tables of 200, 150 and 150 zero ordinates had maximum deviations of 0.000e+00 from the reference catalogue. The three prime arrays of lengths 200, 150 and 200 contained primes. This establishes agreement of those inputs only. Their original generation was not verified.

## What the 50 values measured

The historical calculation extracted 50 values using eigsh. The reported range was −2.614838 × 10¹⁰ to −3.605723 × 10⁹. The sorted grid dispersion −(1 + kₓ²)² + 0.5 reproduced them to a maximum relative discrepancy of 5.4 × 10⁻⁹. The leading scale is therefore explained by the grid. The perturbations from the state and advection terms are small on that scale.

For a domain of length L = 2π and N = 128, the calculation used fftfreq(N, d=L/(2πN)) times 2π. The extra factor of 2π raised the maximum absolute wavenumber from 64 to 402.12 and changed the most negative dispersion from about −1.68 × 10⁷ to −2.61 × 10¹⁰. The fourth-power scaling factor is approximately 1,558. The figure compared absolute values of 3.61 × 10⁹ to 2.61 × 10¹⁰ with ordinates of 14.135 to 143.112 on one linear axis. Their upper endpoints differ by a factor of 1.83 × 10⁸.

## Spacing check

| Sequence | Mean adjacent smaller-to-larger spacing ratio | Reference in the audit |
|---|---:|---:|
| 50 archived values | 0.0000 | — |
| 500 zeta ordinates | 0.6162 | 0.603 |
| Exponential spacings | 0.4024 | 0.386 |
| Equal spacings | 1.0000 | 1.000 |

The first six recorded spacings were 1,596,358,003.30, 2.28, 1,522,124,323.21, 4.27, 1,450,228,461.55 and 4.90. Median small and large spacings were 22.7 and 8.52 × 10⁸, a ratio of about 3.75 × 10⁷. The 50 values form 25 near-doublets consistent with ±k Fourier symmetry. The previous spacing interpretation is unsupported.

## Limits of the evidence

The term 0.3 x ∂ₓv raises a separate self-adjointness issue for a symmetric eigensolver. This was an analytical warning. The audit did not assemble the discrete matrix or measure its symmetry. The returned array was real, so the unused imaginary-part diagnostic had maximum zero. The original scripts depended on fixed filesystem paths and handled solver exceptions without preserving a failure record in the output.

Possible matches for three figures were identified by subject only. They were not verified, so unresolved filenames do not establish that the images were absent. Higher-resolution scripts, auxiliary calculations and the rendered field patterns were outside this audit. The eigenvalues do not supply evidence about zeta zeros.
