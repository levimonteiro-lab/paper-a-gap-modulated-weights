# A-06 | Two shuffle controls for triad leakage

The two shuffles give different mean leakage even before a floor is applied.
Raising the floor from zero to 0.05 reduces the difference by **19.87%** at
100 modes and **16.98%** at 1,000. Using the signed rule as the baseline gives
**22.04%** and **28.05%**. This supplement checks the 6 December 2026
retrospective calculations on two nested prime prefixes.

## Verification

Run either command from this directory with Python 3.9 or later. Both use
only the standard library and work offline.

~~~sh
python -I -B check.py
python -I -B check.py --replay
~~~

The first command checks the numerical extract, the contrasts, the two
decompositions, the pooled standard errors and the receiver totals. The
second also reconstructs exactly the four archived permutation streams
from the recorded PCG64 state. Each stream must match its SHA-256 before
scoring. Playback recomputes the triads, scores, changes, standard errors
and receiver contributions. Floating-point comparisons allow an absolute
difference of 5 × 10⁻¹². A failure gives a nonzero exit status.

## 1. How the floor affects the original comparison

For the first $N$ primes let $g_i$ be the preceding gap, with gap 1 at
prime 2. For a permutation $\pi$ taking a destination to its source, use

$$
b_i^W=1-\frac{g_{\pi(i)}}{2\ln p_{\pi(i)}},\qquad
b_i^G=1-\frac{g_{\pi(i)}}{2\ln p_i}.
$$

**W** permutes finished weights. **G** reassigns gaps and recomputes the
weights using the destination logarithm. Each rule sets $w_i$ to the
signed value $b_i$, to $\max(0,b_i)$ or to $\max(0.05,b_i)$.

Use $a_i=w_i/(1+\sqrt{p_i})$. For each $i\leq j$ choose the nearest
$\ln p_t$ to $\ln p_i+\ln p_j$. Retain the pair if the absolute mismatch
$d$ is at most $\delta=0.1$ (181 and 2,320 retained pairs). The score is

$$
R=UZ,\qquad U=\sum e^{-(d/\delta)^2}|a_i a_j a_t|,\qquad
Z=E^{-3/2},\qquad E=\sum_i a_i^2 .
$$

Playback adds machine epsilon to the energy and tolerance as in the archive.
Signed weights contribute through magnitudes and squares. Setting a negative
weight to zero therefore changes the score.

Each original arm used its own 1,000 orders. The contrast $D$ is mean W
minus mean G. Changes compare the same orders across policies within each
arm. The denominator for each percentage is $D$ at its stated baseline.

| Modes | Signed D | Zero-floor D | D at 0.05 | Change from signed (MC SE) | Change from zero (MC SE) |
|---:|---:|---:|---:|---:|---:|
| 100 | 0.200911 | 0.195461 | 0.156627 | −0.044284 (0.002495) | −0.038835 (0.000326) |
| 1,000 | 0.305014 | 0.264328 | 0.219454 | −0.085561 (0.002562) | −0.044874 (0.000303) |

The standard error of a change uses the sum of the two sample variances
of the within-arm changes divided by 1,000, then takes the square root.
The earlier 200-mode regression compared the natural order with reassigned
gaps and used a different denominator.

## 2. Where the signed contrast comes from

Apply both W and G to **each of the 2,000 archived orders per prefix**.
This reuses the two streams. For each order average the two possible
orders of replacing factors in $UZ$ before taking sample means.

$$
R_W-R_G =
  (U_W-U_G)(Z_W+Z_G)/2 + (Z_W-Z_G)(U_W+U_G)/2 .
$$

| Modes | Numerator term | Normalization term | Paired D (MC SE) | Selected receivers' contribution | Share of paired D |
|---:|---:|---:|---:|---:|---:|
| 100 | −0.509383 | +0.707975 | +0.198592 (0.001727) | +0.163727 | 82.44% |
| 1,000 | −1.048881 | +1.355504 | +0.306623 (0.001623) | +0.248271 | 80.97% |

G increases both mean $U$ and mean $E$. The normalization term dominates
on the original amplitude scale. The split depends on the scale and the
choice of how to allocate the interaction. Taking the ratio of means
would change the estimator.

Selected receivers satisfy $p_i\leq13$ and $g_{\pi(i)}>2\ln p_i$, making
their signed G weight negative. This selects 8,172 and 9,513 of 12,000
slots. Integrate each slot's contribution to the change in $U$ along
the straight segment in amplitude magnitudes from G to W, counting
repeated slots. For $Z$, multiply each slot's energy change by the
secant slope of $E^{-3/2}$, using the derivative at equal energies.
Use the same symmetric factors as above, including zero contributions
for unselected slots. These shares describe this allocation only.

For a separate check, averaging all pairings of W from its original stream
and G from its own stream recovers the signed column of §1. Only the two
cross-stream products factor into products of means. These pairings
reuse the original draws. All Monte Carlo standard errors describe
permutation sampling at fixed prefixes. Neither the paired comparison
nor the cross-stream check supplies an independent replication.

## 3. Records and provenance

[records.json](records.json) contains selected numerical fields with
English labels. Its `source_sha256` entries identify the complete source
files by SHA-256 over their original bytes.

| Source key | Fields used |
|---|---|
| floor_comparison | Three policies, per-arm changes and same-order contrasts |
| signed_decomposition | Per-stream, pooled and cross-stream terms and Monte Carlo errors |
| receiver_crosscheck | Independently tabulated selected counts, terms and shares |
| historical_controls | Original 0.05 floor, natural and shuffled means |
| order_inventory | Initial PCG64 state for seed 20261005 and four stream hashes |

The streams follow the sequence 100 W, 100 G, 1,000 W, 1,000 G with no
reset. Hashes cover concatenated zero-based indices as unsigned little-endian
16-bit integers. The verifier checks the distributed extract after normalizing
CRLF to LF. Source hashes document provenance. The full original files are
not required or read during verification.
