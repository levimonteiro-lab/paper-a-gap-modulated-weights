# ORDEM-01 · Does assignment to fixed modes matter when the weight floor is held fixed?

Scientific extract of the historical protocol frozen on 21 August 2026, before the [ORDEM-01 results](order_result.md). The exploratory comparisons and the separate regression in Section 1 predate the test.

Original protocol SHA-256 `3433947bcbab4b439360429fd6bbd469748c13bbf8c4ad5e83bee8cb639ee49f`

## 0. Scope and validity

The triadic leakage score Rδ is homogeneous of degree zero in the amplitudes. An overall positive rescaling leaves it unchanged, so the amplitude budget S₁ serves as metadata for this test. The protocol requires reproduction of two numerical anchors, exact preservation of the weight multiset and floor occupancy, and one of the three outcomes in Section 6.

**Terminology.** The main Paper A statement C3 compares the natural gap weights with uniform weights for the leakage score. The historical control also called C3 **reassigns raw gaps and rebuilds weights**. ORDEM-01 instead permutes finished weights among the same modes. These three comparisons answer different questions.

## 1. Motivation and exploratory evidence

### 1.1 Opposite directions under the two permutation rules

The fixed-seed exploratory comparison used 200 draws per cell. Lower Rδ means less leakage.

| Modes | Natural | Mean after raw-gap reassignment | Mean after finished-weight reassignment |
|---|---:|---:|---:|
| 100 | 0.2246 | 0.1166 | 0.2744 |
| 200 | 0.2582 | 0.1196 | 0.3108 |
| 400 | 0.2679 | 0.1372 | 0.3369 |

At all three sizes, the natural score was above the first control mean and below the second. This exploratory pattern motivated the one-sided direction in Section 3.

### 1.2 What the floor changes

For a gap g assigned to mode p, the weight is `max(1 + k g/ln p, 0.05)`. Reassigning gaps changes the denominators paired with them and can change both the weight multiset and the fraction at the floor. The separate historical raw-gap benchmark of 0.1156 was reported as reproduced. Permuting the finished weights preserves both quantities exactly, thereby isolating their assignment to modes.

### 1.3 Exploratory occupancy at 200 modes

In 5,000 raw-gap reassignments the floor fraction had mean 0.1273, SD 0.0132 and minimum 0.0850. The natural assignment also gave 0.0850. Large gaps placed at small p can increase the ratio g/ln p enough to trigger clipping. The observed minimum applies to the sampled permutations.

### 1.4 Separate diagnostic of raw-gap reassignment

The amendment of 21 August retained the original test. A regression on 3,000 raw-gap reassignments at 200 modes excluded the natural point from the fit. With x the fraction at the floor, the reported line was

`Rδ = 0.2365 − 0.9234 x`, with correlation −0.3665 and R² = 0.1343.

The R² describes variation **among permutations**. A different calculation partitions the contrast between the natural score and the permutation mean.

| Quantity | Reported score difference | Share |
|---|---:|---:|
| Natural minus permutation mean | +0.1390 | 100% |
| Associated with floor occupancy by the linear fit | +0.0388 | 27.9% |
| Residual | +0.1002 | 72.1% |

The record gives separately rounded endpoint scores 0.2582 and 0.1191. Subtracting those displayed endpoints gives 0.1391. The reported components sum to 0.1390. The natural residual of +0.1002 was at the reported 99.7th percentile, about 3.3 SD above the permutation residual mean of 0.0000 (SD 0.0308).

The residual can reflect assignment, changes in the shape of the weight distribution or a nonlinear relation to occupancy. Its cause remains unresolved. The original 3,000 vectors are incomplete in the available record. The [ORDEM-01 draws](order_draws.csv) belong to the separate finished-weight experiment below.

## 2. Fixed specification

Use the first 1,000 primes for the primary test and the first 500 for the required replication. Let g₁ = 1 and use the preceding gap thereafter. Set k = −0.5, floor = 0.05, ωᵢ = ln pᵢ and aᵢ = wᵢ/(√pᵢ + 1).

For each pair i ≤ j, including harmonics, choose the nearest mode t to ωᵢ + ωⱼ. Let Δ be the absolute frequency mismatch. Retain terms with Δ ≤ δ = 0.1. The score is

`Rδ = Σ exp(−(Δ/δ)²) |aᵢ aⱼ aₜ| / (Σ aᵢ²)^(3/2)`.

For each size draw 1,000 uniform permutations of the finished vector w. Recompute amplitudes using the original mode denominators. The seed label was `20260821_ORDEM`, distinct from the exploratory series. The archived generator used the two children of NumPy `SeedSequence(20260821).spawn(2)` in order of size 1,000 then 500, each with `default_rng` and repeated `permutation(w)`.

### 2.1 Number of permutations

The minimum attainable add-one probability is 1/1001 ≈ 9.99 × 10⁻⁴, below the 0.05 threshold. The number of draws was fixed before the test.

## 3. One-sided hypothesis

The natural gap assignment was hypothesized to yield lower leakage than random reassignment of those same weights. Count b draws with Rδ **at or below** the natural score. Compute `p = (b + 1)/1001`. The criterion is strictly p < 0.05. The design specifies one direction, one score and a required replication, without a multiplicity adjustment. Spectral entropy, energy ratio and energy at 1/2 were designated descriptive only.

## 4. Validation checks

| Check | Requirement | Failure exit code |
|---|---|---:|
| V0 | Before testing, recover 0.2246 for natural weights and 0.3908 for uniform weights at 100 modes. The runner uses absolute tolerance 10⁻⁴. | 2 |
| V1 | Sorted weight arrays and floor fractions agree exactly in every draw. | 3 |
| V2 | Natural floor occupancy ≤ 20% at each size. | 4 |
| V3 | A single analysis function computes p from the saved CSV. | 5 |

## 5. Required replication

Use the same protocol at 500 modes with its own child seed. A different decision at the two sizes leads to 6.2. The two prefixes overlap.

## 6. Prespecified outcomes in priority order

### 6.3 — Invalid measurement

Any failed check takes precedence. The protocol requires correction of the instrument and repetition under unchanged rules before interpretation.

### 6.1 — Both sizes pass

Both probabilities are below 0.05. This supports a lower score for the natural assignment relative to the fixed-multiset null at these sizes. Any implication for the separate raw-gap contrast remains limited by Section 1.4.

### 6.2 — At least one size fails

Either probability is at least 0.05, including disagreement between sizes or an effect in the opposite direction. The specified lower-tail criterion then lacks support across both sizes. The protocol anticipated this outcome.

## 7. Restrictions on changes

1. Keep δ, k, floor, sizes, permutation count and null fixed.
2. Do not increase the draw count after observing p.
3. Keep the lower tail even if the opposite direction appears stronger.
4. Keep spectral entropy and energy ratio secondary.
5. Add no arms. Rejection sampling of raw gaps matched to floor occupancy was excluded because acceptance was 0.28% at tolerance 0.005 and selection could favor assignments resembling the natural one.
6. Form no composite score.

## 8. Records

The plan listed draw identifiers, seeds, Rδ, spectral entropy, energy ratio, occupancy, metadata and the V0 summary. The distributed [draw table](order_draws.csv) contains mode count, draw identifier, Rδ and floor fraction. The [reader](../../review/core/verify_records.py) recounts the lower-tail hits and checks constant occupancy. The original analysis was specified before the generator.

## 9. Protocol date

The protocol was fixed on 21 August 2026. A change in its test specification requires a separately dated design.
