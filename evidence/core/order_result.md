# ORDEM-01 · Reassignment of finished weights on fixed modes

Scientific extract of the historical result of 21 August 2026. The [protocol](order_plan.md) and lower-tail direction preceded the comparison. The analysis rule was written before the simulation program.

Original result SHA-256 `8086b4316846d1aec160917c8a9ce5b97ba0cf6b5bf6ebf4167978355721bb07`

## Outcome 6.1

Both prefixes met the prespecified lower-tail criterion. The natural assignment had lower triadic leakage Rδ than the mean over random reassignments of the same finished weights. Each reassignment preserved both the multiset of weights and the fraction at the floor.

| Setting | Modes | Natural score | Permutation mean | Scores ≤ natural out of 1,000 | One-sided add-one p |
|---|---:|---:|---:|---:|---:|
| Primary | 1,000 | 0.289110 | 0.362743 | 18 | 19/1001 ≈ 0.0190 |
| Required replication | 500 | 0.274313 | 0.339815 | 41 | 42/1001 ≈ 0.0420 |

The rule required p < 0.05 at **both** sizes, with no multiplicity adjustment. The two prefixes overlap and used distinct random streams. The [draw table](order_draws.csv) contains the two natural scores and 2,000 permutation scores. The [reader](../../review/core/verify_records.py) recounts the hits from these rows.

## 1. Validation checks

| Check | Historical record |
|---|---|
| V0 | At 100 modes the natural score was 0.224611 against 0.2246, and the uniform score 0.390823 against 0.3908. Absolute differences were about 1.1 × 10⁻⁵ and 2.3 × 10⁻⁵. |
| V1 | The generator reported exact equality of sorted weight arrays and floor fractions for all 2,000 permutations. The distributed table directly records the fractions. |
| V2 | Natural floor occupancy was 0.1130 at 1,000 modes and 0.1020 at 500, both below the 20% limit. |
| V3 | One analysis function computed both probabilities from the saved table. |

The natural score at 500 modes, 0.274313, also reproduces the earlier tabulated value 0.2743 to four decimal places.

## 2. Effect size and limitations

| Modes | Natural minus permutation mean | Relative reduction | Standardized difference | Empirical lower-tail frequency | Lowest sampled score |
|---|---:|---:|---:|---:|---:|
| 1,000 | −0.0736 | 20.3% | −2.31 SD | 1.8% | 0.2299 |
| 500 | −0.0655 | 19.3% | −1.91 SD | 4.1% | 0.1859 |

The reductions use the permutation means as denominators. The frequencies use the observed counts before the add-one correction. The 500-mode probability is close to the specified cutoff. At both sizes some reassignments produced still lower scores, so these results give no optimality guarantee for natural assignment.

## 3. Interpreting the two order controls

**Main Paper A statement C3** compares natural and uniform weights for triadic leakage. **Historical control C3** refers to raw-gap reassignment. That control permutes gaps and then rebuilds weights at the original modes. This can change the weight distribution, including its mass at the floor. The separate raw-gap benchmark 0.1156 retains its original meaning.

ORDEM-01 instead holds the finished weights fixed as a multiset and reassigns them to modes. This isolates the effect of their assignment under the stated null. The two controls can give opposite directions.

In a separate 200-mode diagnostic the natural floor fraction was 0.085 and the raw-gap permutation mean was about 0.127. [Protocol Section 1.4](order_plan.md#14-separate-diagnostic-of-raw-gap-reassignment) reports a linear association of 0.0388 (27.9%) with occupancy in a total contrast of 0.1390. The remaining 0.1002 (72.1%) had no identified cause. The natural residual was at the reported 99.7th percentile. The 3,000 regression vectors are incomplete in the available record. The finished-weight experiment does not identify the source of that residual or estimate the fraction caused by clipping.

## 4. Scope

The experiment compares assignments within fixed prime prefixes. It provides no ranking against other alphabets. TRIAD-02/03 examined prediction quality, including the separate reported P-shuffle value 1.0000. TEMP-02 and BEATTY concerned other generating sets. Their conclusions and the Z10–Z12 scope restrictions stand separately. The result supplies no automatic transfer to other frequency conventions, response models or controllers.

## 5. Suggested statement

With k = −0.5, weight floor 0.05, log frequencies and tolerance δ = 0.1, natural assignment reduced Rδ relative to the mean over 1,000 permutations of the finished weights by 20.3% at 1,000 modes and 19.3% at 500. The prespecified one-sided add-one probabilities were 0.019 and 0.042, respectively.

## 6. Questions left open in the original record

1. **Sorted gaps.** Assigning increasing gaps to increasing primes was reported to reduce occupancy by 25–35% relative to natural order at four sizes. The leakage score of that construction was outside the permitted arms.
2. **Rearrangement.** At k = −0.5 the unfloored expression drops below 0.05 when g > 1.90 ln p. Equality also places the finished weight at the floor. Minimizing the number at the floor was posed as a separate rearrangement problem.
3. **Parameter dependence.** The historical discussion reported zero occupancy at k = −0.3 and 33% at k = −0.8 in the exploratory setting. ORDEM-01 tested only k = −0.5. Zero occupancy alone gives no conclusion about an assignment effect.
