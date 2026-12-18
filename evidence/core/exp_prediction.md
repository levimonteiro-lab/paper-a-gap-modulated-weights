# Hard floor and exponential weights · historical forecasts

Public scientific extract · Original record SHA-256 ⟨d591cb96e7f0a0992eb8107e7f11d7c0efe3a8021753cbd76b68953d93a98b2c⟩.

The forecasts below were recorded on 13 October 2026 before the exploratory comparison. The [outcomes](exp_result.md) are recorded separately.

At δ = 0.1, the amplitudes are proportional to w/(√m + 1) with squared sum one and preceding gap g₂ = 1. The three prefixes contain 100, 200 and 1,000 primes. The 100-prime reproduction check matched Rδ(−0.5) = 0.224611 and Rδ(0) = 0.390823 as well as the five table entries 0.143, 0.102, 0.057, 0.344 and 0.407 at their displayed precision.

1. **Hard floor.** Rδ was expected to increase in k on [−1.5, +0.5], with no interior minimum. The interpretation proposed for −0.63 was the last point of the original sweep at or below the 20% floor occupancy limit.
2. **Exponential law.** The same monotonicity was expected, with no floor and no occupancy cutoff. A design choice could use mean weight 1/2 or the coefficient of variation (CV). At x = 1 the exponential weight at k = −0.5 is about 0.61 versus 0.5 under the linear law. The predicted 100-prime score under exponential weights was 0.25–0.30, above the hard-floor value of 0.2246.
3. **Coordinates.** The normalized score Rδ(k)/Rδ(0) was expected to vary less across prefix sizes when plotted against floor occupancy or weight CV. At the same CV the two laws were expected to differ by at most 0.03 up to CV about 0.6, with larger differences at the same k.
4. **Conditional interpretation.** If these expectations held, the admissibility boundary would depend on linearization and clipping, and the choice of tilt would require a separate design criterion.

The comparison concerns the weighting laws. It contains no shuffled or alternative alphabets.
