# What a matched amplitude budget means

See the [main article, p. 8](../../PaperA_core.pdf#page=8) for the guide and [§3.1](../../PaperA_core.pdf#page=17) for the energy calculation. Run the [check](check.py) with Python 3.12 and NumPy from this directory using `python -I -B -X utf8 check.py`.

## Choose the comparison

**How much does the original input produce?** Keep native amplitudes and report the profile, catalogue, probe list and observable.

**What changes after one overall scale factor is removed?** Form the weights, apply any floor and count the weights at the floor. For a nonzero profile multiply every weight by the same positive factor $S_{1,\mathrm{ref}}/S_1(w)$, where

$$
c_p = \frac{w_p}{\sqrt p}, \qquad S_1(w)=\sum_p |c_p|,\qquad
T_w(1/2+it)=\sum_p c_p e^{-it\log p}.
$$

The triangle inequality gives $|T_w|\le S_1$. At zero height with nonnegative weights the value equals the budget. For example, two coefficients of opposite sign and equal magnitude sum to zero at that height even though their budget is positive. Equalising this budget leaves phases, the distribution of magnitudes and the response of a receiver free to vary.

**Which energy?** For a fixed finite catalogue of distinct frequencies the continuous long-time mean of $|T_w|^2$ is $\sum_p |c_p|^2$. On the specified finite probes $t_j$ the mean includes an additional term. For real coefficients it is

$$
2\sum_{p<q} c_pc_q\left(\frac{1}{m}\sum_{j=1}^m\cos(t_j\log(q/p))\right).
$$

For the first 100 primes, with the floored profile at $k=-0.5$ as the reference, the [first 30 ordinates](../../repro/paper_a/data/zeros_500.txt) give these values.

| At the same budget | Uniform | Gap | Uniform / gap |
| --- | ---: | ---: | ---: |
| Long-time mean | 0.44156438 | 0.43622508 | 1.01223980 |
| Contribution from cross terms on 30 probes | +0.30377511 | +0.37956385 | — |
| Mean on 30 probes | 0.74533949 | 0.81578893 | 0.91364257 |

The gap profile has the smaller long-time mean and the larger mean on these probes. Both comparisons keep the same two normalised profiles. The native ratio on the 30 probes was 4.35824060. The check computes the sums from the phases and separately sums the pair contributions.

**Which triads?** The canonical score uses $w_p/(1+\sqrt p)$. Its numerator and denominator each scale by $s^3$ when all amplitudes of one profile are multiplied by $s>0$. Thus the exact score is unchanged. Applying a floor, changing the assignment or changing the catalogue can change it. A prediction of output power requires assumptions on the drive and receiver.

## Separate check of the plate criterion

The [historical companion, p. 4](../../Historical_companion.pdf#page=4) uses an overlap test. It asks whether the simulated rest region changes sufficiently between two settings. The [generator](../../evidence/history/plate/fase0_controlador.py) requires $J\le0.90$ in every configuration. The [record](../../evidence/history/plate/fase0_controlador_out.json) gives both areas and the Jaccard value. Grid C3 at zero phase has areas 520 and 531 in pixel counts. The unique integer intersection compatible with the stored overlap is 498, giving a union of 553. Since $10\cdot498>9\cdot553$, the configuration fails.

The program checks the recorded ratios and compatible pixel counts for all 15 configurations. For six it also compares [saved masks](../../evidence/history/plate/fase0_R.npz) directly. C3 is outside that subset. This is a consistency check of the records, with no new plate simulation. The preliminary plate calculation uses its own squared-amplitude normalisation and gain. It is separate from the $S_1$ comparison above.

The [dynamical companion](../../Dynamical_companion.pdf#page=26) separates three tilts for each of 13 zero-phase grids from the six Schroeder measurements. The zero-phase Golomb maximum is 0.892 after rounding. The 0.908 measurement used Schroeder phases at k = −1. The test also distinguishes individual Cramér values from the ten-grid means and checks the matched endpoints 15 and 75. These satisfy an integer relation even though the original prime logarithms are rationally independent.
