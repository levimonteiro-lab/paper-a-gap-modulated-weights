# Edition notes · 17 December 2026

## Revision 2

* [Main article](PaperA_core.pdf#page=8). The amplitude guide separates coherent magnitude, probe energy, long-time means and the triad statistic. The simplex statement specifies nonnegative coefficients. The 100-prime example gives both energy rankings and the contribution of cross terms. Transfer to sampled random alphabets is qualified explicitly.
* [Mathematical supplement](PaperA_supp.pdf#page=30). A 224-bit calculation rechecks the derivative bounds on complete floor cells using a separate implementation and the same ball arithmetic library. The two original proofs and the permutation-mean scope are unchanged.
* [Dynamical companion](Dynamical_companion.pdf#page=25). The 24-mode Mandelbrot panel, 40-mode particle and Julia examples and 100-mode triad benchmark have distinct scopes. The plate comparison separates Golomb crests by phase and Cramér means from individual samples. Mapping the endpoints to 15 and 75 introduces an integer relation between frequencies.
* [Historical companion](Historical_companion.pdf#page=4). The change-of-map test required overlap at most 0.90 in every configuration. Fourteen met the ceiling. One value rounded to 0.901, so the joint test failed. The counts are preserved.
* The new [checks of the budget and plate](checks/budget/check.py) and [interval check](checks/independent/check.py) run in the default and full suites.

## Research edition

The four research volumes share a source tree. They retain the scope of the December 4 main text, the December 5 supplement and the corrected December 5 companions. See the [source index](review/CLAIMS.tsv) for precise locations. The master text is [PaperA_core.pdf](PaperA_core.pdf).

## Main article

* The primary comparison with uniform weighting is distinct from two order controls. The 69.9% value is a descriptive fraction of differences in scores.
* The design anchor, the certified interval and the first valid points on discrete grids have separate interpretations. The original 29-point validation gives −0.630 for all three prefixes. With steps of 0.005 the three grid minima occur at −0.645, −0.630 and −0.635. The 41-point historical diagnostic has a different set of candidate values. The positive-tilt check is in a separate 31-point table.
* The seeded gap reassignment has an interior minimum and a subsequent increase of 0.140333. The increase falls short of the historical criterion of 0.15. The removal of 11,115 terms was measured at the endpoint only.
* With the same floor and catalogue sizes from 20,000 to 50,000, the energy ratio rises with ten probes and falls with 1,000. In the separate signed ten-probe experiment the cross terms between groups change the endpoint comparison. The ratio is nonlinear. The omitted-term calculation measures sensitivity to an algebraic change in both channels.

## Mathematical supplement

* The earlier two-prefix proof is retained. Section 15.1 extends the slope argument to three finite prefixes on [−0.55, 0]. Its checks cover 82 dyadic leaves and 916 Bernstein coefficients on 229 cells.
* Section 15.2 separates the effect of a positive floor from that of replacing signed weights with nonnegative ones. The original contrasts and the paired decomposition use different streams.
* Section 15.3 reports the adverse result against the fitted global reference alongside the favourable result against the matched-mean reference. It also compares three profiles at the same population coefficient of variation.
* The dynamical and historical volumes preserve the previous scope, including adverse controls, exclusions and unadjudicated comparisons.

## Provenance and limits

The two short documents [Paper_A.pdf](Paper_A.pdf) and [Mathematical_supplement.pdf](Mathematical_supplement.pdf) and the older [paired volumes](archive/) support historical citations. The [earlier formula review](review/CONFERENCIA_SOL_FORMULAS.json) identifies its own PDF and source hashes. It covers the earlier edition. See [BUILD.json](review/BUILD.json) for the current four.

The public repository adds a collaboration invitation, a reference to the related provisional application and archival metadata. The scientific files are unchanged from revision 2. Some preserved protocols refer to the original working directories or editorial workflow. Those historical references are not required for the offline checks. Paths marked as corpus sources identify historical inputs. The package columns and checksums in the five SOURCES tables identify the files supplied here. The dense reconstruction uses only the first 1,000 distinct positive ordinates of the original list. The separate 500-ordinate table retains its own precision.

The suite checks numerical claims at the scope of the included data. The historical regression over 3,000 vectors and the reported residual correlation near 0.84 lack complete original inputs. They remain qualified reports. The dynamical examples do not validate a physical system. The distribution contains no filing dossier.
