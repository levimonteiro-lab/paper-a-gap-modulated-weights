# Gap-Modulated Weights on a Log-Density Alphabet under an Equalised Amplitude Budget

**Levi Monteiro de Carvalho · Research edition of 17 December 2026 · Revision 2**

[**DOI 10.5281/zenodo.25364674**](https://doi.org/10.5281/zenodo.25364674) · [Archived release](https://github.com/levimonteiro-lab/paper-a-gap-modulated-weights/releases/tag/2026-12-17-r2) · [Research partnerships](#research-partnerships)

How much of the difference in a triad score survives when the weights stay the same and only their assignment changes? At 100 primes and _k_ = −0.5 the score is 0.3908 with uniform weights and 0.2246 with the natural assignment. The mean over 1,000 reassignments of the finished weights is 0.2747. Reassigning the raw gaps before constructing the weights gives a different comparison, with a mean of 0.1208 over 50 draws.

**Reading the amplitude budget** · [Guide and worked example](checks/budget/README.md) · [Main article, p. 8](PaperA_core.pdf#page=8). Under the same budget the uniform-to-gap energy ratio is 0.913643 on 30 probes and 1.012240 in the continuous long-time mean. The exact triad score is unchanged by a positive overall rescaling of a profile.

## Research partnerships

I welcome proposals from researchers, laboratories and industry teams for joint projects in spectral analysis and control. I am particularly interested in independent replication and in experiments that test which spectral differences a physical receiver can detect under a fixed amplitude budget.

To start a conversation, [open a GitHub issue](https://github.com/levimonteiro-lab/paper-a-gap-modulated-weights/issues/new?title=Research%20collaboration) with a brief description of the system, the measurement you propose and the collaboration you have in mind. Issues are public. Please keep confidential or proprietary details out of the discussion.

**Related patent application.** Levi Monteiro de Carvalho filed U.S. Provisional Patent Application No. 64/104,352 concerning applications of arithmetic spectral control. See [the related application statement on page 1](PaperA_core.pdf#page=1).

## Read the study

| Volume | Contents |
| --- | --- |
| [Main article](PaperA_core.pdf) · 58 pages | Definitions, equal-budget comparisons, design choices, order and alphabet controls, and probe dependence |
| [Mathematical supplement](PaperA_supp.pdf) · 33 pages | Derivations, bounds on the permutation mean, two proofs of the sign of the slope, and two sensitivity checks |
| [Dynamical companion](Dynamical_companion.pdf) · 27 pages | Experiments on specific systems, including adverse comparisons and scope limits |
| [Historical companion](Historical_companion.pdf) · 6 pages | Earlier experiments, corrections and withdrawn interpretations |

The [label index](review/CLAIMS.tsv) links the four volumes to their TeX sources by page and line. See the [claim record](evidence/CANONICAL_CLAIMS_FROZEN.md) and [edition notes](CHANGES.md). Download the full tree to follow local links from a PDF viewer. Web previews may disable them.

## What can be checked

* [Budget and plate comparisons](checks/budget/README.md). Recompute both energy ratios, their cross terms and the two-mode example. Check the separate Jaccard ceiling against all 15 recorded configurations and six available mask pairs.
* [Additional check of the derivative bounds](checks/independent/README.md). A separate 224-bit implementation uses centred polynomial bounds on 245 subintervals over 229 floor cells. All three interval methods share Arb as their arithmetic library.

* [Choice of k](checks/k/README.md). For the specified floored affine law, tolerance 0.1 and the first 100, 500 or 1,000 primes, the triad score increases strictly over [−0.55, 0]. The local interval checks use two different polynomial bounds. The design choice −0.5 sits inside this interval. A scan beyond it gives grid minima only.
* [Order](checks/order/README.md). The computation compares shuffling completed weights with shuffling the gaps from which they are built. The paired decomposition reuses the same orders across arms. It has its own sample mean.
* [Curves and secondary controls](checks/curve/check.py). Check the seed-137 control, the common probe grids, the three profiles matched by dispersion, and the two-gap class against both reference profiles.
* [Probe dependence](evidence/core/reproduce_dense.py). Recompute 78,497 rows from 1,000 ordinates. The separate signed ten-probe reconstruction is in [checks/k](checks/k/README.md). Its interference terms refer to that particular partition and probe window.

## Verify offline

Extract the repository. Use Python 3.12 with a dedicated environment. Install the [pinned dependencies](requirements.txt) once. The check commands read only this tree and use temporary storage.

~~~sh
python -m pip install -r requirements.txt
python -I -B -X utf8 verify.py --hashes
python -I -B -X utf8 verify.py
python -I -B -X utf8 verify.py --full
~~~

The first check uses only the standard library. It covers the release inventory, the four PDF and source pairs and the five source tables. The default check includes the earlier six numerical checks, three archived record comparisons, the independent slope calculation, the budget and plate checks and the additional controls. The full check adds the 4,000 permutations from four archived streams and the dense scan. A failing check returns a nonzero exit status. Hashes detect file changes relative to the included manifest. They provide no independent authentication.

The test suite recomputes selected results and reads other historical results from records. The historical simulations are outside this suite. Some scripts under **evidence/** are archival sources that require other software or original inputs, such as the forcing array for the two-field example. Original plans and some historical extracts remain in Portuguese. See [edition notes](CHANGES.md) for coverage.

## Build the four PDFs

Use a disposable copy and a Tectonic installation with its TeX resources already cached.

~~~sh
python -I -B -X utf8 build_master.py --cached
~~~

The build resolves cross-volume labels together. It replaces the four PDFs and regenerates the build and label records in that copy. Run file-integrity checks on the unmodified distribution. PDF metadata can vary by build environment.

## Citation and permissions

Cite the [archived research package](https://doi.org/10.5281/zenodo.25364674) for the specific version used in this study. Zenodo registered the article, supporting volumes, data and software together as a software release. The [DOI for all versions](https://doi.org/10.5281/zenodo.25364673) identifies the project across releases.

Carvalho, L. M. de (2026). *Gap-Modulated Weights on a Log-Density Alphabet under an Equalised Amplitude Budget: Interference-Energy and Triad-Leakage Diagnostics with Uniform, Order, and Alphabet Controls* (2026-12-17-r2) [Software]. Zenodo. https://doi.org/10.5281/zenodo.25364674

[CITATION.cff](CITATION.cff) provides the machine-readable citation. The main branch adds these citation details after archiving. The scientific files match the release.

© 2026 Levi Monteiro de Carvalho. All rights reserved in the author's original material. This repository grants no express copyright or patent licence. Third-party materials remain subject to their respective terms.
