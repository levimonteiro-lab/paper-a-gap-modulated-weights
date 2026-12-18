# Reproducing the finite permutation bound and the sieve panel

From this folder run `python -I -B verify.py` with Python 3.10 or later, NumPy and python-flint 0.9.0 installed. The historical panel used NumPy 2.5.1. After the dependencies are installed the verifier runs offline and writes its report to standard output. The certificate is regenerated in a temporary directory. [Execution report](verified.json) · [Hashes and paths of the original files](MANIFEST.json)

## Deterministic bound for the prime prefixes

The archived certifier generates the first 100 and 1,000 primes, determines every nearest target using integer products and checks the retained set by Arb interval arithmetic at 192-bit precision. It evaluates the exact finite-population moment formulas for the numerator U and its product with the energy E. An exact six-position check enumerates all 720 labeled assignments, including repeats of the same weight value.

Weighting the assignment distribution by U gives the Jensen lower bound L = E[U]^(5/2) / E[UE]^(3/2) for the mean of U/E^(3/2). The strict enclosures for **L minus the natural score** are (0.036079967364, 0.036079967365) and (0.062004015386, 0.062004015387). This certifies the sign of the mean difference over every labeled weight permutation at each stated prefix. Individual permutations can yield smaller scores. The code checks the full regenerated certificate against the archived numbers and the hashes of the certifier and plan. [Certificate](order/CERTIFICADO.json) · [Source of the interval calculation](order/certificar.py)

## Historical weight assignments

The verifier reconstructs the two 1,000-draw P2 permutation streams and checks their hashes. It recomputes the natural and uniform scores, the mean difference, and the decomposition into pair weights, target weight and energy normalization. With the same assignments, it checks the additional cofactor–target pairing contribution after conditioning on the smaller input factor and on whether the product is a square. The mean differences were 0.05007306 and 0.07228555. The pairing contributions were 0.01445224 and 0.00987620. In 63/1,000 and 30/1,000 assignments, respectively, the score was at or below the natural score. These counts and means describe the replayed draws. [Archived results](order/RESULTADO.json)

## Recount of the recorded sieve panel

The 101 rows of `PAINEL_100.npz` contain the actual alphabets and the 1,000 recorded pairing contributions for each. The verifier reads those alphabets, reconstructs the incidences and exclusions, and recomputes all 101,000 contributions using centered covariances. All rows use the same checked permutation stream. Only the original experiment sampled the 100 sieve-constrained alphabets. This replay conditions on those recorded alphabets. [Archived panel](sieve/PAINEL_100.npz) · [Panel plan](sieve/PLANO.md) · [Original independent cross-check](sieve/CONFERENCIA.json)

The 100 controls shared 83–90 elements with the first 100 primes. Every control had a positive contribution. Exactly 81 fell below the prime score, none tied, and 19 exceeded it. The prime score ranked 82 of 101 in ascending order. The adjusted upper-tail fraction was 20/101. Since the advance criterion allowed at most four controls at or above the prime score, the planned 1,000-element sieve comparison was skipped. The deterministic certificate above already covers the first 1,000 primes.
