# A direct interval check of the finite slope bounds

From this folder run `python -I -B -X utf8 check.py` with Python 3.12 and python-flint 0.9.0. The program uses 224-bit Arb balls, no network access and no data files. It reconstructs the problem from the definitions in sections 15 and 15.1. It shares the arithmetic library with the other certificates and uses a separate implementation of the bounds.

The first gap is 1. For each input row the nearest output advances when the square of the input product exceeds the product of two consecutive output primes. This is the midpoint test in log frequency. Ties stay on the lower index. Products at least twice the largest prime lie outside the tolerance. All other distances are separated strictly from the cutoff by ball arithmetic. The retained kernel is $\exp(-100\log^2(p_i p_j/p_h))$.

## Method

Reverse the parameter by writing $t=-k$. The mode $i$ reaches its floor at $t_i=19\log(p_i)/(20g_i)$. Compare $p_i^{g_j}$ with $p_j^{g_i}$ to order the knots. A second check separates successive knot balls and both endpoints. Start with all free affine amplitudes $a_i=(1-tg_i/\log p_i)/(1+\sqrt{p_i})$. At each crossing replace the affected mode with $1/[20(1+\sqrt{p_i})]$. Only its quadratic term and its incident triples change. A triple containing a repeated index is updated once.

Let $U$ be the weighted sum of amplitude products, $E$ the sum of squared amplitudes. With dots denoting derivatives in $t$, the derivative in the original variable $k$ is

$$
R'_\delta(k)=\frac{D}{2E^{5/2}},\qquad D=3U\dot E-2\dot U E.
$$

The degrees of $U$ and $E$ are at most three and two. Both terms of $D$ have the same quartic coefficient. The program retains the interval enclosing their difference. On each closed subinterval $[l,r]$, substitute $t=(l+r)/2+u(r-l)/2$ in $D$ to obtain power coefficients $b_j$. The exact polynomial expansion for $|u|\le 1$ gives

$$
D\ge b_0-\sum_{j=1}^{4}|b_j|.
$$

The code requires this expression to exceed both the printed bound for $D$ and the printed slope bound times $2E(0)^{5/2}$. This suffices since $0<E(t)\le E(0)$. If the comparison is inconclusive, bisect and require both children to pass. The two children share the same midpoint. Consecutive cells share the same exact knot. The weights are continuous there, so the positive branchwise slopes imply strict increase on the closed interval. The slope bounds at a knot refer to the two one-sided limits.

## Results

| Interval in k | Primes | Pairs | Floor cells | Taylor subintervals | D exceeds | Slope exceeds |
|---|---:|---:|---:|---:|---:|---:|
| [−0.50, 0] | 100 | 181 | 11 | 15 | 0.047029370 | 0.015634 |
| [−0.50, 0] | 1,000 | 2,320 | 114 | 117 | 0.141072760 | 0.025098 |
| [−0.55, 0] | 100 | 181 | 15 | 21 | 0.030867978 | 0.0102616 |
| [−0.55, 0] | 500 | 1,081 | 70 | 75 | 0.074746902 | 0.0154922 |
| [−0.55, 0] | 1,000 | 2,320 | 144 | 149 | 0.098025784 | 0.0174397 |

A separate point check at 100 primes encloses the scores within $5\times 10^{-10}$ of 0.190797667, 0.224610921 and 0.390822821 at $k=-0.55,-0.50,0$ respectively. All results concern the specified finite catalogues, floor, amplitudes and tolerance. The program produces a JSON summary on standard output and stops with an error if any check fails.
