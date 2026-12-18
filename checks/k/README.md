# Gap weights near k = −1/2

**Numerical supplement to Paper A · 17 December 2026**  
The design parameter is fixed in advance. Two different measurements are collected here. The first uses a positive floor. The second reconstructs a historical signed sum.

| Primes | R at −0.50 | R at −0.55 | R at 0 | Best admissible grid k | R there | At floor there |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 0.224611 | 0.190798 | 0.390823 | −0.645 | 0.133582 | 20 |
| 500 | 0.274313 | 0.235201 | 0.484916 | −0.630 | 0.177681 | 99 |
| 1,000 | 0.289110 | 0.248735 | 0.517128 | −0.635 | 0.185282 | 199 |

## 1. A finite monotonicity result

Let $g_i$ be the preceding prime gap, with $g_1=1$ for $p_1=2$. Set $w_i=\max(1/20,1+k g_i/\log p_i)$ and $a_i=w_i/(1+\sqrt{p_i})$. For each $i\le j$ choose the nearest output $h$ to $\log p_i+\log p_j$ among the log primes of this same prefix. Keep the pair if $|d_{ij}|\le\delta$, where $d_{ij}=\log(p_i p_j/p_h)$ and $\delta=1/10$.

$$
U=\sum_{\mathrm{retained}}e^{-(d_{ij}/\delta)^2}a_i a_j a_h,
\qquad Q=\sum_i a_i^2,\qquad R=U/Q^{3/2}.
$$

For each of the three prefixes, $R$ is strictly increasing on $[-11/20,0]$. On each smooth piece,

$$
R'=\frac{D}{2Q^{5/2}},\qquad D=2U'Q-3UQ'.
$$

Here $Q>0$. On each floor piece $U$ is at most cubic and $Q$ at most quadratic. The degree-four terms in $D$ cancel. One interval computation bounds $D$ from below on 82 dyadic leaves using monotone factors and one-sided derivatives. A second evaluates four Bernstein coefficients per piece. All 916 coefficients over 229 pieces have positive lower bounds. Continuity joins the strictly increasing pieces. The maximum inclusive floor counts on the interval are 14, 69 and 143. The original two-catalogue result is retained in the proof inputs.

The separate floating-point grid uses $k=j/200$ for integers $-200\le j\le0$ and at most 20% of weights at the floor, including equality. There are 130, 127 and 128 admissible grid points. The table reports grid minima only. The earlier 100-prime sweep included −0.630 and omitted −0.645. Its admissible minimum of about 0.143154 at −0.630 belongs to that sweep. The certified interval ends at −0.55 on the left. These data do not establish a continuous optimum or a universal choice of k.

## 2. Where the increase in the historical energy ratio comes from

The second calculation uses ten archived heights and native signed weights with no clipping or budget rescaling. At each height $t$ use $\sum_{p\le p_N}w_p p^{-1/2-it}$ with $w_p=1$ in channel $u$ and $w_p=1-g_p/(2\log p)$ in channel $g$. Write the vectors of values as $S+M+L$ for $p<100$, $100\le p<1000$ and $p\ge1000$. Use the inner product averaged over the ten heights.

For each channel $a$, set $E^0_a=\|S_a+M_a\|^2+\|L_a\|^2$, $C_a=2\operatorname{Re}\langle S_a+M_a,L_a\rangle$ and $E_a=E^0_a+C_a$. The algebraic comparison retains the interference between S and M in both channels.

$$
R_E=E_u/E_g,\quad R_0=E^0_u/E^0_g,\qquad
R_E-R_0=\frac{C_u-R_0 C_g}{E_g}.
$$

| N | Full ratio | Omit SL and ML | Correction |
|---:|---:|---:|---:|
| 5,000 | 2.624299 | 3.454041 | −0.829742 |
| 10,000 | 2.730400 | 3.286188 | −0.555789 |
| 20,000 | 2.812846 | 3.235997 | −0.423151 |
| 50,000 | 2.991524 | 3.196341 | −0.204817 |
| 100,000 | 3.090094 | 3.444112 | −0.354018 |

The full endpoint change is +0.465795. Omitting both cross terms involving L gives −0.009929. The difference is +0.475724, computed before rounding. Interference lowers the ratio at every listed truncation, with a smaller reduction at the last endpoint than at the first. The last step still rises when both terms are omitted. The comparison concerns the net change between endpoints. It establishes neither separate necessity of each term nor a law for other heights. Removing L entirely leaves a ratio of 3.672627 throughout this range.

## Offline verification

Use Python 3.12 with the versions in [requirements.txt](requirements.txt) installed in a dedicated environment. From the extracted folder run `python -I -B -X utf8 check.py`. The command verifies checksums, recomputes both interval arguments in temporary folders, compares the grid to the archived scores and checks 110 historical energy entries and 11 ratios. It needs no external data once dependencies are installed. The grid and energy checks are numerical, with absolute tolerances of 5e−12 for grid scores and 1e−10 for the historical values. Only the sign argument uses interval arithmetic.

[Full decomposition](results.json) · [Input provenance](data/sources.json) · [Numerical reader](recount.py) · [Checks](check.py)

The two original protocol files under `proof/` are preserved in Portuguese because their bytes are hashed by the readers. Paths mentioned in that historical text refer to the original archive. The formulas above and all numerical inputs needed for the checks are included here. The program reads the first ten archived ordinates as data. It makes no claim about the entire zero sequence.
