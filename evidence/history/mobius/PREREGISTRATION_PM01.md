# PM-01 — Pre-registration: prime–Möbius cancellation at ζ zeros

**Written before any numbers were produced.** Decision rules below are frozen.
Anything decided after seeing output is labelled *post-hoc* and cannot be used
to rescue the conjecture.

Source draft: `03.Spectral_Number_Theory/Prime_Mobius_Cancellation_Gap_Modulation.txt`
Compatibility: Paper A lock `CANONICAL_CLAIMS_FROZEN.md` (C1–C4), control philosophy
from `notes/filter_zeros_band_matched_ANC.txt` (structured ≻ matched-random ensemble).

---

## 1. What the draft claims

1. **(Cancellation)** At the ordinates γ_n, the prime field and the Möbius field
   nearly cancel — "typical residual magnitude below 0.07–0.1 for moderate X".
2. **(Gap enhancement)** The cancellation, and the curvature of the energy minima,
   is maximised by gap-modulated prime weights at k ≈ −0.5.
3. **(Anti-phase)** Near γ_n, Δθ = arg T_primes − arg T_möbius → π.

## 2. Why the claim as written is not yet testable

The draft reports an **absolute** residual with no null model. A small
|T_p + T_μ| at γ_n is meaningless unless it is smaller than at comparison
points with the same local density and the same truncation X. Two confounds
must be removed before the claim can be believed:

- **C-a (truncation confound).** Both sums are truncated at the same X. A small
  residual may measure the truncation, not the zeros.
- **C-b (density confound).** Zeros are not uniformly spaced. Any control drawn
  uniformly in t is not comparable; controls must be **density-matched** through
  the Riemann–von Mangoldt counting function.

PM-01 therefore tests a **relative**, not absolute, statement.

## 3. Definitions (locked)

Prime field, with the C1 gap weights verbatim:

    w_p(k) = max(1 + k·g_p/ln p, 0.05),   g_2 = 1,  g_{p_n} = p_n − p_{n−1}
    T_p(t;k) = Σ_{p ≤ X_p}  w_p(k) · p^{−1/2} · e^{−i t ln p}

Möbius field (unmodulated, as in the draft):

    T_μ(t) = Σ_{n ≤ X_μ}  μ(n) · n^{−1/2} · e^{−i t ln n}

**S1 budget (C2).** Whenever k is varied, w is rescaled so that
S1(w) = Σ|w_p|p^{−1/2} equals S1_REF, the budget of the floored design weights
at k = −0.5. Without this, changing k changes amplitude and any k-dependence of
the residual is trivial. Runs are reported in both arms: `raw` and `S1`.

### Primary metric — cancellation index

    C(t) = |T_p(t) + T_μ(t)| / sqrt( |T_p(t)|² + |T_μ(t)|² )

C ≈ 1 under independent phases; C < 1 is destructive interference; C → 0 is
perfect cancellation. C is scale-free in both fields, so it is immune to C-a
amplitude effects.

### Secondary metrics

    cosΔθ(t) = Re( T_p · conj(T_μ) ) / (|T_p|·|T_μ|)      → −1 for anti-phase
    E(t)     = |T_p(t) + T_μ(t)|²
    E''(t)   = 2·Re(T''·conj(T)) + 2·|T'|²                 (analytic, curvature)
    A(t)     = |T_p(t) + T_μ(t)|                           (draft's literal residual)

## 4. Probe sets

All probe sets carry N_z points over the same t-range [γ_1, γ_{N_z}].
Density matching is done in **unfolded** coordinates u = N(t), where
N(T) = (T/2π)(ln(T/2π) − 1) + 7/8; controls are drawn in u and mapped back
through N⁻¹.

| Tag | Set | Destroys |
|---|---|---|
| `zeros` | the true γ_n | — (test set) |
| `rand_dens` | uniform in u, mapped back | all zero structure, **keeps density** |
| `zeros_shuffled` | unfolded gaps permuted | positions, keeps gap multiset |
| `gue` | GUE surrogate, mean spacing 1 in u | arithmetic, keeps GUE-like repulsion |
| `rand_unif` | uniform in t | density too (diagnostic of C-b only) |
| `zeros_offset` | γ_n + Δ, Δ ∈ {0.05,0.1,0.25,0.5,1.0} | tests whether it is sharp at γ_n |

Control ensembles: **20 seeds** each. Seed base 20260808.

## 5. Decision rules (frozen)

Let med_C(S) be the median of C over probe set S, pooled over seeds for controls.
Permutation test: 10 000 relabelings of {zeros ∪ control pool}.

**H1 — cancellation at zeros is real.**
PASS iff *all* of:
- med_C(zeros) < med_C(rand_dens), permutation p < 0.01;
- relative effect R = 1 − med_C(zeros)/med_C(rand_dens) ≥ 0.05;
- med_C(zeros) < med_C(gue) and < med_C(zeros_shuffled);
- holds at both (N_p, N_z) = (100, 30) and (500, 100).

FAIL if p ≥ 0.01 or R < 0.05 at the design point.
AMBIGUOUS if it passes at one scale and not the other → reported as such, not as support.

**H2 — k ≈ −0.5 enhances cancellation.**
Evaluated **only in the S1 arm**. PASS iff both:
- argmin over k of med_C(zeros; k) lies inside the measured Paper A plateau
  k ∈ [−0.60, −0.25];
- med_C(zeros; k=−0.5) < med_C(zeros; k=0) with non-overlapping bootstrap 95% CI.

Note: H2 is conditional on H1. If H1 fails, H2 is not evidence of anything —
a k that minimises a quantity which is not itself distinguishable from noise is
a fit to noise. It is still reported, marked NOT-INTERPRETABLE.

**H3 — anti-phase alignment.**
PASS iff med cosΔθ(zeros) < med cosΔθ(rand_dens) with permutation p < 0.01.

**H4 — the draft's literal number.**
Report median A(t) at γ_n. The draft's "below 0.07–0.1" is treated as PASS only
if median A(zeros) ≤ 0.1 **and** median A(rand_dens) > 0.1. If both are small,
the number describes the truncation, not the zeros.

**H5 — sharpness.** Report C on `zeros_offset`. If C(zeros) ≈ C(zeros+Δ) for
Δ ≥ 0.25, the effect is not localised at the zeros.

**Robustness (does not create claims, only removes them).**
- Asymmetric truncation X_p ≠ X_μ (the draft's §6 concern). If H1 survives only
  at X_p = X_μ, the effect is an artifact of synchronous cutoff → downgrade to FAIL.

## 6. Outputs (validation_out standard)

`tests_prime_mobius/pm01_out/` containing per-probe CSV, k-sweep CSV, offset CSV,
`pm01_meta.json` (seeds, versions, S1_REF, floor %, all config), and `RESULT.md`
stating PASS/FAIL/AMBIGUOUS per hypothesis against the rules above.

## 7. Consequences, agreed in advance

- **H1 PASS** → `Prime_Mobius_Cancellation_Gap_Modulation.txt` becomes a section
  of Paper C, with the null-model table as its core figure.
- **H1 FAIL** → the conjecture is retired. The negative is written up and kept;
  the draft is not deleted without author review.
