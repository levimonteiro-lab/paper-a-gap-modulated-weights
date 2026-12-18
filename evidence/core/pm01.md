# PM-01 — RESULT: prime–Möbius cancellation at ζ zeros

**Verdict: H1 FAIL. The conjecture as stated in
`Prime_Mobius_Cancellation_Gap_Modulation.txt` does not survive.**

Adjudicated against `PREREGISTRATION_PM01.md`, written before any numbers existed.
Run: see `pm01_out/pm01_meta.json` (seed base 20260808, 20 seeds, 10 000 permutations).

---

## Summary table

| Hypothesis | Rule | Observed | Verdict |
|---|---|---|---|
| **H1** cancellation at zeros beats density-matched null | p < 0.01 **and** R ≥ 0.05, at both scales | design (N_p=100, N_z=30): R = +0.052, **p = 0.27**; scale (500, 100): **R = +0.036**, p = 0.21 | **FAIL** |
| **H2** k ≈ −0.5 enhances cancellation (S1 arm) | argmin k ∈ [−0.60, −0.25] **and** C(−0.5) < C(0), CI-separated | Np=100: argmin **k = +0.20**, C(−0.5)=0.7924 vs C(0)=0.7943 (Δ = 0.002); Np=500: argmin k = −0.30 but C(−0.5)=0.7912 **>** C(0)=0.7842 — wrong direction | **FAIL** |
| **H3** anti-phase at zeros | p < 0.01 vs `rand_dens` | design p = 0.11; scale p = 0.0071 | **FAIL at design** (scale-only ⇒ not support) |
| **H4** literal residual < 0.07–0.1 at γ_n | med A(zeros) ≤ 0.1 and med A(rand) > 0.1 | **med A(zeros) = 3.41**, med A(rand) = 1.20. **0 of 30** zeros have A < 0.1 | **FAIL — and inverted** |
| **H5** effect is localised at γ_n | C(zeros) < C(zeros+Δ) for Δ ≥ 0.25 | Np=500: C(zeros)=0.791, **C(zeros+0.25)=0.782** (lower) | **FAIL** |

---

## The decisive finding: the cancellation is an algebraic identity

`check_mobius_identity.py` reproduces this in one line of output.

Because **μ(p) = −1 for every prime p**, the Möbius field literally contains the
unit-weight prime field with a minus sign, term for term:

```
T_p(t; k=0) + T_μ(t)
  = Σ_{p≤X} p^(−1/2) e^(−it ln p)  +  Σ_{n≤X} μ(n) n^(−1/2) e^(−it ln n)
  = Σ_{n≤X, n composite, μ(n)≠0} μ(n) n^(−1/2) e^(−it ln n)
```

Verified numerically: `max_t |(T_p + T_μ) − T_composite| = 2.5e−15` over 4001 values
of t. **Exact to machine precision, for all t.**

So "near-perfect cancellation between the prime field and the Möbius field" is true —
and it is true *everywhere on the line*, because the prime terms are subtracted from
themselves by construction. It says nothing whatsoever about γ_n. The observable
was never sensitive to the zeros; the draft's §2 was measuring its own definition.

This also explains every secondary observation:

- **Anti-phase Δθ ≈ π** is structural, not a zero property: median cos Δθ = −0.76 at
  generic t, −0.95 at zeros, and still −0.88 to −0.95 at *offset* points Δ = 0.05–0.5.
- **No k structure in the S1 arm**: the S1 curve is flat to the third decimal across
  the whole grid (0.790–0.815 over k ∈ [−1, +0.5]), because gap modulation perturbs
  only the residue that survives the identity.
- **The raw arm's apparent optimum at k = +0.5** (C = 0.32) is pure amplitude
  inflation — the denominator grows faster than the numerator. It is the opposite
  sign from the draft's claim and confirms why C2 (S1 budget) is mandatory.

## The draft's number is wrong by a factor of ~34, with the sign reversed

The draft states "typical residual magnitude below 0.07–0.1 for moderate truncation X."

Measured, at the draft's own design point: median |T_p + T_μ| at γ_n = **3.41**.
Median at density-matched random t = **1.20**. The residual at the zeros is roughly
**three times larger** than at generic points — the fields both blow up near γ_n
(1/ζ has poles there), so the absolute residual grows even as the *ratio* dips slightly.
Only 0.4% of generic t reach the claimed 0.1; none of the zeros do.

Whatever produced "0.07–0.1" was a different normalisation than the one written down
in the draft. The formula as published does not yield it.

## What *is* real: a ~4% effect, well below the pre-registered bar

*(Post-hoc / exploratory — declared as such, not part of the PM-01 decision.)*

`pm01_out/pm01_posthoc_power_Nz.csv`:

| N_z | med C(zeros) | med C(rand_dens) | R | p |
|---|---|---|---|---|
| 30 | 0.8098 | 0.8464 | +0.043 | 0.30 |
| 100 | 0.7912 | 0.8205 | +0.036 | 0.21 |
| 200 | 0.7929 | 0.8293 | +0.044 | 0.034 |
| 500 | 0.7893 | 0.8197 | +0.037 | 0.0038 |

The effect size is **flat at ≈ 4%** while p falls with N_z — the signature of a small
but genuine regularity, not a growing one. It is reproducible and it is in the
predicted direction. It is also (a) below the 5% pre-registered threshold, (b) not
localised at the zeros (H5), and (c) an order of magnitude away from "near-perfect
cancellation." It cannot carry the conjecture. At most it is a footnote:
*zeta zeros sit in slightly-better-than-random destructive interference of the
squarefree-composite residue, by about 4%, detectable only above N_z ≈ 200.*

## Asymmetric truncation (draft §6 answered)

`pm01_out/pm01_asymmetric_truncation.csv`. The relative effect is *largest* when the
Möbius sum is truncated **shorter** than the prime sum (X_μ = X_p/4 → R = 0.11–0.14),
and decays as X_μ grows. This is exactly what the identity predicts: shortening X_μ
leaves prime terms in (X_μ, X_p] uncancelled, so the observable stops being degenerate
and starts responding — to the truncation, not to the zeros. The draft's own §6 worry
was well placed and is now settled: the synchronous cutoff was doing the work.

---

## Consequences (per §7 of the pre-registration)

- The conjecture in `Prime_Mobius_Cancellation_Gap_Modulation.txt` is **retired**.
  The file is **not deleted** — a `STATUS` header has been prepended pointing here,
  pending author review.
- It should **not** become a section of Paper C.
- **No Paper A claim is affected.** C1–C4 never used the Möbius channel; the S1
  budget discipline (C2) is what exposed the artifact here, which is a point in its
  favour and worth one sentence in Paper A's methods.
- The salvageable residue — the 4% effect and the identity itself — belongs in a
  short methodological note, not a results paper. Suggested framing: *"why the
  obvious prime–Möbius observable is degenerate, and what is left after removing
  the identity."* The composite-only field `T_composite` is the non-degenerate
  observable and has not been tested; that is the one honest follow-up.

---

## Convention audit (added after author query, 2026-08-08)

### Gap convention — verified bit-identical to Paper A

Checked by importing `spectral_audit_skeleton` directly and diffing arrays:

| Item | Result |
|---|---|
| `primes` array | identical |
| `gaps` array (g_2 = 1, g_{p_n} = p_n − p_{n−1}) | identical |
| `w_p(k)` at k ∈ {−0.5, −0.3, 0, +0.25} | `max|Δ| = 0.000e+00` |
| `S1_REF` | 4.654459552017185 — matches to all 16 digits |
| floor at design | 10.0% — matches C1's "≈10%" |

Matches the master `Spectral_Zeros_Ops_Curvature.tex` §S1 verbatim:
`w_p(k) = max(1 + k·g_p/log p, w_min)`, `g_p = p_n − p_{n−1}`, `g_2 = 1`.

### Zeros convention — the notes contain two, and only one applies here

| # | Convention | Where in the notes | Role of γ | Used in PM-01? |
|---|---|---|---|---|
| 1 | **raw ordinate γ_n as the argument t** of the Dirichlet sum | master §`sec:mirror-half`: `T(σ+it) = Σ_p w_p p^(−σ−it)` … "does not by itself make \|T\| vanish at the ordinates γ_n" | height / time | **yes** |
| 2 | **γ affinely mapped into the {ln p} band** (`{γ_n}_mapped`) | `filter_zeros_band_matched_ANC.txt`, master §`sec:k-cross-cal`; ANC hierarchy {ln p} ≻ γ_mapped ≻ random | frequency axis | no — see below |

Convention 1 is the correct one for this draft: `Prime_Mobius…txt` defines
T(t) = Σ p^(−1/2) e^(−it log p) and evaluates "at the ordinates γ_n", i.e. γ as
the Dirichlet variable t. This is also the only reading in which the claim could
mean anything, since it is the one tied to ζ(1/2 + iγ_n) = 0.

Convention 2 was run for completeness and is **not applicable**: the affine map
γ → 0.06424·γ − 0.21481 sends the first 30 ordinates into t ∈ [0.693, 6.293],
i.e. O(1). There are no zeta zeros at those heights and the Dirichlet sum is not
in its oscillatory regime. (For the record it gives med C = 0.898 — worse than
convention 1, not better.) γ_mapped is a *frequency* grid for the ANC/filter
pipeline; it is not a substitute for the ordinate.

Zeros used: real table `zeta_zeros_500.txt` (γ_1 = 14.134725141734695). Note that
`spectral_audit_skeleton` imported from a non-Windows path silently falls back to
a **linspace proxy**; PM-01 does not, and loads the real table.

### Control convention — the notes' own control is *more* favourable to the claim

The notes prescribe "a random grid of equal size and band" — that is PM-01's
`rand_unif`, not the stricter density-matched `rand_dens` I added. Under the
notes' own convention the effect is *larger* (R = +0.061 vs +0.052) and it still
fails: **p = 0.206**. The verdict does not depend on my having tightened the control.

### Truncation sweep — the verdict is not an artifact of small X

`pm01_out/pm01_truncation_sweep_X.csv` (k = −0.5, N_z = 100, 20 seeds):

| X | N_p | C(zeros) | C(rand) | R | p | med \|resid\| zeros | med \|resid\| rand |
|---|---|---|---|---|---|---|---|
| 541 | 100 | 0.7877 | 0.8239 | +0.044 | 0.13 | 2.61 | 1.17 |
| 2 000 | 303 | 0.7834 | 0.8105 | +0.034 | 0.30 | 3.18 | 1.10 |
| 10 000 | 1 229 | 0.7826 | 0.8203 | +0.046 | 0.071 | 3.57 | 1.12 |
| 50 000 | 5 133 | 0.7924 | 0.8347 | +0.051 | 0.100 | 4.17 | 1.21 |

Stable over two orders of magnitude in X: R pinned at 3–5%, p never below 0.07.
And the draft's residual claim gets *worse* with X — the residual at the zeros
**grows** (2.6 → 4.2) while at control points it stays flat (≈1.1–1.2). "Below
0.07–0.1 for moderate truncation X" is not recovered at any X tested.

**Scope of the FAIL verdict:** X ∈ [541, 5×10⁴], N_p ∈ [100, 5133], N_z ∈ [30, 500],
k ∈ [−1, +0.5], both raw and S1 arms, four control families. Not tested: X ≫ 10⁵.

---

## Reproduce

```
python3 run_prime_mobius_cancellation.py   # ~35 s, writes pm01_out/
python3 check_mobius_identity.py           # the structural check
```
