# ZENV-03 · Blocked comparison in two-dimensional vorticity dynamics

Public scientific extract · Original record SHA-256 ⟨b9a342166f5e89a686098a9e3a3c3ba027715126f02a3d6472e2daa2460632c4⟩.

On 2 September 2026 the calibration selected A* = 2 under the rule requiring the smallest amplitude with chaos statistic above 0.1 and Courant number below 0.6. The forecast was 4. The decay check returned 3.2 × 10⁻¹². The 320 runs took 8,660 s, about 27 s each.

**The all-arm Courant gate failed.** HARM reached a maximum of 1.013 with a mean of 0.858. The values for PRIME, CASADO and Q2 were 0.39, 0.47 and 0.37. HARM was a diagnostic arm, yet the registered bound of 0.6 covered every arm. All other gates passed. The [decision](../../../../evidence/history/fields/zenv/zenv03_out/adjudicacao.json) remained blocked.

## Unadjudicated observations

The means below were seen after the gate failure. No formal test statistic or standard error is assigned to this comparison.

| Q1, matched budget | Mean W | Mean S | Mean high-k fraction |
|---|---:|---:|---:|
| HARM, invalid | 53.3 | 0.456 | 0.044 |
| RAND | 6.6 | 0.669 | 0.369 |
| PRIME | 11.8 | 0.729 | 0.387 |
| CASADO | 10.9 | 0.689 | 0.354 |
| PSHUF | 11.9 | 0.729 | 0.386 |

PRIME and PSHUF had similar W. PRIME lay above CASADO and RAND. Q2 envelopes had W around 11.5–12.1 and temporal energy variances around 3.6–4.4 × 10⁶. These means cannot settle the effect of support or phase. A proposed repeat using half the step, dt = 0.01, would cost roughly twice as much and would follow inspection of these observations. The recorded expectation of outcome 6.4 or 6.5 for such a repeat was retrospective.
