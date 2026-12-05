# 6_two_axis_decoding — Joint LME with two marginal model RDMs

Stage 6 of the chung_replication pipeline. Direct test of whether **both** the time-evolution axis and the semantic-category axis carry significant decodable signal — complementing the Stage 3 (LGA, LGS) finding with an independent statistical test.

## How it works

Two marginal model RDMs over the 6 cells:

```
M_time[i, j] = |t_i - t_j|         (only depends on time-window label)
M_cat[i, j]  = |c_i - c_j|         (only depends on condition label)
```

By construction, these are **uncorrelated** — knowing a pair's time-difference tells you nothing about its condition-difference. The Pearson r should be 0.0000 in the printed output.

Joint LME fit:
```
neural_distance ~ 1 + β_time · M_time + β_cat · M_cat + (1 | subjidx)
```

Because the two predictors are uncorrelated, the joint fit gives the same β values as fitting them separately, and the SEs of the joint fit are unbiased estimates of the unique-variance contribution of each axis.

## Interpretation

| Pattern | Verdict |
|---|---|
| Both β significant & positive | **Both axes orthogonally decoded** — complements Stage 3 LGA = 90° finding |
| β_time significant, β_cat n.s. | Only temporal info is decodable — Real-vs-CF signal is in the noise |
| β_cat significant, β_time n.s. | Only category info; the within-window time changes are not robust |
| Neither significant | Cohort signal is below threshold for either axis |

For our cohort, Stage 3 found LGA = 90° with overwhelming evidence (ΔΔAIC = 490), and both within and between blocks of the Stage 2 RDM showed positive distances. So we expect Stage 6 to confirm both β are significantly positive.

## Files

| File | Role |
|---|---|
| `build_axis_rdms.m`         | Construct M_time and M_category from the cell label scheme. Hardcoded for the 2 × 3 grid. |
| `fit_two_axis_decoding.m`   | Run the joint LME. Returns β estimates, SEs, p-values for each axis. |
| `show_two_axis_decoding.m`  | 3 plots: (a) the two model RDMs side-by-side, (b) bar chart of β with SE error bars, (c) cohort-mean neural RDM next to both model RDMs. |
| **`run_chung_two_axis.m`**  | **Entry point.** Loads `cohort_rdm.mat`, runs the LME, saves `two_axis_decoding_chung.mat`, plots diagnostics. |

## How to run

```matlab
cd chung_replication/6_two_axis_decoding
run_chung_two_axis
```

Single LME fit on a 864-row table — should complete in <1 second.

## Output: `two_axis_decoding_chung.mat`

Struct `results`:

| Field | Notes |
|---|---|
| `.beta_time, .se_time, .p_time`             | time axis β coefficient, SE, p-value |
| `.beta_category, .se_category, .p_category` | category axis equivalent |
| `.model_corr`                                | Pearson r(M_time, M_category) — should be 0 by design |
| `.M_time, .M_category`                       | the two model RDMs |
| `.lme_summary`                               | full fitlme coefficient table |
| `.opts, .n_subj`                             | bookkeeping |

## Why this is informative on top of Stage 3

Stage 3 fits a single combined model parameterised by (LGA, LGS). The verdict is "the orthogonal layout fits best." But that doesn't directly tell you whether each individual axis carries signal — it could in principle be that LGA = 90° just because one axis is large and the other is zero (degenerate case).

Stage 6 fits the two axes independently and reports each β separately. If β_category is significant, it means the real-vs-CF axis truly carries information beyond what the time axis alone explains. Same for β_time.

So Stage 6 acts as a **decomposition** — it converts the holistic Stage 3 result into a per-axis answer.
