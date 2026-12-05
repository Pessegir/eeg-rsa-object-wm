# 3_geometry — Parametric (LGA, LGS) sweep on the 2 × 3 grid

Stage 3 of the chung_replication pipeline. Takes the per-subject 6×6 RDM stack from Stage 2 and asks the orthogonality question:

> **In neural state space, what angle (LGA) does the semantic axis (real vs CF) make with the time-evolution axis (encoding → late delay)?**

LGA ≈ 90° → orthogonal coding (semantic adds a new representational dimension)
LGA ≈ 0°  → aligned coding (semantic just modulates the time-evolution direction)

## How it works

For each candidate (LGA, LGS) on a fine grid (default 181 × 201 ≈ 36,000 points):

1. Build the model 6×6 RDM via `simulate_perceptual_semantic_RDM_2by3(scale=LGS, theta=LGA)`.
   - 3 Real cells along the time axis at x = 0, 1, 2
   - 3 CF cells translated by `(LGS·cos(LGA), LGS·sin(LGA))`
   - Pairwise Euclidean → 6×6 model RDM
2. z-score the flattened model RDM.
3. Stack the model RDM across all subjects, pair with the flattened per-subject neural RDM and a subject-id column.
4. Fit `fitlme(.., 'dis ~ 1 + curr_RDM + (1 | subjidx)')`, a linear mixed model with a random intercept per subject. The random-slopes variant `(1 + curr_RDM | subjidx)` can be selected via `opts.lme_formula`.
5. Record negative log-likelihood, β, p-value at each grid point.

The argmin of the negative log-likelihood surface gives (LGA*, LGS*). The marginal min at LGA = 0° vs LGA = 90° gives the canonical hypothesis ΔAICs.

## Files

| File | Role |
|---|---|
| `simulate_perceptual_semantic_RDM_2by3.m` | 6×6 model RDM builder. Place 6 points in 2D given (LGS, LGA), return pairwise Euclidean. |
| `fit_geometry_chung.m`                    | Main sweep. Vectorises per-subject RDM, loops over (LGA × LGS) grid, fits LME via `fitlme`, returns full neg-logL surface + argmin + canonical hypothesis comparisons. |
| `show_geometry_fit.m`                     | 3 diagnostic plots: (a) neg-logL landscape with argmin marked, (b) LGA marginal showing the angle preference, (c) cohort-mean neural RDM next to best-fit model RDM. |
| **`run_chung_geometry.m`**                | **Entry point.** Loads `cohort_rdm.mat`, runs the sweep, saves `geometry_fit_chung.mat`, shows diagnostics. |

## How to run

```matlab
cd chung_replication/3_geometry
run_chung_geometry
```

Requires `cohort_rdm.mat` at `../` (Stage 2 output).

Expected wall time: ~3–6 minutes on a modern machine (181 × 201 ≈ 36k LME fits, each <10 ms via `fitlme` on a 24×36 = 864-row table with `(1 | subjidx)`).

## Output: `geometry_fit_chung.mat`

A single struct `results` with:

| Field | Type | Notes |
|---|---|---|
| `.LGA_grid_deg, .LGS_grid` | vectors        | sweep grid |
| `.neg_logL`                 | `nA × nS`      | landscape (smaller = better) |
| `.beta, .pvalue`            | `nA × nS`      | fixed-effect slope and p-value per grid point |
| `.LGA_best, .LGS_best`      | scalars        | argmin coordinates |
| `.neg_logL_best`            | scalar         | value at argmin |
| `.hypothesis.aligned`       | struct         | best LGS at LGA = 0°,  ΔAIC vs argmin |
| `.hypothesis.orthogonal`    | struct         | best LGS at LGA = 90°, ΔAIC vs argmin |
| `.opts, .n_subj`            | ‒              | bookkeeping |

## What "good" looks like

After running, the entry script prints a verdict line:

```
  Best-fit:           LGA = 88°, LGS = 0.65, neg_logL = ...
  Aligned hypothesis: LGA = 0°,  LGS = 0.42, ΔAIC = 18.3
  Orthogonal hypoth.: LGA = 90°, LGS = 0.65, ΔAIC = 0.8
  Verdict: orthogonal model is favoured over aligned by ΔΔAIC = 17.5
```

A ΔAIC of ≥10 against a hypothesis is conventionally "strong evidence against" (Burnham & Anderson 2002). The bootstrap CI on LGA in Stage 4 is the honest statistical statement.

## Expected interpretive patterns

| Pattern | Interpretation |
|---|---|
| LGA_best near 90°, aligned ΔAIC ≫ orthogonal ΔAIC | Orthogonal coding confirmed: semantic occupies its own neural axis distinct from time-evolution. User's hypothesis supported. |
| LGA_best near 0° or 180°, aligned ΔAIC small | Semantic modulates the same axis as time-evolution; no separate semantic dimension. Hypothesis disconfirmed. |
| LGA_best ambiguous, both ΔAIC small (<2)        | Indeterminate; need bootstrap CI from Stage 4 to make a confident statement. |

LGS will typically come out smaller than 1 because the cohort RDM showed `between ≈ 743` and `within-CF ≈ 1167` — so the category axis is shorter than the time axis (LGS < 1). LGS is informative but secondary to LGA.

## Conventions and dependencies

- LME formula: `(1 | subjidx)` by default (random intercept only). For a robustness check, swap to `(1 + curr_RDM | subjidx)` via `opts.lme_formula`.
- Calls `fitlme` from the Statistics and Machine Learning Toolbox.
- Grid resolution: 1° in LGA, 0.01 in LGS. Coarser grids reduce runtime but blur the argmin.

## What this stage does NOT do

- Bootstrap CI on (LGA*, LGS*). That's Stage 4.
- Time-resolved β(t) at a fixed model. That's Stage 5.
- Joint two-axis decoding (time + semantic together). That's Stage 6.
