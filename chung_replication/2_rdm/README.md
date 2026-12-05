# 2_rdm — Cross-validated Mahalanobis RDM

Stage 2 of the chung_replication pipeline. Takes the per-cell, per-(trial, window) feature vectors from Stage 1 and produces one symmetric 6×6 Mahalanobis distance matrix per subject.

## Why Mahalanobis, why cross-validated

- **Mahalanobis** accounts for the noise covariance across the 800-dim feature space, so distances reflect *separability* rather than raw amplitude differences. Ledoit–Wolf shrinkage (Fan's `covdiag` helper) keeps the covariance estimate well-conditioned in this high-dim, modest-N regime.
- **Cross-validated (crossnobis)**: on each fold, the difference between two cells' *training-fold* means is projected onto the difference between their *test-fold* means. If two cells have the same representation, the expected distance is 0.

## Why trial-level (not example-level) CV partitioning

Each trial in the Chung dataset contributes **3 examples** to Stage 1 — one per time window (encoding / early-delay / late-delay). Those 3 examples land in 3 different cells (e.g., Real-Enc, Real-D1, Real-D2 for a Real trial). They share the same underlying neural state evolution.

If we partitioned by EXAMPLES, a single trial's windows would land in different folds, so the training set would contain "future" windows of trials whose "past" windows are in the test set. That's leakage — it would inflate within-condition similarity.

Trial-level partitioning keeps all 3 windows of a trial together in train OR test. The between-condition block (Real ↔ CF) is unaffected (different trials anyway); the within-condition block (e.g. Real-Enc ↔ Real-D1) is now estimated honestly from unseen trials.

## Files

| File | Role |
|---|---|
| `compute_chung_rdm_subject.m` | Per-subject 6×6 CV-Mahalanobis. Trial-level K-fold; per-fold cell means; Ledoit-Wolf residual covariance; `pdist2(.., 'mahalanobis', ..)` for test→mean distances; reduce + symmetrise. |
| `compute_cohort_rdm.m`        | Loop the above over all subjects. Returns a struct with per-subject RDMs and the cohort mean. |
| `show_rdm.m`                  | Three diagnostic plots: cohort-mean RDM heatmap, per-subject small multiples, block-mean (within-Real / within-CF / between) bar chart. |
| **`run_chung_rdm.m`**         | **Entry point.** Loads `cohort_chung.mat`, runs the cohort, saves `cohort_rdm.mat`, plots diagnostics. |

## How to run

```matlab
cd chung_replication/2_rdm
run_chung_rdm
```

Requires `cohort_chung.mat` at `../` (i.e., Stage 1 must have completed).

Expected wall time: ~3–5 s per subject (one CV pass over 24 folds × ~365 examples × 800 features), so ~1–2 minutes for the full cohort.

## Output: `cohort_rdm.mat`

A single struct `cohort_rdm` with:

| Field | Type | Notes |
|---|---|---|
| `.rdm`         | `n_subj × 6 × 6` | per-subject symmetric RDMs |
| `.mean_rdm`    | `6 × 6`          | cohort mean for quick visualisation |
| `.sub_nums`    | `n_subj × 1`     | subject numbers in order |
| `.cell_labels` | `1 × 6` cell     | `{'Real-Enc', 'Real-D1', ..., 'CF-D2'}` |
| `.rdm_opts`    | struct           | the options used (`n_folds`, `balance`, `seed`) |

## Expected diagnostic patterns

1. **Cohort-mean heatmap**: between-condition block (top-right & bottom-left 3×3) systematically darker on the colormap (higher distance) than within-condition blocks. The diagonal is exactly zero.
2. **Per-subject small multiples**: most subjects show the same block structure as the cohort. Outlier subjects with diffuse or inverted patterns are candidates for closer inspection.
3. **Block-mean bar chart**: `between > within-Real, within-CF`, with the gap statistically reliable across subjects (visible as non-overlapping ± SEM bars). The Stage 1 diagnostic showed `between ≈ 41.8, within ≈ 34.8` (Euclidean) — Mahalanobis distances will be on a different scale but the ordering should hold and ideally widen, since Mahalanobis discounts directions of pure noise.

## Conventions inherited from Fan

- 8-fold CV by default (Fan's choice)
- `covdiag` for Ledoit–Wolf shrinkage (copied verbatim from `mahal_func_residual_RDM.m`)
- `reduce_distances_to_rdm` for the test→mean → cell×cell reduction
- RNG seeded for reproducibility

## What this stage does NOT do

- Loop over time. Stage 1 already pre-windowed the data into 3 cells per condition (encoding / early-delay / late-delay). Time is *an axis of the RDM*, not the outer loop.
- LME fit or parametric (LGA, LGS) sweep — that's Stage 3.
- Bootstrap CI — that's Stage 4.
