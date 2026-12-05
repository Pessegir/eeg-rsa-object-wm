# 4_bootstrap — Subject bootstrap CI on (LGA*, LGS*)

Stage 4 of the chung_replication pipeline. Takes the per-subject 6×6 RDM stack from Stage 2 and asks: **how confident are we in the Stage 3 (LGA*, LGS*) point estimate?**

Critical because at typical M/EEG SNR, the point estimate can be jittery from subject to subject. The bootstrap CI is the honest report of where the geometry actually lives.

## How it works

Each bootstrap iteration:
1. Sample 24 subjects WITH replacement from the cohort (a "resampled cohort").
2. Re-run the `fit_geometry_chung` sweep on the resampled stack (coarser grid for speed).
3. Record the argmin `(LGA*, LGS*)` and the canonical-hypothesis ΔAICs.

After N iterations, the 95% percentile CIs of `LGA*` and `LGS*` are the bootstrap CIs. The interpretation:
- **If LGA CI excludes 0° and 180°** → orthogonal coding confirmed (LGA close to 90° robustly).
- **If LGA CI spans 0–180°** → no confident statement; either too little data or genuinely ambiguous geometry.

## Files

| File | Role |
|---|---|
| `bootstrap_geometry_chung.m` | Main bootstrap function. Resamples subjects, calls `fit_geometry_chung`, records argmin per iteration. Reports percentile CIs. |
| `show_bootstrap_chung.m`     | 3 diagnostic plots: (a) bootstrap scatter on the (LGA, LGS) plane, (b) LGA marginal histogram, (c) LGS marginal histogram. |
| **`run_chung_bootstrap.m`**  | **Entry point.** Loads `cohort_rdm.mat` + `geometry_fit_chung.mat`, runs 1000 bootstraps, saves `bootstrap_chung.mat`, plots diagnostics. |

## How to run

```matlab
cd chung_replication/4_bootstrap
run_chung_bootstrap
```

Requires `cohort_rdm.mat` (Stage 2) and `geometry_fit_chung.mat` (Stage 3).

## Wall time

The default 1000 bootstraps × `0:5:180` LGA × `0:0.05:2` LGS = 37 × 41 ≈ 1500 LME fits per bootstrap × ~5 ms each ≈ 7 s per bootstrap.

Total wall time depends on whether parallel processing is enabled (`opts.use_parfor = true` by default; needs MATLAB's Parallel Computing Toolbox):

| Mode | 1000 bootstraps | 5000 bootstraps |
|---|---|---|
| Serial | ~2 hours | ~10 hours |
| `parfor` on 8 cores | ~20 minutes | ~1.5 hours |
| `parfor` on 16 cores | ~12 minutes | ~50 minutes |

**Check toolbox availability**: `license('test', 'Distrib_Computing_Toolbox')` returns `1` if licensed, `0` if not. The script falls back to serial automatically if the toolbox isn't available.

If too slow even with parfor, knobs in `opts`:
- `n_bootstraps` lower (1000 → 200 for a quick check; CIs widen accordingly)
- `LGA_grid_deg` coarser (`0:10:180`) — quarters runtime
- `LGS_grid` coarser (`0:0.1:2`) — halves runtime

For dev/sanity, 100 bootstraps with `0:10:180, 0:0.1:2` takes ~30 seconds in parfor (~3 min serial).

## Output: `bootstrap_chung.mat`

A single struct `boot_results` with:

| Field | Type | Notes |
|---|---|---|
| `.LGA_argmin, .LGS_argmin`    | `n_bootstraps × 1` | argmin per resample |
| `.nll_best`                    | `n_bootstraps × 1` | -logL at argmin per resample |
| `.delta_AIC_aligned`           | `n_bootstraps × 1` | ΔAIC for LGA=0° hypothesis per resample |
| `.delta_AIC_orthog`            | `n_bootstraps × 1` | ΔAIC for LGA=90° hypothesis per resample |
| `.LGA_CI, .LGS_CI`             | `[lo, hi]`          | 95% percentile CIs |
| `.LGA_median, .LGA_mean, .LGS_median, .LGS_mean` | scalars | central tendency |
| `.n_valid`                     | scalar              | bootstraps that produced a valid argmin |
| `.opts`, `.timestamp`          | ‒                   | bookkeeping |

## What "good" looks like

Three patterns to watch for in the printed summary:

| Pattern | Interpretation |
|---|---|
| LGA CI tight around 90°, e.g., [75°, 105°] | Strong evidence for orthogonal coding |
| LGA CI [60°, 120°] | Moderate evidence — LGA confidently > 0 and < 180, but exact angle uncertain |
| LGA CI [0°, 180°] | No confident geometry — data too noisy or genuinely ambiguous |
| LGA CI [0°, 30°] or [150°, 180°] | Evidence AGAINST orthogonal coding (axes are aligned or anti-aligned) |

The LGS CI is typically wider than LGA CI — magnitude is harder to estimate than angle at modest SNR. Don't be surprised if LGS CI is [0.5, 2.0] even when LGA CI is tight.

## Caveat — bootstrap-of-bootstrap

Bootstrap is consistent in the limit but not perfect at small subject N. We have 24 subjects. The percentile CI is a good first pass but should not be over-interpreted as a frequentist p-value. For a publishable claim, also report the ΔΔAIC between aligned and orthogonal across resamples — both numbers should tell the same story.

## What this stage does NOT do

- Per-time-point geometry. Our Stage 1 ingest already collapsed time into 3 windows; this stage doesn't iterate over windows.
- Hypothesis-test against a specific theoretical (LGA, LGS) point. Use the ΔAIC values for that.
- Joint two-axis decoding — Stage 6.
