# 1_ingest — Chung Exp 3 EEG ingest (time-window pivot)

Stage 1 of the chung_replication pipeline. Loads the 24 Exp 3 EEG subjects, parses the trial-level event codes, lateralizes to contra-minus-ipsi over four parieto-occipital electrode pairs, slices three time windows (encoding / early-delay / late-delay), and labels each `(trial, time-window)` example with one of 6 cells.

The 2 × 3 cell grid:

```
                  Time phase
              enc.    early.del   late.del
            ┌────────┬────────┬────────┐
    Real    │  R-E   │  R-D1  │  R-D2  │
            ├────────┼────────┼────────┤
    CF      │ CF-E   │ CF-D1  │ CF-D2  │
            └────────┴────────┴────────┘
```

Time windows in ms (matching Chung paper Methods):

| Cell suffix | Window     |
|---|---|
| Enc | 400–800 ms post stimulus onset |
| D1  | 800–1200 ms |
| D2  | 1200–1600 ms |

## Files

| File | Role |
|---|---|
| `parse_event_codes.m`        | EEG event-code → `(condition, hemifield)` per trial. Maps `S11`/`S12`/`S21`/`S22` to the 2 × 2 design. |
| `compute_contra_ipsi.m`      | Lateralize trial-by-trial: `contra - ipsi` at P7/8, PO3/4, PO7/8, O1/2. Sign depends on cued hemifield. |
| `extract_window_features.m`  | Slice each trial's lateralized data into per-time-window feature vectors `(4 pairs × samples-in-window)`. |
| `load_subject_eeg.m`         | Per-subject loader. Joins EEGfiltdata + Behavioral Data, drops rejected & incorrect trials, returns a labelled struct. |
| `ingest_cohort.m`            | Cohort wrapper across N subjects. Returns a `cohort` struct. |
| `show_ingest.m`              | Diagnostic plots (cell counts, mean feature norms, cohort-mean RDM). |
| **`run_chung_ingest.m`**     | **Entry point.** Sets paths, ingests all 24 subjects, saves `cohort_chung.mat`, shows diagnostics. |

## How to run

In MATLAB R2022b (or 2020b — Chung's version):

```matlab
cd chung_replication/1_ingest
run_chung_ingest
```

The first run loads all 24 subjects (~30 s/subject including disk IO). Expected output:
- `cohort_chung.mat` at `../` (chung_replication root), ~few hundred MB
- 3 diagnostic figures

To test on a single subject first (recommended before scale-up):

```matlab
S = load_subject_eeg(10);
show_ingest(S);
```

## Conventions

- **Channel order**: matches `EEG.chanlocs` in the released EEGfilt files (FP1, F3, ..., HEOG, Diode). Channel indices in `compute_contra_ipsi.m` are hardcoded for this layout.
- **Contra-ipsi sign**: contra-minus-ipsi (positive values reflect activity on the contralateral hemisphere relative to the cued side, matching `sample_Exp3.m`).
- **Trial-window flattening order**: within `S.features`, columns iterate trials first then windows — i.e. `(t=1, w=1), (t=2, w=1), …, (t=N, w=1), (t=1, w=2), …`. The accompanying `S.trial_idx`, `S.window_idx`, `S.cell_label` vectors carry the per-column metadata.
- **Drops**: by default, trials flagged by `EEG.reject.rejglobal` or with `accuracy == 0` are excluded. Toggle via `opts.drop_rejected` / `opts.drop_incorrect`.

## Expected diagnostic patterns

1. **Cell counts**: roughly equal across the 6 cells, ~80–100 examples per cell per subject (accounting for ~20% rejection rate per the paper and the correct-trial filter).
2. **Cohort-mean RDM**: between-condition distances (R vs CF rows/columns) should be visibly larger than within-condition (R-Enc vs R-D1 etc.), and the diagonal should be zero.
3. **Feature norms**: a gentle monotonic trend with time-window (late delay typically lower amplitude than encoding) is the expected default; large outliers per subject should be checked.

## What this stage does NOT do

- Compute the neural RDM with cross-validation or Mahalanobis scaling — that's Stage 2.
- Average across subjects — each subject's cell features stay subject-local until Stage 3 (LME fit).
- Use the `Stim Eval/` CNN RDMs at all. Those would become relevant with per-trial object identities, which the public release does not include.
