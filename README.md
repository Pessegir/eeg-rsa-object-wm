# Parametric RSA of EEG during working memory for real-world objects

A MATLAB pipeline that applies parametric representational similarity analysis
(RSA) to the public EEG dataset (Experiment 3) of

> Chung, Jung, Brady & Störmer (2026). *Semantic understanding underlies enhanced
> working memory for real-world objects.* Data and materials: <https://osf.io/v4epf>

The analysis method is the parametric (angle × scale) RSA approach of
Fan et al. (2025, *Nature Human Behaviour*), rebuilt in
[parametric-rsa-replication](https://github.com/Pessegir/parametric-rsa-replication)
and adapted here to a different design.

## The dataset in brief

Participants remembered three lateralised objects that were either **real**
objects or **counterfeit** objects: GAN-generated images matched to real objects
in visual features but without meaning,
while EEG was recorded. The contralateral delay activity (CDA) indexes how much
is being held in working memory.

## Approach

Each (trial, time window) example is labelled by **condition** (real vs
counterfeit) and **time phase** (encoding, early delay, late delay). This gives a
2 × 3 grid of cells:

```
              enc.    early delay   late delay
    Real      R-E       R-D1          R-D2
    CF        CF-E      CF-D1         CF-D2
```

The pipeline estimates a cross-validated neural RDM over these six cells, then
fits a family of model RDMs parameterised by the **angle (LGA)** between the
condition axis and the time axis and their **relative scale (LGS)**. It asks
which geometry best describes the neural data, with subject-bootstrap
confidence intervals and a separate two-axis decoding analysis.

## Pipeline stages

```
chung_replication/
├── 1_ingest/              load 24 subjects, parse event codes, contra-minus-ipsi over
│                          parieto-occipital pairs, slice time windows, label cells
├── 2_rdm/                 per-subject cross-validated Mahalanobis (crossnobis) RDMs,
│                          trial-level fold partitioning, Ledoit-Wolf shrinkage
├── 3_geometry/            (LGA, LGS) sweep over a 2 × 3 model RDM, LME fit across subjects
├── 4_bootstrap/           subject-bootstrap CIs on the best-fit geometry (parallelised)
└── 6_two_axis_decoding/   joint decoding of the condition and time axes, interaction test
```

Each stage has its own README with inputs, outputs, options and expected
diagnostics.

## Running

1. Download the OSF release (<https://osf.io/v4epf>) and extract it into
   `osfstorage-archive/` at the repository root. The pipeline reads
   `osfstorage-archive/Exp 3/EEGfiltdata/` and `.../Behavioral Data/`. The data
   are not redistributed here.
2. In MATLAB:

```matlab
cd chung_replication/1_ingest;             run_chung_ingest      % ~10 min, writes cohort_chung.mat
cd ../2_rdm;                               run_chung_rdm         % neural RDMs
cd ../3_geometry;                          run_chung_geometry    % (LGA, LGS) sweep
cd ../4_bootstrap;                         run_chung_bootstrap   % bootstrap CIs
cd ../6_two_axis_decoding;                 run_chung_two_axis    % two-axis decoding
```

Intermediate `.mat` files are written to `chung_replication/`.

**Requirements:** MATLAB R2022b or later with the Statistics and Machine Learning
Toolbox. `4_bootstrap` uses the Parallel Computing Toolbox if it is available.

## Status

Ongoing analysis.

## License

[MIT](LICENSE)

## Author

Nurullah Ertaş, Sabancı University.
