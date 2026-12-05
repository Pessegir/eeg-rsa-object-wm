% RUN_CHUNG_RDM  Entry script for Stage 2: per-subject Mahalanobis RDM.
%
% Loads cohort_chung.mat (from Stage 1), computes a 6×6 cross-validated
% Mahalanobis RDM per subject, saves cohort_rdm.mat, runs diagnostics.

clearvars; close all; clc;

%% Path setup
script_dir = fileparts(mfilename('fullpath'));     % .../chung_replication/2_rdm
this_dir   = fileparts(script_dir);                % .../chung_replication
addpath(genpath(this_dir));

%% Load Stage 1 output
cohort_path = fullfile(this_dir, 'cohort_chung.mat');
assert(exist(cohort_path, 'file') == 2, ...
    'Missing %s — run Stage 1 (run_chung_ingest) first.', cohort_path);
fprintf('Loading %s ...\n', cohort_path);
L = load(cohort_path);
cohort = L.cohort;

%% Options
opts = struct();
opts.n_folds = 8;       % matches Fan convention
opts.balance = true;    % subsample to min cell N per fold (Fan convention)
opts.seed    = 0;       % reproducibility

%% Compute cohort RDMs
cohort_rdm = compute_cohort_rdm(cohort, opts);

%% Save
out_path = fullfile(this_dir, 'cohort_rdm.mat');
fprintf('\nSaving %s ...\n', out_path);
save(out_path, 'cohort_rdm');
fprintf('Done.\n');

%% Diagnostics
fprintf('\nGenerating diagnostic plots...\n');
show_rdm(cohort_rdm);
