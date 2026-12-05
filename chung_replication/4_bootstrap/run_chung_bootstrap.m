% RUN_CHUNG_BOOTSTRAP  Entry script for Stage 4: subject bootstrap CI.
%
% Loads cohort_rdm.mat (Stage 2 output) and geometry_fit_chung.mat
% (Stage 3 output), resamples subjects 1000× with replacement, redoes
% the (LGA, LGS) sweep on each resample, reports 95% CIs.

clearvars; close all; clc;

%% Path setup
script_dir = fileparts(mfilename('fullpath'));     % .../chung_replication/4_bootstrap
this_dir   = fileparts(script_dir);                % .../chung_replication
addpath(genpath(this_dir));

%% Load Stages 2 & 3
rdm_path = fullfile(this_dir, 'cohort_rdm.mat');
geo_path = fullfile(this_dir, 'geometry_fit_chung.mat');
assert(exist(rdm_path, 'file') == 2, 'Missing %s', rdm_path);
assert(exist(geo_path, 'file') == 2, 'Missing %s', geo_path);

L = load(rdm_path);
if isfield(L, 'cohort_rdm')
    cohort_rdm = L.cohort_rdm;
elseif isfield(L, 'cohort_rdm_m')
    cohort_rdm = L.cohort_rdm_m;
else
    error('cohort_rdm.mat lacks a recognisable RDM struct');
end

G = load(geo_path);
results = G.results;

fprintf('Cohort: %d subjects, %d×%d RDM\n', ...
    cohort_rdm.sub_nums(end), size(cohort_rdm.rdm, 2), size(cohort_rdm.rdm, 3));
fprintf('Stage 3 point estimate: LGA = %d°, LGS = %.2f\n', ...
    results.LGA_best, results.LGS_best);

%% Bootstrap options
opts = struct();
opts.n_bootstraps = 1000;             % 1000 is plenty for tight CIs; 5000 = paper convention
opts.LGA_grid_deg = 0:5:180;          % coarser than primary (1°) to keep total runtime sane
opts.LGS_grid     = 0:0.1:2;          % coarser than primary (0.01); halves bootstrap runtime, CI to 0.1 res
opts.lme_formula  = 'dis ~ 1 + curr_RDM + (1 | subjidx)';  % random intercept only
opts.ci_pct       = [2.5, 97.5];
opts.rng_seed     = 1;
opts.verbose      = true;
opts.use_parfor   = true;             % CPU parallel — needs Parallel Computing Toolbox
opts.n_workers    = [];               % [] = use the default pool size; set explicitly if needed

%% Run bootstrap
fprintf('\n=== Running %d bootstraps (coarse grid: %d LGA × %d LGS) ===\n', ...
    opts.n_bootstraps, length(opts.LGA_grid_deg), length(opts.LGS_grid));
tic;
boot_results = bootstrap_geometry_chung(cohort_rdm.rdm, opts);
total_time = toc;
fprintf('\nTotal bootstrap time: %.0f s  (%.1f min)\n', total_time, total_time / 60);

%% Save
out_path = fullfile(this_dir, 'bootstrap_chung.mat');
fprintf('\nSaving %s ...\n', out_path);
save(out_path, 'boot_results');
fprintf('Done.\n');

%% Diagnostics
fprintf('\nGenerating diagnostic plots...\n');
show_bootstrap_chung(boot_results, results);
