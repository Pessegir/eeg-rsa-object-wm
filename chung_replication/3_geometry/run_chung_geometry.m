% RUN_CHUNG_GEOMETRY  Entry script for Stage 3: parametric (LGA, LGS) sweep.
%
% Loads cohort_rdm.mat from Stage 2, runs the sweep over LGA × LGS,
% computes ΔAIC for aligned vs orthogonal hypotheses, saves results,
% shows diagnostic plots.

clearvars; close all; clc;

%% Path setup
script_dir = fileparts(mfilename('fullpath'));     % .../chung_replication/3_geometry
this_dir   = fileparts(script_dir);                % .../chung_replication
addpath(genpath(this_dir));

%% Load Stage 2 output
rdm_path = fullfile(this_dir, 'cohort_rdm.mat');
assert(exist(rdm_path, 'file') == 2, ...
    'Missing %s — run Stage 2 (run_chung_rdm) first.', rdm_path);
fprintf('Loading %s ...\n', rdm_path);
L = load(rdm_path);
% The file may contain cohort_rdm (Mahalanobis default) or cohort_rdm_m + _e
if isfield(L, 'cohort_rdm')
    cohort_rdm = L.cohort_rdm;
elseif isfield(L, 'cohort_rdm_m')
    cohort_rdm = L.cohort_rdm_m;
    fprintf('Using crossnobis-Mahalanobis RDM (cohort_rdm_m).\n');
else
    error('cohort_rdm.mat does not contain a recognisable RDM struct.');
end

fprintf('Cohort: %d subjects, %d×%d RDM\n', ...
    cohort_rdm.sub_nums(end), size(cohort_rdm.rdm, 2), size(cohort_rdm.rdm, 3));

%% Sweep options
opts = struct();
opts.LGA_grid_deg = 0:1:180;            % 181 points
opts.LGS_grid     = 0:0.01:2;           % 201 points  → 36,381 LME fits
opts.lme_formula  = 'dis ~ 1 + curr_RDM + (1 | subjidx)';  % random intercept only
opts.verbose      = true;

%% Fit
fprintf('\n=== Running (LGA, LGS) sweep ===\n');
tic;
results = fit_geometry_chung(cohort_rdm.rdm, opts);
toc;

%% Save
out_path = fullfile(this_dir, 'geometry_fit_chung.mat');
fprintf('\nSaving %s ...\n', out_path);
save(out_path, 'results');
fprintf('Done.\n');

%% Diagnostics
fprintf('\nGenerating diagnostic plots...\n');
show_geometry_fit(results, cohort_rdm);
