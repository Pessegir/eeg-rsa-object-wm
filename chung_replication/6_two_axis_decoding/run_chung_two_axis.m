% RUN_CHUNG_TWO_AXIS  Entry script for Stage 6: two-axis decoding.
%
% Loads cohort_rdm.mat, runs joint LME with two marginal model RDMs
% (M_time and M_category), reports each β and p-value, plots diagnostics.

clearvars; close all; clc;

%% Path setup
script_dir = fileparts(mfilename('fullpath'));
this_dir   = fileparts(script_dir);
addpath(genpath(this_dir));

%% Load Stage 2 cohort RDM
rdm_path = fullfile(this_dir, 'cohort_rdm.mat');
assert(exist(rdm_path, 'file') == 2, 'Missing %s', rdm_path);
L = load(rdm_path);
if isfield(L, 'cohort_rdm')
    cohort_rdm = L.cohort_rdm;
elseif isfield(L, 'cohort_rdm_m')
    cohort_rdm = L.cohort_rdm_m;
else
    error('cohort_rdm.mat lacks a recognisable RDM struct');
end

%% Run joint two-axis decoding
fprintf('=== Stage 6: two-axis decoding ===\n');
opts = struct();
opts.lme_formula = 'dis ~ 1 + M_time + M_cat + (1 | subjidx)';
results = fit_two_axis_decoding(cohort_rdm.rdm, opts);

%% Save
out_path = fullfile(this_dir, 'two_axis_decoding_chung.mat');
fprintf('\nSaving %s ...\n', out_path);
save(out_path, 'results');
fprintf('Done.\n');

%% Diagnostics
fprintf('\nGenerating diagnostic plots...\n');
show_two_axis_decoding(results, cohort_rdm);
