% RUN_CHUNG_INGEST  Top-level entry script for Stage 1 ingest.
%
% Loads all 24 Exp 3 subjects via load_subject_eeg, saves a single
% cohort_chung.mat at the chung_replication/ root, and produces the Stage-1
% diagnostic plots.
%
% Run from MATLAB with the chung_replication/ folder anywhere on the path —
% this script adds the rest itself.

clearvars; close all; clc;

%% Path setup
script_dir = fileparts(mfilename('fullpath'));     % .../chung_replication/1_ingest
this_dir   = fileparts(script_dir);                % .../chung_replication
addpath(genpath(this_dir));

%% Subjects to ingest
sub_nums = 1:24;

%% Options
opts = struct();
opts.window_edges   = [400 800; 800 1200; 1200 1600];   % ms
opts.drop_incorrect = true;
opts.drop_rejected  = true;

%% Ingest cohort
cohort = ingest_cohort(sub_nums, opts);

%% Save
out_path = fullfile(this_dir, 'cohort_chung.mat');
fprintf('\nSaving %s ...\n', out_path);
save(out_path, 'cohort', '-v7.3');
fprintf('Done.\n');

%% Diagnostics
fprintf('\nGenerating diagnostic plots...\n');
show_ingest(cohort);
