% Smoke test: confirm the parfor path in bootstrap_geometry_chung executes
% (de-risks the parfor + nested-function combo) and times one iteration.
this_dir = fileparts(pwd);   % run from 4_bootstrap
addpath(genpath(this_dir));

L = load(fullfile(this_dir, 'cohort_rdm.mat'));
if isfield(L, 'cohort_rdm'), cohort_rdm = L.cohort_rdm;
elseif isfield(L, 'cohort_rdm_m'), cohort_rdm = L.cohort_rdm_m;
else, error('no rdm'); end

opts = struct();
opts.n_bootstraps = 8;            % tiny — just exercise the parfor path
opts.LGA_grid_deg = 0:5:180;
opts.LGS_grid     = 0:0.05:2;
opts.use_parfor   = true;
opts.verbose      = true;
opts.rng_seed     = 1;

fprintf('=== SMOKE TEST: 8-iter parfor path ===\n');
t = tic;
br = bootstrap_geometry_chung(cohort_rdm.rdm, opts);
el = toc(t);
fprintf('\nSMOKE OK: %d/%d valid, wall %.1f s, ~%.1f s/iter (incl pool startup)\n', ...
    br.n_valid, opts.n_bootstraps, el, el / opts.n_bootstraps);
fprintf('LGA_CI = [%.1f, %.1f], LGS_CI = [%.2f, %.2f]\n', ...
    br.LGA_CI(1), br.LGA_CI(2), br.LGS_CI(1), br.LGS_CI(2));
