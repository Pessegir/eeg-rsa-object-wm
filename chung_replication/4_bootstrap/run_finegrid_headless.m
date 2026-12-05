% Fine-grid bootstrap re-run (headless): resolves the sub-5deg LGA uncertainty
% the coarse 5deg grid could not. Hybrid LGA grid = coarse spine + 1deg band
% around the well bottom. Includes 0deg and 90deg (required by fit_geometry_chung).
% Saves to a NEW file so the original bootstrap_chung.mat is preserved.
this_dir = fileparts(pwd);   % run from 4_bootstrap
addpath(genpath(this_dir));

L = load(fullfile(this_dir, 'cohort_rdm.mat'));
if isfield(L, 'cohort_rdm'), cohort_rdm = L.cohort_rdm;
elseif isfield(L, 'cohort_rdm_m'), cohort_rdm = L.cohort_rdm_m;
else, error('no rdm'); end

opts = struct();
opts.n_bootstraps = 1000;
opts.LGA_grid_deg = unique([0:10:180, 80:1:100]);   % 37 pts, has 0 & 90, 1deg in [80,100]
opts.LGS_grid     = 0:0.1:2;
opts.lme_formula  = 'dis ~ 1 + curr_RDM + (1 | subjidx)';
opts.ci_pct       = [2.5, 97.5];
opts.rng_seed     = 1;
opts.verbose      = true;
opts.use_parfor   = true;

fprintf('=== FINE-GRID bootstrap: %d iters, %d LGA x %d LGS ===\n', ...
    opts.n_bootstraps, numel(opts.LGA_grid_deg), numel(opts.LGS_grid));
t = tic;
boot_results = bootstrap_geometry_chung(cohort_rdm.rdm, opts);
fprintf('\nTotal time: %.0f s (%.1f min)\n', toc(t), toc(t)/60);

save(fullfile(this_dir, 'bootstrap_chung_finegrid.mat'), 'boot_results');
fprintf('SAVED bootstrap_chung_finegrid.mat\n');

% Report distribution of LGA argmin (now resolvable at 1deg)
[uL,~,iL] = unique(boot_results.LGA_argmin);
fprintf('\nLGA argmin distribution:\n');
cnts = accumarray(iL,1);
for k=1:numel(uL), fprintf('  LGA %3d deg : %4d\n', uL(k), cnts(k)); end
fprintf('\nLGA 95%% CI = [%.1f, %.1f], median %.1f\n', ...
    boot_results.LGA_CI(1), boot_results.LGA_CI(2), boot_results.LGA_median);
fprintf('LGS 95%% CI = [%.2f, %.2f]\n', boot_results.LGS_CI(1), boot_results.LGS_CI(2));
fprintf('aligned dAIC 95%% CI = [%.1f, %.1f]\n', ...
    prctile(boot_results.delta_AIC_aligned,2.5), prctile(boot_results.delta_AIC_aligned,97.5));
