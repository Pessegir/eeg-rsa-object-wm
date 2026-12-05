function results = bootstrap_geometry_chung(rdm_per_subj, opts)
% BOOTSTRAP_GEOMETRY_CHUNG  Subject-level bootstrap CI on (LGA*, LGS*).
%
%   results = bootstrap_geometry_chung(rdm_per_subj, opts)
%
% Each bootstrap iteration:
%   1. Resample subjects WITH replacement (n_subj draws from 1..n_subj).
%   2. Build a resampled cohort RDM stack.
%   3. Run fit_geometry_chung on it (coarser grid by default to keep runtime sane).
%   4. Record the argmin (LGA*, LGS*) and the per-hypothesis ΔAIC values.
%
% The distribution of argmins across resamples gives the bootstrap CI.
%
% Inputs:
%   rdm_per_subj  (n_subj × 6 × 6) per-subject RDMs (e.g., cohort_rdm.rdm)
%   opts (all optional):
%     .n_bootstraps  default 1000      (Fan paper uses 5000; 1000 is enough for tight CIs)
%     .LGA_grid_deg  default 0:5:180   (coarser than primary 1° to keep runtime down)
%     .LGS_grid      default 0:0.05:2  (coarser than primary 0.01)
%     .lme_formula   default '(1 | subjidx)' simple LME (random intercept only)
%     .ci_pct        default [2.5, 97.5]
%     .rng_seed      default 1         reproducibility
%     .verbose       default true
%     .use_parfor    default true      use parallel pool if Parallel Toolbox is
%                                      available. Falls back to serial otherwise.
%     .n_workers     default []        number of parallel workers; [] uses default.
%
% Output struct:
%   .LGA_argmin       (n_bootstraps × 1)  best LGA per resample
%   .LGS_argmin       (n_bootstraps × 1)  best LGS per resample
%   .nll_best         (n_bootstraps × 1)  -logL at argmin per resample
%   .delta_AIC_aligned    (n_bootstraps × 1)  ΔAIC for LGA=0° hypothesis
%   .delta_AIC_orthog     (n_bootstraps × 1)  ΔAIC for LGA=90° hypothesis
%   .n_valid          number of successful resamples
%   .LGA_CI, .LGS_CI  [lower upper] percentile-CIs
%   .LGA_median, .LGS_median, .LGA_mean, .LGS_mean
%   .opts             echo of options used
%   .timestamp

if nargin < 2, opts = struct(); end
if ~isfield(opts, 'n_bootstraps'), opts.n_bootstraps = 1000;          end
if ~isfield(opts, 'LGA_grid_deg'), opts.LGA_grid_deg = 0:5:180;       end
if ~isfield(opts, 'LGS_grid'),     opts.LGS_grid     = 0:0.05:2;      end
if ~isfield(opts, 'lme_formula'),  opts.lme_formula  = 'dis ~ 1 + curr_RDM + (1 | subjidx)'; end
if ~isfield(opts, 'ci_pct'),       opts.ci_pct       = [2.5, 97.5];   end
if ~isfield(opts, 'rng_seed'),     opts.rng_seed     = 1;             end
if ~isfield(opts, 'verbose'),      opts.verbose      = true;          end
if ~isfield(opts, 'use_parfor'),   opts.use_parfor   = true;          end
if ~isfield(opts, 'n_workers'),    opts.n_workers    = [];            end

rng(opts.rng_seed);

n_subj = size(rdm_per_subj, 1);

% Pre-generate bootstrap indices so RNG is independent of execution order.
% This is what makes the bootstrap reproducible under parfor.
boot_indices = arrayfun(@(b) randi(n_subj, n_subj, 1), 1:opts.n_bootstraps, ...
    'UniformOutput', false);

LGA_arr     = nan(opts.n_bootstraps, 1);
LGS_arr     = nan(opts.n_bootstraps, 1);
nll_arr     = nan(opts.n_bootstraps, 1);
daic_align  = nan(opts.n_bootstraps, 1);
daic_orthog = nan(opts.n_bootstraps, 1);

sw_opts = struct( ...
    'LGA_grid_deg', opts.LGA_grid_deg, ...
    'LGS_grid',     opts.LGS_grid, ...
    'lme_formula',  opts.lme_formula, ...
    'verbose',      false);

% --- Decide whether to use parfor ---
have_parfor_toolbox = license('test', 'Distrib_Computing_Toolbox');
use_parfor = opts.use_parfor && have_parfor_toolbox;

if use_parfor
    pool = gcp('nocreate');
    if isempty(pool)
        if isempty(opts.n_workers)
            pool = parpool('local');
        else
            pool = parpool('local', opts.n_workers);
        end
    end
    if opts.verbose
        fprintf('  Using parallel pool with %d workers\n', pool.NumWorkers);
    end
else
    if opts.verbose
        if opts.use_parfor && ~have_parfor_toolbox
            fprintf('  Parallel Computing Toolbox not licensed; running serially\n');
        else
            fprintf('  Running serially (opts.use_parfor = false)\n');
        end
    end
end

tstart = tic;

if use_parfor
    % Set up a DataQueue so workers can report progress to the client.
    progress_q = parallel.pool.DataQueue;
    n_total    = opts.n_bootstraps;
    n_done     = 0;
    afterEach(progress_q, @(payload) report_progress(payload));

    parfor b = 1:opts.n_bootstraps
        boot_idx  = boot_indices{b};
        rdms_boot = rdm_per_subj(boot_idx, :, :);
        try
            sw = fit_geometry_chung(rdms_boot, sw_opts);
            LGA_arr(b)     = sw.LGA_best;
            LGS_arr(b)     = sw.LGS_best;
            nll_arr(b)     = sw.neg_logL_best;
            daic_align(b)  = sw.hypothesis.aligned.delta_AIC;
            daic_orthog(b) = sw.hypothesis.orthogonal.delta_AIC;
            send(progress_q, struct('ok', true, 'b', b));
        catch ME
            send(progress_q, struct('ok', false, 'b', b, 'msg', ME.message));
        end
    end
else
    for b = 1:opts.n_bootstraps
        boot_idx  = boot_indices{b};
        rdms_boot = rdm_per_subj(boot_idx, :, :);
        try
            sw = fit_geometry_chung(rdms_boot, sw_opts);
            LGA_arr(b)     = sw.LGA_best;
            LGS_arr(b)     = sw.LGS_best;
            nll_arr(b)     = sw.neg_logL_best;
            daic_align(b)  = sw.hypothesis.aligned.delta_AIC;
            daic_orthog(b) = sw.hypothesis.orthogonal.delta_AIC;
        catch ME
            if opts.verbose
                fprintf('  boot %d failed: %s\n', b, ME.message);
            end
        end
        if opts.verbose && (mod(b, 20) == 0 || b == opts.n_bootstraps)
            elapsed = toc(tstart);
            rate    = b / elapsed;
            eta     = (opts.n_bootstraps - b) / rate;
            fprintf('  boot %4d / %4d   elapsed %.0f s   eta %.0f s   (mean LGA so far %.1f°, LGS %.2f)\n', ...
                b, opts.n_bootstraps, elapsed, eta, ...
                mean(LGA_arr(1:b), 'omitnan'), mean(LGS_arr(1:b), 'omitnan'));
        end
    end
end

    function report_progress(payload)
        n_done = n_done + 1;
        if ~payload.ok && opts.verbose
            fprintf('  boot %d failed: %s\n', payload.b, payload.msg);
        end
        if opts.verbose && (mod(n_done, 20) == 0 || n_done == n_total)
            elapsed = toc(tstart);
            rate    = n_done / elapsed;
            eta     = (n_total - n_done) / rate;
            fprintf('  done %4d / %4d   elapsed %.0f s   eta %.0f s\n', ...
                n_done, n_total, elapsed, eta);
        end
    end

valid = ~isnan(LGA_arr);

results.LGA_argmin        = LGA_arr;
results.LGS_argmin        = LGS_arr;
results.nll_best          = nll_arr;
results.delta_AIC_aligned = daic_align;
results.delta_AIC_orthog  = daic_orthog;
results.n_valid           = sum(valid);
results.LGA_CI            = prctile(LGA_arr(valid), opts.ci_pct);
results.LGS_CI            = prctile(LGS_arr(valid), opts.ci_pct);
results.LGA_median        = median(LGA_arr(valid));
results.LGS_median        = median(LGS_arr(valid));
results.LGA_mean          = mean(LGA_arr(valid));
results.LGS_mean          = mean(LGS_arr(valid));
results.opts              = opts;
results.timestamp         = datestr(now, 'yyyy-mm-dd HH:MM:SS');

if opts.verbose
    fprintf('\n=== Bootstrap summary (n_valid = %d / %d) ===\n', ...
        results.n_valid, opts.n_bootstraps);
    fprintf('  LGA: median %.1f°,  mean %.1f°,  %g%% CI = [%.1f°, %.1f°]\n', ...
        results.LGA_median, results.LGA_mean, ...
        opts.ci_pct(2) - opts.ci_pct(1), ...
        results.LGA_CI(1), results.LGA_CI(2));
    fprintf('  LGS: median %.2f,  mean %.2f,  %g%% CI = [%.2f, %.2f]\n', ...
        results.LGS_median, results.LGS_mean, ...
        opts.ci_pct(2) - opts.ci_pct(1), ...
        results.LGS_CI(1), results.LGS_CI(2));
end

end  % closes function bootstrap_geometry_chung
