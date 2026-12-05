function results = fit_geometry_chung(rdm_per_subj, opts)
% FIT_GEOMETRY_CHUNG  Parametric (LGA, LGS) sweep on a cohort 2×3 RDM stack.
%
%   results = fit_geometry_chung(rdm_per_subj, opts)
%
% Inputs:
%   rdm_per_subj  (n_subj × 6 × 6)  per-subject neural RDMs (from Stage 2 crossnobis)
%   opts (all optional):
%     .LGA_grid_deg  default 0:1:180   sweep angle in degrees
%     .LGS_grid      default 0:0.01:2  sweep scale
%     .lme_formula   default 'dis ~ 1 + curr_RDM + (1 | subjidx)'
%                    (random intercept only; can switch to the full LME as a robustness check)
%     .verbose       default true
%
% Output struct (mirrors Fan's fit_geometry_at_timepoint output):
%   .LGA_grid_deg, .LGS_grid                     sweep grid
%   .neg_logL  (nA × nS)                         -logL surface (smaller = better)
%   .beta      (nA × nS)                         fixed-effect slope at each grid pt
%   .pvalue    (nA × nS)                         slope p-value
%   .LGA_best, .LGS_best                         grid argmin coordinates
%   .neg_logL_best                               value at argmin
%   .hypothesis.aligned                          fit at LGA = 0°, best LGS
%   .hypothesis.orthogonal                       fit at LGA = 90°, best LGS
%   each .hypothesis sub-struct: .LGA .LGS .neg_logL .delta_AIC
%   .opts                                        options used
%   .n_subj

if nargin < 2, opts = struct(); end
if ~isfield(opts, 'LGA_grid_deg'), opts.LGA_grid_deg = 0:1:180; end
if ~isfield(opts, 'LGS_grid'),     opts.LGS_grid     = 0:0.01:2; end
if ~isfield(opts, 'lme_formula'),  opts.lme_formula  = 'dis ~ 1 + curr_RDM + (1 | subjidx)'; end
if ~isfield(opts, 'verbose'),      opts.verbose      = true; end

[n_subj, nC, nC2] = size(rdm_per_subj);
assert(nC == 6 && nC2 == 6, 'Expected 6×6 RDM, got %d×%d', nC, nC2);

% --- vectorize per-subject neural RDMs (matches Model_fitting_function convention) ---
dis_per_subj = cell(n_subj, 1);
for s = 1:n_subj
    sl = squeeze(rdm_per_subj(s, :, :));
    dis_per_subj{s} = reshape(sl, [], 1);   % 36-element vector per subj
end
dis    = cat(1, dis_per_subj{:});
subj_c = repelem((1:n_subj)', nC * nC);

% --- sweep ---
nA = length(opts.LGA_grid_deg);
nS = length(opts.LGS_grid);
neg_logL = nan(nA, nS);
beta     = nan(nA, nS);
pvalue   = nan(nA, nS);

if opts.verbose
    fprintf('  Sweeping %d × %d grid (%d LME fits, formula: %s)\n', ...
        nA, nS, nA * nS, opts.lme_formula);
end

for ia = 1:nA
    theta = deg2rad(opts.LGA_grid_deg(ia));
    for is = 1:nS
        scale = opts.LGS_grid(is);
        if scale == 0; continue; end                   % degenerate
        try
            [nll, b, p] = local_fit_one(theta, scale, dis, n_subj, subj_c, opts.lme_formula);
            neg_logL(ia, is) = nll;
            beta(ia, is)     = b;
            pvalue(ia, is)   = p;
        catch
            % leave NaN
        end
    end
    if opts.verbose && mod(ia, 20) == 0
        fprintf('    LGA %3d°/%3d°\n', opts.LGA_grid_deg(ia), opts.LGA_grid_deg(end));
    end
end

% --- argmin on the grid ---
[neg_logL_best, lin_idx] = min(neg_logL(:));
[ia_best, is_best] = ind2sub([nA, nS], lin_idx);

results.LGA_grid_deg = opts.LGA_grid_deg;
results.LGS_grid     = opts.LGS_grid;
results.neg_logL     = neg_logL;
results.beta         = beta;
results.pvalue       = pvalue;
results.LGA_best     = opts.LGA_grid_deg(ia_best);
results.LGS_best     = opts.LGS_grid(is_best);
results.neg_logL_best = neg_logL_best;

% --- canonical hypothesis fits (aligned vs orthogonal) ---
ia_aligned = find(opts.LGA_grid_deg == 0,  1);
ia_orthog  = find(opts.LGA_grid_deg == 90, 1);
assert(~isempty(ia_aligned) && ~isempty(ia_orthog), ...
    'LGA grid must include 0° and 90° (the two canonical hypotheses).');

[nll_aligned, is_aligned] = min(neg_logL(ia_aligned, :));
[nll_orthog,  is_orthog]  = min(neg_logL(ia_orthog,  :));

results.hypothesis.aligned    = struct( ...
    'LGA',       0, ...
    'LGS',       opts.LGS_grid(is_aligned), ...
    'neg_logL',  nll_aligned, ...
    'delta_AIC', 2 * (nll_aligned - neg_logL_best));
results.hypothesis.orthogonal = struct( ...
    'LGA',       90, ...
    'LGS',       opts.LGS_grid(is_orthog), ...
    'neg_logL',  nll_orthog, ...
    'delta_AIC', 2 * (nll_orthog - neg_logL_best));

results.opts   = opts;
results.n_subj = n_subj;

if opts.verbose
    fprintf('  Argmin: LGA = %d°, LGS = %.2f  (neg-logL = %.2f)\n', ...
        results.LGA_best, results.LGS_best, neg_logL_best);
    fprintf('  Aligned    (LGA=0°,  LGS_best=%.2f): ΔAIC = %.2f\n', ...
        results.hypothesis.aligned.LGS,    results.hypothesis.aligned.delta_AIC);
    fprintf('  Orthogonal (LGA=90°, LGS_best=%.2f): ΔAIC = %.2f\n', ...
        results.hypothesis.orthogonal.LGS, results.hypothesis.orthogonal.delta_AIC);
end


%% ----- nested helper: single LME fit at one (theta, scale) point -----
function [nll, b, p] = local_fit_one(theta, scale, dis, n_subj, subj_c, formula)
    d_h     = simulate_perceptual_semantic_RDM_2by3(scale, theta);
    d_h_x   = zscore(reshape(d_h, [], 1), 0, 1);
    d_new_x = repmat(d_h_x, n_subj, 1);

    tbl = array2table([d_new_x, dis, subj_c], ...
                      'VariableNames', {'curr_RDM', 'dis', 'subjidx'});
    fit_results = fitlme(tbl, formula);
    nll = -fit_results.ModelCriterion.LogLikelihood;
    b   = fit_results.Coefficients.Estimate(2);
    p   = fit_results.Coefficients.pValue(2);
end

end
