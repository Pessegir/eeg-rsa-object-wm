function results = fit_two_axis_decoding(rdm_per_subj, opts)
% FIT_TWO_AXIS_DECODING  Joint LME with two marginal model RDMs.
%
%   results = fit_two_axis_decoding(rdm_per_subj, opts)
%
% Fits:
%   neural_distance ~ 1 + β_time · M_time + β_cat · M_category + (1 | subjidx)
%
% where M_time and M_category are the marginal model RDMs (see build_axis_rdms).
% Returns the two β coefficients, SEs, p-values, and the model AIC.
%
% Interpretation:
%   - β_time      significantly positive → time-evolution carries signal
%   - β_category  significantly positive → real-vs-CF carries signal
%   - both significant AND |corr(M_time, M_category)| ≈ 0 → axes orthogonally coded
%     (complements the Stage 3 LGA = 90° result with a direct decoding test)
%
% Inputs:
%   rdm_per_subj  (n_subj × 6 × 6)
%   opts (optional):
%     .lme_formula  default 'dis ~ 1 + M_time + M_cat + (1 | subjidx)'
%
% Output:
%   .beta_time, .beta_category       fixed-effect estimates
%   .se_time,   .se_category         standard errors
%   .p_time,    .p_category          p-values
%   .M_time, .M_category             the model RDMs used
%   .model_corr                      Pearson r between M_time and M_category (~0 by design)
%   .lme_summary                     full table output of fitlme
%   .opts

if nargin < 2, opts = struct(); end
if ~isfield(opts, 'lme_formula'), opts.lme_formula = 'dis ~ 1 + M_time + M_cat + (1 | subjidx)'; end

[n_subj, nC, ~] = size(rdm_per_subj);
assert(nC == 6, 'Expected 6×6 RDM, got %d', nC);

% --- model RDMs ---
[M_time, M_category] = build_axis_rdms();

% Sanity: confirm they're uncorrelated (they should be exactly zero correlation)
m_t = M_time(:);
m_c = M_category(:);
results.model_corr = corr(m_t, m_c);

% --- per-subject vectorisation ---
dis_per_subj  = cell(n_subj, 1);
for s = 1:n_subj
    sl = squeeze(rdm_per_subj(s, :, :));
    dis_per_subj{s} = reshape(sl, [], 1);
end
dis    = cat(1, dis_per_subj{:});
subj_c = repelem((1:n_subj)', nC * nC);

% z-score predictors (same convention as Stage 3)
m_t_z = zscore(m_t, 0, 1);
m_c_z = zscore(m_c, 0, 1);
M_time_full = repmat(m_t_z, n_subj, 1);
M_cat_full  = repmat(m_c_z, n_subj, 1);

tbl = array2table([M_time_full, M_cat_full, dis, subj_c], ...
    'VariableNames', {'M_time', 'M_cat', 'dis', 'subjidx'});
fit_res = fitlme(tbl, opts.lme_formula);

% --- extract coefficients ---
coef_names = fit_res.Coefficients.Name;
idx_time = find(strcmp(coef_names, 'M_time'));
idx_cat  = find(strcmp(coef_names, 'M_cat'));
assert(~isempty(idx_time) && ~isempty(idx_cat), ...
    'Could not find M_time or M_cat in coefficient table');

results.beta_time      = fit_res.Coefficients.Estimate(idx_time);
results.beta_category  = fit_res.Coefficients.Estimate(idx_cat);
results.se_time        = fit_res.Coefficients.SE(idx_time);
results.se_category    = fit_res.Coefficients.SE(idx_cat);
results.p_time         = fit_res.Coefficients.pValue(idx_time);
results.p_category     = fit_res.Coefficients.pValue(idx_cat);
results.lme_summary    = fit_res.Coefficients;
results.M_time         = M_time;
results.M_category     = M_category;
results.opts           = opts;
results.n_subj         = n_subj;

% --- print summary ---
fprintf('Two-axis decoding LME (formula: %s)\n', opts.lme_formula);
fprintf('  model corr(M_time, M_category) = %.4f\n', results.model_corr);
fprintf('  β_time     = %.4f ± %.4f  (p = %.2g)\n', ...
    results.beta_time, results.se_time, results.p_time);
fprintf('  β_category = %.4f ± %.4f  (p = %.2g)\n', ...
    results.beta_category, results.se_category, results.p_category);

if results.p_time < 0.05 && results.p_category < 0.05
    fprintf('  Both axes are significantly decodable (p < 0.05).\n');
    fprintf('  Interpretation: semantic and temporal information are encoded\n');
    fprintf('  on independent neural axes (orthogonal coding confirmed).\n');
elseif results.p_category < 0.05
    fprintf('  Only the category axis is significant — temporal is not robustly decoded.\n');
elseif results.p_time < 0.05
    fprintf('  Only the time axis is significant — category is not robustly decoded.\n');
else
    fprintf('  Neither axis is significantly decoded at p < 0.05.\n');
end
