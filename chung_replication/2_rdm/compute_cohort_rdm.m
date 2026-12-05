function cohort_rdm = compute_cohort_rdm(cohort, opts)
% COMPUTE_COHORT_RDM  Build a per-subject Mahalanobis RDM stack.
%
%   cohort_rdm = compute_cohort_rdm(cohort, opts)
%
% Inputs:
%   cohort  struct from ingest_cohort, with .subs(i) per subject
%   opts    forwarded to compute_chung_rdm_subject (see that file)
%
% Output struct cohort_rdm:
%   .rdm           (n_subj × n_cells × n_cells)  per-subject RDMs
%   .mean_rdm      (n_cells × n_cells)           cohort mean
%   .sub_nums      (n_subj × 1)
%   .cell_labels   {1 × n_cells}
%   .rdm_opts      the opts struct used
%   .timestamp     datestr

if nargin < 2, opts = struct(); end

n_subj  = cohort.n_subj;
n_cells = length(cohort.common_cell_labels_text);
rdm_all = nan(n_subj, n_cells, n_cells);

fprintf('=== Computing Mahalanobis RDM for %d subjects ===\n', n_subj);

for i = 1:n_subj
    fprintf('Subject %d (%d / %d)\n', cohort.subs(i).sub_num, i, n_subj);
    rdm = compute_chung_rdm_subject(cohort.subs(i), opts);
    rdm_all(i, :, :) = rdm;
end

cohort_rdm.rdm         = rdm_all;
cohort_rdm.mean_rdm    = squeeze(mean(rdm_all, 1, 'omitnan'));
cohort_rdm.sub_nums    = cohort.sub_nums;
cohort_rdm.cell_labels = cohort.common_cell_labels_text;
cohort_rdm.rdm_opts    = opts;
cohort_rdm.timestamp   = datestr(now, 'yyyy-mm-dd HH:MM:SS');

fprintf('\nCohort-mean RDM range: %.3f to %.3f\n', ...
    min(cohort_rdm.mean_rdm(:)), max(cohort_rdm.mean_rdm(:)));
