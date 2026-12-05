function cohort = ingest_cohort(sub_nums, opts)
% INGEST_COHORT  Build a cohort struct over multiple Exp 3 subjects.
%
%   cohort = ingest_cohort(sub_nums, opts)
%
% Inputs:
%   sub_nums  vector of subject numbers (e.g., 1:24)
%   opts      struct of options forwarded to load_subject_eeg (see that file)
%
% Output struct cohort:
%   .subs(i)             struct per subject, the output of load_subject_eeg
%   .sub_nums            (n_subj × 1) subject numbers in order
%   .n_subj              scalar
%   .common_pair_labels  {1 × 4}
%   .common_window_edges (3 × 2)
%   .common_window_centers (3 × 1)
%   .common_cell_labels_text {1 × 6}
%   .ingest_opts         struct that was used
%   .timestamp           datestr of when ingest completed

if nargin < 2, opts = struct(); end
if nargin < 1, error('sub_nums is required (e.g. 1:24)'); end

n_subj = length(sub_nums);
fprintf('=== Ingesting cohort of %d subjects ===\n', n_subj);

subs = cell(n_subj, 1);
for i = 1:n_subj
    s = sub_nums(i);
    fprintf('\n--- Subject %d (%d / %d) ---\n', s, i, n_subj);
    try
        subs{i} = load_subject_eeg(s, opts);
    catch ME
        warning('Subject %d FAILED: %s', s, ME.message);
        subs{i} = struct('sub_num', s, 'load_error', ME.message);
    end
end

% Stitch into a struct array (only successful ones)
ok_mask  = cellfun(@(x) isfield(x, 'features'), subs);
sub_arr  = [subs{ok_mask}];

cohort.subs                    = sub_arr;
cohort.sub_nums                = sub_nums(ok_mask);
cohort.failed_subs             = sub_nums(~ok_mask);
cohort.n_subj                  = sum(ok_mask);
cohort.common_pair_labels      = sub_arr(1).pair_labels;
cohort.common_window_edges     = sub_arr(1).window_edges;
cohort.common_window_centers   = sub_arr(1).window_centers;
cohort.common_cell_labels_text = sub_arr(1).cell_labels_text;
cohort.ingest_opts             = opts;
cohort.timestamp               = datestr(now, 'yyyy-mm-dd HH:MM:SS');

fprintf('\n=== Cohort summary ===\n');
fprintf('  Subjects loaded: %d / %d\n', cohort.n_subj, n_subj);
if ~isempty(cohort.failed_subs)
    fprintf('  Failures: %s\n', mat2str(cohort.failed_subs));
end
fprintf('  Pair labels: %s\n', strjoin(cohort.common_pair_labels, ', '));
fprintf('  Windows (ms): %s\n', mat2str(cohort.common_window_edges));
fprintf('  Cells: %s\n', strjoin(cohort.common_cell_labels_text, ', '));
