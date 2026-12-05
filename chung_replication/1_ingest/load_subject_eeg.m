function S = load_subject_eeg(sub_num, opts)
% LOAD_SUBJECT_EEG  Ingest one subject's Exp 3 EEG into a 6-cell-ready struct.
%
%   S = load_subject_eeg(sub_num)
%   S = load_subject_eeg(sub_num, opts)
%
% Inputs:
%   sub_num  scalar 1..24                    subject number
%   opts     struct with optional fields:
%       .window_edges   (3×2)   [begin_ms end_ms] per window
%                               default: [400 800; 800 1200; 1200 1600]
%       .drop_incorrect logical default true   drop trials with accuracy==0
%       .drop_rejected  logical default true   drop trials flagged by EEG.reject.rejglobal
%       .data_root      char    default infers from script location
%
% Output struct S:
%   .sub_num                 scalar
%   .features                (n_features × n_trial_window × 1) flattened so that
%                            each column is one (trial, time-window) example
%   .cell_label              (n_trial_window × 1)  cell index 1..6
%   .cell_labels_text        {1 × 6} cell of names: 'Real-Enc', 'Real-D1', ...
%   .condition               (n_trial_window × 1)  1=Real, 2=CF
%   .window_idx              (n_trial_window × 1)  1=Enc, 2=ED, 3=LD
%   .trial_idx               (n_trial_window × 1)  source trial index 1..n_trials_kept
%   .hemifield               (n_trial_window × 1)  1=Left, 2=Right
%   .accuracy                (n_trial_window × 1)  1=correct, 0=incorrect (pre-drop)
%   .window_centers          (3 × 1)               ms
%   .window_edges            (3 × 2)               ms
%   .pair_labels             {1 × 4}               'P7/8', 'PO3/4', 'PO7/8', 'O1/2'
%   .n_features              scalar                4 pairs × n_samples_per_window
%   .n_samples_per_window    scalar
%   .n_trials_raw            scalar                480 (or fewer if subject excluded by author)
%   .n_trials_kept           scalar                after dropping incorrect/rejected
%   .source_files            struct                paths to EEGfilt and Object_CDA files

if nargin < 2, opts = struct(); end
if ~isfield(opts, 'window_edges'),   opts.window_edges   = [400 800; 800 1200; 1200 1600]; end
if ~isfield(opts, 'drop_incorrect'), opts.drop_incorrect = true; end
if ~isfield(opts, 'drop_rejected'),  opts.drop_rejected  = true; end

if ~isfield(opts, 'data_root')
    script_dir = fileparts(mfilename('fullpath'));     % .../chung_replication/1_ingest
    proj_root  = fileparts(fileparts(script_dir));     % .../chung_tim_brady_2026
    opts.data_root = fullfile(proj_root, 'osfstorage-archive', 'Exp 3');
end

eeg_path  = fullfile(opts.data_root, 'EEGfiltdata', sprintf('subject_%d_EEGfilt.mat', sub_num));
beh_path  = fullfile(opts.data_root, 'Behavioral Data', sprintf('Object_CDA%d.mat',     sub_num));

fprintf('Loading subject %d:\n  EEG:  %s\n  Beh:  %s\n', sub_num, eeg_path, beh_path);
assert(exist(eeg_path, 'file') == 2, 'EEG file not found: %s', eeg_path);
assert(exist(beh_path, 'file') == 2, 'Behavioural file not found: %s', beh_path);

eeg_struct = load(eeg_path);
EEG = eeg_struct.EEG;
beh_struct = load(beh_path);
beh = beh_struct.data;

n_trials_raw = double(EEG.trials);
times        = double(EEG.times);

% Trial-level metadata from event codes
[condition_raw, hemifield_raw] = parse_event_codes(EEG);

% Map surviving epochs to original trial indices. For subjects with no
% rejection this is just 1:480; for hand-rejected subjects the EEGfilt file
% has fewer trials, and we need to know which original ones survived so we
% can pull the matching accuracy values from the behavioural log.
orig_trial_idx = map_surviving_to_original(EEG);
assert(length(orig_trial_idx) == n_trials_raw, ...
    'orig_trial_idx length %d != n_trials_raw %d', ...
    length(orig_trial_idx), n_trials_raw);

beh_accuracy = beh.accuracy(:);
n_beh = length(beh_accuracy);
assert(max(orig_trial_idx) <= n_beh, ...
    'Maximum mapped original trial idx %d exceeds beh.accuracy length %d', ...
    max(orig_trial_idx), n_beh);

accuracy_raw = beh_accuracy(orig_trial_idx);

if n_trials_raw < n_beh
    fprintf('  (subject had %d trials hand-rejected pre-release; mapped %d surviving to original)\n', ...
        n_beh - n_trials_raw, n_trials_raw);
end

% Rejection flags (1 = rejected by author's pipeline)
if isfield(EEG, 'reject') && isfield(EEG.reject, 'rejglobal') && ~isempty(EEG.reject.rejglobal)
    rejected_raw = logical(EEG.reject.rejglobal(:));
else
    rejected_raw = false(n_trials_raw, 1);
end

% Build keep mask
keep_mask = true(n_trials_raw, 1);
if opts.drop_rejected
    keep_mask = keep_mask & ~rejected_raw;
end
if opts.drop_incorrect
    keep_mask = keep_mask & accuracy_raw == 1;
end
n_trials_kept = sum(keep_mask);
fprintf('  Trials raw=%d  rejected=%d  incorrect=%d  kept=%d\n', ...
    n_trials_raw, sum(rejected_raw), sum(accuracy_raw == 0), n_trials_kept);

% Lateralize: contra-minus-ipsi at PO3/4, PO7/8, P7/8, O1/2
[lat_data_raw, pair_labels] = compute_contra_ipsi(EEG.data, hemifield_raw);

% Slice to kept trials only
lat_data  = lat_data_raw(:, :, keep_mask);
condition = condition_raw(keep_mask);
hemifield = hemifield_raw(keep_mask);
accuracy  = accuracy_raw(keep_mask);

% Extract per-(trial, window) feature vectors
[features_3d, window_centers] = extract_window_features( ...
    lat_data, times, opts.window_edges);
% features_3d: (n_features × n_trials_kept × n_windows)

n_features        = size(features_3d, 1);
n_windows         = size(opts.window_edges, 1);
n_samples_per_win = n_features / length(pair_labels);

% Flatten to (n_features × n_trial_window)
n_tw = n_trials_kept * n_windows;
S.features  = reshape(permute(features_3d, [1 2 3]), n_features, n_tw);

% Per (trial, window) labels — generated so they align with the flatten above.
%   permute does nothing here (we kept order [feat, trial, win]); the reshape
%   then walks trials within window, then window. So order is:
%   (trial=1, win=1), (trial=2, win=1), ..., (trial=N, win=1),
%   (trial=1, win=2), ..., (trial=N, win=W)
trial_idx_tw = repmat((1:n_trials_kept)', n_windows, 1);
window_idx_tw = reshape(repmat(1:n_windows, n_trials_kept, 1), n_tw, 1);

S.trial_idx  = trial_idx_tw;
S.window_idx = window_idx_tw;
S.condition  = condition(trial_idx_tw);
S.hemifield  = hemifield(trial_idx_tw);
S.accuracy   = accuracy(trial_idx_tw);

% Cell label: cell = (condition - 1) * n_windows + window_idx
S.cell_label = (S.condition - 1) * n_windows + S.window_idx;
S.cell_labels_text = {'Real-Enc', 'Real-D1', 'Real-D2', 'CF-Enc', 'CF-D1', 'CF-D2'};

S.sub_num               = sub_num;
S.window_centers        = window_centers;
S.window_edges          = opts.window_edges;
S.pair_labels           = pair_labels;
S.n_features            = n_features;
S.n_samples_per_window  = n_samples_per_win;
S.n_trials_raw          = n_trials_raw;
S.n_trials_kept         = n_trials_kept;
S.source_files          = struct('eeg', eeg_path, 'beh', beh_path);

fprintf('  Output: %d features × %d (trial, window) examples, %d cells\n', ...
    n_features, n_tw, length(unique(S.cell_label)));
