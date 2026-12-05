function S = load_subject_eeg_full(sub_num, opts)
% LOAD_SUBJECT_EEG_FULL  Full-montage ingest for Stage 5' (raw + all 13 pairs).
% Mirrors load_subject_eeg but retains cue-aligned raw channels AND all 13
% lateralized pairs, optionally time-downsampled. Same trial-keep logic
% (bepoch rejection mapping, drop incorrect/rejected).
%
%   S = load_subject_eeg_full(sub_num, opts)
% opts: .window_edges (default [400 800;800 1200;1200 1600]),
%       .drop_incorrect (true), .drop_rejected (true),
%       .ds_factor (default 5 => 500->100 Hz), .data_root

if nargin < 2, opts = struct(); end
if ~isfield(opts,'window_edges'),   opts.window_edges   = [400 800;800 1200;1200 1600]; end
if ~isfield(opts,'drop_incorrect'), opts.drop_incorrect = true; end
if ~isfield(opts,'drop_rejected'),  opts.drop_rejected  = true; end
if ~isfield(opts,'ds_factor'),      opts.ds_factor      = 5; end
if ~isfield(opts,'data_root')
    sd = fileparts(mfilename('fullpath')); pr = fileparts(fileparts(sd));
    opts.data_root = fullfile(pr,'osfstorage-archive','Exp 3');
end

eeg_path = fullfile(opts.data_root,'EEGfiltdata',sprintf('subject_%d_EEGfilt.mat',sub_num));
beh_path = fullfile(opts.data_root,'Behavioral Data',sprintf('Object_CDA%d.mat',sub_num));
assert(exist(eeg_path,'file')==2,'EEG not found: %s',eeg_path);
assert(exist(beh_path,'file')==2,'Beh not found: %s',beh_path);
fprintf('Loading subject %d (full montage)\n', sub_num);

E = load(eeg_path); EEG = E.EEG;
B = load(beh_path); beh = B.data;
n_raw = double(EEG.trials); times = double(EEG.times);

[condition_raw, hemifield_raw] = parse_event_codes(EEG);
orig = map_surviving_to_original(EEG);
assert(numel(orig)==n_raw,'orig map mismatch');
acc_raw = beh.accuracy(:); acc_raw = acc_raw(orig);

if isfield(EEG,'reject') && isfield(EEG.reject,'rejglobal') && ~isempty(EEG.reject.rejglobal)
    rej = logical(EEG.reject.rejglobal(:));
else, rej = false(n_raw,1); end

keep = true(n_raw,1);
if opts.drop_rejected,  keep = keep & ~rej; end
if opts.drop_incorrect, keep = keep & acc_raw==1; end
fprintf('  raw=%d rej=%d incorrect=%d kept=%d\n', n_raw, sum(rej), sum(acc_raw==0), sum(keep));

% full-montage raw + lateralized
M = compute_all_pairs_and_raw(EEG.data, hemifield_raw);
raw = M.raw(:,:,keep); lat = M.lat(:,:,keep);
condition = condition_raw(keep); hemifield = hemifield_raw(keep); accuracy = acc_raw(keep);
% per-kept-trial original behavioral index + RT (for behavioural joins, e.g. regression-DDM)
rt_raw = beh.RT(:); rt_kept = rt_raw(orig); rt_kept = rt_kept(keep);
orig_kept = orig(keep);

% time downsample (data already 30 Hz low-passed; plain decimation is fine)
ds = opts.ds_factor;
ti = 1:ds:numel(times); times_ds = times(ti);
raw = raw(:,ti,:); lat = lat(:,ti,:);

% per-(trial,window) features for both montages
[rawF, wc] = extract_window_features(raw, times_ds, opts.window_edges);  % (nfeat x ntr x nwin)
[latF, ~ ] = extract_window_features(lat, times_ds, opts.window_edges);

nwin = size(opts.window_edges,1); nkeep = size(raw,3); ntw = nkeep*nwin;
flat = @(F) reshape(F, size(F,1), ntw);
S.raw_features = flat(rawF);
S.lat_features = flat(latF);

trial_tw  = repmat((1:nkeep)', nwin, 1);
window_tw = reshape(repmat(1:nwin, nkeep, 1), ntw, 1);
S.trial_idx = trial_tw; S.window_idx = window_tw;
S.condition = condition(trial_tw); S.hemifield = hemifield(trial_tw); S.accuracy = accuracy(trial_tw);
S.rt = rt_kept(trial_tw); S.orig_idx = orig_kept(trial_tw);
S.cell_label = (S.condition-1)*nwin + S.window_idx;
S.cell_labels_text = {'Real-Enc','Real-D1','Real-D2','CF-Enc','CF-D1','CF-D2'};

S.sub_num = sub_num; S.window_centers = wc; S.window_edges = opts.window_edges;
S.raw_labels = M.raw_labels; S.raw_region = M.raw_region;
S.lat_labels = M.lat_labels; S.lat_region = M.lat_region;
S.n_raw_features = size(S.raw_features,1); S.n_lat_features = size(S.lat_features,1);
S.n_samples_per_window = S.n_lat_features/numel(M.lat_labels);
S.fs_hz = 1000/median(diff(times_ds));
S.n_trials_raw = n_raw; S.n_trials_kept = nkeep;
S.source_files = struct('eeg',eeg_path,'beh',beh_path);
fprintf('  out: raw %d feat, lat %d feat, %d (trial,win) examples, fs=%.0f Hz\n', ...
    S.n_raw_features, S.n_lat_features, ntw, S.fs_hz);
end
