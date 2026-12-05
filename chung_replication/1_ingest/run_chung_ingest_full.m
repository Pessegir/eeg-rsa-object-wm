% RUN_CHUNG_INGEST_FULL  Full-montage cohort ingest for Stage 5'.
% Loads all 24 subjects retaining cue-aligned raw (31 ch) + all 13 lateralized
% pairs at 100 Hz, saves cohort_chung_full.mat.
sd = fileparts(mfilename('fullpath')); root = fileparts(sd);
addpath(genpath(sd));
subs_to_run = 1:24;
opts = struct('ds_factor',1);   % 500 Hz full res — 100 Hz washed out the category effect
                                % (controlled test: same 4 PO pairs M_cat p=2e-60 @500Hz -> p=0.063 @100Hz)

subs = struct([]); ok = []; failed = [];
for i = 1:numel(subs_to_run)
    sn = subs_to_run(i);
    try
        S = load_subject_eeg_full(sn, opts);
        if isempty(subs), subs = S; else, subs(end+1) = S; end %#ok<AGROW>
        ok(end+1) = sn; %#ok<AGROW>
    catch ME
        fprintf('  !! subject %d FAILED: %s\n', sn, ME.message);
        failed(end+1) = sn; %#ok<AGROW>
    end
end

cohort_full = struct();
cohort_full.subs = subs;
cohort_full.sub_nums = ok;
cohort_full.failed_subs = failed;
cohort_full.n_subj = numel(subs);
cohort_full.raw_labels = subs(1).raw_labels;
cohort_full.raw_region = subs(1).raw_region;
cohort_full.lat_labels = subs(1).lat_labels;
cohort_full.lat_region = subs(1).lat_region;
cohort_full.window_centers = subs(1).window_centers;
cohort_full.fs_hz = subs(1).fs_hz;
cohort_full.ingest_opts = opts;
cohort_full.timestamp = datestr(now,'yyyy-mm-dd HH:MM:SS');

outp = fullfile(root,'cohort_chung_full.mat');
save(outp, 'cohort_full', '-v7.3');
fprintf('\nSAVED %s  (%d subjects, %d failed)\n', outp, cohort_full.n_subj, numel(failed));
