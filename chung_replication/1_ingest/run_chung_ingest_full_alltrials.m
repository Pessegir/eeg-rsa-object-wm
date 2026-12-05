% RUN_CHUNG_INGEST_FULL_ALLTRIALS  Full-montage ingest KEEPING incorrect trials,
% for subsequent-memory + time-resolved analyses. Same as run_chung_ingest_full
% but drop_incorrect=false, so S.accuracy distinguishes remembered vs forgotten.
% 500 Hz, raw 31ch + 13 lat pairs. Saves cohort_chung_full_alltrials.mat.
sd = fileparts(mfilename('fullpath')); root = fileparts(sd);
addpath(genpath(sd));
opts = struct('ds_factor',1,'drop_incorrect',false,'drop_rejected',true);

subs = struct([]); ok = []; failed = [];
for sn = 1:24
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
cohort_full.subs = subs; cohort_full.sub_nums = ok; cohort_full.failed_subs = failed;
cohort_full.n_subj = numel(subs);
cohort_full.raw_labels = subs(1).raw_labels; cohort_full.raw_region = subs(1).raw_region;
cohort_full.lat_labels = subs(1).lat_labels; cohort_full.lat_region = subs(1).lat_region;
cohort_full.window_centers = subs(1).window_centers; cohort_full.fs_hz = subs(1).fs_hz;
cohort_full.ingest_opts = opts; cohort_full.kept_incorrect = true;
cohort_full.timestamp = datestr(now,'yyyy-mm-dd HH:MM:SS');

% report correct/incorrect counts per condition (cohort)
nC_real=0; nI_real=0; nC_cf=0; nI_cf=0;
for i=1:numel(subs), s=subs(i); a=s.accuracy(:); c=s.condition(:);
    nC_real=nC_real+sum(a==1&c==1); nI_real=nI_real+sum(a==0&c==1);
    nC_cf=nC_cf+sum(a==1&c==2);     nI_cf=nI_cf+sum(a==0&c==2); end
fprintf('\nCohort trial-window counts: Real correct=%d incorrect=%d | CF correct=%d incorrect=%d\n', ...
    nC_real,nI_real,nC_cf,nI_cf);

outp = fullfile(root,'cohort_chung_full_alltrials.mat');
save(outp,'cohort_full','-v7.3');
fprintf('SAVED %s  (%d subj, %d failed)\n', outp, cohort_full.n_subj, numel(failed));
