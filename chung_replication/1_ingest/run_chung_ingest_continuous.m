% Continuous-epoch cohort ingest (-200..1600 ms, 250 Hz, cue-aligned raw 31ch)
% for full time-resolved decoding. Saves cohort_chung_continuous.mat.
sd=fileparts(mfilename('fullpath')); root=fileparts(sd); addpath(genpath(sd));
opts=struct('tmin',-200,'tmax',1600,'ds_factor',2);
subs=struct([]); ok=[]; failed=[];
for sn=1:24
    try
        S=load_subject_eeg_continuous(sn,opts);
        if isempty(subs), subs=S; else, subs(end+1)=S; end %#ok<AGROW>
        ok(end+1)=sn; %#ok<AGROW>
    catch ME
        fprintf('  !! subj %d FAILED: %s\n',sn,ME.message); failed(end+1)=sn; %#ok<AGROW>
    end
end
cohort_cont=struct();
cohort_cont.subs=subs; cohort_cont.sub_nums=ok; cohort_cont.failed_subs=failed;
cohort_cont.n_subj=numel(subs); cohort_cont.times=subs(1).times;
cohort_cont.raw_region=subs(1).raw_region; cohort_cont.raw_labels=subs(1).raw_labels;
cohort_cont.fs_hz=subs(1).fs_hz; cohort_cont.opts=opts;
cohort_cont.timestamp=datestr(now,'yyyy-mm-dd HH:MM:SS');
outp=fullfile(root,'cohort_chung_continuous.mat');
save(outp,'cohort_cont','-v7.3');
fprintf('\nSAVED %s (%d subj, %d failed), times %d..%d ms (%d samples)\n', ...
    outp, cohort_cont.n_subj, numel(failed), cohort_cont.times(1), cohort_cont.times(end), numel(cohort_cont.times));
