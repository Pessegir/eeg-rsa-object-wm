function S = load_subject_eeg_continuous(sub_num, opts)
% LOAD_SUBJECT_EEG_CONTINUOUS  Cue-aligned raw montage, CONTINUOUS epoch
% (default -200..1600 ms, 250 Hz) for full time-resolved decoding incl. the
% early visual response (0-400 ms) that the windowed ingest omitted.
% Keeps ALL non-rejected trials (correct+incorrect) with condition+accuracy.
if nargin<2, opts=struct(); end
if ~isfield(opts,'tmin'), opts.tmin=-200; end
if ~isfield(opts,'tmax'), opts.tmax=1600; end
if ~isfield(opts,'ds_factor'), opts.ds_factor=2; end          % 500->250 Hz
if ~isfield(opts,'data_root')
    sd=fileparts(mfilename('fullpath')); pr=fileparts(fileparts(sd));
    opts.data_root=fullfile(pr,'osfstorage-archive','Exp 3');
end
eeg_path=fullfile(opts.data_root,'EEGfiltdata',sprintf('subject_%d_EEGfilt.mat',sub_num));
beh_path=fullfile(opts.data_root,'Behavioral Data',sprintf('Object_CDA%d.mat',sub_num));
assert(exist(eeg_path,'file')==2&&exist(beh_path,'file')==2,'missing files');
fprintf('Loading subject %d (continuous)\n',sub_num);
E=load(eeg_path); EEG=E.EEG; B=load(beh_path); beh=B.data;
times=double(EEG.times); n_raw=double(EEG.trials);
[condition_raw,hemifield_raw]=parse_event_codes(EEG);
orig=map_surviving_to_original(EEG); acc_raw=beh.accuracy(:); acc_raw=acc_raw(orig);
if isfield(EEG,'reject')&&isfield(EEG.reject,'rejglobal')&&~isempty(EEG.reject.rejglobal)
    rej=logical(EEG.reject.rejglobal(:)); else, rej=false(n_raw,1); end
keep=~rej;                                  % keep all correct+incorrect non-rejected
M=compute_all_pairs_and_raw(EEG.data,hemifield_raw);    % .raw 31 x ntime x ntrials (cue-aligned)
ti=find(times>=opts.tmin & times<=opts.tmax);
ti=ti(1:opts.ds_factor:end);
S.raw_cont=single(M.raw(:,ti,keep));        % 31 x ntime_ds x nkeep
S.times=times(ti);
S.condition=condition_raw(keep); S.accuracy=acc_raw(keep); S.hemifield=hemifield_raw(keep);
S.raw_labels=M.raw_labels; S.raw_region=M.raw_region; S.sub_num=sub_num;
S.fs_hz=1000/median(diff(S.times)); S.n_trials_kept=sum(keep);
fprintf('  raw_cont %s, %d ms..%d ms, fs=%.0f Hz, nkeep=%d (corr=%d inc=%d)\n', ...
    mat2str(size(S.raw_cont)), S.times(1), S.times(end), S.fs_hz, sum(keep), sum(S.accuracy==1), sum(S.accuracy==0));
end
