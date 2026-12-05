function orig_trial_idx = map_surviving_to_original(EEG)
% MAP_SURVIVING_TO_ORIGINAL  Recover the original trial index for each
% surviving epoch via the ERPLAB 'bepoch' field on its trial-start event.
%
%   orig_trial_idx = map_surviving_to_original(EEG)
%
% For subjects without hand-rejection, the released EEGfilt files contain
% all 480 trials and this returns 1:480. For subjects with hand-rejection,
% the file has fewer trials (e.g., subject 20 has 336), and this returns
% the corresponding subset of 1..480 in original recording order — derived
% from ERPLAB's per-event 'bepoch' field, which is preserved through the
% pop_rejepoch step.
%
% Output: orig_trial_idx (n_epochs × 1)

trial_start_codes = {'S11', 'S12', 'S21', 'S22'};

n_epochs = length(EEG.epoch);
orig_trial_idx = nan(n_epochs, 1);

for e = 1:n_epochs
    ep = EEG.epoch(e);
    codes  = ep.eventcodelabel;
    evinds = ep.event(:);
    if ~iscell(codes)
        codes = {codes};
    end

    found = false;
    for k = 1:numel(codes)
        c = codes{k};
        if ischar(c) && any(strcmp(c, trial_start_codes))
            ev_idx = evinds(k);
            orig_trial_idx(e) = double(EEG.event(ev_idx).bepoch);
            found = true;
            break
        end
    end
    assert(found, 'Epoch %d has no trial-start S-code in its events', e);
end

assert(all(~isnan(orig_trial_idx)), 'Some epochs failed mapping');
assert(all(orig_trial_idx >= 1), 'orig_trial_idx must be >= 1');
assert(numel(unique(orig_trial_idx)) == n_epochs, ...
    'Duplicate original-trial indices in mapping — bepoch should be unique per epoch');
