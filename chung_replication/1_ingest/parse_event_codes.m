function [condition, hemifield] = parse_event_codes(EEG)
% PARSE_EVENT_CODES  Recover (condition, hemifield) per trial from EEGLAB event codes.
%
%   [condition, hemifield] = parse_event_codes(EEG)
%
% The Chung Exp 3 event codebook (from EVENTLIST.bdf):
%   S11 -> B1 = Left  Upright     = cue-Left,  Real
%   S21 -> B2 = Right Upright     = cue-Right, Real
%   S12 -> B3 = Left  Upside Down = cue-Left,  Counterfeit
%   S22 -> B4 = Right Upside Down = cue-Right, Counterfeit
%
% First digit of S-code  = hemifield (1 = Left, 2 = Right)
% Second digit of S-code = condition (1 = Real / Upright, 2 = CF / Upside Down)
%
% Each trial (epoch) has three events: the trial-start S-code, followed by
% S4 (end of encoding ~810 ms) and S6 (probe ~1620 ms). The first non-empty
% event with a B# binlabel is the trial-start marker.

n_trials = length(EEG.epoch);
condition = zeros(n_trials, 1);   % 1 = Real, 2 = CF
hemifield = zeros(n_trials, 1);   % 1 = Left, 2 = Right

for t = 1:n_trials
    ep = EEG.epoch(t);
    code = '';
    if iscell(ep.eventcodelabel)
        for k = 1:numel(ep.eventcodelabel)
            c = ep.eventcodelabel{k};
            if ~isempty(c) && c(1) == 'S' && length(c) >= 3
                code = c;
                break
            end
        end
    else
        code = ep.eventcodelabel;
    end
    assert(~isempty(code), 'Trial %d has no S-code event', t);

    digits = code(2:end);
    hemifield(t) = str2double(digits(1));
    condition(t) = str2double(digits(2));
end

assert(all(ismember(hemifield, [1 2])), 'Unexpected hemifield codes');
assert(all(ismember(condition, [1 2])), 'Unexpected condition codes');
