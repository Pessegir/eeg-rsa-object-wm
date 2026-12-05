function [lat_data, pair_labels] = compute_contra_ipsi(data, hemifield)
% COMPUTE_CONTRA_IPSI  Lateralize parieto-occipital channels per trial.
%
%   [lat_data, pair_labels] = compute_contra_ipsi(data, hemifield)
%
% Inputs:
%   data       (n_channels × n_time × n_trials)  raw EEG, channel order per
%              EEG.chanlocs in the released EEGfilt files (FP1, F3, FC1, FC5,
%              M1, T7, C3, Cz, CP1, CP5, P7, P3, POz, PO3, PO7, O1, Oz, O2,
%              PO4, PO8, P8, P4, CP2, CP6, C4, T8, FC6, FC2, Fz, F4, FP2, HEOG,
%              Diode).
%   hemifield  (n_trials × 1)   1 = cue-Left, 2 = cue-Right
%
% Outputs:
%   lat_data    (4 pairs × n_time × n_trials)   contra-minus-ipsi
%   pair_labels {1×4 cell}                       human-readable labels
%
% Pairs (matching sample_Exp3.m:40 and the paper Methods):
%   1: P7/8     (ch11 left, ch21 right)
%   2: PO3/4    (ch14 left, ch19 right)
%   3: PO7/8    (ch15 left, ch20 right)
%   4: O1/2     (ch16 left, ch18 right)
%
% Convention:
%   cue-Right (hemifield=2): contra = LEFT-hemisphere channel, ipsi = RIGHT.
%   cue-Left  (hemifield=1): contra = RIGHT-hemisphere channel, ipsi = LEFT.
% So lat_data = contra - ipsi.

% Left- and right-hemisphere channel indices for the 4 PO pairs
LH_chans = [11 14 15 16];      % P7, PO3, PO7, O1
RH_chans = [21 19 20 18];      % P8, PO4, PO8, O2
pair_labels = {'P7/8', 'PO3/4', 'PO7/8', 'O1/2'};

n_time   = size(data, 2);
n_trials = size(data, 3);
n_pairs  = length(LH_chans);

lat_data = zeros(n_pairs, n_time, n_trials, 'single');

for t = 1:n_trials
    if hemifield(t) == 2          % cue Right: contra = LH, ipsi = RH
        contra = data(LH_chans, :, t);
        ipsi   = data(RH_chans, :, t);
    elseif hemifield(t) == 1      % cue Left:  contra = RH, ipsi = LH
        contra = data(RH_chans, :, t);
        ipsi   = data(LH_chans, :, t);
    else
        error('Unexpected hemifield value %d at trial %d', hemifield(t), t);
    end
    lat_data(:, :, t) = contra - ipsi;
end
