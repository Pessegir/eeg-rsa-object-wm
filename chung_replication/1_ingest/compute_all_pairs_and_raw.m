function out = compute_all_pairs_and_raw(data, hemifield)
% COMPUTE_ALL_PAIRS_AND_RAW  Full-montage ingest: cue-aligned raw channels +
% all 13 lateralized pairs with region tags. For Stage 5' subspace/region tests.
%
%   out = compute_all_pairs_and_raw(data, hemifield)
%
% Inputs:
%   data       (n_ch x n_time x n_trials)  channel order per EEGfilt chanlocs:
%     1 FP1  2 F3  3 FC1  4 FC5  5 M1  6 T7  7 C3  8 Cz  9 CP1 10 CP5
%    11 P7  12 P3 13 POz 14 PO3 15 PO7 16 O1 17 Oz 18 O2 19 PO4 20 PO8
%    21 P8  22 P4 23 CP2 24 CP6 25 C4  26 T8 27 FC6 28 FC2 29 Fz 30 F4
%    31 FP2 32 HEOG 33 Diode
%   hemifield  (n_trials x 1)   1 = cue-Left, 2 = cue-Right
%
% Output struct OUT:
%   .raw        (31 x n_time x n_trials)  cue-aligned scalp channels (HEOG/Diode dropped);
%                                         left-cued trials flipped L<->R so contra is canonical-left
%   .raw_labels {1 x 31}                  channel names in cue-aligned order
%   .raw_region {1 x 31}                  'frontal'/'central'/'parietal'/'occipital'/'midline'
%   .lat        (13 x n_time x n_trials)  contra-minus-ipsi per pair
%   .lat_labels {1 x 13}
%   .lat_region {1 x 13}                  'frontal'/'central'/'parietooccipital'
%
% Cue alignment: canonical = contra-on-LEFT. cue-Right (hemifield 2): contra already
% left -> no flip. cue-Left (hemifield 1): swap L<->R so contra moves to left.

ch.FP1=1; ch.F3=2; ch.FC1=3; ch.FC5=4; ch.M1=5; ch.T7=6; ch.C3=7; ch.Cz=8;
ch.CP1=9; ch.CP5=10; ch.P7=11; ch.P3=12; ch.POz=13; ch.PO3=14; ch.PO7=15;
ch.O1=16; ch.Oz=17; ch.O2=18; ch.PO4=19; ch.PO8=20; ch.P8=21; ch.P4=22;
ch.CP2=23; ch.CP6=24; ch.C4=25; ch.T8=26; ch.FC6=27; ch.FC2=28; ch.Fz=29;
ch.F4=30; ch.FP2=31;

% 13 homologous L/R pairs (Lchan, Rchan) + region
pairs = { ...
  'FP1/2',ch.FP1,ch.FP2,'frontal'; 'F3/4',ch.F3,ch.F4,'frontal'; ...
  'FC1/2',ch.FC1,ch.FC2,'frontal'; 'FC5/6',ch.FC5,ch.FC6,'frontal'; ...
  'T7/8',ch.T7,ch.T8,'central'; 'C3/4',ch.C3,ch.C4,'central'; ...
  'CP1/2',ch.CP1,ch.CP2,'central'; 'CP5/6',ch.CP5,ch.CP6,'central'; ...
  'P7/8',ch.P7,ch.P8,'parietooccipital'; 'P3/4',ch.P3,ch.P4,'parietooccipital'; ...
  'PO3/4',ch.PO3,ch.PO4,'parietooccipital'; 'PO7/8',ch.PO7,ch.PO8,'parietooccipital'; ...
  'O1/2',ch.O1,ch.O2,'parietooccipital'};
nP = size(pairs,1);
L = cell2mat(pairs(:,2))'; R = cell2mat(pairs(:,3))';

n_time = size(data,2); n_tr = size(data,3);

% ---- lateralized (contra - ipsi), contra = left-hem for cue-Right ----
lat = zeros(nP, n_time, n_tr, 'single');
for t = 1:n_tr
    if hemifield(t) == 2          % cue Right: contra = L, ipsi = R
        lat(:,:,t) = data(L,:,t) - data(R,:,t);
    elseif hemifield(t) == 1      % cue Left:  contra = R, ipsi = L
        lat(:,:,t) = data(R,:,t) - data(L,:,t);
    else
        error('bad hemifield %d', hemifield(t));
    end
end

% ---- cue-aligned raw (31 scalp channels) ----
scalp = 1:31;
% build a flip permutation that swaps L<->R pair members, leaves midline fixed
flip = 1:31;
for p = 1:nP, flip([L(p) R(p)]) = [R(p) L(p)]; end
raw = zeros(31, n_time, n_tr, 'single');
for t = 1:n_tr
    if hemifield(t) == 1          % cue-Left: flip so contra(right) -> left
        raw(:,:,t) = data(flip(scalp),:,t);
    else                          % cue-Right: already canonical
        raw(:,:,t) = data(scalp,:,t);
    end
end

% labels/regions (in original scalp index order 1..31)
names = {'FP1','F3','FC1','FC5','M1','T7','C3','Cz','CP1','CP5','P7','P3','POz', ...
    'PO3','PO7','O1','Oz','O2','PO4','PO8','P8','P4','CP2','CP6','C4','T8','FC6', ...
    'FC2','Fz','F4','FP2'};
reg = repmat({'midline'},1,31);
front = [ch.FP1 ch.F3 ch.FC1 ch.FC5 ch.FC6 ch.FC2 ch.Fz ch.F4 ch.FP2];
cent  = [ch.M1 ch.T7 ch.C3 ch.CP1 ch.CP5 ch.CP2 ch.CP6 ch.C4 ch.T8 ch.Cz];
par   = [ch.P7 ch.P3 ch.P4 ch.P8];
occ   = [ch.POz ch.PO3 ch.PO7 ch.O1 ch.Oz ch.O2 ch.PO4 ch.PO8];
reg(front)={'frontal'}; reg(cent)={'central'}; reg(par)={'parietal'}; reg(occ)={'occipital'};

out.raw = raw; out.raw_labels = names; out.raw_region = reg;
out.lat = lat; out.lat_labels = pairs(:,1)'; out.lat_region = pairs(:,4)';
end
