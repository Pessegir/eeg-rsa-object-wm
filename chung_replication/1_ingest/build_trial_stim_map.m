function T = build_trial_stim_map(sub_num, opts)
% BUILD_TRIAL_STIM_MAP  Recover per-trial stimulus identities for Exp 3, using
% the assignment scheme Chung confirmed (2026-06-18):
%   - Conditions / cued side / object locations were intermixed per subject.
%   - BUT within each condition, targets+fillers were assigned in FIXED order:
%       the k-th REAL trial (presentation order) -> ObjectTargetFoil/Pair{k}
%       the k-th CF   trial (presentation order) -> CounterfeitTargetFoil/Pair{k}
%       fillers for that k-th trial = Fillers_<cond>/{5k-4 .. 5k}.jpg
%     1.jpg = encoded TARGET, 2.jpg = test-only FOIL (never repeated).
% => recover via a running per-condition counter over the behavioral trial order
%    (no trialCounter row needed).
%
%   T = build_trial_stim_map(sub_num)
%
% Output table T (480 rows, presentation/original-trial order) with columns:
%   trial, condition{Real|CF}, cued_side{L|R}, probed_loc(1-6), cond_rank(k),
%   target_pair, target_file, foil_file, filler_idx(1x5), filler_files(1x5 cell)
% Indexing note: row t == original trial t == behavioural trialstruct column t
% == EEG bepoch original index t. Join EEG epochs via map_surviving_to_original.

if nargin<2, opts=struct(); end
if ~isfield(opts,'proj_root')
    sd=fileparts(mfilename('fullpath')); opts.proj_root=fileparts(fileparts(sd));
end
beh_path=fullfile(opts.proj_root,'osfstorage-archive','Exp 3','Behavioral Data', ...
    sprintf('Object_CDA%d.mat',sub_num));
stim_root=fullfile(opts.proj_root,'stims','stims','Images_Objects');

d=load(beh_path); d=d.data;
ts=d.trialstruct;
cond=ts(4,:);            % 1=Real(upRight)  2=CF(upsideDown)
side=ts(1,:);            % 1=Left 2=Right
ploc=ts(2,:);            % probed location 1-6
n=numel(cond);

condname={'Real','CF'}; sidename={'L','R'}; folderTF={'ObjectTargetFoil','CounterfeitTargetFoil'};
folderFill={'Fillers_Objects','Fillers_Counterfeit'};
rank=zeros(1,n); rc=[0 0];
trial=(1:n)'; conditionC=cell(n,1); sideC=cell(n,1);
target_pair=zeros(n,1); target_file=cell(n,1); foil_file=cell(n,1);
filler_idx=zeros(n,5); filler_files=cell(n,1);
for t=1:n
    c=cond(t); rc(c)=rc(c)+1; k=rc(c); rank(t)=k;
    conditionC{t}=condname{c}; sideC{t}=sidename{side(t)};
    target_pair(t)=k;
    target_file{t}=fullfile(stim_root,folderTF{c},sprintf('Pair%d',k),'1.jpg');
    foil_file{t}  =fullfile(stim_root,folderTF{c},sprintf('Pair%d',k),'2.jpg');
    fi=(5*k-4):(5*k); filler_idx(t,:)=fi;
    filler_files{t}=arrayfun(@(x) fullfile(stim_root,folderFill{c},sprintf('%d.jpg',x)), fi, 'uni',0);
end
T=table(trial, conditionC, sideC, ploc(:), rank(:), target_pair, target_file, foil_file, ...
    filler_idx, filler_files, 'VariableNames', ...
    {'trial','condition','cued_side','probed_loc','cond_rank','target_pair', ...
     'target_file','foil_file','filler_idx','filler_files'});
end
