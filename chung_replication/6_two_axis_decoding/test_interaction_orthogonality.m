% Orthogonality as "no category x time interaction": extend the Stage 6
% two-axis LME with an interaction RDM and test whether its beta is null.
this_dir = fileparts(pwd);
addpath(genpath(this_dir));

L = load(fullfile(this_dir, 'cohort_rdm.mat'));
if isfield(L,'cohort_rdm'), cohort_rdm = L.cohort_rdm; else, cohort_rdm = L.cohort_rdm_m; end
rdm = cohort_rdm.rdm;                 % n_subj x 6 x 6
[n_subj, nC, ~] = size(rdm);

cond = [0 0 0 1 1 1]';  tw = [0 1 2 0 1 2]';
M_cat   = abs(cond - cond');                      % |Dcond|
M_time  = abs(tw   - tw');                        % |Dtime|
M_inter = (cond - cond') .* (tw - tw');           % signed Dcond * Dtime  (the LGA cross-term)

mc = M_cat(:); mt = M_time(:); mi = M_inter(:);
fprintf('Pairwise model-RDM correlations (off-diagonal structure):\n');
fprintf('  corr(cat,  time)  = %.4f\n', corr(mc, mt));
fprintf('  corr(cat,  inter) = %.4f\n', corr(mc, mi));
fprintf('  corr(time, inter) = %.4f\n', corr(mt, mi));

% z-score predictors, stack subjects
z = @(x) zscore(x,0,1);
dis = zeros(nC*nC*n_subj,1); k=0;
for s=1:n_subj
    sl = squeeze(rdm(s,:,:)); dis(k+1:k+nC*nC) = sl(:); k=k+nC*nC;
end
subj = repelem((1:n_subj)', nC*nC);
T = array2table([repmat(z(mt),n_subj,1), repmat(z(mc),n_subj,1), repmat(z(mi),n_subj,1), dis, subj], ...
    'VariableNames', {'M_time','M_cat','M_inter','dis','subjidx'});

fprintf('\n=== Full model: dis ~ 1 + M_time + M_cat + M_inter + (1|subj) ===\n');
lme = fitlme(T, 'dis ~ 1 + M_time + M_cat + M_inter + (1 | subjidx)');
C = lme.Coefficients;
for r=1:numel(C.Name)
    fprintf('  %-8s  beta = %8.4f  SE = %.4f  p = %.3g\n', C.Name{r}, C.Estimate(r), C.SE(r), C.pValue(r));
end
idx = @(nm) find(strcmp(C.Name,nm));
bi = idx('M_inter');
ci = [C.Estimate(bi)-1.96*C.SE(bi), C.Estimate(bi)+1.96*C.SE(bi)];
fprintf('\n  Interaction beta 95%% CI (Wald) = [%.4f, %.4f]\n', ci(1), ci(2));
if C.pValue(bi) > 0.05 && C.pValue(idx('M_cat'))<0.05 && C.pValue(idx('M_time'))<0.05
    fprintf('  => ORTHOGONAL: both main axes significant, interaction NOT (p=%.3g).\n', C.pValue(bi));
else
    fprintf('  => interaction p = %.3g (check).\n', C.pValue(bi));
end
save(fullfile(this_dir,'interaction_test_chung.mat'),'C');
