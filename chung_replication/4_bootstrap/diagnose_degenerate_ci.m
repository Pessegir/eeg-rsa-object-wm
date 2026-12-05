% Diagnose why the bootstrap LGA/LGS CI collapsed to zero width.
this_dir = fileparts(pwd);   % run from 4_bootstrap
addpath(genpath(this_dir));

B = load(fullfile(this_dir, 'bootstrap_chung.mat'));  br = B.boot_results;
G = load(fullfile(this_dir, 'geometry_fit_chung.mat')); res = G.results;

fprintf('\n===== 1. Are the argmins TRULY all identical? =====\n');
[uL, ~, iL] = unique(br.LGA_argmin);
[uS, ~, iS] = unique(br.LGS_argmin);
fprintf('LGA unique values: %s\n', mat2str(uL'));
fprintf('  counts: %s\n', mat2str(accumarray(iL,1)'));
fprintf('LGS unique values: %s\n', mat2str(uS'));
fprintf('  counts: %s\n', mat2str(accumarray(iS,1)'));

fprintf('\n===== 2. Distribution of the CONTINUOUS statistic delta_AIC_aligned =====\n');
da = br.delta_AIC_aligned;
fprintf('  min   = %.1f\n', min(da));
fprintf('  2.5%%  = %.1f\n', prctile(da,2.5));
fprintf('  median= %.1f\n', median(da));
fprintf('  97.5%% = %.1f\n', prctile(da,97.5));
fprintf('  max   = %.1f\n', max(da));
fprintf('  std   = %.2f   (0 std => bootstrap not responding to resampling at all)\n', std(da));
fprintf('  CI excludes 0? %d  (aligned penalty robustly > 0 => orthogonal beats aligned)\n', prctile(da,2.5) > 0);

fprintf('\n===== 3. delta_AIC_orthog distribution (should be ~0 by our framing) =====\n');
do = br.delta_AIC_orthog;
fprintf('  min/med/max = %.2f / %.2f / %.2f, std = %.3f\n', min(do), median(do), max(do), std(do));

fprintf('\n===== 4. How peaked is the cohort objective across LGA? =====\n');
% Recompute the cohort sweep, recording AIC at every (LGA,LGS) so we can see
% whether 90 deg is a sharp winner or barely beats its neighbours.
sw_opts = struct('LGA_grid_deg',0:5:180,'LGS_grid',0:0.1:2,...
    'lme_formula','dis ~ 1 + curr_RDM + (1 | subjidx)','verbose',false);
sw = fit_geometry_chung(res_rdm_stack(), sw_opts);
% Print whatever surface field exists
fn = fieldnames(sw);
fprintf('  fit_geometry_chung returned fields: %s\n', strjoin(fn, ', '));
fprintf('  LGA_best=%g  LGS_best=%g\n', sw.LGA_best, sw.LGS_best);

% Try to find an AIC/deviance surface to slice
surfname = '';
for k=1:numel(fn)
    v = sw.(fn{k});
    if isnumeric(v) && ismatrix(v) && all(size(v) > 3)
        surfname = fn{k};
    end
end
if ~isempty(surfname)
    S = sw.(surfname);
    fprintf('  using surface field "%s" size %s\n', surfname, mat2str(size(S)));
    % collapse over LGS (min along LGS) to get profile vs LGA
    LGA_grid = 0:5:180;
    if size(S,1)==numel(LGA_grid), prof = min(S,[],2);
    elseif size(S,2)==numel(LGA_grid), prof = min(S,[],1)';
    else, prof = []; end
    if ~isempty(prof)
        [~,imin] = min(prof);
        fprintf('  AIC(or obj) profile vs LGA (min over LGS):\n');
        for a=1:numel(LGA_grid)
            marker = ''; if a==imin, marker=' <-- argmin'; end
            fprintf('    LGA %3d : %.2f%s\n', LGA_grid(a), prof(a)-min(prof), marker);
        end
        fprintf('  (values shown as DELTA from the minimum)\n');
    end
else
    fprintf('  No 2-D surface field found to slice.\n');
end

function stack = res_rdm_stack()
    % load cohort rdm stack for the recompute above
    p = fullfile(fileparts(pwd),'cohort_rdm.mat');
    L = load(p);
    if isfield(L,'cohort_rdm'), stack = L.cohort_rdm.rdm;
    else, stack = L.cohort_rdm_m.rdm; end
end
