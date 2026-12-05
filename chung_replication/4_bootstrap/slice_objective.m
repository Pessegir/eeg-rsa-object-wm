% Slice the cohort neg_logL objective across LGA (min over LGS) to see how
% sharply 90 deg wins.
this_dir = fileparts(pwd);
G = load(fullfile(this_dir, 'geometry_fit_chung.mat')); res = G.results;
fprintf('res fields: %s\n', strjoin(fieldnames(res), ', '));
if ~isfield(res,'neg_logL'); error('no neg_logL in Stage 3 results'); end
NLL = res.neg_logL;                 % [nLGA x nLGS]
LGA = res.LGA_grid_deg(:);
fprintf('neg_logL size %s, LGA grid %d pts\n', mat2str(size(NLL)), numel(LGA));
if size(NLL,1) ~= numel(LGA); NLL = NLL.'; end
prof = min(NLL, [], 2);             % best over LGS at each LGA
% Convert NLL delta to an approximate AIC delta (AIC = 2k + 2*NLL; k same across LGA at matched LGS)
dprof = 2*(prof - min(prof));       % ~AIC delta from minimum
[~, imin] = min(prof);
fprintf('\nAIC-delta vs LGA (best over LGS), argmin at LGA=%d:\n', LGA(imin));
for a = 1:numel(LGA)
    if mod(LGA(a),10)==0 || abs(LGA(a)-90)<=6
        m = ''; if a==imin, m=' <-- argmin'; end
        fprintf('   LGA %3d : dAIC %8.2f%s\n', LGA(a), dprof(a), m);
    end
end
fprintf('\nNeighbours of 90: dAIC(85)=%.2f, dAIC(90)=%.2f, dAIC(95)=%.2f\n', ...
    dprof(LGA==85), dprof(LGA==90), dprof(LGA==95));
fprintf('dAIC(0 aligned) = %.2f\n', dprof(LGA==0));
