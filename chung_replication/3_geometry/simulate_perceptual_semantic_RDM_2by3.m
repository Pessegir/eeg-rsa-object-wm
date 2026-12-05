function rdm = simulate_perceptual_semantic_RDM_2by3(scale, theta)
% SIMULATE_PERCEPTUAL_SEMANTIC_RDM_2BY3  6×6 model RDM for given (LGS, LGA).
%
%   rdm = simulate_perceptual_semantic_RDM_2by3(scale, theta)
%
% 2D point layout:
%   - Time axis (perceptual / temporal evolution): along x, 3 levels at x = 0, 1, 2
%   - Category axis (semantic): offset between Real and CF cells, length `scale`,
%     direction at angle `theta` (radians) from the time axis.
%
% Cell index ordering (matches Stage 1 cell_label):
%   1 = Real-Enc   (t=0, cond=0)   at  ( 0,                       0 )
%   2 = Real-D1    (t=1, cond=0)   at  ( 1,                       0 )
%   3 = Real-D2    (t=2, cond=0)   at  ( 2,                       0 )
%   4 = CF-Enc     (t=0, cond=1)   at  ( scale*cos(theta),  scale*sin(theta) )
%   5 = CF-D1      (t=1, cond=1)   at  ( 1 + scale*cos(theta), scale*sin(theta) )
%   6 = CF-D2      (t=2, cond=1)   at  ( 2 + scale*cos(theta), scale*sin(theta) )
%
% Interpretation:
%   theta = 0°   — category axis aligned with time axis (CF just shifted along x).
%                  Category content lives on the same neural direction as time evolution.
%   theta = 90°  — category axis orthogonal to time axis (CF shifted perpendicular).
%                  Category content lives on a NEW neural direction. User's hypothesis.
%   theta = 180° — anti-aligned (CF shifted backward along x).
%
% Inputs:
%   scale  scalar  LGS — magnitude of category offset (time unit length is 1)
%   theta  scalar  LGA in RADIANS (NOT degrees) — convert outside this function
%
% Output:
%   rdm    (6 × 6)  symmetric Euclidean distance matrix between the 6 points.

offset = [scale * cos(theta), scale * sin(theta)];

pts = zeros(6, 2);
for cond = 0:1
    for t = 0:2
        cell_idx = cond * 3 + t + 1;     % 1..6
        pts(cell_idx, :) = [t, 0] + cond * offset;
    end
end

rdm = squareform(pdist(pts, 'euclidean'));
