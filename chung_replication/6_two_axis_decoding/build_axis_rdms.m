function [M_time, M_category] = build_axis_rdms()
% BUILD_AXIS_RDMS  Build the two marginal model RDMs for two-axis decoding.
%
%   [M_time, M_category] = build_axis_rdms()
%
% Cell index ordering (matches Stage 1 cell_label):
%   1 Real-Enc  (cond=0, time=0)
%   2 Real-D1   (cond=0, time=1)
%   3 Real-D2   (cond=0, time=2)
%   4 CF-Enc    (cond=1, time=0)
%   5 CF-D1     (cond=1, time=1)
%   6 CF-D2     (cond=1, time=2)
%
% Two marginal model RDMs:
%   M_time(i, j)     = |t_i - t_j|      (depends only on time-window labels)
%   M_category(i, j) = |c_i - c_j|      (depends only on condition labels)
%
% These are uncorrelated by construction: knowing the time-difference of a
% pair tells you nothing about the condition-difference, and vice versa.
% In a joint LME, this means β_time and β_category coefficients are
% identifiable independently — the cleanest version of "two-axis decoding."

cond = [0 0 0 1 1 1]';   % condition label per cell
tw   = [0 1 2 0 1 2]';   % time-window label per cell

M_time     = abs(tw   - tw').';
M_category = abs(cond - cond').';

% Sanity: matrices are symmetric with zero diagonal
assert(isequal(M_time,     M_time.'),     'M_time not symmetric');
assert(isequal(M_category, M_category.'), 'M_category not symmetric');
assert(all(diag(M_time)     == 0),         'M_time diagonal nonzero');
assert(all(diag(M_category) == 0),         'M_category diagonal nonzero');
