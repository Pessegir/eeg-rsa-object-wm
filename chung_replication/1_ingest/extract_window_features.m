function [features, window_centers] = extract_window_features(lat_data, times, window_edges)
% EXTRACT_WINDOW_FEATURES  Per-trial feature vector at each time window.
%
%   [features, window_centers] = extract_window_features(lat_data, times, window_edges)
%
% Inputs:
%   lat_data      (n_pairs × n_time × n_trials)  contra-minus-ipsi data
%   times         (n_time × 1)                   time axis in ms
%   window_edges  (n_windows × 2)                [begin_ms end_ms] per window
%
% Outputs:
%   features        (n_features × n_trials × n_windows)
%                   n_features = n_pairs × n_samples_per_window
%                   Trial-window feature vector: concatenate samples within window
%                   across all 4 PO pairs.
%   window_centers  (n_windows × 1)              center time per window in ms
%
% Default windows (matching the plan, in ms):
%   encoding   : [400  800]
%   early-delay: [800  1200]
%   late-delay : [1200 1600]

if nargin < 3
    window_edges = [400 800; 800 1200; 1200 1600];
end

n_pairs   = size(lat_data, 1);
n_trials  = size(lat_data, 3);
n_windows = size(window_edges, 1);

% Find sample indices for each window (closed on the left, open on the right)
samples_per_window = nan(n_windows, 2);  % [start_idx end_idx]
for w = 1:n_windows
    s_idx = find(times >= window_edges(w, 1), 1, 'first');
    e_idx = find(times <  window_edges(w, 2), 1, 'last');
    assert(~isempty(s_idx) && ~isempty(e_idx), ...
        'Window %g-%g ms is outside the time axis [%g %g] ms', ...
        window_edges(w,1), window_edges(w,2), times(1), times(end));
    samples_per_window(w, :) = [s_idx e_idx];
end

% Build feature vectors. All windows must share n_samples for stacking.
n_samples = samples_per_window(:, 2) - samples_per_window(:, 1) + 1;
assert(all(n_samples == n_samples(1)), ...
    'All windows must contain the same number of samples (got %s)', mat2str(n_samples'));
n_samples = n_samples(1);
n_features = n_pairs * n_samples;

features = zeros(n_features, n_trials, n_windows, 'single');

for w = 1:n_windows
    s = samples_per_window(w, 1);
    e = samples_per_window(w, 2);
    % lat_data: (n_pairs × n_time × n_trials)  -> slice -> (n_pairs × n_samples × n_trials)
    chunk = lat_data(:, s:e, :);
    % Reshape to (n_pairs * n_samples) × n_trials
    features(:, :, w) = reshape(chunk, n_features, n_trials);
end

window_centers = mean(window_edges, 2);
