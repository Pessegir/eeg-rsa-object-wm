function rdm = compute_chung_rdm_subject(S, opts)
% COMPUTE_CHUNG_RDM_SUBJECT  Cross-validated Mahalanobis RDM for one subject.
%
%   rdm = compute_chung_rdm_subject(S, opts)
%
% Inputs:
%   S     subject struct from load_subject_eeg with fields:
%           .features    (n_features × n_examples)
%           .cell_label  (n_examples × 1) in 1..6
%           .trial_idx   (n_examples × 1) trial-of-origin within this subject;
%                        each unique trial number appears 3 times (one per
%                        time window).
%   opts  struct with fields:
%           .n_folds          default 8     K-fold CV
%           .balance          default true  subsample to min cell N per fold (Fan convention)
%           .seed             default 0     RNG seed for reproducibility
%           .distance_metric  default 'mahalanobis'   one of:
%               'mahalanobis' — full CV-Mahalanobis with Ledoit-Wolf shrinkage
%               'euclidean'   — plain CV-Euclidean (sanity check for high-D Mahalanobis whitening)
%
% Output:
%   rdm   (n_cells × n_cells) symmetric distance matrix
%
% Method — crossnobis estimator (Walther et al., NeuroImage 2016):
%   - Partition TRIALS into K folds (not examples) — keeps all 3 windows of a
%     trial together in train OR test, preventing leakage between cells that
%     share trials (e.g., Real-Enc and Real-D1).
%   - On each fold k:
%       Compute m_train(c) = mean of training examples in cell c
%       Compute m_test(c)  = mean of test     examples in cell c
%       For each pair (c1, c2):
%         d² = (m_train_c1 - m_train_c2)' Σ⁻¹ (m_test_c1 - m_test_c2)
%       where Σ is the LW-shrunk residual covariance (Mahalanobis variant) or
%       the identity (Euclidean variant).
%   - Average d² across folds.
%   - Expected distance between two cells with the same representation
%     is 0: E[d²(c, c)] = 0.
%   - The diagonal can drift slightly negative from noise; we clamp to 0.

if nargin < 2, opts = struct(); end
if ~isfield(opts, 'n_folds'),         opts.n_folds         = 8;             end
if ~isfield(opts, 'balance'),         opts.balance         = true;          end
if ~isfield(opts, 'seed'),            opts.seed            = 0;             end
if ~isfield(opts, 'distance_metric'), opts.distance_metric = 'mahalanobis'; end
assert(ismember(opts.distance_metric, {'mahalanobis', 'euclidean'}), ...
    'opts.distance_metric must be ''mahalanobis'' or ''euclidean'' (got ''%s'')', ...
    opts.distance_metric);

% ---------------------------------------------------------- setup
rng(opts.seed);

features   = S.features;            % (n_features × n_examples)
cell_label = S.cell_label(:);       % (n_examples × 1)
trial_idx  = S.trial_idx(:);        % (n_examples × 1)
n_examples = size(features, 2);
n_cells    = max(cell_label);
assert(numel(cell_label) == n_examples, 'cell_label / features mismatch');
assert(numel(trial_idx)  == n_examples, 'trial_idx  / features mismatch');

% Trial-level CV partition: assign each unique trial to one fold
unique_trials = unique(trial_idx);
n_trials = numel(unique_trials);
cv = cvpartition(n_trials, 'KFold', opts.n_folds);
trial_to_fold = nan(n_trials, 1);
for k = 1:opts.n_folds
    trial_to_fold(test(cv, k)) = k;
end
% Push fold label back to per-example
[~, locb]   = ismember(trial_idx, unique_trials);
example_fold = trial_to_fold(locb);

% ---------------------------------------------------------- fold loop (crossnobis)
n_features = size(features, 1);
rdm_per_fold = nan(opts.n_folds, n_cells, n_cells);

for k = 1:opts.n_folds
    train_mask = (example_fold ~= k);
    test_mask  = (example_fold == k);

    % Train-half cell means
    m_train = nan(n_features, n_cells);
    for c = 1:n_cells
        m_train(:, c) = mean(features(:, train_mask & cell_label == c), 2);
    end

    % Test-half cell means
    m_test = nan(n_features, n_cells);
    for c = 1:n_cells
        sel_test = test_mask & cell_label == c;
        if any(sel_test)
            m_test(:, c) = mean(features(:, sel_test), 2);
        end
    end

    % Skip the fold if any cell has empty test (very rare with balanced design)
    if any(isnan(m_train(:))) || any(isnan(m_test(:)))
        warning('Fold %d has empty cell(s); skipping', k);
        continue
    end

    % Optionally balance train means by subsampling (Fan convention) —
    % only affects the training half; test half stays unbalanced.
    if opts.balance
        cell_train_n = zeros(n_cells, 1);
        for c = 1:n_cells
            cell_train_n(c) = sum(train_mask & cell_label == c);
        end
        n_sub = min(cell_train_n);
        for c = 1:n_cells
            cand = find(train_mask & cell_label == c);
            sel = cand(randperm(numel(cand), n_sub));
            m_train(:, c) = mean(features(:, sel), 2);
        end
    end

    % Residual covariance for Mahalanobis weighting (training half, cell-mean centered)
    use_mahal = strcmp(opts.distance_metric, 'mahalanobis');
    if use_mahal
        train_idx = find(train_mask);
        resid = zeros(n_features, numel(train_idx), 'single');
        for jj = 1:numel(train_idx)
            c = cell_label(train_idx(jj));
            resid(:, jj) = features(:, train_idx(jj)) - m_train(:, c);
        end
        Sigma = covdiag(double(resid'));
        Sigma_inv = pinv(Sigma);
    end

    % Per-pair inner product: d²_cv(c1, c2) = d_train' [Σ⁻¹] d_test
    for c1 = 1:n_cells
        for c2 = 1:n_cells
            if c1 == c2
                rdm_per_fold(k, c1, c2) = 0;
                continue
            end
            d_train = double(m_train(:, c1) - m_train(:, c2));
            d_test  = double(m_test(:, c1)  - m_test(:, c2));
            if use_mahal
                rdm_per_fold(k, c1, c2) = d_train' * Sigma_inv * d_test;
            else
                rdm_per_fold(k, c1, c2) = d_train' * d_test;
            end
        end
    end
end

% Average across folds
rdm = squeeze(mean(rdm_per_fold, 1, 'omitnan'));

% Symmetrise (the estimator is symmetric in expectation; numerical drift only)
rdm = 0.5 * (rdm + rdm');

% Force exact zero on the diagonal (estimator unbiased -> 0; tiny drift only)
rdm(1:n_cells+1:end) = 0;


%% ----- nested helper: Ledoit-Wolf shrinkage (identical to Fan's covdiag) -----
function sigma = covdiag(x)
    [t, n] = size(x);
    meanx = mean(x);
    x = x - meanx(ones(t, 1), :);

    sample = (1/t) .* (x' * x);
    prior  = diag(diag(sample));

    d  = 1/n * norm(sample - prior, 'fro')^2;
    y  = x.^2;
    r2 = 1/n/t^2 * sum(sum(y' * y)) - 1/n/t * sum(sum(sample.^2));

    shrinkage = max(0, min(1, r2/d));
    sigma = shrinkage * prior + (1 - shrinkage) * sample;
end

end
