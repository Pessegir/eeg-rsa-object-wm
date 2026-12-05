function show_ingest(sub_or_cohort)
% SHOW_INGEST  Diagnostic plots for a Stage-1 ingest output.
%
%   show_ingest(S)        — single subject struct from load_subject_eeg
%   show_ingest(cohort)   — cohort struct from ingest_cohort
%
% Plots:
%   (a) Cell-N bar chart per cell (1..6)
%   (b) Contra-minus-ipsi grand-average waveform per condition (recreates the
%       shape of Chung Fig 3A — Real should be more negative than CF in the
%       CDA windows)
%   (c) Heatmap of pairwise cell-mean Euclidean distances (sanity check that
%       the 6×6 structure has signal)

is_cohort = isfield(sub_or_cohort, 'subs');
if is_cohort
    cohort = sub_or_cohort;
    fprintf('Diagnostic plots for cohort of %d subjects\n', cohort.n_subj);
else
    % Wrap a single subject into a 1-element cohort. Build fields one at a
    % time — struct(...) with cell-valued args would try to broadcast.
    single = sub_or_cohort;
    cohort = struct();
    cohort.subs                    = single;
    cohort.n_subj                  = 1;
    cohort.common_pair_labels      = single.pair_labels;
    cohort.common_window_edges     = single.window_edges;
    cohort.common_window_centers   = single.window_centers;
    cohort.common_cell_labels_text = single.cell_labels_text;
end

n_subj = cohort.n_subj;
labels = cohort.common_cell_labels_text;

%% (a) Cell N per subject
cell_n = zeros(n_subj, 6);
for i = 1:n_subj
    s = cohort.subs(i);
    for c = 1:6
        cell_n(i, c) = sum(s.cell_label == c);
    end
end

figure('Name', 'Stage 1 diagnostic — cell counts'); clf
bar(cell_n', 'stacked');
set(gca, 'XTick', 1:6, 'XTickLabel', labels);
ylabel('# (trial, window) examples'); xlabel('Cell');
title(sprintf('Cell counts (stacked across %d subj). Mean per subj: %.1f', ...
    n_subj, mean(cell_n(:))));
legend(arrayfun(@(s) sprintf('S%d', s.sub_num), cohort.subs, 'uni', 0), ...
    'Location', 'eastoutside');

%% (b) Lateralized contra-ipsi waveform per condition (Chung Fig 3A style)
% Reload raw lat_data via re-running the lateralization on each subject's
% stored features... cannot do that since we discarded the time-resolved
% lat_data. Skip if features only. Instead, plot mean feature-vector magnitude
% per cell as a coarse stand-in.
figure('Name', 'Stage 1 diagnostic — cell-mean feature norms'); clf
cell_mean_norms = zeros(n_subj, 6);
for i = 1:n_subj
    s = cohort.subs(i);
    for c = 1:6
        mask = s.cell_label == c;
        if any(mask)
            cell_mean_feat = mean(s.features(:, mask), 2);   % (n_features × 1)
            cell_mean_norms(i, c) = norm(cell_mean_feat);
        end
    end
end
mu  = mean(cell_mean_norms, 1);
if n_subj > 1
    sem = std(cell_mean_norms, 0, 1) ./ sqrt(n_subj);
else
    sem = zeros(1, 6);
end
bar(mu, 'FaceColor', [0.4 0.6 0.8], 'EdgeColor', 'none'); hold on;
if n_subj > 1
    errorbar(1:6, mu, sem, 'k', 'LineStyle', 'none', 'LineWidth', 1.5, 'CapSize', 10);
end
set(gca, 'XTick', 1:6, 'XTickLabel', labels);
ylabel('||cell-mean feature vector||');
if n_subj > 1
    title(sprintf('Cell-mean feature norms (mean \\pm SEM, n=%d subj)', n_subj));
else
    title(sprintf('Cell-mean feature norms (subject %d)', cohort.subs(1).sub_num));
end

%% (c) Pairwise Euclidean distances between cell means (cohort-mean RDM)
% Grand-mean RDM by averaging the (cell × cell) Euclidean distance matrix
% across subjects.
rdm_per_subj = zeros(n_subj, 6, 6);
for i = 1:n_subj
    s = cohort.subs(i);
    cell_means = zeros(s.n_features, 6);
    for c = 1:6
        mask = s.cell_label == c;
        if any(mask)
            cell_means(:, c) = mean(s.features(:, mask), 2);
        end
    end
    rdm = squareform(pdist(cell_means'));         % (6 × 6) Euclidean
    rdm_per_subj(i, :, :) = rdm;
end
mean_rdm = squeeze(mean(rdm_per_subj, 1));

figure('Name', 'Stage 1 diagnostic — cohort-mean cell RDM'); clf
imagesc(mean_rdm);
axis square; colorbar;
set(gca, 'XTick', 1:6, 'XTickLabel', labels, 'XTickLabelRotation', 30);
set(gca, 'YTick', 1:6, 'YTickLabel', labels);
title(sprintf('Cohort-mean cell × cell Euclidean RDM (n=%d subj)', n_subj));
colormap(parula);

% Print summary
fprintf('\nDiagnostic summary:\n');
fprintf('  Cell N per subject (mean ± sd):\n');
for c = 1:6
    fprintf('    %s: %.1f ± %.1f\n', labels{c}, mean(cell_n(:, c)), std(cell_n(:, c)));
end
fprintf('  Cohort-mean RDM range: %.2f to %.2f\n', min(mean_rdm(:)), max(mean_rdm(:)));
fprintf('  Mean within-condition distance:  %.2f\n', ...
    mean([mean_rdm(1,2) mean_rdm(1,3) mean_rdm(2,3) mean_rdm(4,5) mean_rdm(4,6) mean_rdm(5,6)]));
fprintf('  Mean between-condition distance: %.2f\n', ...
    mean(reshape(mean_rdm(1:3, 4:6), 1, [])));
