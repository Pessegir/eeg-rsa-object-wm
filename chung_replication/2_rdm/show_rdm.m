function show_rdm(cohort_rdm)
% SHOW_RDM  Diagnostic plots for the Stage-2 Mahalanobis RDM output.
%
%   show_rdm(cohort_rdm)
%
% Plots:
%   (a) Cohort-mean RDM heatmap (6 × 6) — primary sanity check
%   (b) Per-subject RDM heatmaps (small multiples) — spot inhomogeneous subjects
%   (c) Within-block vs between-block distances (Real-internal, CF-internal,
%       cross-condition) per subject

labels  = cohort_rdm.cell_labels;
rdm     = cohort_rdm.rdm;            % (n_subj × n_cells × n_cells)
mean_rdm = cohort_rdm.mean_rdm;
n_subj  = size(rdm, 1);
n_cells = size(rdm, 2);

%% (a) cohort-mean RDM heatmap
figure('Name', 'Stage 2 — cohort-mean Mahalanobis RDM'); clf
imagesc(mean_rdm); axis square; colorbar;
set(gca, 'XTick', 1:n_cells, 'XTickLabel', labels, 'XTickLabelRotation', 30);
set(gca, 'YTick', 1:n_cells, 'YTickLabel', labels);
title(sprintf('Cohort-mean Mahalanobis RDM (n=%d subj)', n_subj));
colormap(parula);

%% (b) per-subject small multiples
cols = ceil(sqrt(n_subj));
rows = ceil(n_subj / cols);
figure('Name', 'Stage 2 — per-subject RDMs'); clf
clim_max = prctile(rdm(:), 95);
for i = 1:n_subj
    subplot(rows, cols, i);
    imagesc(squeeze(rdm(i, :, :)), [0, clim_max]);
    axis square; axis off;
    title(sprintf('S%d', cohort_rdm.sub_nums(i)), 'FontSize', 8);
end
colormap(parula);
sgtitle(sprintf('Per-subject RDMs (common color limit 0..%.2f)', clim_max));

%% (c) within / between block distances per subject
% Block masks
within_real_mask = false(n_cells);
within_real_mask(1:3, 1:3) = true;
within_real_mask = within_real_mask & ~eye(n_cells, 'logical');

within_cf_mask = false(n_cells);
within_cf_mask(4:6, 4:6) = true;
within_cf_mask = within_cf_mask & ~eye(n_cells, 'logical');

between_mask = false(n_cells);
between_mask(1:3, 4:6) = true;
between_mask(4:6, 1:3) = true;

dist_within_real = zeros(n_subj, 1);
dist_within_cf   = zeros(n_subj, 1);
dist_between     = zeros(n_subj, 1);
for i = 1:n_subj
    r = squeeze(rdm(i, :, :));
    dist_within_real(i) = mean(r(within_real_mask));
    dist_within_cf(i)   = mean(r(within_cf_mask));
    dist_between(i)     = mean(r(between_mask));
end

figure('Name', 'Stage 2 — block-mean distances'); clf
mu  = [mean(dist_within_real), mean(dist_within_cf), mean(dist_between)];
sem = [std(dist_within_real), std(dist_within_cf), std(dist_between)] / sqrt(n_subj);
bar(mu, 'FaceColor', [0.4 0.6 0.8], 'EdgeColor', 'none'); hold on;
errorbar(1:3, mu, sem, 'k', 'LineStyle', 'none', 'LineWidth', 1.5);
set(gca, 'XTick', 1:3, 'XTickLabel', {'within-Real', 'within-CF', 'between (Real↔CF)'});
ylabel('Mean Mahalanobis distance');
title(sprintf('Block-mean distances (mean \\pm SEM, n=%d subj)', n_subj));

fprintf('\nDiagnostic summary:\n');
fprintf('  Within-Real:  %.2f ± %.2f\n', mean(dist_within_real), std(dist_within_real));
fprintf('  Within-CF:    %.2f ± %.2f\n', mean(dist_within_cf),   std(dist_within_cf));
fprintf('  Between:      %.2f ± %.2f\n', mean(dist_between),     std(dist_between));
fprintf('  Between / within ratio: %.2f\n', ...
    mean(dist_between) / mean([dist_within_real; dist_within_cf]));
