function show_two_axis_decoding(results, cohort_rdm)
% SHOW_TWO_AXIS_DECODING  Diagnostic plots for Stage 6.

cell_labels = {'Real-Enc', 'Real-D1', 'Real-D2', 'CF-Enc', 'CF-D1', 'CF-D2'};

%% (a) the two model RDMs
figure('Name', 'Stage 6 — model RDMs'); clf
subplot(1, 2, 1);
imagesc(results.M_time); axis square; colorbar;
set(gca, 'XTick', 1:6, 'XTickLabel', cell_labels, 'XTickLabelRotation', 30, ...
         'YTick', 1:6, 'YTickLabel', cell_labels);
title('M_{time}  (|t_i - t_j|)');

subplot(1, 2, 2);
imagesc(results.M_category); axis square; colorbar;
set(gca, 'XTick', 1:6, 'XTickLabel', cell_labels, 'XTickLabelRotation', 30, ...
         'YTick', 1:6, 'YTickLabel', cell_labels);
title('M_{category}  (|c_i - c_j|)');
sgtitle(sprintf('Marginal model RDMs (corr = %.4f \\approx 0 by design)', ...
    results.model_corr));

%% (b) bar chart of betas
figure('Name', 'Stage 6 — joint LME coefficients'); clf
bar([1 2], [results.beta_time, results.beta_category], 'FaceColor', [0.4 0.6 0.8], 'EdgeColor', 'none');
hold on
errorbar([1 2], [results.beta_time, results.beta_category], ...
    [results.se_time, results.se_category], 'k', 'LineStyle', 'none', 'LineWidth', 1.5);
set(gca, 'XTick', [1 2], 'XTickLabel', {'\beta_{time}', '\beta_{category}'});
ylabel('coefficient ± SE');
title(sprintf('Joint LME coefficients (n=%d subj)', results.n_subj));
yl = ylim;
text(1, yl(2)*0.92, sprintf('p = %.2g', results.p_time),     'HorizontalAlignment', 'center');
text(2, yl(2)*0.92, sprintf('p = %.2g', results.p_category), 'HorizontalAlignment', 'center');

%% (c) neural cohort-mean alongside both model RDMs
if nargin >= 2
    neural_mean = squeeze(mean(cohort_rdm.rdm, 1, 'omitnan'));

    figure('Name', 'Stage 6 — neural RDM vs both model RDMs'); clf
    subplot(1, 3, 1);
    imagesc(neural_mean); axis square; colorbar;
    set(gca, 'XTick', 1:6, 'XTickLabel', cell_labels, 'XTickLabelRotation', 30, ...
             'YTick', 1:6, 'YTickLabel', cell_labels);
    title('Cohort-mean neural RDM');

    subplot(1, 3, 2);
    imagesc(results.M_time); axis square; colorbar;
    set(gca, 'XTick', 1:6, 'XTickLabel', cell_labels, 'XTickLabelRotation', 30, ...
             'YTick', 1:6, 'YTickLabel', cell_labels);
    title(sprintf('M_{time}  (β=%.3f, p=%.2g)', results.beta_time, results.p_time));

    subplot(1, 3, 3);
    imagesc(results.M_category); axis square; colorbar;
    set(gca, 'XTick', 1:6, 'XTickLabel', cell_labels, 'XTickLabelRotation', 30, ...
             'YTick', 1:6, 'YTickLabel', cell_labels);
    title(sprintf('M_{category}  (β=%.3f, p=%.2g)', results.beta_category, results.p_category));
end
