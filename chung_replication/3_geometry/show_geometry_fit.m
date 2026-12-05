function show_geometry_fit(results, cohort_rdm)
% SHOW_GEOMETRY_FIT  Diagnostic plots for Stage 3 (LGA, LGS) sweep.
%
%   show_geometry_fit(results)              — sweep + landscape only
%   show_geometry_fit(results, cohort_rdm)  — additionally compare model vs neural RDMs

%% (a) neg-logL landscape over (LGA, LGS)
figure('Name', 'Stage 3 — (LGA, LGS) landscape'); clf
imagesc(results.LGS_grid, results.LGA_grid_deg, results.neg_logL);
set(gca, 'YDir', 'normal');
xlabel('LGS (category / time scale)');
ylabel('LGA (degrees) — angle between category and time axes');
colorbar
title(sprintf('Negative log-likelihood landscape  (n=%d subj)', results.n_subj));
hold on
% Argmin
plot(results.LGS_best, results.LGA_best, 'wo', 'MarkerSize', 14, 'LineWidth', 2);
plot(results.LGS_best, results.LGA_best, 'k.', 'MarkerSize', 14);
% Canonical hypothesis points
hp = results.hypothesis;
plot(hp.aligned.LGS,    0,  'wx', 'MarkerSize', 10, 'LineWidth', 2);
plot(hp.orthogonal.LGS, 90, 'wx', 'MarkerSize', 10, 'LineWidth', 2);
text(hp.aligned.LGS    + 0.05, 5,  'aligned',    'Color', 'w');
text(hp.orthogonal.LGS + 0.05, 95, 'orthogonal', 'Color', 'w');
text(results.LGS_best + 0.05, results.LGA_best + 5, ...
    sprintf('best (%d°, %.2f)', results.LGA_best, results.LGS_best), 'Color', 'k');

%% (b) marginal: best LGS at each LGA — to see the LGA preference clearly
[best_per_lga, ~] = min(results.neg_logL, [], 2);
figure('Name', 'Stage 3 — LGA marginal'); clf
plot(results.LGA_grid_deg, best_per_lga, 'b-', 'LineWidth', 2); hold on
yl = ylim;
plot([0  0],  yl, 'k:', 'LineWidth', 1);
plot([90 90], yl, 'k:', 'LineWidth', 1);
text(2,  yl(1) + 0.92 * diff(yl), sprintf('aligned\nΔAIC=%.2f', hp.aligned.delta_AIC), ...
    'Color', 'k');
text(92, yl(1) + 0.92 * diff(yl), sprintf('orthogonal\nΔAIC=%.2f', hp.orthogonal.delta_AIC), ...
    'Color', 'k');
xlabel('LGA (degrees)');
ylabel('best negative log-likelihood (across LGS)');
title('LGA marginal — best LGS per angle');

%% (c) model vs neural cohort-mean RDMs side by side
if nargin >= 2
    % Cohort-mean neural RDM
    mean_neural = squeeze(mean(cohort_rdm.rdm, 1, 'omitnan'));
    % Best-fit model RDM (z-scored as fit does)
    best_model = simulate_perceptual_semantic_RDM_2by3( ...
        results.LGS_best, deg2rad(results.LGA_best));

    labels = cohort_rdm.cell_labels;
    figure('Name', 'Stage 3 — neural vs best-fit model RDM'); clf
    subplot(1, 2, 1);
    imagesc(mean_neural); axis square; colorbar;
    set(gca, 'XTick', 1:6, 'XTickLabel', labels, 'XTickLabelRotation', 30, ...
             'YTick', 1:6, 'YTickLabel', labels);
    title('Cohort-mean neural RDM (Stage 2)');

    subplot(1, 2, 2);
    imagesc(best_model); axis square; colorbar;
    set(gca, 'XTick', 1:6, 'XTickLabel', labels, 'XTickLabelRotation', 30, ...
             'YTick', 1:6, 'YTickLabel', labels);
    title(sprintf('Best-fit model RDM  (LGA=%d°, LGS=%.2f)', ...
        results.LGA_best, results.LGS_best));
end

%% Print summary
fprintf('\nStage 3 summary:\n');
fprintf('  Best-fit:           LGA = %d°, LGS = %.2f, neg_logL = %.2f\n', ...
    results.LGA_best, results.LGS_best, results.neg_logL_best);
fprintf('  Aligned hypothesis: LGA = 0°,  LGS = %.2f, ΔAIC = %.2f\n', ...
    hp.aligned.LGS, hp.aligned.delta_AIC);
fprintf('  Orthogonal hypoth.: LGA = 90°, LGS = %.2f, ΔAIC = %.2f\n', ...
    hp.orthogonal.LGS, hp.orthogonal.delta_AIC);
fprintf('  (ΔAIC = 0 at best; smaller = better; ≥10 = strong evidence against.)\n');
if hp.aligned.delta_AIC > hp.orthogonal.delta_AIC
    fprintf('  Verdict: orthogonal model is favoured over aligned by ΔΔAIC = %.2f\n', ...
        hp.aligned.delta_AIC - hp.orthogonal.delta_AIC);
else
    fprintf('  Verdict: aligned model is favoured over orthogonal by ΔΔAIC = %.2f\n', ...
        hp.orthogonal.delta_AIC - hp.aligned.delta_AIC);
end
