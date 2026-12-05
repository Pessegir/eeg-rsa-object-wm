function show_bootstrap_chung(boot_results, point_results)
% SHOW_BOOTSTRAP_CHUNG  Diagnostic plots for Stage 4 bootstrap.
%
%   show_bootstrap_chung(boot_results)                — bootstrap alone
%   show_bootstrap_chung(boot_results, point_results) — overlay Stage 3 point estimate

valid = ~isnan(boot_results.LGA_argmin);
lga = boot_results.LGA_argmin(valid);
lgs = boot_results.LGS_argmin(valid);

%% (a) scatter of all bootstrap (LGA, LGS) samples
figure('Name', 'Stage 4 — bootstrap scatter'); clf
scatter(lga, lgs, 8, [0.4 0.6 0.9], 'filled', 'MarkerFaceAlpha', 0.2);
hold on
% Marker for cohort point estimate (Stage 3) if provided
if nargin >= 2
    plot(point_results.LGA_best, point_results.LGS_best, 'rp', ...
        'MarkerSize', 14, 'MarkerFaceColor', 'r', 'LineWidth', 1.5);
    text(point_results.LGA_best + 3, point_results.LGS_best, ...
        sprintf('point estimate (%d°, %.2f)', point_results.LGA_best, point_results.LGS_best), ...
        'Color', 'r');
end
% 95% CI box
plot([boot_results.LGA_CI(1)  boot_results.LGA_CI(2)], ...
     [boot_results.LGS_median boot_results.LGS_median], 'k-', 'LineWidth', 2);
plot([boot_results.LGA_median boot_results.LGA_median], ...
     [boot_results.LGS_CI(1)  boot_results.LGS_CI(2)],  'k-', 'LineWidth', 2);
plot(boot_results.LGA_median, boot_results.LGS_median, 'ko', ...
    'MarkerSize', 10, 'LineWidth', 2);
% Reference lines for hypotheses
yl = ylim;
plot([0  0],  yl, 'k:');
plot([90 90], yl, 'k:');
text(2,   yl(2)*0.95, 'aligned (LGA=0°)',    'Color', [0.4 0.4 0.4]);
text(92,  yl(2)*0.95, 'orthogonal (LGA=90°)', 'Color', [0.4 0.4 0.4]);
xlabel('LGA (degrees)');
ylabel('LGS');
title(sprintf('Bootstrap scatter (n=%d resamples)', length(lga)));
xlim([0 180]); ylim([0 max(boot_results.opts.LGS_grid)]);

%% (b) LGA marginal histogram
figure('Name', 'Stage 4 — LGA distribution'); clf
hold on
histogram(lga, 'BinWidth', max(diff(boot_results.opts.LGA_grid_deg)), ...
    'FaceColor', [0.3 0.5 0.8], 'EdgeColor', 'none');
yl = ylim;
fill([boot_results.LGA_CI(1) boot_results.LGA_CI(2) boot_results.LGA_CI(2) boot_results.LGA_CI(1)], ...
     [0 0 yl(2) yl(2)], 'k', 'FaceAlpha', 0.08, 'EdgeColor', 'none');
plot([boot_results.LGA_median boot_results.LGA_median], yl, 'k-', 'LineWidth', 2);
plot([90 90], yl, 'r--', 'LineWidth', 1.5);
plot([0  0],  yl, 'r--', 'LineWidth', 1.5);
text(boot_results.LGA_median + 2, yl(2)*0.92, ...
    sprintf('median %.1f°', boot_results.LGA_median));
text(boot_results.LGA_CI(1)  + 2, yl(2)*0.82, sprintf('CI lo %.1f°', boot_results.LGA_CI(1)), 'FontSize', 9);
text(boot_results.LGA_CI(2)  + 2, yl(2)*0.82, sprintf('CI hi %.1f°', boot_results.LGA_CI(2)), 'FontSize', 9);
xlabel('LGA (degrees)');
ylabel('# bootstraps');
title(sprintf('LGA distribution: median %.1f°, %g%% CI [%.1f°, %.1f°]', ...
    boot_results.LGA_median, boot_results.opts.ci_pct(2)-boot_results.opts.ci_pct(1), ...
    boot_results.LGA_CI(1), boot_results.LGA_CI(2)));
xlim([0 180]);

%% (c) LGS marginal histogram
figure('Name', 'Stage 4 — LGS distribution'); clf
hold on
histogram(lgs, 'BinWidth', max(diff(boot_results.opts.LGS_grid)), ...
    'FaceColor', [0.8 0.5 0.3], 'EdgeColor', 'none');
yl = ylim;
fill([boot_results.LGS_CI(1) boot_results.LGS_CI(2) boot_results.LGS_CI(2) boot_results.LGS_CI(1)], ...
     [0 0 yl(2) yl(2)], 'k', 'FaceAlpha', 0.08, 'EdgeColor', 'none');
plot([boot_results.LGS_median boot_results.LGS_median], yl, 'k-', 'LineWidth', 2);
xlabel('LGS');
ylabel('# bootstraps');
title(sprintf('LGS distribution: median %.2f, %g%% CI [%.2f, %.2f]', ...
    boot_results.LGS_median, boot_results.opts.ci_pct(2)-boot_results.opts.ci_pct(1), ...
    boot_results.LGS_CI(1), boot_results.LGS_CI(2)));

%% Summary print
fprintf('\nStage 4 bootstrap summary:\n');
fprintf('  Valid resamples:    %d / %d\n', boot_results.n_valid, boot_results.opts.n_bootstraps);
fprintf('  LGA median %.1f°    %g%% CI [%.1f°, %.1f°]    width %.1f°\n', ...
    boot_results.LGA_median, ...
    boot_results.opts.ci_pct(2) - boot_results.opts.ci_pct(1), ...
    boot_results.LGA_CI(1), boot_results.LGA_CI(2), ...
    diff(boot_results.LGA_CI));
fprintf('  LGS median %.2f     %g%% CI [%.2f, %.2f]    width %.2f\n', ...
    boot_results.LGS_median, ...
    boot_results.opts.ci_pct(2) - boot_results.opts.ci_pct(1), ...
    boot_results.LGS_CI(1), boot_results.LGS_CI(2), ...
    diff(boot_results.LGS_CI));

% Interpret LGA CI
if boot_results.LGA_CI(1) > 20 && boot_results.LGA_CI(2) < 160
    fprintf('\n  LGA CI excludes 0° / 180° (aligned) — supports orthogonal-coding hypothesis.\n');
else
    fprintf('\n  LGA CI overlaps an aligned-coding region — orthogonality is NOT confidently supported.\n');
end
