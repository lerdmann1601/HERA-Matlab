function [h_fig_hist_thr, h_fig_hist_raw] = threshold_distributions(all_bootstat_d, all_bootstat_rel, d_vals_all, rel_vals_all, d_thresh, rel_thresh, rel_thresh_b, selected_B, metric_names, styles, lang, graphics_dir, config)
% THRESHOLD_DISTRIBUTIONS - Generates histograms for Bootstrap Thresholds and Raw Effect Sizes.
%
% Syntax:
%   [h_fig_hist_thr, h_fig_hist_raw] = threshold_distributions(all_bootstat_d, all_bootstat_rel, d_vals_all, ...
%       rel_vals_all, d_thresh, rel_thresh, rel_thresh_b, selected_B, metric_names, styles, lang, graphics_dir, config)
%
% Description:
%   This function creates two figures to visualize the distribution of effect sizes and thresholds:
%   1. Bootstrap Threshold Distribution: Pure probability histograms of the bootstrapped medians
%      for |Cliff's Delta| (in [0, 1]) and Relative Difference (in [0, 2]) with threshold markers.
%   2. Raw Effect Size Distribution: Pure probability histograms of the raw pairwise effect
%      magnitudes (|Cliff's Delta| in [0, 1] and Relative Difference in [0, 2]), invariant to
%      dataset column order.
%
%   Both figures share flush domain-aligned equal-width bins via plot_domain_histogram so
%   boundary bars are unbiased, stay strictly inside mathematical bounds, and remain visually
%   consistent across both threshold and raw effect size figures.
%
%   Both plots are saved to the 'Threshold_Analysis' subdirectory within graphics_dir.
%
% Inputs:
%   all_bootstat_d   - Cell array of bootstrap distributions for Cliff's Delta.
%   all_bootstat_rel - Cell array of bootstrap distributions for Relative Difference.
%   d_vals_all       - Matrix of all raw Cliff's Delta values.
%   rel_vals_all     - Matrix of all raw Relative Difference values.
%   d_thresh         - Vector of final Cliff's Delta thresholds.
%   rel_thresh       - Vector of final Relative Difference thresholds (max of bootstrap and SEM).
%   rel_thresh_b     - Vector of pure bootstrap thresholds for Relative Difference.
%   selected_B       - Number of bootstrap repetitions used.
%   metric_names     - Cell array of metric names.
%   styles           - Struct with plot styling information.
%   lang             - Language package loaded from a JSON file.
%   graphics_dir     - Directory where plots should be saved.
%   config           - Configuration struct (for timestamp).
%
% Outputs:
%   h_fig_hist_thr   - Handle to the bootstrap threshold distribution figure.
%   h_fig_hist_raw   - Handle to the raw effect size distribution figure.
%
% Author: Lukas von Erdmannsdorff

% Create a dedicated subfolder for the threshold analysis plots.
subfolder_thresholds = fullfile(graphics_dir, 'Threshold_Analysis');
if ~exist(subfolder_thresholds, 'dir')
    mkdir(subfolder_thresholds);
end

ts = config.timestamp;

% Save current global font defaults and restore them automatically on exit.
orig_axes_font = get(0, 'DefaultAxesFontName');
orig_text_font = get(0, 'DefaultTextFontName');
cleanup_defaults = onCleanup(@() set(0, ...
    'DefaultAxesFontName', orig_axes_font, ...
    'DefaultTextFontName', orig_text_font));

% Use the passed global styles.
set(0, 'DefaultAxesFontName', 'Arial');
set(0, 'DefaultTextFontName', 'Arial');

num_metrics = numel(metric_names);
effect_type_names = {'Cliff''s Delta', 'Rel Diff'};

% Expand width gently if long metric names appear in a multi-column subplot grid.
max_metric_len = max(cellfun(@strlength, metric_names));
scale_w_grid = max(1.0, (num_metrics * (max_metric_len + 16)) / 105);

%% Plot 1: Histogram Distribution of Bootstrap Thresholds
% Create the figure.
h_fig_hist_thr = figure('Name', lang.plots.titles.threshold_dist_name, 'Color', styles.colors.background, 'Visible', 'off');
HERA.plot.set_figure_size(h_fig_hist_thr, scale_w_grid, 1.0);

% Dynamic tiled layout
tcl_thr = tiledlayout(2, num_metrics, 'TileSpacing', 'compact', 'Padding', 'compact');
sgtitle_str = sprintf([lang.plots.titles.threshold_dist '\n'], selected_B);
title(tcl_thr, sgtitle_str, 'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text);

% Loop for the top row (|Cliff's Delta|).
for metric_idx = 1:num_metrics
    ax = nexttile;
    bootstat_d = all_bootstat_d{metric_idx};
    % Filter non-finite bootstrap draws and take magnitudes to align with |Cliff's Delta|.
    data_clean = abs(bootstat_d(isfinite(bootstat_d)));
    thr_pts = d_thresh(metric_idx);
    thr_pts = thr_pts(isfinite(thr_pts));

    plot_domain_histogram(ax, data_clean, styles.colors.delta_face, styles, [0, 1], 0.02, thr_pts);

    % Overlay bootstrap threshold indicator (flip label side near right axis edge to avoid clipping).
    if isfinite(d_thresh(metric_idx))
        hold(ax, 'on');
        xl = xlim(ax);
        valign = 'top';
        if (xl(2) - d_thresh(metric_idx)) < 0.12 * max(eps, xl(2) - xl(1))
            valign = 'bottom';
        end
        xline(ax, d_thresh(metric_idx), '--', 'Color', styles.colors.holm_threshold, 'LineWidth', 2);
        text(ax, d_thresh(metric_idx), 1, sprintf(lang.plots.misc.boot_thr, d_thresh(metric_idx)), ...
            'Color', styles.colors.holm_threshold, 'VerticalAlignment', valign, ...
            'HorizontalAlignment', 'right', 'Rotation', 90, 'FontSize', styles.font.tick);
        hold(ax, 'off');
    end

    title(ax, sprintf('%s - %s', metric_names{metric_idx}, effect_type_names{1}), 'FontSize', styles.font.label, ...
        'Color', styles.colors.text, 'Interpreter', 'none');
    ylabel(ax, lang.plots.ylabels.rel_frequency, 'FontSize', styles.font.label, 'Color', styles.colors.text);
    xlabel(ax, lang.plots.xlabels.median_delta, 'FontSize', styles.font.label, 'Color', styles.colors.text);
end

% Loop for the bottom row (Relative Difference).
for metric_idx = 1:num_metrics
    ax = nexttile;
    bootstat_rel = all_bootstat_rel{metric_idx};
    data_clean = bootstat_rel(isfinite(bootstat_rel));

    % Check whether the SEM lower bound overrides the pure bootstrap threshold.
    has_sem_override = isfinite(rel_thresh(metric_idx)) && ...
        (~isfinite(rel_thresh_b(metric_idx)) || rel_thresh(metric_idx) > rel_thresh_b(metric_idx));

    % Collect active threshold values so the x-axis span always covers all plotted indicator lines.
    if has_sem_override
        thr_pts = [rel_thresh_b(metric_idx), rel_thresh(metric_idx)];
    else
        thr_pts = rel_thresh_b(metric_idx);
    end
    thr_pts = thr_pts(isfinite(thr_pts));

    plot_domain_histogram(ax, data_clean, styles.colors.rel_face, styles, [0, 2], 0.05, thr_pts);

    % Overlay bootstrap and (when active) SEM threshold indicators.
    xl = xlim(ax);
    hold(ax, 'on');
    if isfinite(rel_thresh_b(metric_idx))
        valign_b = 'top';
        if (xl(2) - rel_thresh_b(metric_idx)) < 0.12 * max(eps, xl(2) - xl(1))
            valign_b = 'bottom';
        end
        xline(ax, rel_thresh_b(metric_idx), '--', 'Color', styles.colors.holm_threshold, 'LineWidth', 2);
        text(ax, rel_thresh_b(metric_idx), 1, sprintf(lang.plots.misc.boot_thr, rel_thresh_b(metric_idx)), ...
            'Color', styles.colors.holm_threshold, 'VerticalAlignment', valign_b, ...
            'HorizontalAlignment', 'right', 'Rotation', 90, 'FontSize', styles.font.tick);
    end
    if has_sem_override
        valign_s = 'top';
        if (xl(2) - rel_thresh(metric_idx)) < 0.12 * max(eps, xl(2) - xl(1))
            valign_s = 'bottom';
        end
        xline(ax, rel_thresh(metric_idx), '--', 'Color', styles.colors.sem_threshold, 'LineWidth', 2);
        text(ax, rel_thresh(metric_idx), 1, sprintf(lang.plots.misc.sem_thr, rel_thresh(metric_idx)), ...
            'Color', styles.colors.sem_threshold, 'VerticalAlignment', valign_s, ...
            'HorizontalAlignment', 'right', 'Rotation', 90, 'FontSize', styles.font.tick, 'FontWeight', 'bold');
    end
    hold(ax, 'off');

    title(ax, sprintf('%s - %s', metric_names{metric_idx}, effect_type_names{2}), ...
        'FontSize', styles.font.label, 'Color', styles.colors.text, 'Interpreter', 'none');
    xlabel(ax, lang.plots.xlabels.median_rel_diff, 'FontSize', styles.font.label, 'Color', styles.colors.text);
    ylabel(ax, lang.plots.ylabels.rel_frequency, 'FontSize', styles.font.label, 'Color', styles.colors.text);
end
% Save graphic with padding.
[~, fName, fExt] = fileparts(lang.files.dist_bootstrap_thresholds);
filename = fullfile(subfolder_thresholds, [fName, '_', ts, fExt]);
drawnow;
exportgraphics(h_fig_hist_thr, filename, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
fprintf([lang.thresholds.histogram_plot_saved '\n'], filename);

%% Plot 2: Histogram Distribution of Raw Effect Sizes
% Creates the figure.
h_fig_hist_raw = figure('Name', lang.plots.titles.raw_effect_dist_name, 'Color', styles.colors.background, 'Visible', 'off');
HERA.plot.set_figure_size(h_fig_hist_raw, scale_w_grid, 1.0);

% Dynamic tiled layout
tcl_thr = tiledlayout(2, num_metrics, 'TileSpacing', 'compact', 'Padding', 'compact');
sgtitle_str = sprintf([lang.plots.titles.raw_effect_dist '\n']);
title(tcl_thr, sgtitle_str, 'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text);

% Loop for the top row (|Cliff's Delta|).
for metric_idx = 1:num_metrics
    ax = nexttile;
    % Use |Cliff's Delta| so the unlabeled pooled pairwise distribution is invariant to
    % arbitrary dataset column order (since d(i,j) = -d(j,i)) and directly aligns with d_thresh.
    data = abs(d_vals_all(:, metric_idx));
    data_clean = data(isfinite(data));

    plot_domain_histogram(ax, data_clean, styles.colors.delta_face, styles, [0, 1], 0.05);

    % Final axis properties.
    title(ax, sprintf('%s - %s', metric_names{metric_idx}, effect_type_names{1}), 'FontSize', styles.font.label, ...
        'Color', styles.colors.text, 'Interpreter', 'none');
    ylabel(ax, lang.plots.ylabels.rel_frequency, 'FontSize', styles.font.label, 'Color', styles.colors.text);
    xlabel(ax, '|Cliff''s Delta|', 'FontSize', styles.font.label, 'Color', styles.colors.text);
end

% Loop for the bottom row (Relative Difference).
for metric_idx = 1:num_metrics
    ax = nexttile;
    data = rel_vals_all(:, metric_idx);
    data_clean = data(isfinite(data));

    plot_domain_histogram(ax, data_clean, styles.colors.rel_face, styles, [0, 2], 0.1);

    % Final axis properties.
    title(ax, sprintf('%s - %s', metric_names{metric_idx}, effect_type_names{2}), ...
        'FontSize', styles.font.label, 'Color', styles.colors.text, 'Interpreter', 'none');
    xlabel(ax, 'Relative Difference', 'FontSize', styles.font.label, 'Color', styles.colors.text);
    ylabel(ax, lang.plots.ylabels.rel_frequency, 'FontSize', styles.font.label, 'Color', styles.colors.text);
end

% Save graphic with padding.
[~, fName, fExt] = fileparts(lang.files.dist_raw_effects);
filename = fullfile(subfolder_thresholds, [fName, '_', ts, fExt]);
drawnow;
exportgraphics(h_fig_hist_raw, filename, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
fprintf([lang.thresholds.effects_plot_saved '\n'], filename);
end

function plot_domain_histogram(ax, data_clean, face_color, styles, domain_bounds, const_bin_width, extra_points)
% PLOT_DOMAIN_HISTOGRAM - Renders a probability histogram with flush, domain-aligned equal-width bins.
%
% Syntax:
%   plot_domain_histogram(ax, data_clean, face_color, styles, domain_bounds, const_bin_width, extra_points)
%
% Description:
%   Constructs bin edges strictly aligned to the natural domain [L, U] (e.g., [0, 1] for
%   |Cliff's Delta| and [0, 2] for ratio-scale Relative Difference) rather than tick-centered
%   bins. This prevents impossible-region overhangs (< 0 or > 1) and avoids the factor-of-2
%   effective-width bias on boundary bars while ensuring every valid observation (including
%   exact boundary values L and U) is captured via linspace endpoint precision.
%
% Inputs:
%   ax              - Target axes handle.
%   data_clean      - Vector of finite numeric values to bin.
%   face_color      - 1x3 RGB color vector for the histogram bars.
%   styles          - Style definitions struct (edge color, grid, fonts, text color).
%   domain_bounds   - 1x2 vector [L, U] giving the nominal mathematical domain.
%   const_bin_width - Fallback bin width used when data (and extra_points) are constant.
%   extra_points    - (Optional) Additional finite x-values (e.g., thresholds) to keep in view.

if nargin < 7 || isempty(extra_points)
    extra_points = [];
else
    extra_points = extra_points(isfinite(extra_points));
end

domain_min = domain_bounds(1);
domain_max = domain_bounds(2);
unique_data = unique(data_clean);
all_pts = [data_clean(:); extra_points(:)];

hold(ax, 'on');
if isempty(unique_data)
    % Case 1: No finite data available -> render empty bounded axes safely.
    xlim(ax, [domain_min, domain_max]);
    xticks(ax, linspace(domain_min, domain_max, 3));
elseif (max(all_pts) - min(all_pts)) <= 1e-6
    % Case 2: Constant or near-constant data (and thresholds) -> single flush bin inside domain.
    val_lo = min(all_pts);
    val_hi = max(all_pts);
    bin_center = (val_lo + val_hi) / 2;
    eff_min = min(domain_min, val_lo);
    eff_max = max(domain_max, val_hi);
    w = min(const_bin_width, eff_max - eff_min);
    if w <= 0, w = 0.05; end

    if bin_center - w/2 < eff_min
        edge_lo = eff_min;
        edge_hi = min(eff_max, eff_min + w);
    elseif bin_center + w/2 > eff_max
        edge_hi = eff_max;
        edge_lo = max(eff_min, eff_max - w);
    else
        edge_lo = bin_center - w/2;
        edge_hi = bin_center + w/2;
    end
    edge_lo = min(edge_lo, val_lo);
    edge_hi = max(edge_hi, val_hi);
    if edge_hi <= edge_lo, edge_hi = edge_lo + w; end

    histogram(ax, data_clean, 'BinEdges', [edge_lo, edge_hi], 'Normalization', 'probability', ...
        'FaceColor', face_color, 'EdgeColor', styles.colors.bar_edge);
    xlim(ax, [eff_min, eff_max]);
    xticks(ax, unique(sort([eff_min, (eff_min + eff_max)/2, eff_max])));
else
    % Case 3: Standard distribution -> choose a clean {1, 2, 5} * 10^k bin width so bin edges
    % align flush to domain boundaries (0, 1, 2) with identical width across all bars.
    min_val = min(all_pts);
    max_val = max(all_pts);
    data_range = max_val - min_val;

    num_bins_target = 5;
    raw_step = data_range / num_bins_target;
    power = 10^floor(log10(raw_step));
    norm_step = raw_step / power;
    if norm_step < 1.5
        nice_step = 1 * power;
    elseif norm_step < 3.5
        nice_step = 2 * power;
    elseif norm_step < 7
        nice_step = 5 * power;
    else
        nice_step = 10 * power;
    end

    % Align bin boundaries to clean multiples of nice_step while respecting domain bounds
    % whenever the data stays inside [domain_min, domain_max].
    bin_min = floor(min_val / nice_step) * nice_step;
    bin_max = ceil(max_val / nice_step) * nice_step;
    if min_val >= domain_min
        bin_min = max(domain_min, bin_min);
    end
    if max_val <= domain_max
        bin_max = min(domain_max, bin_max);
    end

    % Guarantee bin_min <= min_val and bin_max >= max_val with at least one full bin.
    if bin_min > min_val, bin_min = bin_min - nice_step; end
    if bin_max < max_val, bin_max = bin_max + nice_step; end
    if bin_max <= bin_min, bin_max = bin_min + nice_step; end

    % Use linspace so first and last edges match bin_min and bin_max bit-identically
    % (prevents IEEE-754 colon drift from dropping exact boundary observations like 0 or 1).
    n_bins = max(1, round((bin_max - bin_min) / nice_step));
    bin_edges = linspace(bin_min, bin_max, n_bins + 1);
    bin_edges(1) = min(bin_edges(1), min_val);
    bin_edges(end) = max(bin_edges(end), max_val);

    histogram(ax, data_clean, 'BinEdges', bin_edges, 'Normalization', 'probability', ...
        'FaceColor', face_color, 'EdgeColor', styles.colors.bar_edge);

    xlim(ax, [bin_edges(1), bin_edges(end)]);
    if numel(bin_edges) <= 11
        xticks(ax, bin_edges);
    else
        % Thin ticks cleanly when > 10 bins occur so x-axis labels never collide.
        tick_step = ceil((numel(bin_edges) - 1) / 8);
        ticks = bin_edges(1:tick_step:end);
        if abs(ticks(end) - bin_edges(end)) > 1e-12
            ticks(end+1) = bin_edges(end);
        end
        xticks(ax, ticks);
    end
end

% Apply consistent grid, box, colors, and fixed [0, 1] probability y-axis.
grid(ax, 'on'); box(ax, 'on'); hold(ax, 'off');
set(ax, 'Color', styles.colors.background, 'GridColor', styles.colors.grid_color, ...
    'FontSize', styles.font.tick, 'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
    'YTick', 0:0.1:1);
ylim(ax, [0 1]);
end
