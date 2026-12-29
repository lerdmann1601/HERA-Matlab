function [h_fig_hist_thr, h_fig_hist_raw] = threshold_distributions(all_bootstat_d, all_bootstat_rel, d_vals_all, rel_vals_all, d_thresh, rel_thresh, rel_thresh_b, selected_B, metric_names, styles, lang, graphics_dir, config, thr_spec)
% THRESHOLD_DISTRIBUTIONS - Generates histograms for Bootstrap Thresholds and Raw Effect Sizes.
%
% Syntax:
%   [h_fig_hist_thr, h_fig_hist_raw] = threshold_distributions(all_bootstat_d, all_bootstat_rel, d_vals_all, ...
%       rel_vals_all, d_thresh, rel_thresh, rel_thresh_b, selected_B, metric_names, styles, lang, graphics_dir, config)
%   [h_fig_hist_thr, h_fig_hist_raw] = threshold_distributions(..., thr_spec)
%
% Description:
%   This function creates up to two figures to visualize the distribution of effect sizes and thresholds:
%   1. Bootstrap Threshold Distribution: Pure probability histograms of the bootstrapped medians
%      for |Cliff's Delta| (in [0, 1]) and Relative Difference (in [0, 2]) with threshold markers.
%      Skipped completely when all thresholds are user-defined fixed values (`h_fig_hist_thr = gobjects(0)`).
%      In mixed mode, fixed subplots display an explicit fixed-threshold notice.
%   2. Raw Effect Size Distribution: Pure probability histograms of the raw pairwise effect
%      magnitudes (|Cliff's Delta| in [0, 1] and Relative Difference in [0, 2]), invariant to
%      dataset column order. For any metric/effect with a fixed threshold, the fixed threshold line
%      (and SEM lower bound if active and overriding) is overlaid directly on the empirical distribution.
%
%   Both figures share flush domain-aligned equal-width bins via plot_domain_histogram so
%   boundary bars are unbiased, stay strictly inside mathematical bounds, and remain visually
%   consistent across both threshold and raw effect size figures.
%
%   Both plots are saved to the 'Threshold_Analysis' subdirectory within graphics_dir.
%
% Workflow:
%   1. Switch root fonts to Arial (RAII), resolve optional fixed-threshold metadata, and scale grid width.
%   2. Plot and export bootstrap threshold median distributions (skipped when all thresholds are fixed).
%   3. Plot and export raw effect-size distributions with domain-aligned bins and threshold overlays.
%
% Inputs:
%   all_bootstat_d   - Cell array of bootstrap distributions for Cliff's Delta.
%   all_bootstat_rel - Cell array of bootstrap distributions for Relative Difference.
%   d_vals_all       - Matrix of all raw Cliff's Delta values.
%   rel_vals_all     - Matrix of all raw Relative Difference values.
%   d_thresh         - Vector of final Cliff's Delta thresholds.
%   rel_thresh       - Vector of final Relative Difference thresholds (max of bootstrap/fixed and SEM when active).
%   rel_thresh_b     - Vector of pure bootstrap thresholds for Relative Difference (NaN where fixed).
%   selected_B       - Number of bootstrap repetitions used (0 if all thresholds fixed).
%   metric_names     - Cell array of metric names.
%   styles           - Struct with plot styling information.
%   lang             - Language package loaded from a JSON file.
%   graphics_dir     - Directory where plots should be saved.
%   config           - Configuration struct (for timestamp).
%   thr_spec         - (Optional) Normalized fixed-threshold struct from HERA.run.resolve_fixed_thresholds.
%
% Outputs:
%   h_fig_hist_thr   - Handle to the bootstrap threshold distribution figure (empty gobjects if all fixed).
%   h_fig_hist_raw   - Handle to the raw effect size distribution figure.
%
% Author: Lukas von Erdmannsdorff

% Create a dedicated subfolder for the threshold analysis plots.
subfolder_thresholds = fullfile(graphics_dir, 'Threshold_Analysis');
if ~exist(subfolder_thresholds, 'dir')
    mkdir(subfolder_thresholds);
end

ts = config.timestamp;

% Temporarily set Arial for cross-platform typography; onCleanup restores root defaults even on error.
[orig_axes_font, orig_text_font] = set_arial_font_defaults();
cleanup_defaults = onCleanup(@() restore_font_defaults(orig_axes_font, orig_text_font));

num_metrics = numel(metric_names);
effect_type_names = {lang.plots.misc.effect_cliffs_delta, lang.plots.misc.effect_rel_diff};

% Resolve optional fixed-threshold metadata (backward-compatible when omitted)
if nargin < 14 || isempty(thr_spec)
    thr_spec = HERA.run.resolve_fixed_thresholds(config, num_metrics, lang);
end

% Expand width gently if long metric names appear in a multi-column subplot grid.
% +16 accounts for the " - Cliff's Delta" / " - Rel Diff" title suffix; 105 is the default-width char budget.
max_metric_len = max(cellfun(@strlength, metric_names));
scale_w_grid = max(1.0, (num_metrics * (max_metric_len + 16)) / 105);

%% Plot 1: Histogram Distribution of Bootstrap Thresholds
% Skip Plot 1 completely when every threshold is user-defined fixed (no bootstrap distribution exists).
if thr_spec.all_fixed
    h_fig_hist_thr = gobjects(0);
else
    % Create the figure.
    h_fig_hist_thr = figure('Name', lang.plots.titles.threshold_dist_name, 'Color', styles.colors.background, 'Visible', 'off');
    HERA.plot.set_figure_size(h_fig_hist_thr, scale_w_grid, 1.0);

    % Dynamic tiled layout
    tcl_thr = tiledlayout(h_fig_hist_thr, 2, num_metrics, 'TileSpacing', 'compact', 'Padding', 'compact');
    sgtitle_str = sprintf([lang.plots.titles.threshold_dist '\n'], selected_B);
    title(tcl_thr, sgtitle_str, 'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text);

    % Loop for the top row (|Cliff's Delta|).
    for metric_idx = 1:num_metrics
        ax = nexttile(tcl_thr);
        if thr_spec.is_fixed_d(metric_idx)
            % Mixed mode: fixed tile has no bootstrap distribution -> render clean notice.
            render_fixed_placeholder(ax, sprintf(lang.plots.misc.fixed_no_bootstrap_val, d_thresh(metric_idx)), styles);
        else
            bootstat_d = all_bootstat_d{metric_idx};
            % Filter non-finite bootstrap draws and take magnitudes to align with |Cliff's Delta|.
            data_clean = abs(bootstat_d(isfinite(bootstat_d)));
            thr_pts = d_thresh(metric_idx);
            thr_pts = thr_pts(isfinite(thr_pts));

            % Constant-data fallback width 0.02 (2% of [0, 1]) matches tighter bootstrap median dispersion.
            plot_domain_histogram(ax, data_clean, styles.colors.delta_face, styles, [0, 1], 0.02, thr_pts);

            % Overlay bootstrap threshold indicator (flip label side near right axis edge to avoid clipping).
            if isfinite(d_thresh(metric_idx))
                overlay_threshold_line(ax, d_thresh(metric_idx), ...
                    sprintf(lang.plots.misc.boot_thr, d_thresh(metric_idx)), ...
                    styles.colors.holm_threshold, styles, 'normal');
            end
        end

        title(ax, sprintf('%s - %s', metric_names{metric_idx}, effect_type_names{1}), 'FontSize', styles.font.label, ...
            'Color', styles.colors.text, 'Interpreter', 'none');
        ylabel(ax, lang.plots.ylabels.rel_frequency, 'FontSize', styles.font.label, 'Color', styles.colors.text);
        xlabel(ax, lang.plots.xlabels.median_delta, 'FontSize', styles.font.label, 'Color', styles.colors.text);
    end

    % Loop for the bottom row (Relative Difference).
    for metric_idx = 1:num_metrics
        ax = nexttile(tcl_thr);
        if thr_spec.is_fixed_rel(metric_idx)
            % Mixed mode: fixed tile has no bootstrap distribution -> render clean notice.
            has_sem_override_fixed = thr_spec.fixed_rel_sem_cap && isfinite(rel_thresh(metric_idx)) && ...
                isfinite(thr_spec.fixed_rel(metric_idx)) && rel_thresh(metric_idx) > thr_spec.fixed_rel(metric_idx);
            if has_sem_override_fixed
                msg_str = sprintf(lang.plots.misc.fixed_no_bootstrap_sem, thr_spec.fixed_rel(metric_idx), rel_thresh(metric_idx));
            else
                msg_str = sprintf(lang.plots.misc.fixed_no_bootstrap_val, rel_thresh(metric_idx));
            end
            render_fixed_placeholder(ax, msg_str, styles);
        else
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
            if isfinite(rel_thresh_b(metric_idx))
                overlay_threshold_line(ax, rel_thresh_b(metric_idx), ...
                    sprintf(lang.plots.misc.boot_thr, rel_thresh_b(metric_idx)), ...
                    styles.colors.holm_threshold, styles, 'normal');
            end
            if has_sem_override
                overlay_threshold_line(ax, rel_thresh(metric_idx), ...
                    sprintf(lang.plots.misc.sem_thr, rel_thresh(metric_idx)), ...
                    styles.colors.sem_threshold, styles, 'bold');
            end
        end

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
end

%% Plot 2: Histogram Distribution of Raw Effect Sizes
% Creates the figure.
h_fig_hist_raw = figure('Name', lang.plots.titles.raw_effect_dist_name, 'Color', styles.colors.background, 'Visible', 'off');
HERA.plot.set_figure_size(h_fig_hist_raw, scale_w_grid, 1.0);

% Dynamic tiled layout
tcl_thr = tiledlayout(h_fig_hist_raw, 2, num_metrics, 'TileSpacing', 'compact', 'Padding', 'compact');
sgtitle_str = sprintf([lang.plots.titles.raw_effect_dist '\n']);
title(tcl_thr, sgtitle_str, 'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text);

% Loop for the top row (|Cliff's Delta|).
for metric_idx = 1:num_metrics
    ax = nexttile(tcl_thr);
    % Use |Cliff's Delta| so the unlabeled pooled pairwise distribution is invariant to
    % arbitrary dataset column order (since d(i,j) = -d(j,i)) and directly aligns with d_thresh.
    data = abs(d_vals_all(:, metric_idx));
    data_clean = data(isfinite(data));

    if thr_spec.is_fixed_d(metric_idx) && isfinite(d_thresh(metric_idx))
        % Fixed threshold mode: ensure x-axis covers fixed cutoff and overlay threshold line.
        % Constant-data fallback width 0.05 (5% of [0, 1]) matches wider raw effect-size spread.
        plot_domain_histogram(ax, data_clean, styles.colors.delta_face, styles, [0, 1], 0.05, d_thresh(metric_idx));
        overlay_threshold_line(ax, d_thresh(metric_idx), ...
            sprintf(lang.plots.misc.fixed_thr, d_thresh(metric_idx)), ...
            styles.colors.holm_threshold, styles, 'normal');
    else
        plot_domain_histogram(ax, data_clean, styles.colors.delta_face, styles, [0, 1], 0.05);
    end

    % Final axis properties.
    title(ax, sprintf('%s - %s', metric_names{metric_idx}, effect_type_names{1}), 'FontSize', styles.font.label, ...
        'Color', styles.colors.text, 'Interpreter', 'none');
    ylabel(ax, lang.plots.ylabels.rel_frequency, 'FontSize', styles.font.label, 'Color', styles.colors.text);
    xlabel(ax, lang.plots.xlabels.raw_abs_delta, 'FontSize', styles.font.label, 'Color', styles.colors.text);
end

% Loop for the bottom row (Relative Difference).
for metric_idx = 1:num_metrics
    ax = nexttile(tcl_thr);
    data = rel_vals_all(:, metric_idx);
    data_clean = data(isfinite(data));

    if thr_spec.is_fixed_rel(metric_idx) && isfinite(rel_thresh(metric_idx))
        % Fixed threshold mode: overlay fixed cutoff (and SEM lower bound if overriding).
        fixed_r_val = thr_spec.fixed_rel(metric_idx);
        has_sem_override = thr_spec.fixed_rel_sem_cap && isfinite(fixed_r_val) && rel_thresh(metric_idx) > fixed_r_val;
        if has_sem_override
            thr_pts = [fixed_r_val, rel_thresh(metric_idx)];
        else
            thr_pts = rel_thresh(metric_idx);
        end
        plot_domain_histogram(ax, data_clean, styles.colors.rel_face, styles, [0, 2], 0.1, thr_pts);

        if isfinite(fixed_r_val)
            overlay_threshold_line(ax, fixed_r_val, ...
                sprintf(lang.plots.misc.fixed_thr, fixed_r_val), ...
                styles.colors.holm_threshold, styles, 'normal');
        end
        if has_sem_override
            overlay_threshold_line(ax, rel_thresh(metric_idx), ...
                sprintf(lang.plots.misc.sem_thr, rel_thresh(metric_idx)), ...
                styles.colors.sem_threshold, styles, 'bold');
        end
    else
        plot_domain_histogram(ax, data_clean, styles.colors.rel_face, styles, [0, 2], 0.1);
    end

    % Final axis properties.
    title(ax, sprintf('%s - %s', metric_names{metric_idx}, effect_type_names{2}), ...
        'FontSize', styles.font.label, 'Color', styles.colors.text, 'Interpreter', 'none');
    xlabel(ax, lang.plots.xlabels.raw_rel_diff, 'FontSize', styles.font.label, 'Color', styles.colors.text);
    ylabel(ax, lang.plots.ylabels.rel_frequency, 'FontSize', styles.font.label, 'Color', styles.colors.text);
end

% Save graphic with padding.
[~, fName, fExt] = fileparts(lang.files.dist_raw_effects);
filename = fullfile(subfolder_thresholds, [fName, '_', ts, fExt]);
drawnow;
exportgraphics(h_fig_hist_raw, filename, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
fprintf([lang.thresholds.effects_plot_saved '\n'], filename);
end

function overlay_threshold_line(ax, x_val, label_str, line_color, styles, font_weight)
% OVERLAY_THRESHOLD_LINE - Draws a dashed vertical threshold marker with edge-aware vertical label.
%
% Inputs:
%   ax          - (Axes) Target histogram axes handle.
%   x_val       - (double) Threshold x-coordinate.
%   label_str   - (char) Localized indicator label.
%   line_color  - [1 x 3] RGB line and text color.
%   styles      - (struct) Theme/font style struct.
%   font_weight - (char) Text weight ('normal' or 'bold').
    hold(ax, 'on');
    xl = xlim(ax);
    % With Rotation=90 & HorizontalAlignment='right' at y=1, text hangs downward inside [0, 1];
    % 'top' places it right of x_val, flipping to 'bottom' (left) within 12% of xl(2) to prevent clipping.
    % max(eps, ...) guards against zero-width x-limits.
    valign = 'top';
    if (xl(2) - x_val) < 0.12 * max(eps, xl(2) - xl(1))
        valign = 'bottom';
    end
    xline(ax, x_val, '--', 'Color', line_color, 'LineWidth', 2);
    text(ax, x_val, 1, label_str, ...
        'Color', line_color, 'VerticalAlignment', valign, ...
        'HorizontalAlignment', 'right', 'Rotation', 90, ...
        'FontSize', styles.font.tick, 'FontWeight', font_weight);
    hold(ax, 'off');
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
    % Case 1: No finite data available -> render empty axes, expanding if extra_points exceed domain.
    if isempty(extra_points)
        eff_min = domain_min;
        eff_max = domain_max;
    else
        eff_min = min(domain_min, min(extra_points));
        eff_max = max(domain_max, max(extra_points));
    end
    xlim(ax, [eff_min, eff_max]);
    xticks(ax, unique(sort([eff_min, (eff_min + eff_max)/2, eff_max])));
% 1e-6 tolerance absorbs floating-point noise when data and thresholds coincide.
elseif (max(all_pts) - min(all_pts)) <= 1e-6
    % Case 2: Constant or near-constant data (and thresholds) -> single flush bin inside domain.
    val_lo = min(all_pts);
    val_hi = max(all_pts);
    bin_center = (val_lo + val_hi) / 2;
    % Expand beyond nominal domain bounds only when an out-of-domain threshold/point must stay visible.
    eff_min = min(domain_min, val_lo);
    eff_max = max(domain_max, val_hi);
    w = min(const_bin_width, eff_max - eff_min);
    if w <= 0, w = 0.05; end

    % Shift the single bin flush against eff_min or eff_max to avoid impossible (< 0 or > U) overhangs.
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
    % Final clamp guarantees [val_lo, val_hi] lies strictly inside the rendered bin.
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

    nice_step = compute_nice_step(data_range, 5);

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
        % 1e-12 guard avoids duplicate overlapping end ticks from IEEE-754 rounding drift.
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
