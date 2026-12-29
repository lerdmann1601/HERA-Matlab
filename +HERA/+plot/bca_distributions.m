function [h_z0, h_a, h_widths] = bca_distributions(z0_d_all, a_d_all, z0_r_all, a_r_all, ci_d_all, ci_r_all, metric_names, styles, lang, graphics_dir, timestamp, B_ci)
% BCA_DISTRIBUTIONS - Generates and saves histograms for BCa parameters and CI widths.
%
% Syntax:
%   [h_z0, h_a, h_widths] = bca_distributions(z0_d_all, a_d_all, z0_r_all, a_r_all, ...
%       ci_d_all, ci_r_all, metric_names, styles, lang, graphics_dir, timestamp, B_ci)
%
% Description:
%   This function creates three main visualization figures to assess the quality of the
%   Bootstrap Confidence Intervals:
%   1. z0 Distribution: Histograms of the bias-correction factors.
%   2. a Distribution: Histograms of the acceleration (skewness) factors.
%   3. CI Width Distribution: Histograms of the final Confidence Interval widths.
%
%   Each figure uses a dynamic tiled layout corresponding to the number of metrics and
%   effect types (Cliff's Delta vs Relative Difference).
%
% Workflow:
%   1. Ensure output subfolder exists and temporarily switch root fonts to Arial (RAII).
%   2. Render and export z0 (bias) and a (acceleration) unbounded distribution grids.
%   3. Compute CI widths in [0, 2] and render/export the bounded width distribution grid.
%
% Inputs:
%   z0_d_all, a_d_all   - Matrices of correction factors for Cliff's Delta [Pairs x Metrics].
%   z0_r_all, a_r_all   - Matrices of correction factors for Relative Diff [Pairs x Metrics].
%   ci_d_all, ci_r_all  - 3D Arrays of Confidence Intervals [Pairs x 2 x Metrics].
%   metric_names        - Cell array of strings with names of metrics.
%   styles, lang        - Structs for styling (colors/fonts) and localization.
%   graphics_dir        - Directory path where plots will be saved.
%   timestamp           - Timestamp string for unique filenames.
%   B_ci                - Optimal B value (used in plot titles).
%
% Outputs:
%   h_z0                - Handle to the z0 Distribution Figure.
%   h_a                 - Handle to the a (Acceleration) Distribution Figure.
%   h_widths            - Handle to the CI Width Distribution Figure.
%
% Author: Lukas von Erdmannsdorff

    num_metrics = numel(metric_names);
    num_pairs = size(z0_d_all, 1);
    ts = timestamp;
    
    subfolder_bca_CI = fullfile(graphics_dir, 'CI_Histograms');
    if ~exist(subfolder_bca_CI, 'dir')
        mkdir(subfolder_bca_CI);
    end

    % Temporarily set Arial for cross-platform typography; onCleanup restores root defaults even on error.
    [orig_axes_font, orig_text_font] = set_arial_font_defaults();
    cleanup_defaults = onCleanup(@() restore_font_defaults(orig_axes_font, orig_text_font));
    effect_type_names = {lang.plots.misc.effect_cliffs_delta, lang.plots.misc.effect_rel_diff};

    % Expand width gently if long metric names appear in a multi-column subplot grid.
    % +16 accounts for the " - Cliff's Delta" / " - Rel Diff" title suffix; 105 is the default-width char budget.
    max_metric_len = max(cellfun(@strlength, metric_names));
    scale_w_grid = max(1.0, (num_metrics * (max_metric_len + 16)) / 105);

    %% 1. Z0 Distribution (Bias Correction)
    % z0 is a normal quantile (theoretically unbounded, realistically within [-3, 3] or [-5, 5];
    % unlike CI widths, no hard clip is applied).
    h_z0 = render_bca_hist_figure( ...
        z0_d_all, z0_r_all, [], metric_names, effect_type_names, ...
        lang.plots.titles.bca_z0_dist_name, sprintf(lang.plots.titles.bca_z0_dist, num_pairs), ...
        lang.plots.xlabels.bias_z0, lang.plots.ylabels.rel_frequency, ...
        lang.files.dist_bca_bias_z0, lang.bca.z0_histogram_saved, ...
        subfolder_bca_CI, ts, scale_w_grid, styles);

    %% 2. A Distribution (Acceleration/Skewness)
    % The acceleration factor 'a' is also theoretically unbounded, but practically small.
    h_a = render_bca_hist_figure( ...
        a_d_all, a_r_all, [], metric_names, effect_type_names, ...
        lang.plots.titles.bca_a_dist_name, sprintf(lang.plots.titles.bca_a_dist, num_pairs), ...
        lang.plots.xlabels.skewness_a, lang.plots.ylabels.rel_frequency, ...
        lang.files.dist_bca_skew_a, lang.bca.a_histogram_saved, ...
        subfolder_bca_CI, ts, scale_w_grid, styles);

    %% 3. CI Widths Distribution
    % Both Cliff's Delta ([-1, 1]) and Relative Difference ([0, 2]) have CI widths in [0, 2].
    ci_widths_d = reshape(ci_d_all(:, 2, :) - ci_d_all(:, 1, :), num_pairs, num_metrics);
    ci_widths_r = reshape(ci_r_all(:, 2, :) - ci_r_all(:, 1, :), num_pairs, num_metrics);
    h_widths = render_bca_hist_figure( ...
        ci_widths_d, ci_widths_r, [0, 2], metric_names, effect_type_names, ...
        lang.plots.titles.ci_width_dist_name, sprintf(lang.plots.titles.ci_width_dist, num_pairs, B_ci), ...
        lang.plots.xlabels.ci_width, lang.plots.ylabels.rel_frequency, ...
        lang.files.dist_ci_widths, lang.bca.ci_width_histogram_saved, ...
        subfolder_bca_CI, ts, scale_w_grid, styles);
end

function h_fig = render_bca_hist_figure(data_d, data_r, bounds, metric_names, effect_type_names, ...
    fig_name, sgtitle_str, xlabel_str, ylabel_str, file_tpl, log_fmt, subfolder, ts, scale_w_grid, styles)
% RENDER_BCA_HIST_FIGURE - Creates, styles (explicit axes handles), and exports one 2 x M BCa histogram grid.
%
% Inputs:
%   data_d, data_r    - [P x M] matrices for Cliff's Delta (row 1) and RelDiff (row 2).
%   bounds            - Optional [min, max] theoretical clip bounds ([] for unbounded).
%   metric_names      - {1 x M} metric name labels.
%   effect_type_names - {1 x 2} row labels ({'Cliff''s Delta', 'Rel Diff'}).
%   fig_name          - (char) Figure window title.
%   sgtitle_str       - (char) Super-title text.
%   xlabel_str, ylabel_str - Axis labels.
%   file_tpl, log_fmt - Filename template and localized save-log format string.
%   subfolder, ts     - Output directory and timestamp string.
%   scale_w_grid      - (double) Horizontal figure width scaling factor.
%   styles            - (struct) Theme/font style struct from HERA.design.
%
% Outputs:
%   h_fig - Handle to the exported 2 x M histogram figure.
    num_metrics = numel(metric_names);
    h_fig = figure('Name', fig_name, 'Color', styles.colors.background, 'Visible', 'off');
    HERA.plot.set_figure_size(h_fig, scale_w_grid, 1.0);

    tcl = tiledlayout(h_fig, 2, num_metrics, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tcl, sgtitle_str, 'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text);

    for es_type = 1:2
        for m_idx = 1:num_metrics
            ax = nexttile(tcl);
            if es_type == 1
                data = data_d(:, m_idx);
                face_color = styles.colors.delta_face;
            else
                data = data_r(:, m_idx);
                face_color = styles.colors.rel_face;
            end

            plot_distribution(ax, data, face_color, styles, bounds);

            title(ax, sprintf('%s - %s', metric_names{m_idx}, effect_type_names{es_type}), ...
                'FontSize', styles.font.label, 'Color', styles.colors.text, 'Interpreter', 'none');
            set(ax, 'FontSize', styles.font.tick, 'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
                'YTick', 0:0.1:1);
            xlabel(ax, xlabel_str, 'FontSize', styles.font.label, 'Color', styles.colors.text);
            ylabel(ax, ylabel_str, 'FontSize', styles.font.label, 'Color', styles.colors.text);
            ylim(ax, [0, 1]);
        end
    end

    [~, fName, fExt] = fileparts(file_tpl);
    filename = fullfile(subfolder, [fName, '_', ts, fExt]);
    drawnow;
    exportgraphics(h_fig, filename, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
    fprintf([log_fmt '\n'], filename);
end

%% Helper Function: Robust Histogram + Density Plotting
function plot_distribution(ax, data, face_color, styles, bounds)
% PLOT_DISTRIBUTION - Automatically handles data scaling and binning.
%
% Inputs:
%   ax         - (Axes) Target subplot axes handle.
%   data       - Numeric vector of finite/non-finite factor or CI-width values.
%   face_color - [1 x 3] RGB bar fill color.
%   styles     - (struct) Theme/font style struct from HERA.design.
%   bounds     - (Optional) [min, max] theoretical clip bounds ([] for unbounded z0/a).
    if nargin < 5
        bounds = [];
    end

    hold(ax, 'on');
    grid(ax, 'on'); box(ax, 'on');
    set(ax, 'Color', styles.colors.background, 'GridColor', styles.colors.grid_color);

    % --- Step 1: Data Categorization & Initial Plotting ---
    % Distinguish between constant data (e.g., zero variance) and standard distributions
    % so histogram bins and axis limits always remain meaningful.
    % Filter non-finite values (NaN / Inf) before histogram binning.
    data_clean = data(isfinite(data));
    unique_data = unique(data_clean);

    if isempty(unique_data)
        hold(ax, 'off');
        return;
    elseif isscalar(unique_data) || (max(data_clean) - min(data_clean)) <= 1e-6
        % Case 1: Constant or effectively single-value data (within 1e-6 rounding dust).
        % Synthetic width 0.02 renders a visible bar instead of a zero-width degenerate bin;
        % unbounded z0/a receives a wider 5x view margin than bounded CI widths (2x).
        val_lo = min(data_clean);
        val_hi = max(data_clean);
        bin_center = (val_lo + val_hi) / 2;
        bin_width = 0.02;
        edge_lo = min(bin_center - bin_width/2, val_lo);
        edge_hi = max(bin_center + bin_width/2, val_hi);
        histogram(ax, data_clean, 'BinEdges', [edge_lo, edge_hi], ...
            'Normalization', 'probability', 'FaceColor', face_color, 'EdgeColor', styles.colors.bar_edge);
        % --- Step 2: Axis Scaling (Constant Data) ---
        % If bounds are provided and data lies within them, clip the view to the theoretical range.
        if ~isempty(bounds)
            final_xlim_min = bin_center - bin_width*2;
            final_xlim_max = bin_center + bin_width*2;
            if val_lo >= bounds(1)
                final_xlim_min = max(bounds(1) - bin_width/2, final_xlim_min);
            end
            if val_hi <= bounds(2)
                final_xlim_max = min(bounds(2) + bin_width/2, final_xlim_max);
            end
        else
            final_xlim_min = bin_center - bin_width*5;
            final_xlim_max = bin_center + bin_width*5;
        end
        % Final safety guard: strictly enforce min < max to prevent MATLAB errors.
        if final_xlim_min >= final_xlim_max
            final_xlim_min = bin_center - bin_width*2;
            final_xlim_max = bin_center + bin_width*2;
        end
        xlim(ax, [final_xlim_min, final_xlim_max]);
        xticks(ax, sort([bin_center, bin_center - bin_width*2, bin_center + bin_width*2]));
    else
        % Case 2: Standard Distribution.
        % Calculate "nice" axis ticks for a clean auto-scaled display.
        min_val = min(data_clean);
        max_val = max(data_clean);
        data_range = max_val - min_val;

        nice_step = compute_nice_step(data_range, 5);
        nice_min = floor(min_val / nice_step) * nice_step;
        nice_max = ceil(max_val / nice_step) * nice_step;
        ticks = nice_min:nice_step:nice_max;
        % Guarantee at least 2 strictly increasing ticks so bin_edges and xlim never degenerate.
        if isempty(ticks), ticks = linspace(min_val, max_val, 3); nice_step = ticks(2) - ticks(1); end
        if numel(ticks) < 2, ticks = linspace(ticks(1) - nice_step, ticks(1) + nice_step, 3); end

        % --- Step 2: Binning and Scaling (Standard Data) ---
        % Center bins precisely on the calculated ticks via linspace to avoid floating-point step drift.
        bin_edges = linspace(ticks(1) - nice_step/2, ticks(end) + nice_step/2, numel(ticks) + 1);
        % Clip x-axis to bounds only when observed data stays within theoretical bounds.
        if ~isempty(bounds)
            final_xlim_min = bin_edges(1);
            final_xlim_max = bin_edges(end);
            if min_val >= bounds(1)
                final_xlim_min = max(bounds(1) - nice_step/2, final_xlim_min);
            end
            if max_val <= bounds(2)
                final_xlim_max = min(bounds(2) + nice_step/2, final_xlim_max);
            end
        else
            final_xlim_min = bin_edges(1);
            final_xlim_max = bin_edges(end);
        end
        % Final safety guard: ensure valid numeric limits even with extreme data.
        if final_xlim_min >= final_xlim_max
            final_xlim_min = bin_edges(1);
            final_xlim_max = bin_edges(end);
        end

        histogram(ax, data_clean, 'BinEdges', bin_edges, 'Normalization', 'probability', ...
            'FaceColor', face_color, 'EdgeColor', styles.colors.bar_edge);
        xlim(ax, [final_xlim_min, final_xlim_max]);
        xticks(ax, ticks);
    end
    hold(ax, 'off');
end
