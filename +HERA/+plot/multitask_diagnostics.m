function [h_fig, png_path] = multitask_diagnostics(results, styles, lang, graphics_dir, ts)
% MULTITASK_DIAGNOSTICS - Generates the 3-panel per-task score, resolution, and LOO-leverage graphic.
%
% Syntax:
%   [h_fig, png_path] = HERA.plot.multitask_diagnostics(results, styles, lang, graphics_dir, ts)
%
% Description:
%   Visualizes task-level behavior across T tasks and N ranked models strictly using
%   HERA.design semantic colors across all four themes:
%     - Top Panel: HERA win-resolution rate rho_t^win (%) per task with low-resolution
%       threshold line (highlighting low-resolution tasks in styles.colors.loss).
%     - Middle Panel: Model-by-Task heatmap of normalized Mid-Rank Borda scores
%       s_{i,t} in [-1, +1] (diverging theme palette loss -> background -> win) with
%       per-task ranks annotated in cells (when N <= 15 and T <= 20) and borders
%       marking each model's worst task(s).
%     - Bottom Panel: Leave-one-task-out (LOO) Kendall's tau_b leverage per task,
%       with global LOO Stability (%) shown in the main title.
%
% Workflow:
%   1. Configure off-screen figure, RAII Arial font defaults, and dynamic dimensions.
%   2. Render Top (win-resolution bars), Middle (diverging score heatmap), and Bottom (LOO leverage).
%   3. Export 300-DPI PNG to graphics_dir.
%
% Inputs:
%   results      - (struct) Aggregation results from HERA.stats.aggregate_tasks.
%   styles       - (struct) Style definitions from HERA.design.
%   lang         - (struct) Localized language pack.
%   graphics_dir - (char/string) Path to Graphics/ folder (or '' to skip export).
%   ts           - (char/string) Timestamp suffix for output filename.
%
% Outputs:
%   h_fig    - (matlab.ui.Figure) Handle to the generated off-screen figure.
%   png_path - (char) Full path to saved 300-DPI PNG (or '' if graphics_dir empty).
%
% Author: Lukas von Erdmannsdorff

    arguments
        results (1,1) struct
        styles (1,1) struct
        lang (1,1) struct
        graphics_dir = ''
        ts = ''
    end

    lm = lang.multitask;
    meta = results.meta;
    ord = results.final_order;
    N = numel(ord);
    T = numel(results.task_names);
    t_rows = results.tasks;

    ordered_models = results.method_names(ord);
    S_ord = results.task_scores(ord, :);
    R_ord = results.task_ranks(ord, :);
    W_ord = results.worst_task_mask(ord, :);

    rho_pct = [t_rows.Resolution_Rate] * 100.0;
    low_res_mask = logical([t_rows.Low_Resolution_Flag]);
    lev_vals = [t_rows.LOO_Leverage];
    low_res_thr_pct = meta.low_resolution_threshold * 100.0;

    task_labels = cell(1, T);
    for t = 1:T
        if low_res_mask(t)
            task_labels{t} = [results.task_names{t}, '*'];
        else
            task_labels{t} = results.task_names{t};
        end
    end

    %% 1. Figure Setup & RAII Font Management
    [orig_axes_font, orig_text_font] = set_arial_font_defaults();
    cleanup_fonts = onCleanup(@() restore_font_defaults(orig_axes_font, orig_text_font));

    h_fig = figure('Name', lm.plot_diag_fig_name, 'Color', styles.colors.background, 'Visible', 'off');
    max_model_len = max(cellfun(@strlength, ordered_models));
    max_task_len = max(cellfun(@strlength, task_labels));
    scale_w = max([1.0, T / 10, (max_model_len + T * 2.5) / 36]);
    scale_h = max([1.0, N / 12, max_task_len / 24]);
    HERA.plot.set_figure_size(h_fig, scale_w, scale_h, [11.5, 8.2]);

    tcl = tiledlayout(h_fig, 5, 1, 'Padding', 'loose', 'TileSpacing', 'compact');
    title(tcl, sprintf(lm.plot_diag_title, meta.loo_stability_pct), ...
        'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text, 'Interpreter', 'none');
    sub_parts = {lm.plot_diag_worst_legend};
    if any(low_res_mask)
        sub_parts{end + 1} = sprintf(lm.plot_diag_low_res_note, low_res_thr_pct);
    end
    subtitle(tcl, strjoin(sub_parts, '  |  '), ...
        'FontSize', styles.font.small_text, 'Color', styles.colors.text, 'Interpreter', 'none');

    %% 2. Top Panel: HERA Win-Resolution Rate rho_t^win (%)
    ax_res = nexttile(tcl, 1, [1, 1]);
    hold(ax_res, 'on');
    set(ax_res, 'Color', styles.colors.background);

    b_res = bar(ax_res, 1:T, rho_pct, 0.65, 'FaceColor', 'flat', 'EdgeColor', styles.colors.bar_edge);
    bar_colors = repmat(styles.colors.bar_face, T, 1);
    if any(low_res_mask)
        bar_colors(low_res_mask, :) = repmat(styles.colors.loss, sum(low_res_mask), 1);
    end
    b_res.CData = bar_colors;

    yline(ax_res, low_res_thr_pct, styles.line.threshold{:});
    text(ax_res, T + 0.45, min(98, low_res_thr_pct + 4), sprintf(lm.plot_diag_res_thr_label, low_res_thr_pct), ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
        'FontSize', styles.font.small_text, 'Color', styles.colors.holm_threshold, 'Interpreter', 'none');

    set(ax_res, 'FontSize', styles.font.tick, 'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
        'XTick', 1:T, 'XTickLabel', {}, 'YGrid', 'on', 'GridColor', styles.colors.grid_color, ...
        'GridLineStyle', styles.line.grid, 'Box', 'on');
    xlim(ax_res, [0.5, T + 0.5]);
    ylim(ax_res, [0, 108]);
    ylabel(ax_res, lm.plot_diag_res_ylabel, 'FontSize', styles.font.small_text, 'Color', styles.colors.text, 'Interpreter', 'none');
    hold(ax_res, 'off');

    %% 3. Middle Panel: Diverging Task-Score Heatmap (s_{i,t} in [-1, +1])
    ax_heat = nexttile(tcl, 2, [3, 1]);
    hold(ax_heat, 'on');
    set(ax_heat, 'Color', styles.colors.background);

    % Build 256-stop theme-safe diverging colormap: loss (-1) -> background (0) -> win (+1).
    div_cmap = build_diverging_cmap(styles.colors.loss, styles.colors.background, styles.colors.win, 256);
    imagesc(ax_heat, 1:T, 1:N, S_ord, [-1, 1]);
    colormap(ax_heat, div_cmap);

    % Show cell ranks cleanly for compact matrices (suppress above N > 15 or T > 20).
    show_text = (N <= 15) && (T <= 20);
    bg_lum = rgb_luminance(styles.colors.background);
    txt_lum = rgb_luminance(styles.colors.text);

    for i = 1:N
        for t = 1:T
            if show_text
                val = S_ord(i, t);
                c_idx = min(256, max(1, round((val + 1) / 2 * 255) + 1));
                cell_lum = rgb_luminance(div_cmap(c_idx, :));
                if abs(cell_lum - txt_lum) >= abs(cell_lum - bg_lum)
                    t_col = styles.colors.text;
                else
                    t_col = styles.colors.background;
                end
                text(ax_heat, t, i, sprintf('%g', R_ord(i, t)), ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                    'FontSize', styles.font.small_text, 'FontWeight', 'bold', 'Color', t_col);
            end
            if W_ord(i, t)
                rectangle(ax_heat, 'Position', [t - 0.47, i - 0.47, 0.94, 0.94], ...
                    'EdgeColor', styles.colors.text, 'LineWidth', 1.8);
            end
        end
    end

    set(ax_heat, 'YDir', 'reverse', 'FontSize', styles.font.tick, ...
        'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
        'XTick', 1:T, 'XTickLabel', {}, ...
        'YTick', 1:N, 'YTickLabel', ordered_models, 'TickLabelInterpreter', 'none', ...
        'Box', 'on', 'Layer', 'top');
    xlim(ax_heat, [0.5, T + 0.5]);
    ylim(ax_heat, [0.5, N + 0.5]);
    hold(ax_heat, 'off');

    % Attach the colorbar to the tiledlayout east slot (rather than inside ax_heat) so all three
    % vertically stacked panels keep identical horizontal data-column alignment across tasks 1..T.
    cb = colorbar(ax_heat);
    cb.Layout.Tile = 'east';
    cb.Color = styles.colors.text;
    cb.FontSize = styles.font.small_text;
    cb.Label.String = lm.plot_diag_heat_cbar;
    cb.Label.Color = styles.colors.text;
    cb.Label.FontSize = styles.font.small_text;
    cb.Label.Interpreter = 'none';

    %% 4. Bottom Panel: Task LOO-Leverage [0, 1]
    ax_lev = nexttile(tcl, 5, [1, 1]);
    hold(ax_lev, 'on');
    set(ax_lev, 'Color', styles.colors.background);

    bar(ax_lev, 1:T, lev_vals, 0.65, 'FaceColor', styles.colors.bar_face, 'EdgeColor', styles.colors.bar_edge);
    y_max_lev = min(1.05, max(0.25, max([0, lev_vals]) * 1.25));
    set(ax_lev, 'FontSize', styles.font.tick, 'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
        'XTick', 1:T, 'XTickLabel', task_labels, 'XTickLabelRotation', 35, ...
        'TickLabelInterpreter', 'none', 'YGrid', 'on', 'GridColor', styles.colors.grid_color, ...
        'GridLineStyle', styles.line.grid, 'Box', 'on');
    xlim(ax_lev, [0.5, T + 0.5]);
    ylim(ax_lev, [0, y_max_lev]);
    ylabel(ax_lev, lm.plot_diag_lev_ylabel, 'FontSize', styles.font.small_text, 'Color', styles.colors.text, 'Interpreter', 'none');
    hold(ax_lev, 'off');

    linkaxes([ax_res, ax_heat, ax_lev], 'x');

    %% 5. Export 300-DPI PNG
    png_path = '';
    g_dir = char(graphics_dir);
    if ~isempty(g_dir)
        if ~exist(g_dir, 'dir'), mkdir(g_dir); end
        [~, f_stem, f_ext] = fileparts(lm.files.diagnostics_png);
        ts_str = char(ts);
        if isempty(ts_str)
            png_path = fullfile(g_dir, [f_stem, f_ext]);
        else
            png_path = fullfile(g_dir, [f_stem, '_', ts_str, f_ext]);
        end
        drawnow;
        exportgraphics(h_fig, png_path, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
    end

    clear cleanup_fonts;
end

function cmap = build_diverging_cmap(col_lo, col_mid, col_hi, n_steps)
% BUILD_DIVERGING_CMAP - Interpolates a theme-derived diverging colormap [col_lo -> col_mid -> col_hi].
%
% Description:
%   Constructs a continuous perceptual ramp anchored exclusively on HERA.design semantic colors
%   (loss -> background -> win) so light, dark, and Okabe-Ito colourblind themes stay consistent
%   with zero hardcoded RGB triplets.
%
% Inputs:
%   col_lo  - [1 x 3] RGB triplet mapped to -1 (styles.colors.loss).
%   col_mid - [1 x 3] RGB triplet mapped to  0 (styles.colors.background).
%   col_hi  - [1 x 3] RGB triplet mapped to +1 (styles.colors.win).
%   n_steps - (double) Number of discrete colormap rows (typically 256).
%
% Outputs:
%   cmap    - [n_steps x 3] RGB colormap matrix clamped to [0, 1].
    half = floor(n_steps / 2);
    t1 = linspace(0, 1, half)';
    t2 = linspace(0, 1, n_steps - half)';
    c1 = (1 - t1) .* col_lo + t1 .* col_mid;
    c2 = (1 - t2) .* col_mid + t2 .* col_hi;
    cmap = max(0, min(1, [c1; c2]));
end

function lum = rgb_luminance(rgb)
% RGB_LUMINANCE - Computes relative perceptual luminance of an RGB triplet (Rec. 601).
%
% Inputs:
%   rgb - [1 x 3] RGB color triplet in [0, 1].
%
% Outputs:
%   lum - (double) Perceptual luminance scalar in [0, 1] used to pick high-contrast cell text.
    lum = 0.299 * rgb(1) + 0.587 * rgb(2) + 0.114 * rgb(3);
end
