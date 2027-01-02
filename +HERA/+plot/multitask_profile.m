function [h_fig, png_path] = multitask_profile(results, styles, lang, graphics_dir, ts)
% MULTITASK_PROFILE - Generates the standalone Model x Task performance profile heatmap.
%
% Syntax:
%   [h_fig, png_path] = HERA.plot.multitask_profile(results, styles, lang, graphics_dir, ts)
%
% Description:
%   Visualizes per-task normalized model performance and task ranks as a dedicated,
%   publication-ready heatmap strictly using HERA.design semantic colors across all four
%   themes ('light', 'dark', 'colourblind light', 'colourblind dark'):
%     - Rows: Models sorted in final aggregate rank order (Rank 1..N).
%     - Columns: Individual tasks, marking low-resolution tasks with an asterisk (*) and
%       explanatory footnote beneath the X-axis.
%     - Cells: Diverging theme-calibrated color scale from -1 (Worst) through 0 (Neutral)
%       to +1 (Best), annotated with WCAG-contrasted per-task ranks (for N <= 15, T <= 20)
%       and crisp half-integer borders. Standout worst-task drops strictly worse than a
%       model's own median task rank are outlined.
%     - Colorbar: Attached directly to the heatmap axes so its height matches the matrix
%       rows identically.
%
% Workflow:
%   1. Configure off-screen figure, RAII Arial font defaults, and dynamic dimensions.
%   2. Build theme-calibrated diverging colormap and render heatmap with borders and ranks.
%   3. Attach axes-matched colorbar, axis labels/footnote, and export 300-DPI PNG.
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
    ranked_models = cell(1, N);
    for k = 1:N
        ranked_models{k} = sprintf('%g. %s', results.summary(k).Rank, ordered_models{k});
    end

    S_ord = results.task_scores(ord, :);
    R_ord = results.task_ranks(ord, :);
    W_ord = results.worst_task_mask(ord, :);
    low_res_mask = logical([t_rows.Low_Resolution_Flag]);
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

    h_fig = figure('Name', lm.plot_prof_fig_name, 'Color', styles.colors.background, 'Visible', 'off');
    max_model_len = max(cellfun(@strlength, ranked_models));
    max_task_len = max(cellfun(@strlength, task_labels));
    base_size_in = [11.8, 6.4];
    % Scale smoothly for large T/N while keeping publication-friendly aspect ratios and readable 10pt text.
    scale_w = max([1.0, (T + 5) / 16, (max_model_len + T * 1.6) / 38]);
    scale_h = max([1.0, N / 11, max_task_len / 28]);
    HERA.plot.set_figure_size(h_fig, scale_w, scale_h, base_size_in);

    tcl = tiledlayout(h_fig, 1, 1, 'Padding', 'loose');
    set_multitask_header(tcl, lm.plot_prof_title, lm.plot_prof_subtitle, styles, 6, 10);

    [~, bg_lum] = pick_contrasting_text_color(styles.colors.background);
    is_dark = bg_lum < 0.5;

    %% 2. Render Diverging Heatmap & Per-Task Rank Annotations
    ax = nexttile(tcl);
    hold(ax, 'on');
    set(ax, 'Color', styles.colors.background);

    % Build a theme-calibrated diverging colormap anchored strictly on HERA.design win/loss colors.
    if is_dark
        col_mid = 0.72 * styles.colors.background + 0.28 * styles.colors.grid_color;
        col_lo  = 0.80 * styles.colors.loss + 0.20 * col_mid;
        col_hi  = 0.72 * styles.colors.win  + 0.28 * col_mid;
        cell_grid_col = 0.55 * styles.colors.background + 0.45 * styles.colors.grid_color;
    else
        col_mid = 0.94 * styles.colors.background + 0.06 * styles.colors.grid_color;
        col_lo  = 0.82 * styles.colors.loss + 0.18 * styles.colors.background;
        col_hi  = 0.82 * styles.colors.win  + 0.18 * styles.colors.background;
        cell_grid_col = 0.65 * styles.colors.background + 0.35 * styles.colors.grid_color;
    end
    div_cmap = build_diverging_cmap(col_lo, col_mid, col_hi, 256);
    imagesc(ax, 1:T, 1:N, S_ord, [-1, 1]);
    colormap(ax, div_cmap);

    % Draw crisp half-integer cell borders that never intersect cell rank values.
    for x_edge = 1.5:1:(T - 0.5)
        xline(ax, x_edge, '-', 'Color', cell_grid_col, 'LineWidth', 0.6, 'HandleVisibility', 'off');
    end
    for y_edge = 1.5:1:(N - 0.5)
        yline(ax, y_edge, '-', 'Color', cell_grid_col, 'LineWidth', 0.6, 'HandleVisibility', 'off');
    end

    show_text = (N <= 15) && (T <= 20);
    for i = 1:N
        % Outline a model's worst task(s) only when strictly worse than its own median task rank.
        row_med_rank = median(R_ord(i, :), 'omitnan');
        for t = 1:T
            val = S_ord(i, t);
            c_idx = min(256, max(1, round((val + 1) / 2 * 255) + 1));
            cell_rgb = div_cmap(c_idx, :);
            t_col = pick_contrasting_text_color(cell_rgb);
            is_worst = W_ord(i, t) && (R_ord(i, t) > row_med_rank + 1e-12);

            if show_text
                fw = 'normal';
                if is_worst, fw = 'bold'; end
                text(ax, t, i, sprintf('%g', R_ord(i, t)), ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                    'FontSize', styles.font.text, 'FontWeight', fw, 'Color', t_col);
            end
            if is_worst
                rectangle(ax, 'Position', [t - 0.43, i - 0.41, 0.86, 0.82], ...
                    'EdgeColor', t_col, 'LineWidth', 1.3, 'LineStyle', '-');
            end
        end
    end

    rot_deg = 0;
    if T > 6 || max_task_len > 14
        rot_deg = 30;
    end

    set(ax, 'YDir', 'reverse', 'FontSize', styles.font.tick, ...
        'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
        'XTick', 1:T, 'XTickLabel', task_labels, 'XTickLabelRotation', rot_deg, ...
        'YTick', 1:N, 'YTickLabel', ranked_models, 'TickLabelInterpreter', 'none', ...
        'TickLength', [0.004, 0.008], 'Box', 'on', 'Layer', 'top');
    xlim(ax, [0.5, T + 0.5]);
    ylim(ax, [0.5, N + 0.5]);

    if any(low_res_mask)
        xlabel(ax, sprintf(['\n', lm.plot_diag_low_res_note], low_res_thr_pct), ...
            'FontSize', styles.font.small_text, 'Color', styles.colors.text, 'Interpreter', 'none');
    end
    hold(ax, 'off');

    %% 3. Attach Axes-Matched Colorbar & Export 300-DPI PNG
    cb = colorbar(ax);
    cb.Ticks = [-1, -0.5, 0, 0.5, 1];
    cb.Color = styles.colors.text;
    cb.FontSize = styles.font.tick;
    cb.Label.String = lm.plot_prof_cbar;
    cb.Label.Color = styles.colors.text;
    cb.Label.FontSize = styles.font.text;
    cb.Label.Interpreter = 'none';

    png_path = '';
    g_dir = char(graphics_dir);
    if ~isempty(g_dir)
        if ~exist(g_dir, 'dir'), mkdir(g_dir); end
        [~, f_stem, f_ext] = fileparts(lm.files.profile_png);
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
% Inputs:
%   col_lo  - [1 x 3] RGB triplet mapped to -1.
%   col_mid - [1 x 3] RGB triplet mapped to  0.
%   col_hi  - [1 x 3] RGB triplet mapped to +1.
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
