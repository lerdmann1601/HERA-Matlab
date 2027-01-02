function [h_fig, png_path] = multitask_diagnostics(results, styles, lang, graphics_dir, ts)
% MULTITASK_DIAGNOSTICS - Generates the 2-panel task discriminative power and ranking influence figure.
%
% Syntax:
%   [h_fig, png_path] = HERA.plot.multitask_diagnostics(results, styles, lang, graphics_dir, ts)
%
% Description:
%   Visualizes per-task benchmark quality and stability across all four HERA themes
%   ('light', 'dark', 'colourblind light', 'colourblind dark') using two aligned bar panels
%   along a shared task X-axis:
%     - Top Panel: Discriminative power — percentage of model pairs separated by HERA
%       statistical and practical relevance criteria, with direct percentage labels (for T <= 30)
%       and a low-resolution reference threshold (highlighting low-resolution tasks in styles.colors.loss).
%     - Bottom Panel: Ranking influence — leave-one-task-out rank leverage (0 = no ranking
%       change when removing the task, 1 = complete rank reversal), with direct numeric labels
%       (for T <= 30) and task names (marking low-resolution tasks with an asterisk explained
%       in the top subplot legend).
%
% Workflow:
%   1. Configure off-screen figure, RAII Arial font defaults, and dynamic dimensions.
%   2. Render Top (discriminative power + subplot-attached legend) and Bottom (ranking influence).
%   3. Link X-axes, label the shared task X-axis, and export 300-DPI PNG.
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
    T = numel(results.task_names);
    t_rows = results.tasks;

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
    max_task_len = max(cellfun(@strlength, task_labels));
    base_size_in = [11.5, 8.4];
    % Scale width smoothly for large T without creating overly panoramic ribbon figures.
    scale_w = max([1.0, (T + 4) / 15]);
    scale_h = max([1.0, 1.0 + max(0, T - 10) / 70, max_task_len / 24]);
    HERA.plot.set_figure_size(h_fig, scale_w, scale_h, base_size_in);

    % 6:5 row split gives the top subplot room for its own task labels + southoutside legend
    % so both bar plot boxes keep balanced heights and independent task-label readability.
    tcl = tiledlayout(h_fig, 11, 1, 'Padding', 'loose', 'TileSpacing', 'compact');
    sub_str = sprintf(lm.plot_diag_subtitle, meta.loo_stability_pct, T);
    set_multitask_header(tcl, lm.plot_diag_title, sub_str, styles, 6, 10);

    rot_deg = 0;
    if T > 6 || max_task_len > 14
        rot_deg = 30;
    end

    %% 2. Top Panel: Task Discriminative Power (% Model Pairs Separated by HERA Criteria)
    ax_res = nexttile(tcl, 1, [6, 1]);
    hold(ax_res, 'on');
    set(ax_res, 'Color', styles.colors.background);

    b_res = bar(ax_res, 1:T, rho_pct, 0.50, 'FaceColor', 'flat', ...
        'EdgeColor', styles.colors.bar_edge, 'LineWidth', 0.8);
    bar_colors = repmat(styles.colors.bar_face, T, 1);
    if any(low_res_mask)
        bar_colors(low_res_mask, :) = repmat(styles.colors.loss, sum(low_res_mask), 1);
    end
    b_res.CData = bar_colors;

    % Annotate exact percentages directly above every bar for compact/medium benchmarks (T <= 30).
    % Use compact integer formatting above T > 12 and suppress above T > 30 to avoid crowding.
    show_bar_labels = (T <= 30);
    if show_bar_labels
        pct_fmt = '%.1f%%';
        if T > 12
            pct_fmt = '%.0f%%';
        end
        for t = 1:T
            lbl_col = styles.colors.text;
            if low_res_mask(t)
                lbl_col = styles.colors.loss;
            end
            lbl_y = max(rho_pct(t) + 3.0, 4.0);
            text(ax_res, t, lbl_y, sprintf(pct_fmt, rho_pct(t)), ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                'FontSize', styles.font.small_text, 'FontWeight', 'bold', 'Color', lbl_col, 'Interpreter', 'none');
        end
    end

    % Draw clean threshold reference line without floating text inside the subplot;
    % its label lives in the framed horizontal legend directly beneath the top subplot.
    yline(ax_res, low_res_thr_pct, styles.line.threshold{:}, 'HandleVisibility', 'off');

    % Create legend proxy handles so the top subplot legend explains its bars and threshold cleanly.
    h_leg_inf = patch(ax_res, NaN, NaN, styles.colors.bar_face, ...
        'EdgeColor', styles.colors.bar_edge, 'LineWidth', 0.8, ...
        'DisplayName', sprintf(lm.plot_diag_legend_informative, low_res_thr_pct));
    h_leg_thr = plot(ax_res, NaN, NaN, styles.line.threshold{:}, ...
        'DisplayName', sprintf(lm.plot_diag_res_thr_label, low_res_thr_pct));
    if any(low_res_mask)
        h_leg_lr = patch(ax_res, NaN, NaN, styles.colors.loss, ...
            'EdgeColor', styles.colors.bar_edge, 'LineWidth', 0.8, ...
            'DisplayName', sprintf(lm.plot_diag_legend_low_res, low_res_thr_pct));
        diag_leg_handles = [h_leg_inf, h_leg_lr, h_leg_thr];
    else
        diag_leg_handles = [h_leg_inf, h_leg_thr];
    end

    set(ax_res, 'FontSize', styles.font.tick, 'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
        'XTick', 1:T, 'XTickLabel', task_labels, 'XTickLabelRotation', rot_deg, ...
        'TickLabelInterpreter', 'none', 'TickLength', [0.003, 0.008], ...
        'YTick', 0:25:100, 'YGrid', 'on', 'GridColor', styles.colors.grid_color, ...
        'GridLineStyle', styles.line.grid, 'Box', 'on');
    xlim(ax_res, [0.5, T + 0.5]);
    if show_bar_labels
        ylim(ax_res, [0, 118]);
    else
        ylim(ax_res, [0, 108]);
    end
    title(ax_res, lm.plot_diag_panel_res, 'FontSize', styles.font.label, ...
        'FontWeight', 'bold', 'Color', styles.colors.text, 'Interpreter', 'none');
    ylabel(ax_res, lm.plot_diag_res_ylabel, 'FontSize', styles.font.text, 'Color', styles.colors.text, 'Interpreter', 'none');

    % Attach framed horizontal legend directly beneath the top subplot where the threshold applies.
    lgd_res = legend(ax_res, diag_leg_handles, 'Orientation', 'horizontal', 'Location', 'southoutside');
    set(lgd_res, 'TextColor', styles.colors.text, 'Color', styles.colors.background, ...
        'EdgeColor', styles.colors.grid_color, 'FontSize', styles.font.small_text, 'Interpreter', 'none');
    hold(ax_res, 'off');

    %% 3. Bottom Panel: Ranking Influence (Leave-One-Task-Out Rank Leverage)
    ax_lev = nexttile(tcl, 7, [5, 1]);
    hold(ax_lev, 'on');
    set(ax_lev, 'Color', styles.colors.background);

    bar(ax_lev, 1:T, lev_vals, 0.50, 'FaceColor', styles.colors.bar_face, ...
        'EdgeColor', styles.colors.bar_edge, 'LineWidth', 0.8);
    y_max_lev = min(1.15, max(0.25, max([0, lev_vals]) * 1.38));

    % Print numeric leverage directly above each bar for T <= 30, clearing bottom ticks even at 0.00.
    if show_bar_labels
        for t = 1:T
            lev_y = max(lev_vals(t) + 0.035 * y_max_lev, 0.055 * y_max_lev);
            text(ax_lev, t, lev_y, sprintf('%.2f', lev_vals(t)), ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                'FontSize', styles.font.small_text, 'Color', styles.colors.text, 'Interpreter', 'none');
        end
    end

    set(ax_lev, 'FontSize', styles.font.tick, 'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
        'XTick', 1:T, 'XTickLabel', task_labels, 'XTickLabelRotation', rot_deg, ...
        'TickLabelInterpreter', 'none', 'TickLength', [0.003, 0.008], ...
        'YGrid', 'on', 'GridColor', styles.colors.grid_color, ...
        'GridLineStyle', styles.line.grid, 'Box', 'on');
    xlim(ax_lev, [0.5, T + 0.5]);
    ylim(ax_lev, [0, y_max_lev]);
    title(ax_lev, lm.plot_diag_panel_lev, 'FontSize', styles.font.label, ...
        'FontWeight', 'bold', 'Color', styles.colors.text, 'Interpreter', 'none');
    ylabel(ax_lev, splitlines(string(lm.plot_diag_lev_ylabel)), ...
        'FontSize', styles.font.text, 'Color', styles.colors.text, 'Interpreter', 'none');
    xlabel(ax_lev, lm.plot_diag_xlabel, 'FontSize', styles.font.label, ...
        'Color', styles.colors.text, 'Interpreter', 'none');
    hold(ax_lev, 'off');

    linkaxes([ax_res, ax_lev], 'x');

    %% 4. Export 300-DPI PNG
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
