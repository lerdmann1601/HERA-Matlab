function [h_fig, saved_paths] = multitask_summary(results, styles, lang, graphics_dir, top_output_dir, ts)
% MULTITASK_SUMMARY - Generates the 3-panel multi-task decision summary figure.
%
% Syntax:
%   [h_fig, saved_paths] = HERA.plot.multitask_summary(results, styles, lang, graphics_dir, top_output_dir, ts)
%
% Description:
%   Creates the primary decision-view graphic for HERA.aggregate_tasks strictly using
%   HERA.design semantic colors across all four themes ('light', 'dark', 'colourblind light',
%   'colourblind dark'):
%     - Tile 1 (Table): Dynamically measured HERA summary table aligned row-for-row
%       with Rank 1..N (Rank, CLD, Model, Score [CI], Worst, LOO), flagging single-task
%       collapse alerts with styles.colors.loss.
%     - Tile 2 (Scores): Horizontal primary-mode score errorbars (Mid-p BC-CI) with
%       neutral reference line and collapse highlighting.
%     - Tile 3 (Ranks): Area-proportional bootstrap rank frequency bubbles (1..N),
%       empirical Rank-CI bars, worst-task rank diamond (styles.colors.loss), and
%       shadow-mode rank marker for collapsed models.
%   Saves 300-DPI PNG copies to Graphics/ and the top-level MultiTask_<ts>/ folder.
%
% Workflow:
%   1. Configure off-screen figure, RAII Arial font defaults, and dynamic text measurements.
%   2. Render Tile 1 (table), Tile 2 (BC-CI scores), and Tile 3 (rank bubbles & worst-task).
%   3. Export 300-DPI PNGs to graphics_dir and top_output_dir.
%
% Inputs:
%   results        - (struct) Aggregation results from HERA.stats.aggregate_tasks.
%   styles         - (struct) Style definitions from HERA.design.
%   lang           - (struct) Localized language pack.
%   graphics_dir   - (char/string) Path to Graphics/ folder (or '' to skip export).
%   top_output_dir - (char/string) Top-level MultiTask_<ts>/ folder for convenience copy (or '').
%   ts             - (char/string) Timestamp suffix for output filenames.
%
% Outputs:
%   h_fig       - (matlab.ui.Figure) Handle to the generated off-screen figure.
%   saved_paths - (struct) Paths .graphics_png and .top_png (empty when not saved).
%
% Author: Lukas von Erdmannsdorff

    arguments
        results (1,1) struct
        styles (1,1) struct
        lang (1,1) struct
        graphics_dir = ''
        top_output_dir = ''
        ts = ''
    end

    lm = lang.multitask;
    meta = results.meta;
    s_rows = results.summary;
    N = numel(s_rows);
    ci_pct = meta.ci_level * 100;
    is_additive = strcmp(meta.mode, 'additive');

    %% 1. Figure Setup & RAII Font Management
    [orig_axes_font, orig_text_font] = set_arial_font_defaults();
    cleanup_fonts = onCleanup(@() restore_font_defaults(orig_axes_font, orig_text_font));

    h_fig = figure('Name', lm.plot_summary_fig_name, 'Color', styles.colors.background, 'Visible', 'off');
    HERA.plot.set_figure_size(h_fig, 1.0, 1.0, [13.5, 7.2]);

    tcl = tiledlayout(h_fig, 1, 7, 'Padding', 'loose', 'TileSpacing', 'compact');
    if is_additive
        mode_lbl = lm.mode_label_additive;
    else
        mode_lbl = lm.mode_label_soft_veto;
    end
    title(tcl, sprintf(lm.plot_summary_title, mode_lbl, meta.n_tasks), ...
        'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text, 'Interpreter', 'none');
    subtitle(tcl, sprintf(lm.plot_summary_subtitle, meta.rank_source_used, meta.B_agg, ci_pct, meta.loo_stability_pct), ...
        'FontSize', styles.font.small_text, 'Color', styles.colors.text, 'Interpreter', 'none');

    %% 2. Tile 1: Dynamically Measured Summary Table
    ax_tbl = nexttile(tcl, [1, 3]);
    set(ax_tbl, 'Visible', 'off', 'YDir', 'reverse');
    ylim(ax_tbl, [0.5, N + 0.5]);
    xlim(ax_tbl, [0, 1]);

    col_headers = { ...
        lm.plot_summary_col_rank, ...
        lm.plot_summary_col_cld, ...
        lm.plot_summary_col_model, ...
        sprintf(lm.plot_summary_col_score, ci_pct), ...
        lm.plot_summary_col_worst, ...
        lm.plot_summary_col_loo};
    num_cols = numel(col_headers);
    tbl_cells = cell(N, num_cols);
    is_collapsed = false(N, 1);

    for i = 1:N
        r = s_rows(i);
        is_collapsed(i) = logical(r.Collapse_Flag);
        model_lbl = char(r.Model);
        if is_collapsed(i)
            model_lbl = sprintf('%s%s', model_lbl, lm.plot_summary_collapse_tag);
        end
        tbl_cells{i, 1} = sprintf('%g', r.Rank);
        tbl_cells{i, 2} = char(r.CLD_Group);
        tbl_cells{i, 3} = model_lbl;
        tbl_cells{i, 4} = sprintf('%+.2f [%+.2f, %+.2f]', r.Score, r.Score_CI_Lower, r.Score_CI_Upper);
        if ~is_additive
            tbl_cells{i, 4} = sprintf('%.2f [%.2f, %.2f]', r.Score, r.Score_CI_Lower, r.Score_CI_Upper);
        end
        tbl_cells{i, 5} = sprintf('%g', r.Worst_Task_Rank);
        tbl_cells{i, 6} = sprintf('%g-%g', r.LOO_Rank_Min, r.LOO_Rank_Max);
    end

    % Measure exact rendered widths before resizing so fixed-point text never clips.
    max_w = zeros(1, num_cols);
    for j = 1:num_cols
        th = text(ax_tbl, 0, 0, col_headers{j}, 'Visible', 'off', 'FontWeight', 'bold', ...
            'FontSize', styles.font.small_text, 'HorizontalAlignment', 'center', 'Interpreter', 'none');
        ext = get(th, 'Extent');
        max_w(j) = max(max_w(j), ext(3));
        delete(th);
    end
    for i = 1:N
        for j = 1:num_cols
            fw = 'normal';
            if j == 1, fw = 'bold'; end
            tc = text(ax_tbl, 0, 0, tbl_cells{i, j}, 'Visible', 'off', 'FontWeight', fw, ...
                'FontSize', styles.font.small_text, 'HorizontalAlignment', 'center', 'Interpreter', 'none');
            ext = get(tc, 'Extent');
            max_w(j) = max(max_w(j), ext(3));
            delete(tc);
        end
    end

    col_pad = 0.03;
    req_tbl_w = sum(max_w) + col_pad * (num_cols - 1);
    scale_w = max([1.0, req_tbl_w / 0.94, N / 15]);
    scale_h = max(1.0, N / 14);
    if scale_w > 1.0 || scale_h > 1.0
        [eff_sw, ~] = HERA.plot.set_figure_size(h_fig, scale_w, scale_h, [13.5, 7.2]);
        max_w = max_w / eff_sw;
    end

    total_w = sum(max_w) + col_pad * (num_cols - 1);
    if total_w > 0.98
        % If capped at 48 in, compress column spacing smoothly to keep everything inside [0.01, 0.99].
        shrink = 0.96 / total_w;
        max_w = max_w * shrink;
        col_pad = col_pad * shrink;
        total_w = sum(max_w) + col_pad * (num_cols - 1);
    end
    start_x = (1.0 - total_w) / 2;
    col_x = zeros(1, num_cols);
    col_x(1) = start_x + max_w(1) / 2;
    for j = 2:num_cols
        col_x(j) = col_x(j - 1) + max_w(j - 1) / 2 + max_w(j) / 2 + col_pad;
    end

    y_hdr = 0.5;
    for j = 1:num_cols
        text(ax_tbl, col_x(j), y_hdr, col_headers{j}, 'FontWeight', 'bold', ...
            'FontSize', styles.font.small_text, 'HorizontalAlignment', 'center', ...
            'Color', styles.colors.text, 'Interpreter', 'none');
    end
    for i = 1:N
        row_col = styles.colors.text;
        if is_collapsed(i)
            row_col = styles.colors.loss;
        end
        for j = 1:num_cols
            fw = 'normal';
            c_use = styles.colors.text;
            if j == 1
                fw = 'bold';
            elseif j == 3 && is_collapsed(i)
                fw = 'bold';
                c_use = row_col;
            elseif j == 5 && is_collapsed(i)
                c_use = row_col;
            end
            text(ax_tbl, col_x(j), i, tbl_cells{i, j}, 'FontSize', styles.font.small_text, ...
                'FontWeight', fw, 'HorizontalAlignment', 'center', 'Color', c_use, 'Interpreter', 'none');
        end
    end

    %% 3. Tile 2: Horizontal Primary Score Errorbars (Mid-p BC-CI)
    ax_score = nexttile(tcl, [1, 2]);
    hold(ax_score, 'on');
    set(ax_score, 'Color', styles.colors.background);

    scores_ord = [s_rows.Score]';
    ci_lo_ord = [s_rows.Score_CI_Lower]';
    ci_hi_ord = [s_rows.Score_CI_Upper]';
    y_idx = (1:N)';

    if is_additive
        ref_x = 0.0;
        x_lim = [-1.08, 1.08];
        x_lbl = sprintf(lm.plot_summary_xlabel_add, ci_pct);
    else
        ref_x = (N + 1) / (2 * N);
        x_lim = [max(0.0, 1 / N - 0.06), 1.06];
        x_lbl = sprintf(lm.plot_summary_xlabel_sv, ci_pct);
    end
    xline(ax_score, ref_x, '--', 'Color', styles.colors.grid_color, 'LineWidth', 1.0, 'HandleVisibility', 'off');

    % Draw exact [ci_lo_ord, ci_hi_ord] intervals centered on the CI midpoint with LineStyle='none'
    % (styles.errorbar.detail_ci) so strongly skewed BC-CIs never invert errorbars or draw
    % unintended diagonal lines connecting consecutive rows.
    mid_score_ci = 0.5 * (ci_lo_ord + ci_hi_ord);
    half_score_ci = max(0, 0.5 * (ci_hi_ord - ci_lo_ord));
    errorbar(ax_score, mid_score_ci, y_idx, half_score_ci, half_score_ci, ...
        styles.errorbar.detail_ci{:}, 'HandleVisibility', 'off');

    % Plot normal vs collapse-flagged models with semantic theme colors.
    norm_mask = ~is_collapsed;
    if any(norm_mask)
        scatter(ax_score, scores_ord(norm_mask), y_idx(norm_mask), 46, styles.colors.p_significant, 'filled', ...
            'MarkerEdgeColor', styles.colors.marker_edge, 'LineWidth', 0.8, 'DisplayName', lm.plot_summary_legend_primary);
    end
    if any(is_collapsed)
        scatter(ax_score, scores_ord(is_collapsed), y_idx(is_collapsed), 60, styles.colors.loss, 'filled', 's', ...
            'MarkerEdgeColor', styles.colors.marker_edge, 'LineWidth', 0.9, 'DisplayName', lm.plot_summary_legend_shadow);
    end

    set(ax_score, 'YDir', 'reverse', 'FontSize', styles.font.tick, ...
        'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
        'YTick', 1:N, 'YTickLabel', {}, 'XGrid', 'on', 'YGrid', 'on', ...
        'GridColor', styles.colors.grid_color, 'GridLineStyle', styles.line.grid, 'Box', 'on');
    xlim(ax_score, x_lim);
    ylim(ax_score, [0.5, N + 0.5]);
    xlabel(ax_score, x_lbl, 'FontSize', styles.font.small_text, 'Color', styles.colors.text, 'Interpreter', 'none');
    hold(ax_score, 'off');

    %% 4. Tile 3: Bootstrap Rank Bubbles, 95% Rank-CI & Worst-Task Rank Diamond
    ax_rank = nexttile(tcl, [1, 2]);
    hold(ax_rank, 'on');
    set(ax_rank, 'Color', styles.colors.background);

    rank_ord = [s_rows.Rank]';
    rci_lo_ord = [s_rows.Rank_CI_Lower]';
    rci_hi_ord = [s_rows.Rank_CI_Upper]';
    worst_ord = [s_rows.Worst_Task_Rank]';
    shadow_ord = [s_rows.Shadow_Mode_Rank]';

    % Draw exact empirical [rci_lo_ord, rci_hi_ord] intervals via midpoint + half-width so
    % skewed bootstrap rank distributions stay strictly accurate beneath the bubble overlay.
    mid_rank_ci = 0.5 * (rci_lo_ord + rci_hi_ord);
    half_rank_ci = max(0, 0.5 * (rci_hi_ord - rci_lo_ord));
    errorbar(ax_rank, mid_rank_ci, y_idx, half_rank_ci, half_rank_ci, ...
        styles.errorbar.detail_ci{:}, 'HandleVisibility', 'off');

    % Scale bubble area smoothly by N so adjacent integer rank columns never overlap.
    max_bubble = min(360, max(180, round(2400 / max(N, 6))));
    min_bubble = max(25, round(max_bubble * 0.12));
    has_boot = isfield(results, 'boot_ranks') && ~isempty(results.boot_ranks);

    for i = 1:N
        orig_i = results.final_order(i);
        if has_boot
            r_dist = results.boot_ranks(orig_i, :);
            r_dist = r_dist(isfinite(r_dist));
            if isempty(r_dist), continue; end
            [u_r, ~, g_idx] = unique(round(r_dist, 4));
            counts = accumarray(g_idx, 1);
            rel_freq = counts / numel(r_dist);
        else
            rel_freq = results.rank_distribution(orig_i, :)';
            nz = rel_freq > 0;
            u_r = find(nz);
            rel_freq = rel_freq(nz);
        end
        b_sizes = min_bubble + rel_freq * (max_bubble - min_bubble);
        scatter(ax_rank, u_r, repmat(i, size(u_r)), b_sizes, 'filled', ...
            'MarkerFaceColor', styles.colors.p_significant, 'MarkerEdgeColor', styles.colors.marker_edge, ...
            'LineWidth', 0.6, 'MarkerFaceAlpha', 0.72, 'HandleVisibility', 'off');
    end

    % Worst-task rank diamond (semantic loss color).
    scatter(ax_rank, worst_ord, y_idx, 52, styles.colors.loss, 'filled', 'd', ...
        'MarkerEdgeColor', styles.colors.marker_edge, 'LineWidth', 0.7, ...
        'DisplayName', lm.plot_summary_legend_worst);

    % Shadow-mode rank marker for collapse-flagged models (semantic secondary accent).
    if any(is_collapsed)
        scatter(ax_rank, shadow_ord(is_collapsed), y_idx(is_collapsed), 64, styles.colors.rel_face, 's', ...
            'LineWidth', 1.6, 'DisplayName', lm.plot_summary_legend_shadow);
    end

    % Primary rank point marker on top.
    plot(ax_rank, rank_ord, y_idx, styles.marker.final_rank{:}, 'DisplayName', lm.plot_summary_legend_primary);

    set(ax_rank, 'YDir', 'reverse', 'FontSize', styles.font.tick, ...
        'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
        'YTick', 1:N, 'YTickLabel', {}, 'XGrid', 'on', 'YGrid', 'on', ...
        'GridColor', styles.colors.grid_color, 'GridLineStyle', styles.line.grid, 'Box', 'on');
    if N <= 20
        xticks(ax_rank, 1:N);
    end
    xlim(ax_rank, [0.5, N + 0.5]);
    ylim(ax_rank, [0.5, N + 0.5]);
    xlabel(ax_rank, sprintf(lm.plot_summary_xlabel_rank, ci_pct), ...
        'FontSize', styles.font.small_text, 'Color', styles.colors.text, 'Interpreter', 'none');

    % Anchor horizontal legend along the full south margin of the 7-column tiledlayout so
    % multi-item labels (including collapse markers) span cleanly without clipping in Tile 3.
    lgd = legend(ax_rank, 'Orientation', 'horizontal');
    lgd.Layout.Tile = 'south';
    set(lgd, 'TextColor', styles.colors.text, 'Color', styles.colors.background, ...
        'EdgeColor', styles.colors.grid_color, 'FontSize', styles.font.small_text, 'Interpreter', 'none');
    hold(ax_rank, 'off');

    % Lock Y-limits across table, score, and rank panels for exact row-by-row alignment.
    linkaxes([ax_tbl, ax_score, ax_rank], 'y');

    %% 5. Export 300-DPI PNGs
    saved_paths = struct('graphics_png', '', 'top_png', '');
    ts_str = char(ts);
    [~, f_stem, f_ext] = fileparts(lm.files.summary_png);
    if isempty(ts_str)
        out_fname = [f_stem, f_ext];
    else
        out_fname = [f_stem, '_', ts_str, f_ext];
    end

    drawnow;
    g_dir = char(graphics_dir);
    if ~isempty(g_dir)
        if ~exist(g_dir, 'dir'), mkdir(g_dir); end
        g_path = fullfile(g_dir, out_fname);
        exportgraphics(h_fig, g_path, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
        saved_paths.graphics_png = g_path;
    end

    t_dir = char(top_output_dir);
    if ~isempty(t_dir)
        if ~exist(t_dir, 'dir'), mkdir(t_dir); end
        t_path = fullfile(t_dir, out_fname);
        if ~isempty(saved_paths.graphics_png) && isfile(saved_paths.graphics_png)
            copyfile(saved_paths.graphics_png, t_path);
        else
            exportgraphics(h_fig, t_path, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
        end
        saved_paths.top_png = t_path;
    end

    clear cleanup_fonts;
end
