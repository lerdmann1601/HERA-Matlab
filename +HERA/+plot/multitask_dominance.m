function [h_fig, png_path] = multitask_dominance(results, styles, lang, graphics_dir, ts)
% MULTITASK_DOMINANCE - Generates the rank-ordered N x N pairwise bootstrap dominance matrix.
%
% Syntax:
%   [h_fig, png_path] = HERA.plot.multitask_dominance(results, styles, lang, graphics_dir, ts)
%
% Description:
%   Visualizes the full N x N pairwise bootstrap dominance matrix across all four HERA themes
%   ('light', 'dark', 'colourblind light', 'colourblind dark'):
%     - Row Outranks Column (>= 1 - alpha/2): styles.colors.win
%     - Column Outranks Row (<= alpha/2):     styles.colors.loss
%     - No Clear Separation (middle zone):    distinct theme-calibrated neutral gray
%     - Diagonal:                             styles.win_loss.diag_color
%   Displays rank-prefixed model labels ('1. Model') along top (90-degree vertical) and left
%   axes, crisp half-integer cell borders, WCAG-contrasted empirical bootstrap percentages
%   for N <= 15, and a centered horizontal bottom legend.
%
% Workflow:
%   1. Reorder dominance matrix into Rank 1..N order and configure isotropic square figure.
%   2. Render RGB cell image from semantic theme colors, half-integer borders, and percentages.
%   3. Attach centered bottom legend and export 300-DPI PNG.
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
    ordered_names = results.method_names(ord);
    P_ord = results.dominance_matrix(ord, ord);

    ranked_labels = cell(1, N);
    for k = 1:N
        ranked_labels{k} = sprintf('%g. %s', results.summary(k).Rank, ordered_names{k});
    end

    ci_pct = meta.ci_level * 100.0;
    sig_hi = meta.cld_threshold;
    sig_lo = 1.0 - sig_hi;
    eps_tol = 1e-12;

    %% 1. Figure Setup & RAII Font Management
    [orig_axes_font, orig_text_font] = set_arial_font_defaults();
    cleanup_fonts = onCleanup(@() restore_font_defaults(orig_axes_font, orig_text_font));

    h_fig = figure('Name', lm.plot_dom_fig_name, 'Color', styles.colors.background, 'Visible', 'off');
    max_len = max(cellfun(@strlength, ranked_labels));
    scale_dim = max([1.0, N / 11, max_len / 20]);
    HERA.plot.set_figure_size(h_fig, scale_dim, scale_dim, [9.8, 10.0]);

    [~, bg_lum] = pick_contrasting_text_color(styles.colors.background);
    is_dark = bg_lum < 0.5;
    if is_dark
        col_diag    = styles.win_loss.diag_color;
        col_neutral = 0.24 * styles.colors.background + 0.76 * styles.colors.grid_color;
        border_col  = 0.55 * styles.colors.background + 0.45 * styles.colors.grid_color;
    else
        col_diag    = styles.win_loss.diag_color;
        col_neutral = 0.52 * styles.colors.background + 0.48 * styles.colors.grid_color;
        border_col  = 0.65 * styles.colors.background + 0.35 * styles.colors.grid_color;
    end
    col_win  = styles.colors.win;
    col_loss = styles.colors.loss;

    %% 2. Build RGB Dominance Image & Balanced Layout
    dom_img = zeros(N, N, 3);
    for i = 1:N
        for j = 1:N
            if i == j || ~isfinite(P_ord(i, j))
                dom_img(i, j, :) = col_diag;
            elseif P_ord(i, j) >= (sig_hi - eps_tol)
                dom_img(i, j, :) = col_win;
            elseif P_ord(i, j) <= (sig_lo + eps_tol)
                dom_img(i, j, :) = col_loss;
            else
                dom_img(i, j, :) = col_neutral;
            end
        end
    end

    % Standard 1x1 loose tiledlayout matching HERA.plot.win_loss_matrix (centered title, matrix, and legend).
    tcl = tiledlayout(h_fig, 1, 1, 'Padding', 'loose', 'TileSpacing', 'compact');
    sub_str = sprintf(lm.plot_dom_subtitle, ci_pct, sig_hi * 100, sig_lo * 100);
    set_multitask_header(tcl, lm.plot_dom_title, sub_str, styles, 6, 16);

    ax = nexttile(tcl);
    imagesc(ax, dom_img);
    axis(ax, 'square');
    hold(ax, 'on');

    % Draw crisp half-integer cell borders that never cross percentage text.
    for edge_pos = 1.5:1:(N - 0.5)
        xline(ax, edge_pos, '-', 'Color', border_col, 'LineWidth', 0.7, 'HandleVisibility', 'off');
        yline(ax, edge_pos, '-', 'Color', border_col, 'LineWidth', 0.7, 'HandleVisibility', 'off');
    end

    % Annotate empirical bootstrap outranking frequencies for compact matrices (N <= 15).
    if N <= 15
        for i = 1:N
            for j = 1:N
                if i == j || ~isfinite(P_ord(i, j))
                    continue;
                end
                c_rgb = reshape(dom_img(i, j, :), 1, 3);
                t_col = pick_contrasting_text_color(c_rgb);
                text(ax, j, i, sprintf('%.0f%%', P_ord(i, j) * 100), ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                    'FontSize', styles.font.text, 'FontWeight', 'bold', 'Color', t_col);
            end
        end
    end

    h_w = patch(ax, NaN, NaN, col_win, 'EdgeColor', styles.colors.text, 'LineWidth', 0.8, ...
        'DisplayName', sprintf(lm.plot_dom_legend_win, sig_hi * 100));
    h_n = patch(ax, NaN, NaN, col_neutral, 'EdgeColor', styles.colors.text, 'LineWidth', 0.8, ...
        'DisplayName', sprintf(lm.plot_dom_legend_neutral, sig_lo * 100, sig_hi * 100));
    h_l = patch(ax, NaN, NaN, col_loss, 'EdgeColor', styles.colors.text, 'LineWidth', 0.8, ...
        'DisplayName', sprintf(lm.plot_dom_legend_loss, sig_lo * 100));
    hold(ax, 'off');

    set(ax, 'XTick', 1:N, 'XTickLabel', ranked_labels, 'XTickLabelRotation', 90, ...
        'YTick', 1:N, 'YTickLabel', ranked_labels, 'TickLabelInterpreter', 'none', ...
        'FontSize', styles.font.tick, 'XAxisLocation', 'top', 'Box', 'on', ...
        'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
        'XGrid', 'off', 'YGrid', 'off', 'Layer', 'top');
    xlim(ax, [0.5, N + 0.5]);
    ylim(ax, [0.5, N + 0.5]);

    %% 3. Centered Horizontal Legend Below Matrix
    lgd = legend(ax, [h_w, h_n, h_l], 'Orientation', 'horizontal');
    lgd.Layout.Tile = 'south';
    set(lgd, 'TextColor', styles.colors.text, 'Color', styles.colors.background, ...
        'EdgeColor', styles.colors.grid_color, 'FontSize', styles.font.text, 'Interpreter', 'none');

    %% 4. Export 300-DPI PNG
    png_path = '';
    g_dir = char(graphics_dir);
    if ~isempty(g_dir)
        if ~exist(g_dir, 'dir'), mkdir(g_dir); end
        [~, f_stem, f_ext] = fileparts(lm.files.dominance_png);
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
