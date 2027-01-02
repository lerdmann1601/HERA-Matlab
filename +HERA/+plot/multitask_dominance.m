function [h_fig, png_path] = multitask_dominance(results, styles, lang, graphics_dir, ts)
% MULTITASK_DOMINANCE - Generates the rank-ordered N x N pairwise bootstrap dominance matrix.
%
% Syntax:
%   [h_fig, png_path] = HERA.plot.multitask_dominance(results, styles, lang, graphics_dir, ts)
%
% Description:
%   Visualizes the full N x N pairwise bootstrap dominance matrix P_agg(Row > Col) in
%   Rank 1..N order strictly using HERA.design semantic colors across all four themes:
%     - Dominates (P >= 1 - alpha/2): styles.colors.win
%     - Dominated (P <= alpha/2):     styles.colors.loss
%     - Indifference zone:            theme-blended neutral shade
%     - Diagonal:                     theme-blended diagonal shade
%   Displays percentage annotations in cells for N <= 15 (suppressed for N > 15 to prevent
%   overlap) with a clean bottom legend matching win_loss_matrix.m proportions.
%
% Workflow:
%   1. Reorder dominance matrix into Rank 1..N order and configure isotropic square figure.
%   2. Build RGB cell image from semantic theme colors and annotate percentages when N <= 15.
%   3. Add non-overlapping bottom legend and export 300-DPI PNG.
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

    sig_hi = meta.cld_threshold;
    sig_lo = 1.0 - sig_hi;
    eps_tol = 1e-12;

    %% 1. Figure Setup & RAII Font Management
    [orig_axes_font, orig_text_font] = set_arial_font_defaults();
    cleanup_fonts = onCleanup(@() restore_font_defaults(orig_axes_font, orig_text_font));

    h_fig = figure('Name', lm.plot_dom_fig_name, 'Color', styles.colors.background, 'Visible', 'off');
    max_len = max(cellfun(@strlength, ordered_names));
    scale_dim = max([1.0, N / 12, max_len / 22]);
    HERA.plot.set_figure_size(h_fig, scale_dim, scale_dim, [9.2, 9.2]);

    % Blend neutral & diagonal cells from theme palette so both light and dark modes have crisp contrast.
    bg_lum = rgb_luminance(styles.colors.background);
    if bg_lum < 0.5
        col_neutral = 0.65 * styles.colors.background + 0.35 * styles.colors.grid_color;
        col_diag    = 0.85 * styles.colors.background + 0.15 * styles.colors.grid_color;
    else
        col_neutral = styles.colors.neutral;
        col_diag    = styles.win_loss.diag_color;
    end
    col_win  = styles.colors.win;
    col_loss = styles.colors.loss;

    %% 2. Build RGB Dominance Image & Render Matrix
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

    tcl = tiledlayout(h_fig, 1, 1, 'Padding', 'loose', 'TileSpacing', 'compact');
    tcl.OuterPosition = [0.03, 0.13, 0.94, 0.84];
    title(tcl, sprintf(lm.plot_dom_title, sig_hi * 100, sig_lo * 100), ...
        'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text, 'Interpreter', 'none');

    ax = nexttile(tcl);
    imagesc(ax, dom_img);
    axis(ax, 'square');
    hold(ax, 'on');

    % Cell percentage annotations only for N <= 15 (keeps large matrices uncluttered).
    if N <= 15
        txt_lum = rgb_luminance(styles.colors.text);
        for i = 1:N
            for j = 1:N
                if i == j || ~isfinite(P_ord(i, j))
                    continue;
                end
                c_rgb = reshape(dom_img(i, j, :), 1, 3);
                c_lum = rgb_luminance(c_rgb);
                if abs(c_lum - txt_lum) >= abs(c_lum - bg_lum)
                    t_col = styles.colors.text;
                else
                    t_col = styles.colors.background;
                end
                text(ax, j, i, sprintf('%.0f%%', P_ord(i, j) * 100), ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                    'FontSize', styles.font.small_text, 'FontWeight', 'bold', 'Color', t_col);
            end
        end
    end
    hold(ax, 'off');

    set(ax, 'XTick', 1:N, 'XTickLabel', ordered_names, 'XTickLabelRotation', 60, ...
        'YTick', 1:N, 'YTickLabel', ordered_names, 'TickLabelInterpreter', 'none', ...
        'FontSize', styles.font.tick, 'XAxisLocation', 'top', 'Box', 'on', ...
        'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
        'GridColor', styles.colors.grid_color, 'GridAlpha', 0.5, ...
        'XGrid', 'on', 'YGrid', 'on', 'Layer', 'top');
    ylabel(ax, lm.plot_dom_ylabel, 'FontSize', styles.font.label, 'Color', styles.colors.text, 'Interpreter', 'none');
    xlabel(ax, lm.plot_dom_xlabel, 'FontSize', styles.font.label, 'Color', styles.colors.text, 'Interpreter', 'none');

    %% 3. Dedicated Non-Overlapping Legend Below Matrix
    ax_leg = axes('Parent', h_fig, 'Position', [0.08, 0.02, 0.84, 0.09], ...
        'Visible', 'off', 'XLim', [0, 1], 'YLim', [0, 1]);
    hold(ax_leg, 'on');
    x_pos = [0.14, 0.48, 0.80];
    swatches = {col_win, col_neutral, col_loss};
    labels = { ...
        sprintf(lm.plot_dom_legend_win, sig_hi * 100), ...
        sprintf(lm.plot_dom_legend_neutral, sig_lo * 100, sig_hi * 100), ...
        sprintf(lm.plot_dom_legend_loss, sig_lo * 100)};
    for k = 1:3
        scatter(ax_leg, x_pos(k) - 0.04, 0.5, 160, swatches{k}, 's', 'filled', ...
            'MarkerEdgeColor', styles.colors.text, 'LineWidth', 0.8);
        text(ax_leg, x_pos(k), 0.5, labels{k}, 'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'middle', 'FontSize', styles.font.small_text, ...
            'Color', styles.colors.text, 'Interpreter', 'none');
    end
    hold(ax_leg, 'off');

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
