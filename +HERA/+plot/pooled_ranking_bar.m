function h_fig = pooled_ranking_bar(results, shared_info, styles, lang, subfolder_path)
% POOLED_RANKING_BAR - Generates and saves the pooled multi-metric Net-Win (Copeland) barplot.
%
% Syntax:
%   h_fig = HERA.plot.pooled_ranking_bar(results, shared_info, styles, lang, subfolder_path)
%
% Description:
%   Creates a horizontal bar chart visualizing the non-hierarchical pooled ranking
%   ('M1_POOLED') across all loaded metrics. Each dataset is ordered from Rank 1 (top)
%   to Rank N (bottom) and displays its pooled Copeland net-win score (Wins - Losses),
%   color-coded using theme- and colourblind-safe semantic colors (positive = win,
%   zero = neutral, negative = loss) with inline win/loss count annotations.
%   The figure scales dynamically with dataset count and name length, supports all
%   HERA color themes, and is saved as a 300 DPI PNG for inclusion in Ranking_Report.pdf.
%
% Workflow:
%   1. Resolve final rank ordering and pooled Copeland wins, losses, and net scores.
%   2. Map semantic colors and render horizontal net-win bars with inline W/L annotations.
%   3. Expand xlim dynamically from measured text.Extent and anchor integer ticks at 0.
%   4. Attach legend/titles and export the 300 DPI PNG.
%
% Inputs:
%   results        - (struct) Contains final_order, final_rank, all_sig_matrices, and swap_details.
%   shared_info    - (struct) General info (metric_names, dataset_names, num_datasets, config).
%   styles         - (struct) Style definitions from HERA.design (colors, fonts, lines).
%   lang           - (struct) Language pack for localized titles, labels, and filenames.
%   subfolder_path - (string) Directory path where the PNG file is saved.
%
% Outputs:
%   h_fig          - (handle) Handle to the created figure object.
%
% Author: Lukas von Erdmannsdorff

arguments
    results (1,1) struct
    shared_info (1,1) struct
    styles (1,1) struct
    lang (1,1) struct
    subfolder_path (1,1) string
end

%% 1. Resolve Rank Order & Pooled Scores
% Unpack shared metadata.
metric_names = shared_info.metric_names;
dataset_names = shared_info.dataset_names;
num_datasets = shared_info.num_datasets;
num_metrics = numel(metric_names);
ts = shared_info.config.timestamp;

% Resolve final ranking order (Rank 1 .. Rank N) with defensive fallbacks.
if isfield(results, 'final_order') && numel(results.final_order) == num_datasets
    order = results.final_order(:)';
elseif isfield(results, 'final_rank') && numel(results.final_rank) == num_datasets
    [~, order] = sort(results.final_rank(:));
    order = order(:)';
else
    order = 1:num_datasets;
end

% Resolve pooled wins, losses, and net-win scores (recompute loop-based from sig matrices if absent).
has_pooled_details = isfield(results, 'swap_details') && isstruct(results.swap_details) ...
    && isfield(results.swap_details, 'pooled_net_scores') ...
    && numel(results.swap_details.pooled_net_scores) == num_datasets ...
    && isfield(results.swap_details, 'pooled_wins') ...
    && isfield(results.swap_details, 'pooled_losses');

if has_pooled_details
    pooled_wins   = results.swap_details.pooled_wins(:);
    pooled_losses = results.swap_details.pooled_losses(:);
    pooled_net    = results.swap_details.pooled_net_scores(:);
else
    wins_per_m   = zeros(num_datasets, num_metrics);
    losses_per_m = zeros(num_datasets, num_metrics);
    for m_idx = 1:num_metrics
        sig_mat = results.all_sig_matrices{m_idx};
        % sig_mat orientation invariant: row sums count wins, column sums count losses.
        wins_per_m(:, m_idx)   = sum(sig_mat, 2);
        losses_per_m(:, m_idx) = sum(sig_mat, 1)';
    end
    pooled_wins   = sum(wins_per_m, 2);
    pooled_losses = sum(losses_per_m, 2);
    pooled_net    = pooled_wins - pooled_losses;
end

% Order values and labels from Rank 1 (top) to Rank N (bottom).
sorted_net    = pooled_net(order);
sorted_wins   = pooled_wins(order);
sorted_losses = pooled_losses(order);
sorted_names  = dataset_names(order);

% Assign theme- and colourblind-safe bar colors based on net-win sign.
bar_colors = repmat(styles.colors.p_nonsignificant, num_datasets, 1);
pos_mask = sorted_net > 0;
neg_mask = sorted_net < 0;
if any(pos_mask)
    bar_colors(pos_mask, :) = repmat(styles.colors.win, sum(pos_mask), 1);
end
if any(neg_mask)
    bar_colors(neg_mask, :) = repmat(styles.colors.loss, sum(neg_mask), 1);
end

%% 2. Render Horizontal Net-Win Bars & Annotations
% Create figure with DPI-independent physical dimensions, expanding for long names or large N.
h_fig = figure('Name', lang.plots.figure_names.pooled_ranking, 'Color', styles.colors.background, 'Visible', 'off');
scale_w = max(1.0, max(cellfun(@strlength, sorted_names)) / 28);
scale_h = max(1.0, num_datasets / 15);
HERA.plot.set_figure_size(h_fig, scale_w, scale_h);

tcl = tiledlayout(h_fig, 1, 1, 'Padding', 'compact');
ax = nexttile(tcl);
hold(ax, 'on');
set(ax, 'Color', styles.colors.background);

% Plot horizontal net-win bars with flat per-bar semantic coloring.
barh(ax, 1:num_datasets, sorted_net, 'FaceColor', 'flat', 'CData', bar_colors, ...
    'EdgeColor', styles.colors.bar_edge, 'BarWidth', 0.7, 'HandleVisibility', 'off');

% Draw vertical zero reference axis line separating positive and negative Copeland scores.
xline(ax, 0, '-', 'Color', styles.colors.text, 'LineWidth', 1.0, 'HandleVisibility', 'off');

% Add compact semantic legend entries using invisible patches so all three states are clearly explained.
h_leg_pos = patch(ax, NaN, NaN, styles.colors.win, 'EdgeColor', styles.colors.bar_edge, ...
    'DisplayName', lang.plots.legend.net_positive);
h_leg_neu = patch(ax, NaN, NaN, styles.colors.p_nonsignificant, 'EdgeColor', styles.colors.bar_edge, ...
    'DisplayName', lang.plots.legend.net_neutral);
h_leg_neg = patch(ax, NaN, NaN, styles.colors.loss, 'EdgeColor', styles.colors.bar_edge, ...
    'DisplayName', lang.plots.legend.net_negative);

% Determine initial horizontal span and clean integer ticks (guarded against all-zero degenerate case).
% Include 0 so the reference line stays in range; floor raw_span at 2 so pad_offset stays strictly positive.
min_val = min([0; sorted_net(:)]);
max_val = max([0; sorted_net(:)]);
raw_span = max(2, max_val - min_val);
pad_offset = 0.02 * raw_span;

% Place crisp inline annotations (Net Score + W/L breakdown) beside every bar.
% Positive bars extend left-aligned right of v, negative right-aligned left of v, and zero bars sit
% right of x = 0 so labels never collide with the vertical zero reference line.
h_labels = gobjects(num_datasets, 1);
for r = 1:num_datasets
    v = sorted_net(r);
    if v > 0
        lbl_str = sprintf('%+d (%dW / %dL)', v, sorted_wins(r), sorted_losses(r));
        h_labels(r) = text(ax, v + pad_offset, r, lbl_str, ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
            'FontSize', styles.font.small_text, 'Color', styles.colors.text, 'Interpreter', 'none');
    elseif v < 0
        lbl_str = sprintf('%+d (%dW / %dL)', v, sorted_wins(r), sorted_losses(r));
        h_labels(r) = text(ax, v - pad_offset, r, lbl_str, ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', ...
            'FontSize', styles.font.small_text, 'Color', styles.colors.text, 'Interpreter', 'none');
    else
        lbl_str = sprintf('0 (%dW / %dL)', sorted_wins(r), sorted_losses(r));
        h_labels(r) = text(ax, pad_offset, r, lbl_str, ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
            'FontSize', styles.font.small_text, 'Color', styles.colors.text, 'Interpreter', 'none');
    end
end

% Configure axes, grid, labels, and integer x-ticks.
set(ax, 'YDir', 'reverse', 'FontSize', styles.font.tick, ...
    'YTick', 1:num_datasets, 'YTickLabel', sorted_names, ...
    'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
    'GridColor', styles.colors.grid_color, 'GridLineStyle', styles.line.grid, ...
    'TickLabelInterpreter', 'none', 'XGrid', 'on', 'YGrid', 'on', 'Box', 'on');
ylim(ax, [0.5, num_datasets + 0.5]);

%% 3. Dynamic Extent-Based Scaling & Zero-Anchored Integer Ticks
% Compute generous initial xlim, then refine dynamically from measured label extents so text never clips.
% A preliminary xlim + drawnow is required because text.Extent is returned in current data units.
xlim(ax, [min_val - 0.35 * raw_span, max_val + 0.35 * raw_span]);
drawnow;
label_left_min  = min_val;
label_right_max = max_val;
for r = 1:num_datasets
    ext = h_labels(r).Extent;
    label_left_min  = min(label_left_min, ext(1));
    label_right_max = max(label_right_max, ext(1) + ext(3));
end
margin_x = max(0.35, 0.08 * (label_right_max - label_left_min));
x_lo = min(min_val - margin_x, label_left_min - margin_x);
x_hi = max(max_val + margin_x, label_right_max + margin_x);
if x_hi <= x_lo
    x_lo = -1; x_hi = 1;
end
xlim(ax, [x_lo, x_hi]);

% Build clean integer ticks anchored at 0.
% Copeland net scores are exact integers; stepping symmetrically outward from 0 guarantees 0 is labeled
% while capping tick count near ~10 (tick_hi < tick_lo guards degenerate narrow spans).
tick_lo = ceil(x_lo);
tick_hi = floor(x_hi);
if tick_hi < tick_lo
    tick_vals = 0;
else
    tick_step = max(1, ceil((tick_hi - tick_lo) / 10));
    pos_ticks = 0:tick_step:tick_hi;
    neg_ticks = fliplr(0:-tick_step:tick_lo);
    tick_vals = unique([neg_ticks, pos_ticks]);
end
xticks(ax, tick_vals);

xlabel(ax, sprintf(lang.plots.xlabels.pooled_net_score, num_metrics), ...
    'FontSize', styles.font.label, 'Color', styles.colors.text, 'Interpreter', 'none');
ylabel(ax, lang.plots.ylabels.rank_pooled, ...
    'FontSize', styles.font.label, 'Color', styles.colors.text);

%% 4. Legend, Title & PNG Export
% Place compact horizontal legend below the axes so it never overlaps bars or annotations.
lgd = legend(ax, [h_leg_pos, h_leg_neu, h_leg_neg], 'Location', 'southoutside', 'Orientation', 'horizontal');
set(lgd, 'Color', styles.colors.background, 'TextColor', styles.colors.text, 'EdgeColor', styles.colors.text, ...
    'FontSize', styles.font.small_text);

% Add two-line title showing the pooled mode and all participating metrics.
title_lines = { ...
    lang.plots.titles.pooled_ranking, ...
    sprintf(lang.plots.titles.pooled_ranking_subtitle, strjoin(metric_names, ', '))};
title(tcl, title_lines, 'FontSize', styles.font.title, 'FontWeight', 'bold', ...
    'Color', styles.colors.text, 'Interpreter', 'none');
hold(ax, 'off');

% Save high-resolution PNG graphic.
[~, fName, fExt] = fileparts(lang.files.pooled_ranking);
filename = fullfile(subfolder_path, [fName, '_', ts, fExt]);
drawnow;
exportgraphics(h_fig, filename, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
fprintf(['  ' lang.plots.log_messages.graphic_saved '\n'], filename);

end
