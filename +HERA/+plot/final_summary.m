function h_fig_summary = final_summary(results, shared_info, styles, lang, output_dir)
% FINAL_SUMMARY - Creates a combined figure with the final ranking plot and a results table.
%
% Syntax:
%   h_fig_summary = HERA.plot.final_summary(results, shared_info, styles, lang, output_dir)
%
% Description:
%   This function generates the final summary graphic which consists of two panels:
%   1. A data table showing the ranks, dataset names, and mean/sd for each metric.
%   2. A ranking plot summarizing the distribution of bootstrap ranks (area-proportional
%      frequency bubbles, globally normalized per dataset across valid bootstrap draws),
%      the confidence intervals (error bars), and the final rank.
%   The resulting figure is saved as a high-resolution PNG.
%
% Workflow:
%   1. Initialize off-screen figure and measure rendered table column widths for dynamic scaling.
%   2. Render the rank-sorted summary table (Tile 1) aligned row-for-row with rank ticks.
%   3. Render bootstrap rank CIs and globally normalized frequency bubbles (Tile 2) and export PNG.
%
% Inputs:
%   results     - (struct) Contains final ranks, bootstrap distributions, etc.
%   shared_info - (struct) General info (names, metrics, timestamp).
%   styles      - (struct) Style definitions.
%   lang        - (struct) Language pack.
%   output_dir  - (string) Path to save the PNG file.
%
% Outputs:
%   h_fig_summary - (handle) Handle to the created figure object.
%
% Author: Lukas von Erdmannsdorff

%% 1. Initialization & Figure Setup
% Unpack necessary variables.
metric_names = shared_info.metric_names;
dataset_names = shared_info.dataset_names;
num_datasets = shared_info.num_datasets;
num_metrics = numel(metric_names);
ts = shared_info.config.timestamp;

h_fig_summary = figure('Name', lang.plots.figure_names.final_ranking, 'Color', styles.colors.background, 'Visible', 'off');

% Set deterministic DPI-independent physical figure size before measuring table text extents.
HERA.plot.set_figure_size(h_fig_summary);
tcl_summary = tiledlayout(h_fig_summary, 1, 2, 'Padding', 'loose', 'TileSpacing', 'compact');
title_str_summary = sprintf([lang.plots.titles.final_ranking '\n']);
title(tcl_summary, title_str_summary, 'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text, 'Interpreter', 'none');

%% 2. Tile 1: Dynamically Sized Results Table
% Tile 1: Create the results table.
ax_table = nexttile(tcl_summary);
set(ax_table, 'Visible', 'off', 'YDir', 'reverse');
ylim(ax_table, [0.5, num_datasets + 0.5]); xlim(ax_table, [0, 1]);
% Sort by final_rank (Rank 1 -> Rank N) to enforce column-order invariance across both panels.
[~, sort_idx] = sort(results.final_rank);
sorted_names = dataset_names(sort_idx);

% Prepare all table content as strings to calculate column widths dynamically.
num_table_cols = 2 + num_metrics;
col_headers = [{lang.plots.table.rank, lang.plots.table.dataset}, reshape(metric_names, 1, [])];
table_content = cell(num_datasets, num_table_cols);

for i = 1:num_datasets
    original_idx = sort_idx(i);
    table_content{i, 1} = sprintf('%d', i);
    table_content{i, 2} = sorted_names{i};
    for m_idx = 1:num_metrics
        table_content{i, 2+m_idx} = sprintf('%.3f ± %.3f', shared_info.mean_metrics(original_idx, m_idx), shared_info.std_metrics(original_idx, m_idx));
    end
end

% Calculate the maximum width required for each column based on its content.
% Spawn temporary invisible text objects to measure exact rendered font extents in normalized tile coordinates.
max_widths = zeros(1, num_table_cols);
for j = 1:num_table_cols % Check headers first.
    t = text(ax_table, 0, 0, col_headers{j}, 'Visible', 'off', 'FontWeight', 'bold', 'FontSize', ...
        styles.font.tick, 'HorizontalAlignment', 'center', 'Interpreter', 'none');
    ext = get(t, 'Extent'); max_widths(j) = max(max_widths(j), ext(3)); delete(t);
end
for i = 1:num_datasets % Then check all content rows.
    for j = 1:num_table_cols
        fontWeight = 'normal'; if j == 1, fontWeight = 'bold'; end
        t = text(ax_table, 0, 0, table_content{i, j}, 'Visible', 'off', ...
            'FontWeight', fontWeight, 'FontSize', styles.font.text, 'HorizontalAlignment', 'center', 'Interpreter', 'none');
        ext = get(t, 'Extent'); max_widths(j) = max(max_widths(j), ext(3)); delete(t);
    end
end

% Calculate column positions based on the calculated content widths.
padding = 0.04; % Relative spacing between columns.
col_pos_vals = zeros(1, num_table_cols);

% Dynamically expand figure size if table content or dataset count exceed standard bounds.
% Scaling width by both table content and candidate count ensures rank columns (1..N) in Tile 2 remain readable.
% max() with the 3-metric reference span ensures the anchor box fits; / 0.94 reserves 6% horizontal margins;
% dividing max_widths by eff_scale_w accounts for fixed point-size fonts occupying a smaller fraction of the
% widened figure (using eff_scale_w honors set_figure_size's 48-in cap).
req_table_width = max(sum(max_widths) + padding * (num_table_cols - 1), ...
                      max_widths(1) + max_widths(2) + 3 * mean(max_widths(3:end)) + 4 * padding);
scale_w = max([1.0, req_table_width / 0.94, num_datasets / 15]);
scale_h = max(1.0, num_datasets / 15);
if scale_w > 1.0 || scale_h > 1.0
    [eff_scale_w, ~] = HERA.plot.set_figure_size(h_fig_summary, scale_w, scale_h);
    max_widths = max_widths / eff_scale_w;
end

if num_metrics >= 3
    % Center all columns together for 3 or more metrics.
    total_width = sum(max_widths) + padding * (num_table_cols - 1);
    start_pos = (1.0 - total_width) / 2; % Center the entire table within the tile.
    col_pos_vals(1) = start_pos + max_widths(1)/2;
    for j = 2:num_table_cols
        col_pos_vals(j) = col_pos_vals(j-1) + max_widths(j-1)/2 + max_widths(j)/2 + padding;
    end
else
    % For 1 or 2 metrics, anchor Rank and Dataset on the left as if 3 metric columns were present,
    % and center the metric column(s) between the Dataset column and the right edge of the tile (Rank plot).
    % (Note: this else branch handles any num_metrics ~= 3, including M >= 4 in M1_POOLED.)
    mean_metric_width = mean(max_widths(3:end));
    ref_total_width = max_widths(1) + max_widths(2) + 3 * mean_metric_width + 4 * padding;
    start_pos = max(0, (1.0 - ref_total_width) / 2);
    
    % Position Rank and Dataset columns.
    col_pos_vals(1) = start_pos + max_widths(1)/2;
    col_pos_vals(2) = col_pos_vals(1) + max_widths(1)/2 + max_widths(2)/2 + padding;
    
    % Calculate available space between Dataset column right edge and right boundary of the reference table.
    left_bound = col_pos_vals(2) + max_widths(2)/2;
    right_bound = min(1.0, start_pos + ref_total_width);
    
    % Center the active metric columns within this space.
    metrics_width = sum(max_widths(3:end)) + padding * (num_metrics - 1);
    metrics_start = left_bound + ((right_bound - left_bound) - metrics_width) / 2;
    
    col_pos_vals(3) = metrics_start + max_widths(3)/2;
    for j = 4:num_table_cols
        col_pos_vals(j) = col_pos_vals(j-1) + max_widths(j-1)/2 + max_widths(j)/2 + padding;
    end
end

% Place the headers in the table.
% y = 0.5 places headers at the top edge of reversed ylim [0.5, N+0.5] so rows 1..N align with ax_rank ticks.
y_header_pos = 0.5;
for j = 1:num_table_cols
    text(ax_table, col_pos_vals(j), y_header_pos, col_headers{j}, 'FontWeight', 'bold', 'FontSize', styles.font.tick, ...
        'HorizontalAlignment', 'center', 'Color', styles.colors.text, 'Interpreter', 'none');
end

% Place the content for each row in the table.
for i = 1:num_datasets
    y_pos = i; % This aligns rows perfectly with the plot ticks (1, 2, 3...).
    % Rank and Name
    text(ax_table, col_pos_vals(1), y_pos, table_content{i, 1}, 'FontSize', styles.font.text, ...
        'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'Color', styles.colors.text, 'Interpreter', 'none');
    text(ax_table, col_pos_vals(2), y_pos, table_content{i, 2}, 'FontSize', styles.font.text, ...
        'HorizontalAlignment', 'center', 'Color', styles.colors.text, 'Interpreter', 'none');
    % Metric data
    for m_idx = 1:num_metrics
         text(ax_table, col_pos_vals(2+m_idx), y_pos, table_content{i, 2+m_idx}, 'FontSize', styles.font.text, ...
            'HorizontalAlignment', 'center', 'Color', styles.colors.text, 'Interpreter', 'none');
    end
end

%% 3. Tile 2: Final Rank Distribution Plot & Export
% Tile 2: Create the final rank plot.
ax_rank = nexttile(tcl_summary);
hold(ax_rank, 'on');
set(ax_rank, 'Color', styles.colors.background);

% Prepare data for the rank plot, sorted by the final rank.
% Resolve confidence level safely for both CI computation (fallback) and axis labeling.
if isfield(shared_info, 'config') && isfield(shared_info.config, 'ci_level') && ~isempty(shared_info.config.ci_level)
    ci_level = shared_info.config.ci_level;
else
    ci_level = 0.95;
end
% Reuse pre-calculated rank confidence intervals if available, otherwise compute dynamically from ci_level.
if isfield(results, 'ci_lower_rank') && isfield(results, 'ci_upper_rank') && ...
   ~isempty(results.ci_lower_rank) && ~isempty(results.ci_upper_rank)
    ci_ranks = [results.ci_lower_rank(:), results.ci_upper_rank(:)];
elseif isfield(results, 'final_bootstrap_ranks') && ~isempty(results.final_bootstrap_ranks)
    alpha_rank = 1 - ci_level;
    ci_ranks = quantile(results.final_bootstrap_ranks, [alpha_rank / 2, 1 - (alpha_rank / 2)], 2);
else
    ci_ranks = [results.final_rank(:), results.final_rank(:)];
end
[~, sort_idx] = sort(results.final_rank);
sorted_names = dataset_names(sort_idx);
sorted_ci = ci_ranks(sort_idx, :);
sorted_ranks_final = reshape(results.final_rank(sort_idx), [], 1);

% Plot the confidence interval error bars as a background element.
errorbar(ax_rank, sorted_ranks_final, 1:num_datasets, ...
    sorted_ranks_final - sorted_ci(:, 1), sorted_ci(:, 2) - sorted_ranks_final, ...
    styles.errorbar.final_rank{:});

% Adapt bubble area bounds smoothly to candidate count (matching borda_consensus) so
% adjacent rank columns stay visually crisp and comparable across all dataset rows.
max_bubble_size = min(360, max(180, round(2400 / max(num_datasets, 6))));
min_bubble_size = max(25, round(max_bubble_size * 0.12));
bubble_color = styles.colors.p_significant;
bubble_edge_color = styles.colors.marker_edge;

% Loop over each dataset to plot frequency bubbles representing the bootstrap rank distribution.
for i = 1:num_datasets
    y_pos = i;
    original_idx = sort_idx(i);
    if ~isfield(results, 'final_bootstrap_ranks') || isempty(results.final_bootstrap_ranks)
        continue;
    end
    % Filter non-finite entries defensively so relative frequencies sum to 1 over valid draws.
    rank_distribution = results.final_bootstrap_ranks(original_idx, :);
    rank_distribution = rank_distribution(isfinite(rank_distribution));
    if isempty(rank_distribution), continue; end

    [unique_ranks, ~, group_idx] = unique(rank_distribution);
    counts = accumarray(group_idx, 1);
    rel_freq = counts / numel(rank_distribution);

    % Scale bubble area linearly with global bootstrap relative frequency (0..1) so
    % bubble sizes remain strictly comparable across rows (e.g., 100% vs. 5x20%) and
    % stay consistent with borda_consensus.m.
    scaled_sizes = min_bubble_size + rel_freq * (max_bubble_size - min_bubble_size);
    scatter(ax_rank, unique_ranks, repmat(y_pos, size(unique_ranks)), scaled_sizes, 'filled', ...
        'MarkerFaceColor', bubble_color, 'MarkerEdgeColor', bubble_edge_color, 'LineWidth', 0.7, ...
        'MarkerFaceAlpha', 0.8, 'HandleVisibility', 'off');
end

% Plot the final rank marker on top of the bubbles and error bars.
plot(ax_rank, sorted_ranks_final, 1:num_datasets, styles.marker.final_rank{:});
hold(ax_rank, 'off');

% Set up axes, labels, and grid for the rank plot.
set(ax_rank, 'YDir', 'reverse', 'FontSize', styles.font.tick, 'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
    'YTick', 1:num_datasets, 'YTickLabel', sorted_names, 'TickLabelInterpreter', 'none');
ylabel(ax_rank, {''}, 'FontSize', styles.font.label, 'Color', styles.colors.text); % No label, names are sufficient.
xlabel(ax_rank, sprintf(lang.plots.xlabels.final_rank, ci_level * 100), 'FontSize', styles.font.label, 'Color', styles.colors.text);
set(ax_rank, 'XGrid', 'on', 'YGrid', 'on', 'GridLineStyle', styles.line.grid, 'box', 'on', 'GridColor', styles.colors.grid_color);
xticks(ax_rank, 1:num_datasets);
xlim(ax_rank, [0.5, num_datasets + 0.5]); ylim(ax_rank, [0.5, num_datasets + 0.5]);

% Save the final summary graphic.
[~, fName, fExt] = fileparts(lang.files.final_ranking);
filename_summary = fullfile(output_dir, [fName, '_', ts, fExt]);
drawnow;
exportgraphics(h_fig_summary, filename_summary, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
fprintf(['  ' lang.plots.log_messages.graphic_saved '\n'], filename_summary);

end
