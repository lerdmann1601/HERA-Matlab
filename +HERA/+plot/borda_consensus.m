function h_fig_borda = borda_consensus(results, shared_info, styles, lang, subfolder_ranking)
% BORDA_CONSENSUS - Visualizes the result of the sensitivity analysis as a consensus ranking.
%
% Syntax:
%   h_fig_borda = HERA.plot.borda_consensus(results, shared_info, styles, lang, subfolder_ranking)
%
% Description:
%   This function creates a two-panel Borda sensitivity analysis graphic if sensitivity
%   analysis was performed:
%   1. Left panel: A lollipop chart displaying the normalized Borda consensus score (0-100%)
%      for each dataset, sorted from highest to lowest consensus rank.
%   2. Right panel: A shared-row rank distribution panel displaying the observed rank range
%      and permutation rank frequencies (N..1, best on right) across all metric-order permutations.
%   The resulting figure scales dynamically with dataset count and name length, supports all
%   HERA color themes, and is saved as a high-resolution PNG.
%   Returns an empty graphics object if no sensitivity analysis results are present.
%
% Inputs:
%   results           - (struct) Contains borda_results and all_permutation_ranks.
%   shared_info       - (struct) General info (names, dataset count, timestamp).
%   styles            - (struct) Style definitions.
%   lang              - (struct) Language pack.
%   subfolder_ranking - (string) Path to save the PNG file.
%
% Outputs:
%   h_fig_borda       - (handle) Handle to the created figure or gobjects(0).
%
% Author: Lukas von Erdmannsdorff

% Unpack necessary variables.
dataset_names = shared_info.dataset_names;
num_datasets = shared_info.num_datasets;
ts = shared_info.config.timestamp;

if isfield(results, 'borda_results') && ~isempty(results.borda_results)
    % Create the figure for the Borda consensus ranking plot.
    h_fig_borda = figure('Name', lang.plots.figure_names.borda_plot, 'Color', styles.colors.background, 'Visible', 'off');
    
    % Set figure paper properties for consistent PDF export.
    set(h_fig_borda, 'PaperUnits', 'inches');
    set(h_fig_borda, 'PaperSize', [12, 9.5]);
    set(h_fig_borda, 'PaperPosition', [0, 0, 12, 9.5]);
    
    % Dynamically expand figure size if dataset names or candidate count exceed standard bounds.
    % Scaling width by both name length and dataset count ensures long labels in the lollipop panel
    % and discrete rank columns (1..N) in the distribution panel remain clearly readable.
    max_name_len = max(cellfun(@strlength, dataset_names));
    scale_w = max([1.0, max_name_len / 28, num_datasets / 15]);
    scale_h = max(1.0, num_datasets / 15);
    if scale_w > 1.0 || scale_h > 1.0
        fig_pos = get(h_fig_borda, 'Position');
        set(h_fig_borda, 'Position', [fig_pos(1), fig_pos(2), fig_pos(3) * scale_w, fig_pos(4) * scale_h]);
        set(h_fig_borda, 'PaperSize', [12 * scale_w, 9.5 * scale_h]);
        set(h_fig_borda, 'PaperPosition', [0, 0, 12 * scale_w, 9.5 * scale_h]);
    end

    % Use a 3:2 two-panel layout with loose outer margins (matching final_summary and win_loss_matrix)
    % so the left lollipop panel (with Y-axis dataset labels) and right rank distribution panel stay balanced.
    tcl_borda = tiledlayout(1, 5, 'Padding', 'loose', 'TileSpacing', 'compact');
    
    % Prepare and sort data based on the Borda consensus rank.
    num_perms = max(1, size(results.all_permutation_ranks, 2));
    [~, sort_idx_borda] = sort(results.borda_results.rank);
    sorted_names_borda = dataset_names(sort_idx_borda);
    sorted_scores = results.borda_results.score(sort_idx_borda);
    sorted_rank_dist = results.borda_results.rank_distribution(sort_idx_borda);

    %% Tile 1: Borda Consensus Score Lollipop Chart
    ax_lollipop = nexttile(tcl_borda, [1, 3]);
    hold(ax_lollipop, 'on');
    
    for i = 1:num_datasets
        y_pos = i;
        % Draw the lollipop stem.
        plot(ax_lollipop, [0, sorted_scores(i)], [y_pos, y_pos], '-', ...
            'Color', styles.colors.borda, 'LineWidth', 1.5);
        % Draw the main marker for the Borda consensus score.
        scatter(ax_lollipop, sorted_scores(i), y_pos, 100, styles.colors.p_significant, 'filled', ...
            'MarkerEdgeColor', styles.colors.marker_edge, 'LineWidth', 1);
        % Add a clean percentage label directly beside the marker.
        text(ax_lollipop, sorted_scores(i) + 2.8, y_pos, sprintf('%.1f%%', sorted_scores(i)), ...
            'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left', ...
            'FontSize', styles.font.tick, 'Color', styles.colors.text);
    end

    % Configure axes, labels, and grid for the Borda lollipop panel.
    set(ax_lollipop, 'Color', styles.colors.background, 'YDir', 'reverse', 'FontSize', styles.font.tick, ...
        'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
        'YTick', 1:num_datasets, 'YTickLabel', sorted_names_borda, 'TickLabelInterpreter', 'none', ...
        'XGrid', 'on', 'YGrid', 'on', 'GridColor', styles.colors.grid_color, ...
        'GridLineStyle', styles.line.grid, 'Box', 'on');
    xlabel(ax_lollipop, lang.plots.xlabels.borda_rank, 'FontSize', styles.font.label, 'Color', styles.colors.text);
    xticks(ax_lollipop, 0:10:100);
    % Keep symmetric margins [-5, 105] by default, expanding right bound only if high scores need label room.
    max_score = max([0; sorted_scores(:)], [], 'omitnan');
    xlim(ax_lollipop, [-5, max(105, ceil(max_score + 20))]);
    ylim(ax_lollipop, [0.5, num_datasets + 0.5]);
    hold(ax_lollipop, 'off');

    %% Tile 2: Permutation Rank Distribution Panel (1..N)
    ax_dist = nexttile(tcl_borda, [1, 2]);
    hold(ax_dist, 'on');

    % Adapt bubble bounds smoothly to candidate count so adjacent rank columns never overlap.
    max_bubble = min(360, max(180, round(2400 / max(num_datasets, 6))));
    min_bubble = max(25, round(max_bubble * 0.12));

    for i = 1:num_datasets
        y_pos = i;
        dist_data = sorted_rank_dist{i};
        if isempty(dist_data), continue; end
        unique_ranks = dist_data(:, 1);
        counts = dist_data(:, 2);
        scaled_sizes = min_bubble + (counts / num_perms) * (max_bubble - min_bubble);

        % Draw horizontal span line across the observed min-to-max permutation ranks.
        if numel(unique_ranks) > 1
            plot(ax_dist, [min(unique_ranks), max(unique_ranks)], [y_pos, y_pos], '-', ...
                'Color', styles.colors.intermediate_ci, 'LineWidth', 1.2);
        end

        % Draw frequency-scaled bubbles on the inverted rank axis (N = Worst on left, 1 = Best on right).
        scatter(ax_dist, unique_ranks, repmat(y_pos, size(unique_ranks)), scaled_sizes, 'filled', ...
            'MarkerFaceColor', styles.colors.p_significant, 'MarkerEdgeColor', styles.colors.marker_edge, ...
            'MarkerFaceAlpha', 0.75, 'LineWidth', 0.7);
    end

    % Resolve x-axis label with safe fallback for custom/legacy language packs.
    if isfield(lang.plots.xlabels, 'borda_rank_dist')
        xlabel_dist = lang.plots.xlabels.borda_rank_dist;
    else
        xlabel_dist = 'Permutation Ranks (range and frequency)';
    end

    % Configure axes, labels, and grid for the rank distribution panel (shared Y-order with Tile 1).
    % XDir is reversed so best ranks (Rank 1) align to the right, matching the 0-100% Borda score direction.
    set(ax_dist, 'Color', styles.colors.background, 'XDir', 'reverse', 'YDir', 'reverse', 'FontSize', styles.font.tick, ...
        'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
        'YTick', 1:num_datasets, 'YTickLabel', {}, ...
        'XGrid', 'on', 'YGrid', 'on', 'GridColor', styles.colors.grid_color, ...
        'GridLineStyle', styles.line.grid, 'Box', 'on');
    xlabel(ax_dist, xlabel_dist, 'FontSize', styles.font.label, 'Color', styles.colors.text);
    xticks(ax_dist, 1:num_datasets);
    xlim(ax_dist, [0.5, num_datasets + 0.5]);
    ylim(ax_dist, [0.5, num_datasets + 0.5]);
    hold(ax_dist, 'off');

    % Lock Y-limits across both panels for exact row-by-row alignment.
    linkaxes([ax_lollipop, ax_dist], 'y');

    % Set the main title for the combined figure.
    title(tcl_borda, sprintf([lang.plots.titles.sensitivity_analysis '\n']), ...
        'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text, 'Interpreter', 'none');
   
    % Save the Borda plot graphic.
    [~, fName, fExt] = fileparts(lang.files.borda_plot);
    filename_borda = fullfile(subfolder_ranking, [fName, '_', ts, fExt]);
    exportgraphics(h_fig_borda, filename_borda, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
    fprintf(['  ' lang.plots.log_messages.graphic_saved '\n'], filename_borda);
else
    h_fig_borda = gobjects(0); % Create empty handle if no plot is made
end

end
