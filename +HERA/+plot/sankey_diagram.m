function h_fig_sankey = sankey_diagram(results, shared_info, styles, lang, subfolder_ranking)
% SANKEY_DIAGRAM - Visualize the changes in ranking across the ranking stages.
%
% Syntax:
%   h_fig_sankey = HERA.plot.sankey_diagram(results, shared_info, styles, lang, subfolder_ranking)
%
% Description:
%   This function creates a Sankey diagram if there is more than one ranking stage.
%   It visualizes how the position of each dataset shifts from one metric to the next.
%   The resulting figure is saved as a high-resolution PNG.
%   Returns an empty graphics object if no plot is generated (e.g., only 1 metric).
%
% Workflow:
%   1. Assemble ordered ranking stages and skip single-stage modes (M1, M1_POOLED).
%   2. Invert stage permutations into dataset-by-stage rank trajectories.
%   3. Render closed Stage-1-ordered patch ribbons with dataset labels and dynamic text-extent margins.
%   4. Synchronize mirrored right Y-axis, set title, and export 300 DPI PNG.
%
% Inputs:
%   results           - (struct) Contains intermediate ranking orders.
%   shared_info       - (struct) General info (metric names, ranking mode, timestamp).
%   styles            - (struct) Style definitions (colors, fonts).
%   lang              - (struct) Language pack.
%   subfolder_ranking - (string) Path to save the PNG file.
%
% Outputs:
%   h_fig_sankey      - (handle) Handle to the created figure or gobject(0).
%
% Author: Lukas von Erdmannsdorff

%% 1. Resolve Active Ranking Stages
% Unpack necessary variables.
metric_names = shared_info.metric_names;
dataset_names = shared_info.dataset_names;
num_datasets = shared_info.num_datasets;
ts = shared_info.config.timestamp;
ranking_mode = shared_info.config.ranking_mode;
num_metrics = numel(metric_names);

% Dynamically build stages first so single-stage modes (e.g., M1 or M1_POOLED) are skipped cleanly.
stages = {};
x_coords = [];
x_labels = {};
if num_metrics > 1 && ~strcmp(ranking_mode, 'M1') && ~strcmp(ranking_mode, 'M1_POOLED')
    stages = {results.intermediate_orders.after_metric1};
    x_coords = 1;
    x_labels = {sprintf(lang.plots.xlabels.sankey_m1, metric_names{1})};

    if num_metrics >= 2 && (strcmp(ranking_mode, 'M1_M2') || strcmp(ranking_mode, 'M1_M2_M3'))
        stages{end+1} = results.intermediate_orders.after_metric2;
        x_coords(end+1) = 2;
        x_labels{end+1} = sprintf(lang.plots.xlabels.sankey_m2_corr, metric_names{2});
    elseif num_metrics == 3 && strcmp(ranking_mode, 'M1_M3B_M3B')
        stages{end+1} = results.intermediate_orders.after_metric2; % M2 Stage 3B cluster resolution order
        x_coords(end+1) = 2;
        x_labels{end+1} = sprintf(lang.plots.xlabels.sankey_m2_cluster, metric_names{2});
    elseif num_metrics == 2 && strcmp(ranking_mode, 'M1_M3A')
        % Stage-3 tie-break/cluster modes always store their final order in after_metric3, even in 2-metric runs.
        stages{end+1} = results.intermediate_orders.after_metric3; % M3A order
        x_coords(end+1) = 2;
        x_labels{end+1} = sprintf(lang.plots.xlabels.sankey_m2_tie, metric_names{2});
    elseif num_metrics == 2 && strcmp(ranking_mode, 'M1_M3B')
        stages{end+1} = results.intermediate_orders.after_metric3; % M3B cluster resolution order
        x_coords(end+1) = 2;
        x_labels{end+1} = sprintf(lang.plots.xlabels.sankey_m2_cluster, metric_names{2});
    end

    if num_metrics == 3 && strcmp(ranking_mode, 'M1_M2_M3')
        stages{end+1} = results.intermediate_orders.after_metric3;
        x_coords(end+1) = 3;
        x_labels{end+1} = sprintf(lang.plots.xlabels.sankey_m3_corr, metric_names{3});
    elseif num_metrics == 3 && strcmp(ranking_mode, 'M1_M3B_M3B')
        stages{end+1} = results.intermediate_orders.after_metric3;
        x_coords(end+1) = 3;
        x_labels{end+1} = sprintf(lang.plots.xlabels.sankey_m3_cluster, metric_names{3});
    end
end

% Only plot if there is more than one ranking stage to visualize.
if numel(stages) > 1
    
    h_fig_sankey = figure('Name', lang.plots.figure_names.rank_shifts, 'Color', styles.colors.background, 'Visible', 'off');
    
    % Set deterministic DPI-independent physical figure size before measuring text extents.
    HERA.plot.set_figure_size(h_fig_sankey);
    tcl_sankey = tiledlayout(h_fig_sankey, 1, 1, 'Padding', 'compact');
    ax = nexttile(tcl_sankey);
    hold(ax, 'on');
    set(ax, 'Color', styles.colors.background);

    %% 2. Invert Stage Orders into Rank Trajectories
    num_stages = numel(stages);
    all_ranks = zeros(num_datasets, num_stages);
    % Invert each stage's rank -> dataset_id vector into dataset_id -> rank for O(1) ribbon trajectory lookup.
    for s_idx = 1:num_stages
        all_ranks(stages{s_idx}, s_idx) = 1:num_datasets;
    end

    % Define color palette and ribbon styling for the Sankey diagram.
    colors = styles.sankey.colors;
    has_edge_colors = isfield(styles.sankey, 'edge_colors') && isnumeric(styles.sankey.edge_colors) ...
        && size(styles.sankey.edge_colors, 1) >= num_datasets;
    if isfield(styles.sankey, 'face_alpha')
        face_alpha = styles.sankey.face_alpha;
    else
        face_alpha = 0.7;
    end
    if isfield(styles.sankey, 'edge_alpha')
        edge_alpha = styles.sankey.edge_alpha;
    else
        edge_alpha = 0.85;
    end
    if isfield(styles.sankey, 'edge_width')
        edge_width = styles.sankey.edge_width;
    else
        edge_width = 0.75;
    end
    % Half-height 0.4 gives total ribbon thickness 0.8 out of 1.0 spacing, leaving a 0.2 gap between adjacent ranks.
    band_width = 0.4;

    %% 3. Render Closed Ribbons & Dynamic Text-Extent Layout
    % Draw each dataset as one continuous polygon across all stages, ordered and colored by Stage-1
    % rank so both color assignment and crossing z-order remain invariant to input column order.
    h_text_left = gobjects(num_datasets, 1);
    h_text_right = gobjects(num_datasets, 1);
    % Closed non-self-intersecting polygon winds top edges left-to-right then bottom edges right-to-left
    % (under reversed YDir, -band_width is visual top and +band_width is visual bottom).
    x_poly = [x_coords, fliplr(x_coords)];
    for r_idx = 1:num_datasets
        d = stages{1}(r_idx);
        y_top = all_ranks(d, :) - band_width;
        y_bot = all_ranks(d, :) + band_width;
        y_poly = [y_top, fliplr(y_bot)];

        if has_edge_colors
            ribbon_edge = styles.sankey.edge_colors(r_idx, :);
        else
            ribbon_edge = 'none';
        end

        patch(ax, x_poly, y_poly, colors(r_idx, :), ...
            'FaceAlpha', face_alpha, ...
            'EdgeColor', ribbon_edge, ...
            'EdgeAlpha', edge_alpha, ...
            'LineWidth', edge_width);

        % Add vertically centered labels for datasets at the start and end.
        h_text_left(r_idx) = text(ax, x_coords(1) - 0.05, all_ranks(d, 1), dataset_names{d}, 'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'middle', 'FontSize', styles.font.tick, 'FontWeight', 'bold', 'Color', styles.colors.text, 'Interpreter', 'none');
        h_text_right(r_idx) = text(ax, x_coords(end) + 0.05, all_ranks(d, end), dataset_names{d}, 'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'middle', 'FontSize', styles.font.tick, 'FontWeight', 'bold', 'Color', styles.colors.text, 'Interpreter', 'none');
    end

    % Configure the axes properties.
    set(ax, 'YDir', 'reverse', 'YTick', 1:num_datasets, 'YTickLabel', 1:num_datasets, ...
        'XTick', x_coords, 'XTickLabel', x_labels, 'XTickLabelRotation', 0, ...
        'FontSize', styles.font.tick, 'Box', 'on', ...
        'XColor', styles.colors.text, 'YColor', styles.colors.text, 'GridColor', styles.colors.grid_color, 'TickLabelInterpreter', 'none');
    xlim(ax, [min(x_coords)-0.5, max(x_coords)+0.5]); 
    ylim(ax, [0.5, num_datasets + 0.5]);
    
    % Dynamically expand horizontal limits and figure size if dataset names or count exceed standard bounds.
    % drawnow commits layout so Extent(3) reflects actual data-unit widths; 0.12 = 0.05 text offset + 0.07 outer pad.
    drawnow;
    max_text_w = max([arrayfun(@(h) h.Extent(3), h_text_left); arrayfun(@(h) h.Extent(3), h_text_right)]);
    x_span = max(x_coords) - min(x_coords);
    x_margin = max(0.5, max_text_w + 0.12);
    xlim(ax, [min(x_coords) - x_margin, max(x_coords) + x_margin]);
    
    % Scale figure width by expanded-to-default span ratio so the central ribbon core width stays constant.
    scale_w = max(1.0, (x_span + 2 * x_margin) / (x_span + 1.0));
    scale_h = max(1.0, num_datasets / 15);
    if scale_w > 1.0 || scale_h > 1.0
        HERA.plot.set_figure_size(h_fig_sankey, scale_w, scale_h);
    end

    %% 4. Mirrored Right Y-Axis, Title & PNG Export
    % Set the left Y-axis label.
    ylabel(ax, lang.plots.ylabels.rank, 'FontSize', styles.font.label, 'FontWeight', 'bold', 'Color', styles.colors.text);
    % Create and configure a second Y-axis on the right for symmetry.
    % MATLAB initializes the right Y-axis independently with ascending YDir/auto YLim; YGrid='off' avoids double grid lines.
    yyaxis(ax, 'right');
    set(ax, 'YColor', styles.colors.text, 'YDir', 'reverse', 'YLim', [0.5, num_datasets + 0.5], ...
            'YTick', 1:num_datasets, 'YTickLabel', 1:num_datasets, 'FontWeight', 'bold');
    ylabel(ax, lang.plots.ylabels.rank, 'FontSize', styles.font.label, 'FontWeight', 'bold', 'Color', styles.colors.text);
    ax.YGrid = 'off';

    % Restore the left axis as the active one.
    % Re-applying YColor overrides MATLAB's default yyaxis blue/orange accent color with the theme text color.
    yyaxis(ax, 'left');
    set(ax, 'YColor', styles.colors.text);

    % Set the final title for the Sankey diagram.
    title_str_sankey = sprintf(lang.plots.titles.sankey_diagram);
    title(tcl_sankey, sprintf([title_str_sankey '\n']), ...
        'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text, 'Interpreter', 'none');
    hold(ax, 'off');

    % Save the Sankey diagram graphic.
    [~, fName, fExt] = fileparts(lang.files.sankey_rank_shifts);
    filename_sankey = fullfile(subfolder_ranking, [fName, '_', ts, fExt]);
    exportgraphics(h_fig_sankey, filename_sankey, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
    fprintf(['  ' lang.plots.log_messages.graphic_saved '\n'], filename_sankey);
else
    h_fig_sankey = gobjects(0); % Create empty handle if no plot is made
end

end
