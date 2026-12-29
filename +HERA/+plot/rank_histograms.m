function h_fig_hist_rank = rank_histograms(final_bootstrap_ranks, dataset_names, final_rank, selected_B, styles, lang)
% RANK_HISTOGRAMS - Generates histograms for the final rank distributions.
%
% Syntax:
%   h_fig_hist_rank = HERA.plot.rank_histograms(final_bootstrap_ranks, dataset_names, ...
%                     final_rank, selected_B, styles, lang)
%
% Description:
%   This function visualizes the distribution of ranks obtained from the bootstrap analysis
%   for each dataset. It allows for an assessment of the certainty of each rank assignment.
%   The subplot grid and physical figure dimensions scale deterministically with candidate
%   count and name length to remain readable across all displays and HiDPI settings.
%
% Workflow:
%   1. Switch root fonts to Arial (RAII) and compute near-square grid dimensions and figure scale.
%   2. Sort datasets by final_rank and plot empty, single-rank, or integer-centered histograms per tile.
%   3. Apply consistent limits/styling and flush layout via drawnow.
%
% Inputs:
%   final_bootstrap_ranks - Matrix [num_datasets x selected_B] of bootstrap ranks.
%   dataset_names         - Cell array of dataset names.
%   final_rank            - Vector of primary ranks (used for sorting the subplots).
%   selected_B            - Number of bootstrap samples used.
%   styles                - Struct containing settings for graphical design.
%   lang                  - Language pack struct for text outputs.
%
% Outputs:
%   h_fig_hist_rank       - Handle to the generated figure.
%
% Author: Lukas von Erdmannsdorff

    %% 1. Initialization & Grid Sizing
    % Temporarily set Arial for cross-platform typography; onCleanup restores root defaults even on error.
    [orig_axes_font, orig_text_font] = set_arial_font_defaults();
    cleanup_defaults = onCleanup(@() restore_font_defaults(orig_axes_font, orig_text_font));
    
    % Create the figure for the histograms.
    num_datasets_plot = size(final_bootstrap_ranks, 1);
    h_fig_hist_rank = figure('Name', lang.plots.titles.rank_dist_name, 'Color', styles.colors.background, 'Visible', 'off');
    
    % Compute deterministic grid dimensions and DPI-independent physical figure size.
    % ceil(sqrt(N)) produces a near-square grid; /3 uses a 3x3 baseline and /60 bounds total title char width.
    n_cols = ceil(sqrt(num_datasets_plot));
    n_rows = ceil(num_datasets_plot / n_cols);
    max_name_len = max(cellfun(@strlength, dataset_names));
    scale_w = max([1.0, n_cols / 3, (n_cols * max_name_len) / 60]);
    scale_h = max(1.0, n_rows / 3);
    HERA.plot.set_figure_size(h_fig_hist_rank, scale_w, scale_h);
    
    % Set up the title and explicit grid layout for the combined plot.
    tcl_hist = tiledlayout(h_fig_hist_rank, n_rows, n_cols, 'TileSpacing', 'compact', 'Padding', 'compact');
    sgtitle_str = sprintf(lang.plots.titles.rank_dist, selected_B);
    title(tcl_hist, sgtitle_str, 'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text);
    
    %% 2. Render Per-Dataset Rank Histograms
    % Get the sorting order based on the final rank to display histograms in logical order.
    [~, sort_idx] = sort(final_rank);
    
    % Create a separate subplot with a rank histogram for each dataset.
    for plot_idx = 1:num_datasets_plot
        % Get the actual dataset index based on the sorted rank.
        i = sort_idx(plot_idx);
        
        ax = nexttile(tcl_hist);
        ranks_data = final_bootstrap_ranks(i, :);
        unique_ranks = unique(ranks_data(~isnan(ranks_data)));
        
        % Handle empty (all-NaN), single-rank, and standard integer-rank distributions safely.
        if isempty(unique_ranks)
            % No finite bootstrap ranks available; leave empty axes with standard limits.
            x_ticks_plot = 1;
        elseif isscalar(unique_ranks)
            % This prevents histogram errors and creates a single, narrow bar.
            val = unique_ranks(1);
            bin_width = 0.25;
            edges = [val - bin_width/2, val + bin_width/2];
            histogram(ax, ranks_data, 'BinEdges', edges, 'Normalization', 'probability', ...
                'FaceColor', styles.colors.bar_face, 'EdgeColor', styles.colors.bar_edge);
            x_ticks_plot = unique_ranks;
        else
            % Normal case for integer-valued ranks: use a bin width of 1.
            h = histogram(ax, ranks_data, 'Normalization', 'probability', ...
                'FaceColor', styles.colors.bar_face, 'EdgeColor', styles.colors.bar_edge);
            h.BinWidth = 1;
            min_r = min(unique_ranks);
            max_r = max(unique_ranks);
            % Half-integer BinLimits center each integer rank k inside [k - 0.5, k + 0.5) over integer x-ticks.
            h.BinLimits = [min_r - 0.5, max_r + 0.5];
            % Thin integer ticks cleanly only when a single subplot spans > 12 unique ranks.
            if numel(unique_ranks) > 12
                tick_step = max(1, ceil((max_r - min_r) / 8));
                base_ticks = min_r:tick_step:max_r;
                % Explicitly append max_r so the worst observed rank bound is always labeled.
                if base_ticks(end) ~= max_r
                    x_ticks_plot = [base_ticks, max_r];
                else
                    x_ticks_plot = base_ticks;
                end
            else
                x_ticks_plot = unique_ranks;
            end
        end
        grid(ax, 'on');
        box(ax, 'on');
        set(ax, 'Color', styles.colors.background, 'GridColor', styles.colors.grid_color, ...
            'FontSize', styles.font.tick, 'XTick', x_ticks_plot, 'YTick', 0:0.1:1, ...
            'XColor', styles.colors.text, 'YColor', styles.colors.text);
        
        % Set titles and labels for each subplot.
        title(ax, dataset_names{i}, 'FontSize', styles.font.label, 'Color', styles.colors.text, 'Interpreter', 'none');
        xlabel(ax, lang.plots.xlabels.rank, 'FontSize', styles.font.label, 'Color', styles.colors.text);
        ylabel(ax, lang.plots.ylabels.rel_frequency, 'FontSize', styles.font.label, 'Color', styles.colors.text);
        
        if ~isempty(unique_ranks)
            % +/-1 provides a 0.5 half-bar width plus 0.5 outer whitespace margin (and frames single-rank bars).
            xlim(ax, [min(unique_ranks) - 1, max(unique_ranks) + 1]);
        end
        % Enforce the y-axis to always span from 0 to 1.
        ylim(ax, [0, 1]);
    end

    %% 3. Flush Layout
    % Flush completed multi-tile layout synchronously before caller exports the figure.
    drawnow;
end
