function [h_fig_hist_thr, h_fig_hist_raw] = threshold_distributions(all_bootstat_d, all_bootstat_rel, d_vals_all, rel_vals_all, d_thresh, rel_thresh, rel_thresh_b, selected_B, metric_names, styles, lang, graphics_dir, config)
% THRESHOLD_DISTRIBUTIONS - Generates histograms for Bootstrap Thresholds and Raw Effect Sizes.
%
% Syntax:
%   [h_fig_hist_thr, h_fig_hist_raw] = threshold_distributions(all_bootstat_d, all_bootstat_rel, d_vals_all, ...
%       rel_vals_all, d_thresh, rel_thresh, rel_thresh_b, selected_B, metric_names, styles, lang, graphics_dir, config)
%
% Description:
%   This function creates two figures to visualize the distribution of effect sizes and thresholds:
%   1. Bootstrap Threshold Distribution: Histograms of the bootstrapped medians for both Cliff's Delta and Rel Diff.
%      Shows the calculated threshold (CI bound).
%   2. Raw Effect Size Distribution: Histograms of the raw pairwise effect magnitudes
%      (|Cliff's Delta| in [0, 1] and Relative Difference in [0, 2]), invariant to dataset
%      column order, with boundary-respecting Kernel Density Estimates (KDE).
%   
%   Both plots are saved to the 'Threshold_Analysis' subdirectory within graphics_dir.
%
% Inputs:
%   all_bootstat_d   - Cell array of bootstrap distributions for Cliff's Delta.
%   all_bootstat_rel - Cell array of bootstrap distributions for Relative Difference.
%   d_vals_all       - Matrix of all raw Cliff's Delta values.
%   rel_vals_all     - Matrix of all raw Relative Difference values.
%   d_thresh         - Vector of final Cliff's Delta thresholds.
%   rel_thresh       - Vector of final Relative Difference thresholds (max of bootstrap and SEM).
%   rel_thresh_b     - Vector of pure bootstrap thresholds for Relative Difference.
%   selected_B       - Number of bootstrap repetitions used.
%   metric_names     - Cell array of metric names.
%   styles           - Struct with plot styling information.
%   lang             - Language package loaded from a JSON file.
%   graphics_dir     - Directory where plots should be saved.
%   config           - Configuration struct (for timestamp).
%
% Outputs:
%   h_fig_hist_thr   - Handle to the bootstrap threshold distribution figure.
%   h_fig_hist_raw   - Handle to the raw effect size distribution figure.
%
% Author: Lukas von Erdmannsdorff

    % Create a dedicated subfolder for the threshold analysis plots.
    subfolder_thresholds = fullfile(graphics_dir, 'Threshold_Analysis');
    if ~exist(subfolder_thresholds, 'dir')
        mkdir(subfolder_thresholds);
    end
    
    ts = config.timestamp;
    
    % Save current global font defaults and restore them automatically on exit.
    orig_axes_font = get(0, 'DefaultAxesFontName');
    orig_text_font = get(0, 'DefaultTextFontName');
    cleanup_defaults = onCleanup(@() set(0, ...
        'DefaultAxesFontName', orig_axes_font, ...
        'DefaultTextFontName', orig_text_font));

    % Use the passed global styles.
    set(0, 'DefaultAxesFontName', 'Arial');
    set(0, 'DefaultTextFontName', 'Arial');
    
    num_metrics = numel(metric_names);
    effect_type_names = {'Cliff''s Delta', 'Rel Diff'};

    % Expand width gently if long metric names appear in a multi-column subplot grid.
    max_metric_len = max(cellfun(@strlength, metric_names));
    scale_w_grid = max(1.0, (num_metrics * (max_metric_len + 16)) / 105);

    %% Plot 1: Histogram Distribution of Bootstrap Thresholds
    % Create the figure.
    h_fig_hist_thr = figure('Name', lang.plots.titles.threshold_dist_name, 'Color', styles.colors.background, 'Visible', 'off');
    HERA.plot.set_figure_size(h_fig_hist_thr, scale_w_grid, 1.0);
    
    % Dynamic tiled layout
    tcl_thr = tiledlayout(2, num_metrics, 'TileSpacing', 'compact', 'Padding', 'compact');
    sgtitle_str = sprintf([lang.plots.titles.threshold_dist '\n'], selected_B);
    title(tcl_thr, sgtitle_str, 'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text);
    
    % Loop for the top row (Cliff's Delta).
    for metric_idx = 1:num_metrics
        ax = nexttile;
        bootstat_d = all_bootstat_d{metric_idx};
        data_clean = abs(bootstat_d(isfinite(bootstat_d)));
        unique_data = unique(data_clean);
        
        hold(ax, 'on');
        % --- Step 1: Data Categorization & Initial Plotting (Cliff's Delta) ---
        if isempty(unique_data)
            % No finite bootstrap samples available; render an empty bounded axes safely.
            xlim(ax, [0, 1]);
            xticks(ax, [0, 0.5, 1]);
        elseif isscalar(unique_data)
            % Case 1: Constant or effectively single-value data
            bin_center = unique_data;
            bin_width = 0.02; 
            histogram(ax, data_clean, 'BinEdges', [bin_center - bin_width/2, bin_center + bin_width/2], 'Normalization', 'probability', ...
                'FaceColor', styles.colors.delta_face, 'EdgeColor', styles.colors.bar_edge);
            
            % --- Step 2: Axis Scaling (Constant Data) ---
            final_xlim_min = bin_center - bin_width*2;
            final_xlim_max = bin_center + bin_width*2;
            
            % Final safety guard: strictly enforce min < max.
            if final_xlim_min >= final_xlim_max
                final_xlim_min = bin_center - bin_width*2;
                final_xlim_max = bin_center + bin_width*2;
            end
            xlim(ax, [final_xlim_min, final_xlim_max]);
            xticks(ax, sort([bin_center, bin_center - bin_width*2, bin_center + bin_width*2]));
        else
            % Case 2: Standard Distribution
            % Dynamically determine "nice" bin edges and tick marks for the histogram.
            points_of_interest = data_clean(:);
            if isfinite(d_thresh(metric_idx))
                points_of_interest(end+1) = d_thresh(metric_idx);
            end
            min_val = min(points_of_interest, [], 'all', 'omitnan');
            max_val = max(points_of_interest, [], 'all', 'omitnan');
            data_range = max_val - min_val;
            
            if data_range > 1e-6
                num_ticks_target = 5;
                raw_step = data_range / num_ticks_target;
                power = 10^floor(log10(raw_step));
                norm_step = raw_step / power;
                if norm_step < 1.5, nice_step = 1 * power;
                elseif norm_step < 3.5, nice_step = 2 * power;
                elseif norm_step < 7, nice_step = 5 * power;
                else, nice_step = 10 * power; 
                end
                nice_min = floor(min_val / nice_step) * nice_step;
                nice_max = ceil(max_val / nice_step) * nice_step;
                ticks = nice_min:nice_step:nice_max;
            else
                ticks = unique_data;
                nice_step = 0.1 * abs(ticks(1)) + 0.01;
            end
            if isempty(ticks) || numel(ticks) < 2, ticks = linspace(min_val, max_val, 3); nice_step = ticks(2)-ticks(1); end
            
            % --- Step 2: Binning and Scaling (Standard Data) ---
            bin_edges = (ticks(1) - nice_step/2):nice_step:(ticks(end) + nice_step/2);
            
            histogram(ax, data_clean, 'BinEdges', bin_edges, 'Normalization', 'probability', 'FaceColor', styles.colors.delta_face, 'EdgeColor', styles.colors.bar_edge);
            
            % Final safety guard: Ensure valid numeric limits.
            final_xlim_min = bin_edges(1);
            final_xlim_max = bin_edges(end);
            if final_xlim_min >= final_xlim_max
                final_xlim_max = final_xlim_min + 0.1;
            end
            xlim(ax, [final_xlim_min, final_xlim_max]);
            xticks(ax, ticks);
        end    
        % Set final axes properties and add threshold indicator.
        ylim(ax, [0 1]);
        set(ax, 'YTick', 0:0.1:1);

        if isfinite(d_thresh(metric_idx))
            xline(ax, d_thresh(metric_idx), '--', 'Color', styles.colors.holm_threshold, 'LineWidth', 2);
            text(ax, d_thresh(metric_idx), 1, sprintf(lang.plots.misc.boot_thr, d_thresh(metric_idx)), 'Color', styles.colors.holm_threshold, ...
                'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', 'Rotation', 90, 'FontSize', styles.font.tick);
        end
        
        grid(ax, 'on'); box(ax, 'on'); hold(ax, 'off');
        set(ax, 'Color', styles.colors.background, 'GridColor', styles.colors.grid_color, ...
            'FontSize', styles.font.tick, 'XColor', styles.colors.text, 'YColor', styles.colors.text);
        title(ax, sprintf('%s - %s', metric_names{metric_idx}, effect_type_names{1}), 'FontSize', styles.font.label, ...
            'Color', styles.colors.text, 'Interpreter', 'none');
        ylabel(ax, lang.plots.ylabels.rel_frequency, 'FontSize', styles.font.label, 'Color', styles.colors.text); 
        xlabel(ax, lang.plots.xlabels.median_delta, 'FontSize', styles.font.label, 'Color', styles.colors.text);
    end
    
    % Loop for the bottom row (Relative Difference).
    for metric_idx = 1:num_metrics
        ax = nexttile;
        bootstat_rel = all_bootstat_rel{metric_idx};
        data_clean = bootstat_rel(isfinite(bootstat_rel));
        unique_data = unique(data_clean);
        
        hold(ax, 'on');
        % --- Step 1: Data Categorization & Initial Plotting (Rel Diff) ---
        if isempty(unique_data)
            % No finite bootstrap samples available; render an empty bounded axes safely.
            xlim(ax, [0, 2]);
            xticks(ax, [0, 1, 2]);
        elseif isscalar(unique_data)
            % Case 1: Constant or effectively single-value data
            bin_center = unique_data;
            bin_width = max(abs(bin_center) * 0.1, 0.05);
            if bin_width == 0, bin_width = 0.1; end
            histogram(ax, data_clean, 'BinEdges', [bin_center - bin_width/2, bin_center + bin_width/2], 'Normalization', 'probability', ...
                'FaceColor', styles.colors.rel_face, 'EdgeColor', styles.colors.bar_edge);
            
            % --- Step 2: Axis Scaling (Constant Data) ---
            final_xlim_min = bin_center - bin_width*2;
            final_xlim_max = bin_center + bin_width*2;
            if final_xlim_min >= final_xlim_max
                final_xlim_max = final_xlim_min + 0.1;
            end
            xlim(ax, [final_xlim_min, final_xlim_max]);
            xticks(ax, bin_center);
        else
            % Case 2: Standard Distribution
            % Determine optimal points of interest (including threshold indicators) for auto-scaling.
            points_of_interest = data_clean(:);
            if isfinite(rel_thresh_b(metric_idx))
                points_of_interest(end+1) = rel_thresh_b(metric_idx);
            end
            if isfinite(rel_thresh(metric_idx)) && (~isfinite(rel_thresh_b(metric_idx)) || rel_thresh(metric_idx) > rel_thresh_b(metric_idx))
                points_of_interest(end+1) = rel_thresh(metric_idx);
            end
            min_val = min(points_of_interest, [], 'all', 'omitnan');
            max_val = max(points_of_interest, [], 'all', 'omitnan');
            data_range = max_val - min_val;
            
            if data_range > 1e-6
                num_ticks_target = 5;
                raw_step = data_range / num_ticks_target;
                power = 10^floor(log10(raw_step));
                norm_step = raw_step / power;
                if norm_step < 1.5, nice_step = 1 * power;
                elseif norm_step < 3.5, nice_step = 2 * power;
                elseif norm_step < 7, nice_step = 5 * power;
                else, nice_step = 10 * power; 
                end
                nice_min = floor(min_val / nice_step) * nice_step;
                nice_max = ceil(max_val / nice_step) * nice_step;
                ticks = nice_min:nice_step:nice_max;
            else
                ticks = unique_data;
                nice_step = 0.1 * abs(ticks(1)) + 0.01;
            end
            if isempty(ticks) || numel(ticks) < 2, ticks = linspace(min_val, max_val, 3); nice_step = ticks(2)-ticks(1); end
            
            % --- Step 2: Binning and Scaling (Standard Data) ---
            bin_edges = (ticks(1) - nice_step/2):nice_step:(ticks(end) + nice_step/2);
            
            histogram(ax, data_clean, 'BinEdges', bin_edges, 'Normalization', 'probability', 'FaceColor', styles.colors.rel_face, 'EdgeColor', styles.colors.bar_edge);
            
            % Final safety guard.
            final_xlim_min = bin_edges(1);
            final_xlim_max = bin_edges(end);
            if final_xlim_min >= final_xlim_max
                final_xlim_max = final_xlim_min + 0.1;
            end
            xlim(ax, [final_xlim_min, final_xlim_max]);
            xticks(ax, ticks);
        end    
        % Set final axes properties and add threshold indicators.
        ylim(ax, [0 1]);
        set(ax, 'YTick', 0:0.1:1);
        % Add lines and text.
        if isfinite(rel_thresh_b(metric_idx))
            xline(ax, rel_thresh_b(metric_idx), '--', 'Color', styles.colors.holm_threshold, 'LineWidth', 2);
            text(ax, rel_thresh_b(metric_idx), 1, sprintf(lang.plots.misc.boot_thr, rel_thresh_b(metric_idx)), 'Color', styles.colors.holm_threshold, ...
                'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', 'Rotation', 90, 'FontSize', styles.font.tick);
        end
        if isfinite(rel_thresh(metric_idx)) && (~isfinite(rel_thresh_b(metric_idx)) || rel_thresh(metric_idx) > rel_thresh_b(metric_idx))
             xline(ax, rel_thresh(metric_idx), '--', 'Color', styles.colors.sem_threshold, 'LineWidth', 2);
             text(ax, rel_thresh(metric_idx), 1, sprintf(lang.plots.misc.sem_thr, rel_thresh(metric_idx)), 'Color', styles.colors.sem_threshold, ...
                 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', 'Rotation', 90, 'FontSize', styles.font.tick, 'FontWeight', 'bold');
        end
        
        grid(ax, 'on'); box(ax, 'on'); hold(ax, 'off');
        set(ax, 'Color', styles.colors.background, 'GridColor', styles.colors.grid_color, ...
            'FontSize', styles.font.tick, 'XColor', styles.colors.text, 'YColor', styles.colors.text);
        title(ax, sprintf('%s - %s', metric_names{metric_idx}, effect_type_names{2}), ...
            'FontSize', styles.font.label, 'Color', styles.colors.text, 'Interpreter', 'none');
        xlabel(ax, lang.plots.xlabels.median_rel_diff, 'FontSize', styles.font.label, 'Color', styles.colors.text);
        ylabel(ax, lang.plots.ylabels.rel_frequency, 'FontSize', styles.font.label, 'Color', styles.colors.text); 
    end
    % Save graphic with padding.
    [~, fName, fExt] = fileparts(lang.files.dist_bootstrap_thresholds);
    filename = fullfile(subfolder_thresholds, [fName, '_', ts, fExt]);
    drawnow;
    exportgraphics(h_fig_hist_thr, filename, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
    fprintf([lang.thresholds.histogram_plot_saved '\n'], filename);

    %% Plot 2: Histogram Distribution of Raw Effect Sizes
    % Creates the figure.
    h_fig_hist_raw = figure('Name', lang.plots.titles.raw_effect_dist_name, 'Color', styles.colors.background, 'Visible', 'off');
    HERA.plot.set_figure_size(h_fig_hist_raw, scale_w_grid, 1.0);
    
    % Dynamic tiled layout
    tcl_thr = tiledlayout(2, num_metrics, 'TileSpacing', 'compact', 'Padding', 'compact');
    sgtitle_str = sprintf([lang.plots.titles.raw_effect_dist '\n']);
    title(tcl_thr, sgtitle_str, 'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text);
    
    % Loop for the top row (|Cliff's Delta|).
    for metric_idx = 1:num_metrics
        ax = nexttile;
        % Use |Cliff's Delta| so the unlabeled pooled pairwise distribution is invariant to
        % arbitrary dataset column order (since d(i,j) = -d(j,i)) and directly aligns with d_thresh.
        data = abs(d_vals_all(:, metric_idx));
        data_clean = data(isfinite(data));
        unique_data = unique(data_clean);
        
        hold(ax, 'on');
        
        % --- Step 1: Data Categorization & Initial Plotting (|Cliff's Delta| Raw) ---
        if isempty(unique_data)
            % No finite data -> render empty bounded axes safely.
            xlim(ax, [0, 1]);
            xticks(ax, [0, 0.5, 1]);
        elseif isscalar(unique_data)
            % Case 1: Constant data (exactly 1 unique value).
            bin_center = unique_data;
            bin_width = 0.05; 
            histogram(ax, data_clean, 'BinEdges', [bin_center - bin_width/2, bin_center + bin_width/2], 'Normalization', 'probability', ...
                'FaceColor', styles.colors.delta_face, 'EdgeColor', styles.colors.bar_edge);
            
            % --- Step 2: Axis Scaling (Constant Data) ---
            % Maintain the natural [0, 1] domain of |Cliff's Delta| with half-bin visual margin.
            xlim(ax, [0 - bin_width/2, 1 + bin_width/2]);
            xticks(ax, sort(unique([0, 0.5, 1, bin_center])));       
        elseif numel(unique_data) == 2
            % Case 2: Binary data (exactly 2 unique values).
            val1 = unique_data(1);
            val2 = unique_data(2);
            % Clamp bin_width strictly below spacing so BinEdges remain strictly monotonic.
            bin_width = min(0.1, (val2 - val1) * 0.8);
            if bin_width <= 0, bin_width = 0.02; end
            bin_edges = [val1 - bin_width/2, val1 + bin_width/2, val2 - bin_width/2, val2 + bin_width/2];
            histogram(ax, data_clean, 'BinEdges', bin_edges, 'Normalization', 'probability', ...
                'FaceColor', styles.colors.delta_face, 'EdgeColor', styles.colors.bar_edge);
            xlim(ax, [0 - bin_width/2, 1 + bin_width/2]);
            xticks(ax, sort(unique([0, val1, val2, 1])));
        else
            % Case 3: Standard Distribution
            % Dynamic ticks based on the raw magnitude range for highest precision.
            min_val = min(data_clean, [], 'all', 'omitnan');
            max_val = max(data_clean, [], 'all', 'omitnan');
            data_range = max_val - min_val;
            
            if data_range > 1e-6
                num_ticks_target = 5; raw_step = data_range / num_ticks_target;
                power = 10^floor(log10(raw_step)); norm_step = raw_step / power;
                if norm_step < 1.5, nice_step = 1 * power;
                elseif norm_step < 3.5, nice_step = 2 * power;
                elseif norm_step < 7, nice_step = 5 * power;
                else, nice_step = 10 * power; 
                end
                
                nice_min = floor(min_val / nice_step) * nice_step;
                nice_max = ceil(max_val / nice_step) * nice_step;
                ticks = nice_min:nice_step:nice_max;
            else, ticks = unique_data; nice_step = 0.1; 
            end
            if isempty(ticks) || numel(ticks) < 2, ticks = linspace(min_val, max_val, 3); nice_step = ticks(2)-ticks(1); end
    
            bin_edges = (ticks(1) - nice_step/2):nice_step:(ticks(end) + nice_step/2);
            h_hist = histogram(ax, data_clean, 'BinEdges', bin_edges, 'Normalization', 'probability', ...
                'FaceColor', styles.colors.delta_face, 'EdgeColor', styles.colors.bar_edge);
            
            % Restrict the final view to the mathematical [0, 1] domain plus half-bin margin.
            final_xlim_min = max(0 - nice_step/2, bin_edges(1));
            final_xlim_max = min(1 + nice_step/2, bin_edges(end));
            
            % Final safety: strictly enforce min < max.
            if final_xlim_min >= final_xlim_max
                final_xlim_min = bin_edges(1);
                final_xlim_max = bin_edges(end);
            end
            % Extra guard for extreme edge cases.
            if final_xlim_min >= final_xlim_max
                final_xlim_max = final_xlim_min + 0.1;
            end
            
            % Evaluate boundary-respecting reflection KDE strictly inside [0, 1] so the
            % density curve never leaks into impossible |Cliff's Delta| < 0 or > 1 regions.
            kde_upper = max(1, max_val);
            kde_lo = max(0, final_xlim_min);
            kde_hi = min(kde_upper, final_xlim_max);
            if kde_hi > kde_lo
                evaluation_points = linspace(kde_lo, kde_hi, 200);
                [f, xi] = compute_bounded_kde(data_clean, evaluation_points, [0, kde_upper]);
                % Overlay the kernel density estimate, scaled to the histogram height.
                if ~isempty(f) && max(f) > 0 && ~isempty(h_hist.Values) && max(h_hist.Values) > 0
                    plot(ax, xi, f * (max(h_hist.Values)/max(f)), 'Color', styles.colors.kde_line, 'LineWidth', 1.5);
                end
            end      
            % Set final view.
            xlim(ax, [final_xlim_min, final_xlim_max]);
            xticks(ax, ticks);
        end
        
        % Final axis properties.
        grid(ax, 'on'); box(ax, 'on'); hold(ax, 'off');
        set(ax, 'Color', styles.colors.background, 'GridColor', styles.colors.grid_color, ...
            'FontSize', styles.font.tick, 'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
            'YTick', 0:0.1:1);
        title(ax, sprintf('%s - %s', metric_names{metric_idx}, effect_type_names{1}), 'FontSize', styles.font.label, ...
            'Color', styles.colors.text, 'Interpreter', 'none');
        ylabel(ax, lang.plots.ylabels.rel_frequency, 'FontSize', styles.font.label, 'Color', styles.colors.text); 
        xlabel(ax, '|Cliff''s Delta|', 'FontSize', styles.font.label, 'Color', styles.colors.text);
        ylim(ax, [0 1]);
    end
    
    % Loop for the bottom row (Relative Difference).
    for metric_idx = 1:num_metrics
        ax = nexttile;
        data = rel_vals_all(:, metric_idx);
        data_clean = data(isfinite(data));
        unique_data = unique(data_clean);
        
        hold(ax, 'on');
        % --- Step 1: Data Categorization & Initial Plotting (Rel Diff Raw) ---
        if isempty(unique_data) || isscalar(unique_data)
            % Case 1: Constant or empty finite data
            if isempty(unique_data)
                bin_center = 0;
            else
                bin_center = unique_data;
            end
            bin_width = 0.1; 
            if ~isempty(data_clean)
                histogram(ax, data_clean, 'BinEdges', [bin_center - bin_width/2, bin_center + bin_width/2], 'Normalization', 'probability', ...
                    'FaceColor', styles.colors.rel_face, 'EdgeColor', styles.colors.bar_edge);
            end
            
            % --- Step 2: Axis Scaling (Constant Data) ---
            xlim(ax, [0 - bin_width/2, 2 + bin_width/2]);
            xticks(ax, sort(unique([0, 1, 2, bin_center])));
    
        elseif numel(unique_data) == 2
            % Case 2: Binary data
            val1 = unique_data(1); val2 = unique_data(2);
            % Clamp bin_width strictly below spacing so BinEdges remain strictly monotonic
            bin_width = min(0.1, (val2 - val1) * 0.8);
            if bin_width <= 0, bin_width = 0.02; end
            bin_edges = [val1 - bin_width/2, val1 + bin_width/2, val2 - bin_width/2, val2 + bin_width/2];
            histogram(ax, data_clean, 'BinEdges', bin_edges, 'Normalization', 'probability', 'FaceColor', styles.colors.rel_face, 'EdgeColor', styles.colors.bar_edge);
            xlim(ax, [0 - bin_width/2, 2 + bin_width/2]);
            xticks(ax, sort(unique([0, val1, val2, 2])));
        else
            % Case 3: Standard Distribution
            % Dynamic ticks based on the raw data range.
            min_val = min(data_clean, [], 'all', 'omitnan'); 
            max_val = max(data_clean, [], 'all', 'omitnan');
            data_range = max_val - min_val;
            
            if data_range > 1e-6
                num_ticks_target = 5; raw_step = data_range / num_ticks_target;
                power = 10^floor(log10(raw_step)); norm_step = raw_step / power;
                if norm_step < 1.5, nice_step = 1 * power;
                elseif norm_step < 3.5, nice_step = 2 * power;
                elseif norm_step < 7, nice_step = 5 * power;
                else, nice_step = 10 * power; 
                end
                
                nice_min = floor(min_val / nice_step) * nice_step;
                nice_max = ceil(max_val / nice_step) * nice_step;
                ticks = nice_min:nice_step:nice_max;
            else, ticks = unique_data; nice_step = 0.1; 
            end
            if isempty(ticks) || numel(ticks) < 2, ticks = linspace(min_val, max_val, 3); nice_step = ticks(2)-ticks(1); end
    
            bin_edges = (ticks(1) - nice_step/2):nice_step:(ticks(end) + nice_step/2);
            h_hist = histogram(ax, data_clean, 'BinEdges', bin_edges, 'Normalization', 'probability', ...
                'FaceColor', styles.colors.rel_face, 'EdgeColor', styles.colors.bar_edge);
            
            % Restrict the final view to [0, 2] plus half-bin margin (expanding upper limit only if data > 2).
            upper_domain = max(2, max_val);
            final_xlim_min = max(0 - nice_step/2, bin_edges(1));
            final_xlim_max = min(upper_domain + nice_step/2, bin_edges(end));
            
            % Final safety: strictly enforce min < max.
            if final_xlim_min >= final_xlim_max
                final_xlim_min = bin_edges(1);
                final_xlim_max = bin_edges(end);
            end
            % Extra guard for extreme edge cases.
            if final_xlim_min >= final_xlim_max
                final_xlim_max = final_xlim_min + 0.1;
            end
            
            % Evaluate boundary-respecting reflection KDE strictly inside [0, upper_domain] so the
            % density curve never leaks into impossible negative Relative Difference regions.
            kde_lo = max(0, final_xlim_min);
            kde_hi = min(upper_domain, final_xlim_max);
            if kde_hi > kde_lo
                evaluation_points = linspace(kde_lo, kde_hi, 200);
                [f, xi] = compute_bounded_kde(data_clean, evaluation_points, [0, upper_domain]);
                if ~isempty(f) && max(f) > 0 && ~isempty(h_hist.Values) && max(h_hist.Values) > 0
                    plot(ax, xi, f * (max(h_hist.Values)/max(f)), 'Color', styles.colors.kde_line, 'LineWidth', 1.5);
                end
            end
            
            % Set final view.
            xlim(ax, [final_xlim_min, final_xlim_max]);
            xticks(ax, ticks);
        end
        
        % Final axis properties.
        grid(ax, 'on'); box(ax, 'on'); hold(ax, 'off');
        set(ax, 'Color', styles.colors.background, 'GridColor', styles.colors.grid_color, ...
            'FontSize', styles.font.tick, 'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
            'YTick', 0:0.1:1);
        title(ax, sprintf('%s - %s', metric_names{metric_idx}, effect_type_names{2}), ...
            'FontSize', styles.font.label, 'Color', styles.colors.text, 'Interpreter', 'none');
        xlabel(ax, 'Relative Difference', 'FontSize', styles.font.label, 'Color', styles.colors.text);
        ylabel(ax, lang.plots.ylabels.rel_frequency, 'FontSize', styles.font.label, 'Color', styles.colors.text); 
        ylim(ax, [0 1]);
    end
    
    % Save graphic with padding.
    [~, fName, fExt] = fileparts(lang.files.dist_raw_effects);
    filename = fullfile(subfolder_thresholds, [fName, '_', ts, fExt]);
    drawnow;
    exportgraphics(h_fig_hist_raw, filename, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
    fprintf([lang.thresholds.effects_plot_saved '\n'], filename);
end

function [f, xi] = compute_bounded_kde(data_clean, evaluation_points, support_bounds)
% COMPUTE_BOUNDED_KDE - Computes a boundary-respecting KDE using reflection correction.
%
% Description:
%   Uses MATLAB's reflection boundary correction over support_bounds [L, U] so data lying
%   directly on domain boundaries (e.g., |d| = 0, |d| = 1, or RelDiff = 0) are handled
%   smoothly without leaking density mass outside the valid domain. Evaluates strictly
%   inside the open interior (L, U) to prevent ksdensity from zeroing exact boundary
%   endpoints, and guards Silverman's bandwidth against IQR collapse when >50% of values
%   tie at a boundary (e.g., |d| = 1).

    f = [];
    xi = evaluation_points;
    n = numel(data_clean);
    s = std(data_clean);
    if n < 2 || ~isfinite(s) || s <= 0
        return;
    end

    % Compute Silverman's rule-of-thumb bandwidth, falling back to std when heavy boundary
    % ties (e.g., >50% of pairs at |d| = 1) collapse the IQR near zero and would cause spikes.
    iqr_scale = iqr(data_clean) / 1.349;
    if isfinite(iqr_scale) && iqr_scale > 0.1 * s
        spread = min(s, iqr_scale);
    else
        spread = s;
    end
    bw = 0.9 * spread * n^(-1/5);
    if ~isfinite(bw) || bw <= 0
        return;
    end

    % Keep evaluation points strictly inside (L, U) so MATLAB's bounded ksdensity does not
    % force f = 0 at exact endpoints L or U (which would create an artificial vertical cliff).
    L = support_bounds(1);
    U = support_bounds(2);
    eps_pad = 1e-6 * max(1, U - L);
    eval_pts = min(max(evaluation_points, L + eps_pad), U - eps_pad);

    try
        [f, xi] = ksdensity(data_clean, eval_pts, ...
            'Support', support_bounds, 'BoundaryCorrection', 'reflection', ...
            'Bandwidth', bw);
    catch
        try
            [f, xi] = ksdensity(data_clean, eval_pts, 'Bandwidth', bw);
        catch
            f = [];
        end
    end
end
