function [h_z0, h_a, h_widths] = bca_distributions(z0_d_all, a_d_all, z0_r_all, a_r_all, ci_d_all, ci_r_all, metric_names, styles, lang, graphics_dir, timestamp, B_ci)
% BCA_DISTRIBUTIONS - Generates and saves histograms for BCa parameters and CI widths.
%
% Syntax:
%   [h_z0, h_a, h_widths] = bca_distributions(z0_d_all, a_d_all, z0_r_all, a_r_all, ...
%       ci_d_all, ci_r_all, metric_names, styles, lang, graphics_dir, timestamp, B_ci)
%
% Description:
%   This function creates three main visualization figures to assess the quality of the
%   Bootstrap Confidence Intervals:
%   1. z0 Distribution: Histograms of the bias-correction factors.
%   2. a Distribution: Histograms of the acceleration (skewness) factors.
%   3. CI Width Distribution: Histograms of the final Confidence Interval widths.
%
%   Each figure uses a dynamic tiled layout corresponding to the number of metrics and
%   effect types (Cliff's Delta vs Relative Difference).
%
% Inputs:
%   z0_d_all, a_d_all   - Matrices of correction factors for Cliff's Delta [Pairs x Metrics].
%   z0_r_all, a_r_all   - Matrices of correction factors for Relative Diff [Pairs x Metrics].
%   ci_d_all, ci_r_all  - 3D Arrays of Confidence Intervals [Pairs x 2 x Metrics].
%   metric_names        - Cell array of strings with names of metrics.
%   styles, lang        - Structs for styling (colors/fonts) and localization.
%   graphics_dir        - Directory path where plots will be saved.
%   timestamp           - Timestamp string for unique filenames.
%   B_ci                - Optimal B value (used in plot titles).
%
% Outputs:
%   h_z0                - Handle to the z0 Distribution Figure.
%   h_a                 - Handle to the a (Acceleration) Distribution Figure.
%   h_widths            - Handle to the CI Width Distribution Figure.
%
% Author: Lukas von Erdmannsdorff

    num_metrics = numel(metric_names);
    num_pairs = size(z0_d_all, 1);
    ts = timestamp;
    
    subfolder_bca_CI = fullfile(graphics_dir, 'CI_Histograms');
    if ~exist(subfolder_bca_CI, 'dir')
        mkdir(subfolder_bca_CI);
    end

    % Save current global font defaults and restore them automatically on exit.
    orig_axes_font = get(0, 'DefaultAxesFontName');
    orig_text_font = get(0, 'DefaultTextFontName');
    cleanup_defaults = onCleanup(@() set(0, ...
        'DefaultAxesFontName', orig_axes_font, ...
        'DefaultTextFontName', orig_text_font));

    % Set default fonts
    set(0, 'DefaultAxesFontName', 'Arial');
    set(0, 'DefaultTextFontName', 'Arial');
    effect_type_names = {'Cliff''s Delta', 'Rel Diff'};

    %% 1. Z0 Distribution (Bias Correction)
    h_z0 = figure('Name', lang.plots.titles.bca_z0_dist_name, 'Color', styles.colors.background, 'Visible', 'off');
    
    % Set figure paper properties for consistent PDF export
    set(h_z0, 'PaperUnits', 'inches');
    set(h_z0, 'PaperSize', [12, 9.5]);
    set(h_z0, 'PaperPosition', [0, 0, 12, 9.5]);
    
    tcl_z0 = tiledlayout(2, num_metrics, 'TileSpacing', 'compact', 'Padding', 'compact');
    
    sgtitle_str_z0 = sprintf(lang.plots.titles.bca_z0_dist, num_pairs);
    title(tcl_z0, sgtitle_str_z0, 'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text);

    for es_type = 1:2
        for m_idx = 1:num_metrics
            ax = nexttile(tcl_z0);
            if es_type == 1
                data = z0_d_all(:, m_idx);
                face_color = styles.colors.delta_face;
            else
                data = z0_r_all(:, m_idx);
                face_color = styles.colors.rel_face;
            end
            
            % z0 is a normal quantile, theoretically it can span [-inf, inf] 
            % but realistically falls within [-3, 3] or [-5, 5]. We do not apply strict mathematical 
            % constraints here since there is no hard theoretical cut-off like for CI widths.
            plot_distribution(ax, data, face_color, styles);
            
            title(sprintf('%s - %s', metric_names{m_idx}, effect_type_names{es_type}), 'FontSize', styles.font.label, ...
                'Color', styles.colors.text, 'Interpreter', 'none');
            set(gca, 'FontSize', styles.font.tick, 'XColor', styles.colors.text, 'YColor', styles.colors.text);
            xlabel(ax, lang.plots.xlabels.bias_z0, 'FontSize', styles.font.label, 'Color', styles.colors.text);
            ylabel(lang.plots.ylabels.rel_frequency, 'FontSize', styles.font.label, 'Color', styles.colors.text);
            ylim([0 1]);
            set(gca, 'YTick', 0:0.1:1);
        end
    end
    [~, fName, fExt] = fileparts(lang.files.dist_bca_bias_z0); 
    filename_z0 = fullfile(subfolder_bca_CI, [fName, '_', ts, fExt]);
    exportgraphics(h_z0, filename_z0, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
    fprintf([lang.bca.z0_histogram_saved '\n'], filename_z0);

    %% 2. A Distribution (Acceleration/Skewness)
    h_a = figure('Name', lang.plots.titles.bca_a_dist_name, 'Color', styles.colors.background, 'Visible', 'off');
    
    % Set figure paper properties for consistent PDF export
    set(h_a, 'PaperUnits', 'inches');
    set(h_a, 'PaperSize', [12, 9.5]);
    set(h_a, 'PaperPosition', [0, 0, 12, 9.5]);
    
    tcl_a = tiledlayout(2, num_metrics, 'TileSpacing', 'compact', 'Padding', 'compact');
    
    sgtitle_str_a = sprintf(lang.plots.titles.bca_a_dist, num_pairs);
    title(tcl_a, sgtitle_str_a, 'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text);

    for es_type = 1:2
        for m_idx = 1:num_metrics
            ax = nexttile(tcl_a);
            if es_type == 1
                data = a_d_all(:, m_idx);
                face_color = styles.colors.delta_face;
            else
                data = a_r_all(:, m_idx);
                face_color = styles.colors.rel_face;
            end
            
            % the acceleration factor 'a' is also theoretically unbounded, but practically small
            plot_distribution(ax, data, face_color, styles);
            
            title(sprintf('%s - %s', metric_names{m_idx}, effect_type_names{es_type}), 'FontSize', styles.font.label, ...
                'Color', styles.colors.text, 'Interpreter', 'none');
            set(gca, 'FontSize', styles.font.tick, 'XColor', styles.colors.text, 'YColor', styles.colors.text);
            xlabel(lang.plots.xlabels.skewness_a, 'FontSize', styles.font.label, 'Color', styles.colors.text); 
            ylabel(lang.plots.ylabels.rel_frequency, 'FontSize', styles.font.label, 'Color', styles.colors.text);
            ylim([0 1]);
            set(gca, 'YTick', 0:0.1:1);
        end
    end
    [~, fName, fExt] = fileparts(lang.files.dist_bca_skew_a); 
    filename_a = fullfile(subfolder_bca_CI, [fName, '_', ts, fExt]);
    exportgraphics(h_a, filename_a, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
    fprintf([lang.bca.a_histogram_saved '\n'], filename_a);

    %% 3. CI Widths Distribution
    ci_widths_d = ci_d_all(:, 2, :) - ci_d_all(:, 1, :);
    ci_widths_r = ci_r_all(:, 2, :) - ci_r_all(:, 1, :);

    h_widths = figure('Name', lang.plots.titles.ci_width_dist_name, 'Color', styles.colors.background, 'Visible', 'off');
    
    % Set figure paper properties for consistent PDF export
    set(h_widths, 'PaperUnits', 'inches');
    set(h_widths, 'PaperSize', [12, 9.5]);
    set(h_widths, 'PaperPosition', [0, 0, 12, 9.5]);
    
    tcl_widths = tiledlayout(2, num_metrics, 'TileSpacing', 'compact', 'Padding', 'compact');
    
    sgtitle_str = sprintf(lang.plots.titles.ci_width_dist, num_pairs, B_ci);
    title(tcl_widths, sgtitle_str, 'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text);

    for es_type = 1:2
        for m_idx = 1:num_metrics
            ax = nexttile(tcl_widths);
            if es_type == 1
                data = ci_widths_d(:, 1, m_idx);
                face_color = styles.colors.delta_face;
            else
                data = ci_widths_r(:, 1, m_idx);
                face_color = styles.colors.rel_face;
            end
            
            % Both Cliff's Delta ([-1, 1]) and Relative Difference ([0, 2]) have CI widths in [0, 2]
            plot_distribution(ax, data, face_color, styles, [0, 2]);
            title(sprintf('%s - %s', metric_names{m_idx}, effect_type_names{es_type}), 'FontSize', styles.font.label, ...
                'Color', styles.colors.text, 'Interpreter', 'none');
            set(gca, 'FontSize', styles.font.tick, 'XColor', styles.colors.text, 'YColor', styles.colors.text);
            xlabel(lang.plots.xlabels.ci_width, 'FontSize', styles.font.label, 'Color', styles.colors.text); 
            ylabel(lang.plots.ylabels.rel_frequency, 'FontSize', styles.font.label, 'Color', styles.colors.text); 
            ylim([0 1]);
            set(gca, 'YTick', 0:0.1:1);
        end
    end
    [~, fName, fExt] = fileparts(lang.files.dist_ci_widths); 
    filename_widths = fullfile(subfolder_bca_CI, [fName, '_', ts, fExt]);
    exportgraphics(h_widths, filename_widths, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
    fprintf([lang.bca.ci_width_histogram_saved '\n'], filename_widths);

end

%% Helper Function: Robust Histogram + Density Plotting
function plot_distribution(ax, data, face_color, styles, bounds)
% PLOT_DISTRIBUTION - Automatically handles data scaling and binning.
    if nargin < 5
        bounds = [];
    end

    hold(ax, 'on');
    grid(ax, 'on'); box(ax, 'on');
    set(ax, 'Color', styles.colors.background, 'GridColor', styles.colors.grid_color);

    % --- Step 1: Data Categorization & Initial Plotting ---
    % We distinguish between constant data (e.g., zero variance) and standard distributions
    % to ensure the histogram bins and axis limits are always meaningful.

    % Filter non-finite values (NaN / Inf) before histogram binning
    data_clean = data(isfinite(data));
    unique_data = unique(data_clean);

    if isempty(unique_data)
        hold(ax, 'off');
        return;
    elseif isscalar(unique_data)
        % Case 1: Constant or effectively single-value data
        bin_center = unique_data;
        bin_width = 0.02;
        
        histogram(ax, data_clean, 'BinEdges', [bin_center - bin_width/2, bin_center + bin_width/2], ...
            'Normalization', 'probability', 'FaceColor', face_color, 'EdgeColor', styles.colors.bar_edge);
        
        % --- Step 2: Axis Scaling (Constant Data) ---
        % If bounds are provided, we clip the view to stay within the theoretical range
        % while maintaining a minimum buffer around the data point.
        if ~isempty(bounds)
            final_xlim_min = max(bounds(1) - bin_width/2, bin_center - bin_width*2);
            final_xlim_max = min(bounds(2) + bin_width/2, bin_center + bin_width*2);
        else
            final_xlim_min = bin_center - bin_width*5;
            final_xlim_max = bin_center + bin_width*5;
        end
        
        % Final safety guard: strictly enforce min < max to prevent MATLAB errors.
        if final_xlim_min >= final_xlim_max
            final_xlim_min = bin_center - bin_width*2;
            final_xlim_max = bin_center + bin_width*2;
        end
        
        xlim(ax, [final_xlim_min, final_xlim_max]);
        xticks(ax, sort([bin_center, bin_center - bin_width*2, bin_center + bin_width*2]));
        
    else
        % Case 2: Standard Distribution
        % Calculate "nice" axis ticks for a professional look (Auto-Scale).
        min_val = min(data_clean);
        max_val = max(data_clean);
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
        if isempty(ticks), ticks = linspace(min_val, max_val, 3); nice_step = ticks(2)-ticks(1); end
        if numel(ticks) < 2, ticks = linspace(ticks(1)-nice_step, ticks(1)+nice_step, 3); end
        
        % --- Step 2: Binning and Scaling (Standard Data) ---
        % Ensure bins are perfectly centered on the calculated ticks.
        bin_edges = (ticks(1) - nice_step/2):nice_step:(ticks(end) + nice_step/2);
        
        if ~isempty(bounds)
            % Clip x-axis to bounds if provided, while respecting the bin structure.
            final_xlim_min = max(bounds(1) - nice_step/2, bin_edges(1));
            final_xlim_max = min(bounds(2) + nice_step/2, bin_edges(end));
        else
            final_xlim_min = bin_edges(1);
            final_xlim_max = bin_edges(end);
        end
        
        % Final safety guard: Ensure valid numeric limits even with extreme data.
        if final_xlim_min >= final_xlim_max
            final_xlim_min = bin_edges(1);
            final_xlim_max = bin_edges(end);
        end

        h_hist = histogram(ax, data_clean, 'BinEdges', bin_edges, 'Normalization', 'probability', ...
            'FaceColor', face_color, 'EdgeColor', styles.colors.bar_edge);
        
        xlim(ax, [final_xlim_min, final_xlim_max]);
        xticks(ax, ticks);
    end
    hold(ax, 'off');
end
