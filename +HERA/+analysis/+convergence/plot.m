function plot(command, varargin)
% PLOT - Plotting implementation for the convergence robustness analysis.
%
% Syntax:
%   HERA.analysis.convergence.plot('parameter_overview', params, scenarios, modes, refs, out_dir, ts, pdf)
%   HERA.analysis.convergence.plot('parameter_overview', params, scenarios, modes, refs, out_dir, ts, pdf, pdf_dir)
%   HERA.analysis.convergence.plot('scientific_reports', res_struct, modes, styles, refs, limits, params, out_dir, base_name)
%   HERA.analysis.convergence.plot('scientific_reports', res_struct, modes, styles, refs, limits, params, out_dir, base_name, ts_str_in, colors_in)
%
% Description:
%   This function serves as a dispatcher for the various plotting requirements of the robustness study.
%   It encapsulates the logic for generating the parameter overview (config table) and the 
%   scientific report plots (2x2 grid: Errors, Deviation, Cost, Failures).
%   Automatically adjusts layouts for the configured number of candidates (N) and scenarios.
%
% Workflow:
%   1. Dispatch on command string ('parameter_overview' or 'scientific_reports').
%   2. Render standardized 12 x 9.5 in invisible figures and export 300 DPI PNGs plus vector PDFs.
%
% Commands:
%   'parameter_overview' - Generates a visual summary of the scenarios and parameter sets.
%   'scientific_reports' - Generates the main analysis plots for all scenarios and a global summary.
%
% Inputs:
%   command  - (char) Subcommand: 'parameter_overview' or 'scientific_reports'.
%   varargin - Command-specific arguments (see Syntax above).
%
% Outputs:
%   None (exports PNG and PDF report artifacts to disk).
%
% Author: Lukas von Erdmannsdorff

    switch command
        case 'parameter_overview'
            plot_parameter_overview(varargin{:});
        case 'scientific_reports'
            generate_scientific_reports(varargin{:});
        otherwise
            error('HERA:Convergence:UnknownPlotCommand', 'Unknown plot command: %s', command);
    end
end

function generate_scientific_reports(res_struct, modes, ~, refs, limits, ~, out_dir, base_name, ts_str_in, colors_in)
    % GENERATE_SCIENTIFIC_REPORTS - Generates pooled and per-scenario 2x2 convergence report figures.
    %
    % Inputs:
    %   res_struct - (struct array) Scenario simulation result structs.
    %   modes      - {1 x K} mode name labels.
    %   refs       - (struct) Reference B counts/configs for thr/bca/rnk.
    %   limits     - (struct) Maximum B limits shown in failure-rate titles.
    %   out_dir    - (char/string) Target output directory.
    %   base_name  - (char) Report name prefix ('Incremental' suppresses Global_Summary appends).
    %   ts_str_in  - (char/string, optional) Timestamp string.
    %   colors_in  - [K x 3] RGB mode colors (optional).
    % Orchestrates the generation of all scientific report plots.
    if nargin >= 10 && ~isempty(colors_in)
        colors = colors_in;
    else
        full_modes = {'Relaxed', 'Default', 'Strict'};
        % Okabe-Ito CVD-safe palette matching config.m
        full_colors = [0.85, 0.37, 0.01; 0.00, 0.45, 0.70; 0.00, 0.62, 0.45];
        [~, mode_indices] = ismember(modes, full_modes);
        mode_indices = mode_indices(mode_indices > 0);
        if length(mode_indices) == length(modes)
            colors = full_colors(mode_indices, :);
        else
            % Cycle palette to match numel(modes) so bar.CData never fails on non-canonical mode counts.
            color_idx = mod(0:(numel(modes) - 1), size(full_colors, 1)) + 1;
            colors = full_colors(color_idx, :);
        end
    end 
    
    if nargin >= 9 && ~isempty(ts_str_in)
        ts_str = ts_str_in;
    else
        ts_str = string(datetime('now'), 'yyyyMMdd_HHmmss');
    end

    timestamp_folder = [base_name, '_', char(ts_str)];
    
    % Support for incremental reporting mode or if path already contains timestamp
    % If ts_str was passed, we assume the caller might want to use out_dir directly if it matches
    is_incremental = contains(base_name, 'Incremental');
    has_timestamp_in_path = exist(out_dir, 'dir') && contains(out_dir, char(ts_str));
    
    if is_incremental || has_timestamp_in_path
        final_out_dir = out_dir; 
    else
        final_out_dir = fullfile(out_dir, timestamp_folder);
        if ~exist(final_out_dir, 'dir'), mkdir(final_out_dir); end
    end

    dir_graphics = fullfile(final_out_dir, 'Graphics'); 
    dirty_pdfs = fullfile(final_out_dir, 'PDF');
    if ~exist(dir_graphics, 'dir'), mkdir(dir_graphics); end
    if ~exist(dirty_pdfs, 'dir'), mkdir(dirty_pdfs); end

    pdf_full = fullfile(final_out_dir, ['Global_Summary_', char(ts_str), '.pdf']);
    
    % NOTE: The parameter overview tables are created BEFORE simulation in convergence_analysis.m and appended to pdf_full there.
    % Aggregate global results
    if length(res_struct) > 1
        glob.thr = stack_results(res_struct, 'thr');
        glob.bca = stack_results(res_struct, 'bca');
        glob.rnk = stack_results(res_struct, 'rnk');
        
        pdf_global = fullfile(dirty_pdfs, ['Pooled_Results_', char(ts_str), '.pdf']);
        
        % Re-evaluate targets for global since pdf_global name is now known
        % Incremental mode updates live per-scenario/pooled PDFs without duplicating pages inside Global_Summary.
        if is_incremental
             target_pdfs = {pdf_global};
        else
             target_pdfs = {pdf_global, pdf_full};
        end
        
        plot_single_report(glob, 'Pooled_Results', modes, colors, refs, limits, dir_graphics, char(ts_str), target_pdfs);
    end
    
    % Create Per-Scenario Reports (reuse unique safe_name from simulate.m or sanitize/deduplicate locally)
    used_safe_names = repmat({''}, 1, length(res_struct));
    for i = 1:length(res_struct)
        sc = res_struct(i);
        if isfield(sc, 'safe_name') && ~isempty(sc.safe_name)
            safe_name = char(string(sc.safe_name));
        else
            safe_name = regexprep(char(string(sc.name)), '[^a-zA-Z0-9]+', '_');
            safe_name = regexprep(safe_name, '^_|_$', '');
            if isempty(safe_name)
                safe_name = sprintf('Scenario_%d', i);
            end
        end
        if ismember(safe_name, used_safe_names(1:i-1))
            safe_name = sprintf('%s_%d', safe_name, i);
        end
        used_safe_names{i} = safe_name;
        pdf_sc = fullfile(dirty_pdfs, sprintf('%s_%s.pdf', safe_name, char(ts_str)));
        dat.thr = sc.thr; dat.bca = sc.bca; dat.rnk = sc.rnk;
        if isfield(sc, 'eff_median'), dat.eff_median = sc.eff_median; end
        
        if is_incremental
             target_pdfs = {pdf_sc};
        elseif ~isfile(pdf_sc)
             target_pdfs = {pdf_sc, pdf_full};
        else
             target_pdfs = {pdf_full};
        end
        
        plot_single_report(dat, safe_name, modes, colors, refs, limits, dir_graphics, char(ts_str), target_pdfs);
    end
end

function stacked = stack_results(res_struct, field)
    % STACK_RESULTS - Vertically concatenates err, cost, and fail arrays across scenarios.
    %
    % Inputs:
    %   res_struct - (struct array) Scenario result structs.
    %   field      - (char) Method field name ('thr', 'bca', or 'rnk').
    %
    % Outputs:
    %   stacked    - (struct) Pooled .err, .cost, and .fail matrices.
    % Aggregates results across multiple scenarios.
    stacked.err = []; stacked.cost = []; stacked.fail = [];
    for i = 1:length(res_struct)
        stacked.err  = [stacked.err;  res_struct(i).(field).err];
        stacked.cost = [stacked.cost; res_struct(i).(field).cost];
        stacked.fail = [stacked.fail; res_struct(i).(field).fail];
    end
end

function plot_single_report(data, suffix_name, modes, colors, refs, limits, out_path, ts_str, pdf_paths)
    % PLOT_SINGLE_REPORT - Renders a 2x2 diagnostic grid (Error, Deviation, Cost, Failure) per active method.
    %
    % Inputs:
    %   data        - (struct) Contains .thr, .bca, .rnk (and optional .eff_median).
    %   suffix_name - (char) Safe scenario or 'Pooled_Results' filename suffix.
    %   modes       - {1 x K} mode name labels.
    %   colors      - [K x 3] RGB color matrix per mode.
    %   refs        - (struct) Reference B settings.
    %   limits      - (struct) Max B limits per method.
    %   out_path    - (char) Graphics output directory for PNG export.
    %   ts_str      - (char) Timestamp suffix.
    %   pdf_paths   - (char or cellstr) One or more PDF report paths to append to.
    % Generates a 2x2 summary tiled layout for a specific dataset/scenario.
    % Layout: Error (Boxplot), Deviation (Scatter), Cost (Boxplot), Failure (Bar).
    
    % Reuse shared detect_active_metrics (checks err, cost, and fail)
    [~, active_fields] = detect_active_metrics(data);
    metrics = cell(0, 6);
    if ismember('thr', active_fields)
        metrics(end+1, :) = {'Thresholds (Delta)', data.thr, 'Error (Abs)',      'Thresholds', refs.thr, limits.thr};
    end
    if ismember('bca', active_fields)
        metrics(end+1, :) = {'BCa CI (Width)',     data.bca, 'Width Dev (%)',    'BCa',        refs.bca, limits.bca};
    end
    if ismember('rnk', active_fields)
        metrics(end+1, :) = {'Ranking (CI Width)', data.rnk, 'CI Width Dev (%)', 'Ranking',    refs.rnk, limits.rnk};
    end
    if ~iscell(pdf_paths), pdf_paths = {pdf_paths}; end
    if ~exist(out_path, 'dir'), mkdir(out_path); end

    for i = 1:size(metrics, 1)
        name = metrics{i, 1}; d_val = metrics{i, 2}; label_str = metrics{i, 3};
        metric_tag= metrics{i, 4}; ref_B = metrics{i, 5}; limit_B = metrics{i, 6};
        
        f = init_convergence_figure(['Robustness: ' metric_tag ' - ' suffix_name], [100, 100, 1200, 950]);
        cleanF = onCleanup(@() close_if_valid(f));
        
        t = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'normal');
        
        clean_suffix = strrep(suffix_name, '_', ' ');
        if isstruct(ref_B), rb_str = sprintf('%d (Dyn)', ref_B.end); else, rb_str = sprintf('%d', ref_B); end
        
        % Force MATLAB to compute the final layout before saving.
        % This is a workaround for potential rendering issues with dynamic layouts.
        set(f, 'Units', 'pixels'); % Enforce units to prevent DPI scaling collapse
        set(f, 'Position', [100, 100, 1200, 950]); % Re-assert position
        drawnow;
        pause(0.1);
        drawnow; % Double refresh to ensure tiledlayout/alignment expands correctly
        
        if contains(suffix_name, 'Pooled_Results')
            title_str = sprintf('%s Analysis: %s (Ref B = %s)', name, clean_suffix, rb_str);
        else
            % Add Median Cliff's d to the title for context
            if isfield(data, 'eff_median') && ~isempty(data.eff_median)
                title_str = sprintf('%s Analysis: %s (Median Cliff''s d = %.3f)', name, clean_suffix, data.eff_median);
            else
                title_str = sprintf('%s Analysis: %s', name, clean_suffix);
            end
        end
        title(t, title_str, 'FontSize', 16, 'FontWeight', 'bold', 'FontName', 'Helvetica', 'Color', 'k');
          
        % 1. Error Distribution (Boxplot)
        ax1 = nexttile(t); hold(ax1, 'on');
        d_plot = d_val.err;
        
        % Dynamic axis scaling without mutating raw data (preserves exact boxplot quartiles/whiskers)
        if contains(label_str, '(Abs)')
            % Case 1: Absolute Error (Thresholds) -> Range [-1, 1]
            max_actual_err = max(abs(d_plot(abs(d_plot) < 1)), [], 'all', 'omitnan');
            if isempty(max_actual_err) || isnan(max_actual_err), max_actual_err = 0.05; end
            y_err_max = max(0.05, max_actual_err * 1.2); % Min scale ±0.05
            n_outside = sum(abs(d_plot(:)) > y_err_max);
            bound_label = sprintf('±%.2f', y_err_max);
        else
            % Case 2: Percentage Error (BCa, Ranking) -> Range [-Inf, Inf]
            % Ignore massive outliers >= 30% when determining the primary zoom level
            max_actual_err = max(abs(d_plot(abs(d_plot) < 30)), [], 'all', 'omitnan');
            if isempty(max_actual_err) || isnan(max_actual_err), max_actual_err = 5.0; end
            y_err_max = max(5.0, max_actual_err * 1.2); % Min scale ±5%
            n_outside = sum(abs(d_plot(:)) > y_err_max);
            bound_label = sprintf('±%.1f%%', y_err_max);
        end
        
        yline(ax1, 0, '--k', 'LineWidth', 1.2, 'HandleVisibility', 'off');
        num_modes = length(modes);
        for m = 1:num_modes
             boxchart(ax1, m * ones(size(d_plot,1),1), d_plot(:,m), 'BoxFaceColor', colors(m,:), ...
                 'BoxEdgeColor', 'k', 'WhiskerLineColor', 'k', 'MarkerStyle', '.', 'MarkerColor', 'k', 'BoxFaceAlpha', 0.6);
        end
        xticks(ax1, 1:num_modes); xticklabels(ax1, modes);
        ylabel(ax1, label_str, 'FontWeight', 'bold', 'Color', 'k');
        if n_outside > 0
            title(ax1, sprintf('Error Distribution (%d outside %s)', n_outside, bound_label), 'Color', 'k', 'FontSize', 12);
        else
            title(ax1, 'Error Distribution', 'Color', 'k', 'FontSize', 12);
        end
        ylim(ax1, [-y_err_max, y_err_max]);
        setup_axis(ax1);
        
        % 2. Deviation Per Simulation (Scatter)
        ax2 = nexttile(t); hold(ax2, 'on');
        n_points = size(d_plot, 1);
        % Shrink marker size and opacity at higher simulation counts to reduce overplotting.
        if n_points < 50, sz = 30; alpha_val = 0.8;
        elseif n_points < 200, sz = 15; alpha_val = 0.6;
        else, sz = 8;  alpha_val = 0.4;
        end
        num_modes = length(modes);
        h_sc = gobjects(1,num_modes);
        % Evenly spaced horizontal offset across any number of modes to prevent overlapping points
        if num_modes == 1
            jitter_offset = 0;
        else
            jitter_offset = linspace(-0.15, 0.15, num_modes);
        end
        
        for m = 1:num_modes
            x_jittered = (1:n_points) + jitter_offset(m);
            h_sc(m) = scatter(ax2, x_jittered, d_plot(:,m), sz, colors(m,:), 'filled', ...
                'MarkerFaceAlpha', alpha_val, 'MarkerEdgeColor', 'none', 'DisplayName', modes{m});
        end
        yline(ax2, 0, '--k', 'LineWidth', 1.5, 'HandleVisibility', 'off'); 
        if n_points <= 20, xticks(ax2, 1:n_points); else, xticks(ax2, 'auto'); end
        ylabel(ax2, label_str, 'FontWeight', 'bold', 'Color', 'k');
        xlabel(ax2, 'Simulation Index', 'Color', 'k');
        if n_outside > 0
            title(ax2, sprintf('Deviation per Simulation (%d outside %s)', n_outside, bound_label), 'Color', 'k', 'FontSize', 12);
        else
            title(ax2, 'Deviation per Simulation', 'Color', 'k', 'FontSize', 12);
        end
        legend(ax2, h_sc, modes, 'Location', 'best', 'Box', 'off', 'TextColor', 'k');
        ylim(ax2, [-y_err_max, y_err_max]);
        setup_axis(ax2); xlim(ax2, [0, n_points+1]);
        
        % 3. Computational Cost (Boxplot)
        ax3 = nexttile(t); hold(ax3, 'on');
        for m = 1:num_modes
            boxchart(ax3, m * ones(size(d_val.cost,1),1), d_val.cost(:,m), 'BoxFaceColor', colors(m,:), ...
                 'BoxEdgeColor', 'k', 'WhiskerLineColor', 'k', 'MarkerStyle', '+', 'MarkerColor', 'k', 'BoxFaceAlpha', 0.6);
        end
        xticks(ax3, 1:num_modes); xticklabels(ax3, modes);
        ylabel(ax3, 'Bootstrap Steps (B)', 'FontWeight', 'bold', 'Color', 'k');
        title(ax3, 'Computational Cost', 'Color', 'k', 'FontSize', 12);
        max_cost = max(d_val.cost(:), [], 'all', 'omitnan');
        if isempty(max_cost) || ~isfinite(max_cost) || max_cost <= 0, max_cost = 1000; end
        ylim(ax3, [0, max_cost * 1.15]);
        setup_axis(ax3);
        
        % 4. Failure Rate (Bar)
        ax4 = nexttile(t);
        fail_rate = mean(d_val.fail, 1) * 100;
        b = bar(ax4, 1:num_modes, fail_rate(:)', 'FaceColor', 'flat'); 
        if num_modes == 1
            b.FaceColor = colors(1, :); 
        else
            b.CData = colors;
        end
        xticks(ax4, 1:num_modes); xticklabels(ax4, modes);
        ylabel(ax4, 'Failure Rate (%)', 'FontWeight', 'bold', 'Color', 'k');
        title(ax4, sprintf('Convergence Failures (Limit: %d)', limit_B), 'Color', 'k', 'FontSize', 12);
        % 15% headroom above 100% prevents bar-top percentage labels from clipping against the axes frame.
        ylim(ax4, [0 115]); 
        text(ax4, b.XEndPoints, b.YEndPoints, string(round(fail_rate,1))+"%", 'HorizontalAlignment','center', 'VerticalAlignment','bottom', 'Color', 'k');
        setup_axis(ax4);
        
        % Save Graphic
        clean_metric = regexprep(metric_tag, '[^a-zA-Z0-9]', '');
        final_name = fullfile(out_path, sprintf('%s_%s_%s.png', suffix_name, clean_metric, ts_str));
        exportgraphics(f, final_name, 'Resolution', 300, 'BackgroundColor', 'w', 'Padding', 30);
        
        % Append to PDFs
        for k = 1:length(pdf_paths)
            try
                p_parent = fileparts(pdf_paths{k});
                if ~isempty(p_parent) && ~exist(p_parent, 'dir'), mkdir(p_parent); end
                if exist(pdf_paths{k}, 'file')
                     exportgraphics(f, pdf_paths{k}, 'Append', true, 'ContentType', 'vector', 'BackgroundColor', 'w');
                else
                     exportgraphics(f, pdf_paths{k}, 'ContentType', 'vector', 'BackgroundColor', 'w');
                end
            catch ME
                 warning('HERA:Convergence:PdfExportFailed', 'Could not save to PDF %s: %s', pdf_paths{k}, ME.message);
            end
        end
        close(f); clear cleanF;
    end
end

function setup_axis(ax)
% SETUP_AXIS - Applies standardized white-background, font, border, and dashed-grid styling to the given axes.
%
% Inputs:
%   ax - (Axes) Target subplot axes handle.
    set(ax, 'FontSize', 10, 'XColor', 'k', 'YColor', 'k', 'Color', 'w', ... 
        'Box', 'on', 'LineWidth', 1.2, 'FontName', 'Helvetica', ...
        'GridColor', [0.7 0.7 0.7], 'GridAlpha', 0.6, 'GridLineStyle', '--');         
    grid(ax, 'on');
end

function plot_parameter_overview(params, scenarios, modes, refs, out_path, ts_str, pdf_path, pdf_dir)
    % PLOT_PARAMETER_OVERVIEW - Exports Scenarios and Method Parameters summary table figures.
    %
    % Inputs:
    %   params, scenarios, modes, refs - Study configuration structs and mode labels.
    %   out_path, ts_str               - PNG output folder and timestamp string.
    %   pdf_path                       - Combined Global_Summary PDF path.
    %   pdf_dir                        - (Optional) Folder for standalone Config_Tables PDF.
    % Generates the overview table graphics (Scenarios and Method Parameters).
    % Uses onCleanup for robust figure handling to ensure RAM is freed.
    common_font = 'Helvetica'; header_box_h = 0.035; 
    pdf_config = ''; % Initialize for later use
    
    if ~exist(out_path, 'dir'), mkdir(out_path); end
    % Page 1: Scenarios
    f1 = init_convergence_figure('Study Config: Scenarios', [100, 100, 1200, 950]);
    cleanF1 = onCleanup(@() close_if_valid(f1)); % Ensure f1 is closed even on error
    
    ax1 = axes(f1, 'Position', [0 0 1 1], 'Visible', 'off'); hold(ax1, 'on'); xlim(ax1, [0 1]); ylim(ax1, [0 1]);
    
    y_curr = 0.75; 
    text(ax1, 0.5, y_curr, 'Configuration: Data Scenarios', 'HorizontalAlignment', 'center', 'FontSize', 18, 'FontWeight', 'bold', 'FontName', common_font, 'Color', 'k');
    y_curr = y_curr - 0.08; 
    draw_data_section_clean(ax1, scenarios, y_curr);
    
    % Force MATLAB to compute the final layout before saving.
    set(f1, 'Units', 'pixels');
    set(f1, 'Position', [100, 100, 1200, 950]);
    drawnow; pause(0.1); drawnow;
    
    axis(ax1, 'off');
    
    name_p1 = fullfile(out_path, sprintf('Param_Scenarios_%s.png', ts_str));
    exportgraphics(f1, name_p1, 'Resolution', 300, 'BackgroundColor', 'w', 'Padding', 30);
    
    % Export to combined PDF
    if exist(pdf_path, 'file'), exportgraphics(f1, pdf_path, 'Append', true, 'ContentType', 'vector', 'BackgroundColor', 'w');
    else, exportgraphics(f1, pdf_path, 'ContentType', 'vector', 'BackgroundColor', 'w'); end
    
    % Export separate PDF for Configuration tables (will be appended to by Methods)
    if nargin >= 8 && ~isempty(pdf_dir)
        if ~exist(pdf_dir, 'dir'), mkdir(pdf_dir); end
        pdf_config = fullfile(pdf_dir, sprintf('Config_Tables_%s.pdf', ts_str));
        exportgraphics(f1, pdf_config, 'ContentType', 'vector', 'BackgroundColor', 'w');
    end
    
    % Explicitly close f1 and clear cleanup
    close(f1); clear cleanF1;
    
    % Page 2: Methods
    f2 = init_convergence_figure('Study Config: Methods', [150, 150, 1200, 950]);
    cleanF2 = onCleanup(@() close_if_valid(f2)); % Ensure f2 is closed even on error
    
    ax2 = axes(f2, 'Position', [0 0 1 1], 'Visible', 'off'); hold(ax2, 'on'); xlim(ax2, [0 1]); ylim(ax2, [0 1]);
    
    y_curr = 0.75;
    text(ax2, 0.5, y_curr, 'Configuration: Method Parameters', 'HorizontalAlignment', 'center', 'FontSize', 18, 'FontWeight', 'bold', 'FontName', common_font, 'Color', 'k');
    y_curr = y_curr - 0.04; 
    if isstruct(refs.thr), r_t = sprintf('%d (Dyn)', refs.thr.end); else, r_t = sprintf('%d', refs.thr); end
    if isstruct(refs.bca), r_b = sprintf('%d (Dyn)', refs.bca.end); else, r_b = sprintf('%d', refs.bca); end
    if isstruct(refs.rnk), r_r = sprintf('%d (Dyn)', refs.rnk.end); else, r_r = sprintf('%d', refs.rnk); end
    ref_str = sprintf('References (B):   Thresholds = %s   |   BCa = %s   |   Ranking = %s', r_t, r_b, r_r);
    text(ax2, 0.5, y_curr, ref_str, 'HorizontalAlignment', 'center', 'FontSize', 11, 'FontWeight', 'bold', 'Color', 'k', 'FontName', common_font);
    
    % Dynamic Width Calculation for Methods Table
    % Empirically calibrated Helvetica character width/padding in normalized [0, 1] coordinates (0.90 leaves 5% margins).
    char_w = 0.012; pad = 0.02; min_lbl = 0.20; min_col = 0.20;
    
    % 1. Max Label Width
    lbls = {'Parameter Set', 'Trials (n)', 'Smoothing (sm)', 'Streak (st)', 'Tolerance (tol)', 'Step Size (B)', 'B Range'};
    max_lbl = 0;
    for i = 1:length(lbls), max_lbl = max(max_lbl, length(lbls{i})); end
    col_lbl_w = max(min_lbl, max_lbl * char_w + pad);
    
    % 2. Max Value Width (Modes + Params)
    max_val = 0;
    for i = 1:length(modes), max_val = max(max_val, length(modes{i})); end
    
    % Helper to check param values
    check_p = @(p) check_param_struct_len(p);
    if isfield(params, 'thr'), max_val = max(max_val, check_p(params.thr)); end
    if isfield(params, 'bca'), max_val = max(max_val, check_p(params.bca)); end
    if isfield(params, 'rnk'), max_val = max(max_val, check_p(params.rnk)); end
    
    col_w = max(min_col, max_val * char_w + pad);
    num_modes = length(modes);
    total_w = col_lbl_w + num_modes * col_w;
    
    % Center the table
    if total_w < 0.9
        x_start = (1 - total_w) / 2;
    else
        x_start = 0.05;
        % Squeeze if too wide
        factor = 0.9 / total_w;
        col_lbl_w = col_lbl_w * factor;
        col_w = col_w * factor;
        total_w = 0.9;
    end
    
    y_curr = y_curr - 0.04; 
    
    rectangle(ax2, 'Position', [x_start, y_curr - 0.012, total_w, header_box_h], 'FaceColor', [0.95 0.95 0.95], 'EdgeColor', 'none');
    text(ax2, x_start + col_lbl_w/2, y_curr + 0.005, 'Parameter Set', 'FontWeight', 'bold', 'FontSize', 11, 'FontName', common_font, 'Color', 'k', 'HorizontalAlignment', 'center');

    for m = 1:num_modes
        text(ax2, x_start + col_lbl_w + (m-1)*col_w + col_w/2, y_curr + 0.005, modes{m}, 'FontWeight', 'bold', 'FontSize', 11, 'HorizontalAlignment', 'center', 'FontName', common_font, 'Color', 'k');
    end
    plot(ax2, [x_start, x_start + total_w], [y_curr - 0.015, y_curr - 0.015], 'k-', 'LineWidth', 1.5);
    y_curr = y_curr - 0.035;  
    if isfield(params, 'thr')
        y_curr = draw_param_section_clean(ax2, '1. Bootstrap Thresholds', params.thr, y_curr, x_start, col_lbl_w, col_w);
        y_curr = y_curr - 0.005; 
    end
    if isfield(params, 'bca')
        y_curr = draw_param_section_clean(ax2, '2. BCa Confidence Intervals', params.bca, y_curr, x_start, col_lbl_w, col_w);
        y_curr = y_curr - 0.005;
    end
    if isfield(params, 'rnk')
        draw_param_section_clean(ax2, '3. Ranking Stability', params.rnk, y_curr, x_start, col_lbl_w, col_w);
    end
    
    % Force MATLAB to compute the final layout before saving.
    set(f2, 'Units', 'pixels');
    set(f2, 'Position', [150, 150, 1200, 950]);
    drawnow; pause(0.1); drawnow;
    
    axis(ax2, 'off');
    
    name_p2 = fullfile(out_path, sprintf('Param_Methods_%s.png', ts_str));
    exportgraphics(f2, name_p2, 'Resolution', 300, 'BackgroundColor', 'w', 'Padding', 30);
    
    if exist(pdf_path, 'file'), exportgraphics(f2, pdf_path, 'Append', true, 'ContentType', 'vector', 'BackgroundColor', 'w'); end
    
    % Append Methods table to the same Config PDF
    if nargin >= 8 && ~isempty(pdf_dir) && ~isempty(pdf_config)
        exportgraphics(f2, pdf_config, 'Append', true, 'ContentType', 'vector', 'BackgroundColor', 'w');
    end
    
    % Explicitly close f2 and clear cleanup
    close(f2); clear cleanF2;
end

    function draw_data_section_clean(ax, scenarios, y_top)
% DRAW_DATA_SECTION_CLEAN - Draws the centered scenarios summary table in normalized figure coordinates.
%
% Inputs:
%   ax        - (Axes) Target axes handle.
%   scenarios - (struct array) Scenario definitions (name, n, Dist, DataSummary).
%   y_top     - (double) Top normalized y-coordinate for the table header row.
    font_name = 'Helvetica'; row_h = 0.065;
    
    % Fixed dimensions based on standardized 1200x950 resolution
    fig_w = 1200;
    % Constants for a compact and dynamic look
    % Empirical Helvetica pixel-to-normalized conversion on the 1200 px canvas (0.94 leaves 3% side margins).
    char_w_norm = 7.0 / fig_w; 
    pad_norm = 20 / fig_w;      
    
    % 1. Calculate MAX widths for each column
    l_name = length('Scenario');
    l_n    = length('n');
    l_dist = length('Distribution');
    l_sum  = length('Data Summary');
    
    for i = 1:length(scenarios)
        l_name = max(l_name, length(scenarios(i).name));
        l_n    = max(l_n,    length(sprintf('%d', scenarios(i).n)));
        l_dist = max(l_dist, length(scenarios(i).Dist));
        l_sum  = max(l_sum,  length(scenarios(i).DataSummary));
    end
    
    % Define explicit column widths (Content + Padding)
    w_idx  = 0.04; 
    w_name = (l_name * char_w_norm) + pad_norm; 
    w_n    = (l_n    * char_w_norm) + pad_norm; 
    w_dist = (l_dist * char_w_norm) + pad_norm; 
    w_sum  = (l_sum  * char_w_norm) + pad_norm; 
    
    % 2. Calculate Total Width (max 0.94 for safety)
    total_w = w_idx + w_name + w_n + w_dist + w_sum;
    
    % 3. Dynamic Centering (Consistent with Method Parameters)
    if total_w < 0.94
        x_start = (1 - total_w) / 2;
    else
        x_start = 0.03;
        % Squeeze if necessary
        factor = 0.94 / total_w;
        w_idx = w_idx * factor; w_name = w_name * factor; w_n = w_n * factor;
        w_dist = w_dist * factor;
        total_w = 0.94;
    end
    x_end = x_start + total_w;
    
    % 4. Define Column Positions
    c1 = x_start + 0.01;           
    c2 = x_start + w_idx;          
    c3 = c2 + w_name;              
    c4 = c3 + w_n;                 
    c5 = c4 + w_dist;              
    
    cols = {c1, c2, c3, c4, c5}; 
    
    % Draw header background
    rectangle(ax, 'Position', [x_start, y_top - 0.025, total_w, 0.05], 'FaceColor', [0.95 0.95 0.95], 'EdgeColor', 'none');

    headers = {'', 'Scenario', 'n', 'Distribution', 'Data Summary'};
    for i = 1:length(headers)
        text(ax, cols{i}, y_top, headers{i}, 'FontWeight', 'bold', 'FontSize', 11, 'FontName', font_name, 'Color', 'k');
    end
    y = y_top - 0.04; 
    plot(ax, [x_start, x_end], [y, y], 'k-', 'LineWidth', 1.2); 
    y = y - 0.035; 
    for i = 1:length(scenarios)
        sc = scenarios(i); y_text = y + 0.005; 
        text(ax, cols{1}, y_text, sprintf('%d', i), 'FontSize', 10, 'FontName', font_name, 'Color', 'k');
        text(ax, cols{2}, y_text, sc.name, 'FontSize', 10, 'FontWeight', 'bold', 'FontName', font_name, 'Interpreter', 'none', 'Color', 'k');
        text(ax, cols{3}, y_text, sprintf('%d', sc.n), 'FontSize', 10, 'FontName', font_name, 'Color', 'k');
        text(ax, cols{4}, y_text, sc.Dist, 'FontSize', 10, 'FontName', font_name, 'Interpreter', 'none', 'Color', 'k');
        text(ax, cols{5}, y_text, sc.DataSummary, 'FontSize', 10, 'Color', 'k', 'FontName', font_name, 'Interpreter', 'none');
        plot(ax, [x_start, x_end], [y-0.025, y-0.025], 'Color', [0.85 0.85 0.85], 'LineWidth', 0.5);
        y = y - row_h;
    end
end

function y_next = draw_param_section_clean(ax, title_str, p, y, x, lbl_w, val_w)
% DRAW_PARAM_SECTION_CLEAN - Draws one method-parameter table block and returns the next vertical cursor.
%
% Inputs:
%   ax           - (Axes) Target axes handle.
%   title_str    - (char) Section heading.
%   p            - {1 x K} cell array of mode parameter structs.
%   y, x         - (double) Starting normalized top-left coordinates.
%   lbl_w, val_w - (double) Label column width and per-mode column width.
%
% Outputs:
%   y_next       - (double) Updated normalized vertical cursor below the section.
    row_h = 0.026; font_name = 'Helvetica';
    total_w = lbl_w + length(p) * val_w;
    text(ax, x, y, title_str, 'FontWeight', 'bold', 'FontSize', 12, 'Color', 'k', 'FontName', font_name);
    y = y - 0.015; plot(ax, [x, x + total_w], [y, y], 'k-', 'LineWidth', 0.8); y = y - 0.020; 
    lbls = {'Trials (n)', 'Smoothing (sm)', 'Streak (st)', 'Tolerance (tol)', 'Step Size (B)', 'B Range'};
    fields = {'n', 'sm', 'st', 'tol', 'step', 'range'};
    for r = 1:length(lbls)
        y_text = y + 0.003; 
        text(ax, x + 0.02, y_text, lbls{r}, 'FontSize', 10, 'Color', 'k', 'FontName', font_name);
        num_p = numel(p);
        for m = 1:num_p
            str = format_param_value(p{m}, fields{r});
            text(ax, x + lbl_w + (m-1)*val_w + val_w/2, y_text, str, 'HorizontalAlignment', 'center', 'FontSize', 10, 'Color', 'k', 'FontName', font_name);
        end
        plot(ax, [x, x + total_w], [y-0.012, y-0.012], 'Color', [0.85 0.85 0.85], 'LineWidth', 0.5);
        y = y - row_h;
    end
    y_next = y - 0.015; 
end

function l = check_param_struct_len(p_cell)
% CHECK_PARAM_STRUCT_LEN - Computes maximum formatted value string length across a method's modes.
%
% Inputs:
%   p_cell - {1 x K} cell array of mode parameter structs.
%
% Outputs:
%   l      - (double) Maximum character length for dynamic column sizing.
    l = 0;
    fields = {'n', 'sm', 'st', 'tol', 'step', 'range'};
    for m = 1:length(p_cell)
        for f = 1:length(fields)
            l = max(l, length(format_param_value(p_cell{m}, fields{f})));
        end
    end
end

function f = init_convergence_figure(fig_name, pos)
% INIT_CONVERGENCE_FIGURE - Creates a standardized off-screen 12 x 9.5 in PDF-ready figure.
%
% Inputs:
%   fig_name - (char) Figure window title.
%   pos      - [1 x 4] figure position vector [left, bottom, width, height].
%
% Outputs:
%   f        - Handle to the configured invisible figure.
    f = figure('Name', fig_name, 'Color', 'w', 'Position', pos, 'Visible', 'off');
    % Set paper size BEFORE any plotting or export so PNG and PDF output match identically.
    set(f, 'PaperUnits', 'inches', 'PaperSize', [12, 9.5], 'PaperPosition', [0, 0, 12, 9.5]);
end

function close_if_valid(fig)
    % CLOSE_IF_VALID - Safely closes a figure handle inside onCleanup if it is still valid.
    % Helper function for onCleanup - safely closes a figure if it still exists
    %
    % Inputs:
    %   fig - (matlab.ui.Figure) Figure handle to close when still valid.
    if isvalid(fig)
        close(fig);
    end
end
