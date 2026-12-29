function [h_fig_global, h_fig_detailed] = plot_convergence_pair( ...
    B_vector, overall_stability, stability_matrix, selected_B, ...
    stage_cfg, ts, metric_names, elbow_indices, converged, ...
    graphics_dir, styles, lang, spec)
% PLOT_CONVERGENCE_PAIR - Renders and saves paired global and detailed bootstrap convergence plots.
%
% Syntax:
%   [h_fig_global, h_fig_detailed] = plot_convergence_pair( ...
%       B_vector, overall_stability, stability_matrix, selected_B, ...
%       stage_cfg, ts, metric_names, elbow_indices, converged, ...
%       graphics_dir, styles, lang, spec)
%
% Description:
%   Shared Single Source of Truth used by both HERA.plot.bca_convergence and
%   HERA.plot.threshold_convergence to eliminate drift between the two convergence plots.
%
% Workflow:
%   1. Ensure output subfolder exists and temporarily switch root fonts to Arial.
%   2. Render and export the global aggregated convergence curve (with optional trailing smoothing).
%   3. Render and export the 2 x M detailed grid (with fixed-threshold placeholders and local elbows).
%
% Inputs:
%   B_vector          - [1 x S] vector of tested bootstrap sample sizes.
%   overall_stability - [1 x S] aggregated stability curve across metrics/effect sizes.
%   stability_matrix  - [2 x M x S] individual stability curves (row 1: Delta, row 2: RelDiff).
%   selected_B        - (double) Final selected optimal or elbow B value.
%   stage_cfg         - (struct) Stage bootstrap config (n_trials, smoothing_window, convergence_streak_needed).
%   ts                - (char) Timestamp string appended to exported PNG filenames.
%   metric_names      - {1 x M} cell array of metric names.
%   elbow_indices     - (double vector) Optional linear elbow indices [D1..DM, R1..RM].
%   converged         - (logical) True when global convergence succeeded (suppresses local elbows).
%   graphics_dir      - (char/string) Root graphics output directory.
%   styles            - (struct) Theme/font styling specification from HERA.design.
%   lang              - (struct) Localized string table.
%   spec              - (struct) Plot customization fields: subfolder_name, global_fig_name,
%                       detailed_fig_name, global_title_fmt, detailed_title_fmt,
%                       detailed_subplot_title_fmt (optional; default '%s - %s'),
%                       global_file_tpl, detailed_file_tpl, log_fmt, detailed_log_fmt,
%                       handle_fixed_placeholder.
%
% Outputs:
%   h_fig_global   - Handle to the global convergence figure.
%   h_fig_detailed - Handle to the detailed 2 x M convergence figure.
%
% Author: Lukas von Erdmannsdorff

    subfolder = fullfile(graphics_dir, spec.subfolder_name);
    if ~exist(subfolder, 'dir')
        mkdir(subfolder);
    end

    % Determine whether Robust Convergence (trailing smoothing) is active;
    % this controls whether a second smoothed curve and legend are overlaid.
    use_robust = isfield(stage_cfg, 'smoothing_window') && ~isempty(stage_cfg.smoothing_window) ...
                 && isfield(stage_cfg, 'convergence_streak_needed') && ~isempty(stage_cfg.convergence_streak_needed);

    % Temporarily set Arial for cross-platform typography; onCleanup restores root defaults even on error.
    [orig_axes_font, orig_text_font] = set_arial_font_defaults();
    cleanup_defaults = onCleanup(@() restore_font_defaults(orig_axes_font, orig_text_font));

    %% Plot 1: Global Convergence Curve
    % Summarizes the entire process into a single aggregated stability curve.
    h_fig_global = figure('Name', spec.global_fig_name, 'Color', styles.colors.background, 'Visible', 'off');
    % Set deterministic, DPI-independent physical figure size for consistent PNG and PDF export.
    HERA.plot.set_figure_size(h_fig_global);

    tcl_global = tiledlayout(h_fig_global, 1, 1, 'Padding', 'compact');
    ax_global = nexttile(tcl_global);

    p1_global = plot(ax_global, B_vector, overall_stability * 100, '-o', 'LineWidth', 1.5, 'MarkerSize', 5, ...
        'Color', styles.colors.blue_marker, 'MarkerFaceColor', styles.colors.blue_marker);
    grid(ax_global, 'on');
    box(ax_global, 'on');
    hold(ax_global, 'on');
    set(ax_global, 'Color', styles.colors.background, 'GridColor', styles.colors.grid_color);

    fig_title_global = sprintf(spec.global_title_fmt, stage_cfg.n_trials);
    title(tcl_global, fig_title_global, 'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text);

    % 10% initial right buffer provides room for "Optimal B" text before mark_selected_b expands further if needed.
    xlim(ax_global, [min(B_vector), max(B_vector) * 1.1]);
    xlabel(ax_global, lang.plots.xlabels.bootstraps, 'FontSize', styles.font.label, 'Color', styles.colors.text);
    ylabel(ax_global, lang.plots.ylabels.stability, 'FontSize', styles.font.label, 'Color', styles.colors.text);
    set(ax_global, 'FontSize', styles.font.tick, 'XColor', styles.colors.text, 'YColor', styles.colors.text);

    if use_robust
        % Use the exact causal trailing window [w-1, 0] from check_convergence
        smoothed_curve = movmean(overall_stability, [stage_cfg.smoothing_window - 1, 0], 'omitnan');
        p2_global = plot(ax_global, B_vector, smoothed_curve * 100, '-', 'LineWidth', 1.5, 'Color', styles.colors.convergence);
        lgd_global = legend(ax_global, [p1_global, p2_global], ...
            {lang.plots.legend.unsmoothed, lang.plots.legend.smoothed}, ...
            'Location', 'best', 'FontSize', styles.font.small_text);
        set(lgd_global, 'Color', styles.colors.background, 'TextColor', styles.colors.text, 'EdgeColor', styles.colors.text);
        lgd_global.ItemTokenSize = [15, 18];
    end

    mark_selected_b(ax_global, B_vector, overall_stability, selected_B, styles, lang);
    hold(ax_global, 'off');

    [~, fName, fExt] = fileparts(spec.global_file_tpl);
    filename_global = fullfile(subfolder, [fName, '_', ts, fExt]);
    exportgraphics(h_fig_global, filename_global, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
    fprintf([spec.log_fmt '\n'], filename_global);

    %% Plot 2: Detailed Convergence Curves (Grid)
    % Shows individual unsmoothed stability curves per metric and effect size.
    h_fig_detailed = figure('Name', spec.detailed_fig_name, 'Color', styles.colors.background, 'Visible', 'off');

    num_metrics = numel(metric_names);
    % Expand width gently if long metric names appear in a multi-column subplot grid.
    % +16 accounts for the " - Cliff's Delta" / " - Rel Diff" title suffix; 105 is the default-width char budget.
    max_metric_len = max(cellfun(@strlength, metric_names));
    scale_w_grid = max(1.0, (num_metrics * (max_metric_len + 16)) / 105);
    HERA.plot.set_figure_size(h_fig_detailed, scale_w_grid, 1.0);

    tcl_detailed = tiledlayout(h_fig_detailed, 2, num_metrics, 'TileSpacing', 'compact', 'Padding', 'compact');
    fig_title_det = sprintf(spec.detailed_title_fmt, stage_cfg.n_trials);
    title(tcl_detailed, fig_title_det, 'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text);

    effect_type_names = {lang.plots.misc.effect_cliffs_delta, lang.plots.misc.effect_rel_diff};
    % Reuse the global smoothed-curve color for local elbow markers.
    color_local_elbow = styles.colors.convergence;
    subplot_title_fmt = '%s - %s';
    if isfield(spec, 'detailed_subplot_title_fmt') && ~isempty(spec.detailed_subplot_title_fmt)
        subplot_title_fmt = spec.detailed_subplot_title_fmt;
    end

    for es_type = 1:2
        for m_idx = 1:num_metrics
            ax = nexttile(tcl_detailed);
            % stability_matrix dims: [2, num_metrics, steps]
            cur_curve = squeeze(stability_matrix(es_type, m_idx, :));

            % Slicing safety: ensure curve length matches B_vector length
            % (can happen if B_vector was not sliced to final index outside).
            if numel(cur_curve) > numel(B_vector)
                cur_curve = cur_curve(1:numel(B_vector));
                B_local = B_vector;
            elseif numel(cur_curve) < numel(B_vector)
                % Handle gracefully by slicing B_vector locally.
                B_local = B_vector(1:numel(cur_curve));
            else
                B_local = B_vector;
            end

            subplot_title = sprintf(subplot_title_fmt, metric_names{m_idx}, effect_type_names{es_type});

            % In mixed threshold mode, fixed entries have all-NaN stability curves -> render clean notice.
            if spec.handle_fixed_placeholder && all(~isfinite(cur_curve))
                render_fixed_placeholder(ax, lang.plots.misc.fixed_no_bootstrap, styles);
                title(ax, subplot_title, 'FontSize', styles.font.label, 'Color', styles.colors.text, 'Interpreter', 'none');
                xlabel(ax, lang.plots.xlabels.bootstraps, 'FontSize', styles.font.label, 'Color', styles.colors.text);
                ylabel(ax, lang.plots.ylabels.stability, 'FontSize', styles.font.label, 'Color', styles.colors.text);
                continue;
            end

            p1 = plot(ax, B_local, cur_curve * 100, '-o', 'LineWidth', 1.5, 'MarkerSize', 5, ...
                'Color', styles.colors.blue_marker, 'MarkerFaceColor', styles.colors.blue_marker, ...
                'DisplayName', lang.plots.legend.unsmoothed);
            handles_leg = p1;
            names_leg = {lang.plots.legend.unsmoothed};

            grid(ax, 'on');
            box(ax, 'on');
            hold(ax, 'on');
            set(ax, 'Color', styles.colors.background, 'GridColor', styles.colors.grid_color);
            title(ax, subplot_title, 'FontSize', styles.font.label, 'Color', styles.colors.text, 'Interpreter', 'none');
            % 10% initial right buffer provides room for "Optimal B" text before mark_selected_b expands further if needed.
            xlim(ax, [min(B_local), max(B_local) * 1.1]);
            xlabel(ax, lang.plots.xlabels.bootstraps, 'FontSize', styles.font.label, 'Color', styles.colors.text);
            ylabel(ax, lang.plots.ylabels.stability, 'FontSize', styles.font.label, 'Color', styles.colors.text);
            set(ax, 'FontSize', styles.font.tick, 'XColor', styles.colors.text, 'YColor', styles.colors.text);

            % Visualize local elbow only when convergence failed and index is valid
            if ~converged && ~isempty(elbow_indices)
                % Linear index in elbow vector for this subplot: [D1 D2 ... DM R1 R2 ... RM]
                k_elbow = m_idx + (es_type - 1) * num_metrics;
                if k_elbow <= numel(elbow_indices)
                    local_idx = elbow_indices(k_elbow);
                    if isfinite(local_idx) && local_idx >= 1 && local_idx <= numel(B_local) && isfinite(cur_curve(local_idx))
                        x_local = B_local(local_idx);
                        y_local = cur_curve(local_idx) * 100;
                        % Plot as a filled circle with dashed style so the legend shows both marker and line.
                        p_elbow = plot(ax, x_local, y_local, ':o', ...
                            'MarkerFaceColor', color_local_elbow, ...
                            'MarkerEdgeColor', color_local_elbow, ...
                            'MarkerSize', 6, 'HandleVisibility', 'on', ... % Slightly larger (p1 is 5)
                            'LineWidth', 1.5, ... % Match line width for legend
                            'DisplayName', lang.plots.legend.local_elbow);
                        xline(ax, x_local, '--', 'Color', color_local_elbow, 'LineWidth', 1.0, 'HandleVisibility', 'off');
                        handles_leg = [p1, p_elbow];
                        names_leg = {lang.plots.legend.unsmoothed, lang.plots.legend.local_elbow};
                    end
                end
            end

            mark_selected_b(ax, B_local, cur_curve, selected_B, styles, lang);

            lgd = legend(ax, handles_leg, names_leg, 'Location', 'best');
            set(lgd, 'Color', styles.colors.background, 'TextColor', styles.colors.text, 'EdgeColor', styles.colors.text);
            lgd.FontSize = styles.font.small_text;
            lgd.ItemTokenSize = [15, 18];

            hold(ax, 'off');
        end
    end

    [~, fName, fExt] = fileparts(spec.detailed_file_tpl);
    filename_det = fullfile(subfolder, [fName, '_', ts, fExt]);
    drawnow;
    exportgraphics(h_fig_detailed, filename_det, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
    fprintf(spec.detailed_log_fmt, filename_det);
end

function mark_selected_b(ax, B_vec, curve, selected_B, styles, lang)
% MARK_SELECTED_B - Marks the selected optimal B value on a convergence axes with right-edge padding.
%
% Inputs:
%   ax         - (Axes) Target axes handle.
%   B_vec      - [1 x S] bootstrap sample count vector.
%   curve      - [1 x S] stability values corresponding to B_vec.
%   selected_B - (double) Selected B value to annotate.
%   styles     - (struct) Theme/font style struct.
%   lang       - (struct) Localized string table.
    idx_sel = find(B_vec == selected_B, 1);
    if isempty(idx_sel) || idx_sel > numel(curve) || ~isfinite(curve(idx_sel))
        return;
    end
    x_pos = selected_B;
    y_pos = curve(idx_sel) * 100;
    % Hide the 'x' marker from the legend since the adjacent text label identifies it directly.
    plot(ax, x_pos, y_pos, 'x', 'Color', styles.colors.red_marker, 'MarkerSize', 10, 'LineWidth', 2, 'HandleVisibility', 'off');
    cur_xlim = xlim(ax);
    % Extend the right edge when B sits past 85% of the axis span so the label never clips.
    if x_pos > (cur_xlim(1) + (cur_xlim(2) - cur_xlim(1)) * 0.85)
        xlim(ax, [cur_xlim(1), x_pos * 1.2]);
    end
    text(ax, x_pos, y_pos, sprintf(lang.plots.misc.optimal_b_text, selected_B), ...
        'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left', ...
        'FontSize', styles.font.small_text, 'Color', styles.colors.red_marker);
end
