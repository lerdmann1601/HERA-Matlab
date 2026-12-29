function [h_fig_global, h_fig_detailed] = threshold_convergence(B_vector, stability_data, selected_B, config, styles, lang, graphics_dir)
% THRESHOLD_CONVERGENCE - Generates the Global and Detailed convergence plots for thresholds.
%
% Syntax:
%   [h_fig_global, h_fig_detailed] = threshold_convergence(B_vector, stability_data, selected_B, config, styles, lang, graphics_dir)
%
% Description:
%   This function creates two figures to visualize the convergence of bootstrap thresholds:
%   1. Global Convergence: Shows the overall stability (mean across all metrics) vs. B.
%      Includes smoothing if robust convergence was used.
%   2. Detailed Convergence: Shows stability curves for each metric individually.
%      Displays local "elbow" points if global convergence was not reached.
%   
%   Both plots are saved to the 'Threshold_Analysis' subdirectory within graphics_dir.
%
% Workflow:
%   1. Resolve optional elbow_indices and converged flags from stability_data.
%   2. Configure threshold-specific specs (including fixed-threshold placeholder handling) and delegate to plot_convergence_pair.
%
% Inputs:
%   B_vector       - Vector of tested bootstrap repetition counts (B).
%   stability_data - Struct containing stability analysis results:
%                    * .global_stability: Vector of overall stability values.
%                    * .detailed_stability: Matrix [2 x n_metrics x n_steps] of stability values.
%                    * .elbow_indices: (Optional) Indices of local elbows for detailed plot.
%                    * .converged: (Optional) Boolean, true if global convergence reached.
%   selected_B     - The final selected number of bootstrap samples.
%   config         - Configuration struct (specifically config.bootstrap_thresholds).
%   styles         - Struct with plot styling information (colors, fonts).
%   lang           - Language package loaded from a JSON file.
%   graphics_dir   - Directory where plots should be saved.
%
% Outputs:
%   h_fig_global   - Handle to the global convergence figure.
%   h_fig_detailed - Handle to the detailed convergence figure.
%
% Author: Lukas von Erdmannsdorff

    elbow_indices = [];
    if isfield(stability_data, 'elbow_indices')
        elbow_indices = stability_data.elbow_indices;
    end
    converged = false;
    if isfield(stability_data, 'converged') && ~isempty(stability_data.converged)
        converged = stability_data.converged;
    end

    % handle_fixed_placeholder is enabled so mixed fixed/bootstrapped threshold modes render a notice on all-NaN fixed tiles.
    spec = struct( ...
        'subfolder_name', 'Threshold_Analysis', ...
        'global_fig_name', lang.plots.titles.threshold_convergence_global, ...
        'detailed_fig_name', lang.plots.titles.threshold_convergence, ...
        'global_title_fmt', lang.plots.titles.threshold_convergence_long_n_g, ...
        'detailed_title_fmt', lang.plots.titles.threshold_convergence_long_n_d, ...
        'global_file_tpl', lang.files.convergence_thresholds_global, ...
        'detailed_file_tpl', lang.files.convergence_thresholds, ...
        'log_fmt', lang.thresholds.convergence_plot_saved, ...
        'detailed_log_fmt', [lang.thresholds.convergence_plot_saved '\n'], ...
        'handle_fixed_placeholder', true);

    [h_fig_global, h_fig_detailed] = plot_convergence_pair( ...
        B_vector, stability_data.global_stability, stability_data.detailed_stability, selected_B, ...
        config.bootstrap_thresholds, config.timestamp, config.metric_names, elbow_indices, converged, ...
        graphics_dir, styles, lang, spec);
end
