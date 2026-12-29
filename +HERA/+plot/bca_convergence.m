function [h_fig_global, h_fig_detailed] = bca_convergence(B_vector, overall_stability, stability_matrix, selected_B, config, metric_names, graphics_dir, styles, lang, elbow_indices)
% BCA_CONVERGENCE - visualizes the stability analysis of the Bootstrap process.
%
% Syntax:
%   [h_fig_global, h_fig_detailed] = bca_convergence(B_vector, overall_stability, ...
%       stability_matrix, selected_B, config, metric_names, graphics_dir, styles, lang, elbow_indices)
%
% Description:
%   This function creates two figures to diagnose the convergence of the BCa bootstrapping:
%   1. Global Convergence Plot: Shows the aggregated stability metric across all effect sizes
%      and metrics. If 'Robust Convergence' is enabled, it overlays the smoothed curve.
%   2. Detailed Convergence Plot: A tiled layout showing the stability curve for each
%      individual metric and effect type (Delta vs RelDiff). If convergence failed and
%      the elbow method was used, it visualizes the local elbow points.
%
% Workflow:
%   1. Default optional elbow_indices and configure BCa-specific plot labels/paths.
%   2. Delegate rendering and export to private/plot_convergence_pair.
%
% Inputs:
%   B_vector          - Vector of the bootstrap step counts that were tested (X-axis).
%   overall_stability - The scalar stability metric (averaged) for each step in B_vector.
%   stability_matrix  - 3D Matrix of stability values [EffectTypes x Metrics x Steps].
%   selected_B        - The final chosen B value (optimal or elbow).
%   config            - Configuration struct (must contain .bootstrap_ci fields).
%   metric_names      - Cell array of strings with names of metrics.
%   graphics_dir      - Directory path where plots will be saved.
%   styles            - Struct defining colors, fonts, and other visual properties.
%   lang              - Struct containing localized strings for titles and labels.
%   elbow_indices     - (Optional) Vector of indices indicating local elbow points for detailed plots.
%
% Outputs:
%   h_fig_global      - Handle to the Global Convergence Figure.
%   h_fig_detailed    - Handle to the Detailed Tiled Layout Figure.
%
% Author: Lukas von Erdmannsdorff

    if nargin < 10
        elbow_indices = [];
    end

    spec = struct( ...
        'subfolder_name', 'CI_Histograms', ...
        'global_fig_name', lang.plots.titles.bca_convergence_global, ...
        'detailed_fig_name', lang.plots.titles.bca_convergence_long, ...
        'global_title_fmt', lang.plots.titles.bca_convergence_long_n_g, ...
        'detailed_title_fmt', lang.plots.titles.bca_convergence_long_n_d, ...
        'detailed_subplot_title_fmt', '%s - %s\n', ... % Preserve original BCa subplot title padding
        'global_file_tpl', lang.files.convergence_bca_global, ...
        'detailed_file_tpl', lang.files.convergence_bca, ...
        'log_fmt', lang.bca.convergence_plot_saved, ...
        'detailed_log_fmt', [lang.bca.convergence_plot_saved '\n\n'], ...
        'handle_fixed_placeholder', false);

    % BCa convergence callers pass elbow_indices = [] when converged, so converged = false is exact.
    [h_fig_global, h_fig_detailed] = plot_convergence_pair( ...
        B_vector, overall_stability, stability_matrix, selected_B, ...
        config.bootstrap_ci, config.timestamp, metric_names, elbow_indices, false, ...
        graphics_dir, styles, lang, spec);
end
