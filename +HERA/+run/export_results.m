function results = export_results(analysis_results, all_data, dataset_names, num_subjects, num_datasets, userInput, setupData, styles)
% EXPORT_RESULTS - Aggregate results and generate outputs.
%
% Syntax:
%   results = export_results(analysis_results, all_data, dataset_names, num_subjects, num_datasets, userInput, setupData, styles)
%
% Description:
%   This function handles Steps 11-12 of the ranking analysis:
%   11. Result Aggregation & Output (CSV, Plots, PDF)
%   12. JSON Export
%
% Workflow:
%   1. Compute descriptive metric summaries (mean/SD) and assemble the canonical results struct.
%   2. Build shared_info, emit console/CSV/plot outputs, and close off-screen figures if reports are off.
%   3. Serialize the machine-readable analysis summary to UTF-8 JSON (non-fatal on I/O error).
%
% Inputs:
%   analysis_results - Struct from execute_analysis containing calculation results.
%   all_data         - Raw metric data.
%   dataset_names    - Names of datasets.
%   num_subjects     - Number of subjects.
%   num_datasets     - Number of datasets.
%   userInput        - Original user input.
%   setupData        - Environment setup data.
%   styles           - Plot styles.
%
% Outputs:
%   results          - Final results structure.
%
% Author: Lukas von Erdmannsdorff

    import HERA.*

    % Unpack setupData
    lang = setupData.lang;
    config = setupData.config;
    output_dir = setupData.output_dir;
    graphics_dir = setupData.graphics_dir;
    if isfield(setupData, 'pdf_dir')
        pdf_dir = setupData.pdf_dir;
    else
        % Fallback if not set (e.g. create_reports false)
        pdf_dir = ''; 
    end
    csv_dir = setupData.csv_dir;
    base_name = setupData.base_name;
    % setupData.config should be used, but userInput.available_metrics might be needed.
    
    metric_names = config.metric_names; 
    num_metrics = numel(metric_names);

    %% 11. Result Aggregation and Output
    fprintf(['\n' lang.run_ranking.creating_output '\n']);
    
    % Calculate mean and standard deviation of the raw metrics for the final table (ignoring NaNs).
    mean_metrics = zeros(num_datasets, num_metrics);
    std_metrics = zeros(num_datasets, num_metrics);
    for i = 1:num_metrics
        mean_metrics(:, i) = mean(all_data{i}, 1, 'omitnan')';
        std_metrics(:, i) = std(all_data{i}, 0, 1, 'omitnan')';
    end
    
    % Aggregate all analysis results into a single 'results' struct.
    % We pull fields from analysis_results
    results = struct();
    results.dataset_names = dataset_names;
    results.thresholds = analysis_results.thresholds;
    results.final_rank = analysis_results.final_rank;
    if isfield(analysis_results, 'weak_rank') && ~isempty(analysis_results.weak_rank)
        results.weak_rank = analysis_results.weak_rank;
    else
        results.weak_rank = HERA.stats.compute_weak_rank( ...
            analysis_results.final_order, analysis_results.all_sig_matrices, config.ranking_mode, lang);
    end
    results.ci_lower_rank = analysis_results.ci_lower_rank;
    results.ci_upper_rank = analysis_results.ci_upper_rank;
    results.final_bootstrap_ranks = analysis_results.final_bootstrap_ranks;
    if isfield(analysis_results, 'final_bootstrap_weak_ranks')
        results.final_bootstrap_weak_ranks = analysis_results.final_bootstrap_weak_ranks;
    else
        results.final_bootstrap_weak_ranks = [];
    end
    results.all_sig_matrices = analysis_results.all_sig_matrices;
    results.all_alpha_matrices = analysis_results.all_alpha_matrices;
    results.all_p_value_matrices = analysis_results.all_p_value_matrices;
    results.d_vals_all = analysis_results.d_vals_all;
    results.rel_vals_all = analysis_results.rel_vals_all;
    results.ci_d_all = analysis_results.ci_d_all;
    results.ci_r_all = analysis_results.ci_r_all;
    results.z0_d_all = analysis_results.z0_d_all;
    results.a_d_all = analysis_results.a_d_all;
    results.z0_r_all = analysis_results.z0_r_all;
    results.a_r_all = analysis_results.a_r_all;
    results.swap_details = analysis_results.swap_details;
    results.intermediate_orders = analysis_results.intermediate_orders;
    results.final_order = analysis_results.final_order;
    results.borda_results = analysis_results.borda_results;
    results.power_results = analysis_results.power_results;
    results.all_permutation_ranks = analysis_results.all_permutation_ranks;
    results.selected_permutations = userInput.selected_permutations;
    results.stats = struct();
    results.stats.mean = mean_metrics;
    results.stats.std = std_metrics;

    % Add config information directly to results (strip heuristics and raw in-memory matrices)
    tmp_config = config;
    if isfield(tmp_config, 'custom_data')
        % Avoid duplicating large raw subject matrices inside results.config and data_*.json.
        tmp_config = rmfield(tmp_config, 'custom_data');
    end
    if isfield(tmp_config, 'config')
        tmp_config = rmfield(tmp_config, 'config');
    end
    if isfield(tmp_config, 'prepare')
        tmp_config = rmfield(tmp_config, 'prepare');
    end
    if isfield(tmp_config, 'multitask')
        tmp_config = rmfield(tmp_config, 'multitask');
    end
    if isfield(tmp_config, 'system')
        % Strip hardware/performance tuning heuristics (preserve rng_chunk_size for RNG reproducibility)
        tmp_config.system = HERA.start.Utils.strip_system_heuristics(tmp_config.system);
    end
    results.config = tmp_config;
    
    % Retrieve version once to avoid duplicate git calls
    hera_version = HERA.get_version();

    % Add comprehensive metadata directly to results for Python/MATLAB
    results.meta = struct();
    results.meta.n_subjects = num_subjects;
    results.meta.n_datasets = num_datasets;
    results.meta.version = hera_version; 
    results.meta.timestamp = base_name;
    results.meta.pair_indices = analysis_results.pair_idx_all;
    
    results.meta.metric_list = metric_names;
    
    results.meta.stability_analysis = struct();
    results.meta.stability_analysis.thresholds = analysis_results.stability_data_thr;
    results.meta.stability_analysis.ci = analysis_results.stability_data_ci;
    results.meta.stability_analysis.ranks = analysis_results.stability_data_rank;
    
    results.meta.bootstrap_B = struct();
    results.meta.bootstrap_B.thresholds = analysis_results.selected_B;
    results.meta.bootstrap_B.ci = analysis_results.selected_B_ci;
    results.meta.bootstrap_B.ranks = analysis_results.selected_B_rank;
    
    % Aggregate all shared information (paths, names, etc.) into a 'shared_info' struct.
    shared_info = struct();
    shared_info.output_dir = output_dir;
    shared_info.graphics_dir = graphics_dir;
    shared_info.pdf_dir = pdf_dir;
    shared_info.csv_dir = csv_dir;
    shared_info.log_basename = base_name;
    shared_info.dataset_names = dataset_names;
    
    % Handle 'available_metrics' for metadata export.
    % In File-Based Mode (via start_ranking), this contains all metrics found in the folder.
    % In Direct-Developer Mode, this field might be missing. Fallback to the metrics actually analyzed.
    if isfield(userInput, 'available_metrics') && ~isempty(userInput.available_metrics)
        shared_info.available_metrics = userInput.available_metrics;
    else
        shared_info.available_metrics = metric_names;
    end
    
    shared_info.metric_names = metric_names;
    shared_info.num_datasets = num_datasets;
    shared_info.num_subjects = num_subjects;
    shared_info.num_probanden = num_subjects; % Backward-compatible alias for external callers
    shared_info.pair_idx_all = analysis_results.pair_idx_all;
    shared_info.all_data = all_data;
    shared_info.mean_metrics = mean_metrics;
    shared_info.std_metrics = std_metrics;
    shared_info.z0_d_all = analysis_results.z0_d_all;
    shared_info.a_d_all = analysis_results.a_d_all;
    shared_info.z0_r_all = analysis_results.z0_r_all;
    shared_info.a_r_all = analysis_results.a_r_all;
    shared_info.alphas = config.alphas;
    
    shared_info.selected_B_thresholds = analysis_results.selected_B;
    shared_info.selected_B_ci = analysis_results.selected_B_ci;
    shared_info.selected_B_rank = analysis_results.selected_B_rank;
    
    % Unpack handles
    handles = analysis_results.handles;
    shared_info.h_fig_thr_global = handles.h_fig_thr_global;
    shared_info.h_fig_thr_detailed = handles.h_fig_thr_detailed;
    shared_info.h_fig_bca_global = handles.h_fig_bca_global;
    shared_info.h_fig_bca_detailed = handles.h_fig_bca_detailed;
    shared_info.h_fig_rank_conv = handles.h_figs_rank;
    shared_info.h_fig_hist_thr = handles.h_fig_hist_thr;
    shared_info.h_fig_hist_raw = handles.h_fig_hist_raw;
    shared_info.h_fig_hist_z0 = handles.h_fig_hist_z0;
    shared_info.h_fig_hist_a = handles.h_fig_hist_a;
    shared_info.h_fig_hist_widths = handles.h_fig_hist_widths;
    shared_info.h_fig_hist_rank = handles.h_fig_hist_rank;
    
    shared_info.plot_theme = userInput.plot_theme;
    shared_info.lang = lang; 
    shared_info.config = config; 
    
    % Call functions to generate all final outputs.
    generate_output(results, analysis_results.thresholds, config, shared_info);
    
    % Generate comprehensive graphical reports only if requested.
    if userInput.create_reports
        generate_plots(results, analysis_results.thresholds, shared_info, styles);
    else
        % If reports are disabled, generate_plots is not called (which closes figures).
        % Close them manually here to prevent RAM leaks in batch mode.
        all_handles = [handles.h_fig_thr_global, handles.h_fig_thr_detailed, ...
                       handles.h_fig_bca_global, handles.h_fig_bca_detailed, ...
                       handles.h_fig_hist_thr, handles.h_fig_hist_raw, ...
                       handles.h_fig_hist_z0, handles.h_fig_hist_a, ...
                       handles.h_fig_hist_widths, handles.h_figs_rank, ...
                       handles.h_fig_hist_rank];
                   
        % Filter specifically for valid graphics objects to avoid errors with empty/structs
        valid_handles = all_handles(isgraphics(all_handles));
        close(valid_handles);
    end
    
    %% 12. JSON Export for Machine Readability and AI Training
    fprintf(['\n' lang.run_ranking.json_saving '\n']);
    try
        % Bundle all relevant data structures into a single export struct.
    
        % dataset_names: Contains index of dataset names
        json_export_data.dataset_names = shared_info.dataset_names;
        
        % config, meta, and stats reuse the canonical structs already assembled on 'results'
        json_export_data.config = results.config;
        json_export_data.meta = results.meta;
        json_export_data.stats = results.stats;
    
        % thresholds
        json_export_data.thresholds = analysis_results.thresholds;
        
        % stats_calcs
        stats_calcs_export = struct();
        stats_calcs_export.d_vals_all = results.d_vals_all;
        stats_calcs_export.rel_vals_all = results.rel_vals_all;
        stats_calcs_export.ci_d_all = results.ci_d_all;
        stats_calcs_export.ci_r_all = results.ci_r_all;
        stats_calcs_export.z0_d_all = shared_info.z0_d_all;
        stats_calcs_export.a_d_all = shared_info.a_d_all;
        stats_calcs_export.z0_r_all = shared_info.z0_r_all;
        stats_calcs_export.a_r_all = shared_info.a_r_all;
        stats_calcs_export.all_sig_matrices = results.all_sig_matrices;
        stats_calcs_export.all_alpha_matrices = results.all_alpha_matrices;
        stats_calcs_export.all_p_value_matrices = results.all_p_value_matrices;
        json_export_data.stats_calcs = stats_calcs_export;
    
        % results export
        results_export = struct();
        results_export.final_rank = results.final_rank;
        results_export.weak_rank = results.weak_rank;
        results_export.ci_lower_rank = results.ci_lower_rank;
        results_export.ci_upper_rank = results.ci_upper_rank;
        results_export.final_order = results.final_order;
        results_export.intermediate_orders = results.intermediate_orders;
        results_export.swap_details = results.swap_details;
        results_export.final_bootstrap_ranks = results.final_bootstrap_ranks;
        results_export.final_bootstrap_weak_ranks = results.final_bootstrap_weak_ranks;
        results_export.borda_results = results.borda_results;
        results_export.power_results = results.power_results;
        results_export.all_permutation_ranks = results.all_permutation_ranks;
        results_export.selected_permutations = results.selected_permutations;
        json_export_data.results = results_export;
        
        % Generate JSON filename.
        [~, fName, fExt] = fileparts(lang.files.json_analysis_data);
        % Strip optional leading '%s_' placeholder shared with localized templates so timestamp is a trailing suffix.
        fName = strrep(fName, '%s_', '');
        json_filename = fullfile(csv_dir, [fName, '_', char(setupData.timestamp), fExt]);
        
        % Encode the main struct into a readable JSON string.
        json_text = jsonencode(json_export_data, 'PrettyPrint', true);
        
        % Write the UTF-8 JSON string to the file.
        writelines(string(json_text), json_filename);
        
        fprintf([lang.run_ranking.json_save_success '\n'], json_filename);
    
    catch ME
        % Catch and display any errors during the JSON export.
        % Non-fatal so a serialization/disk issue never discards computed results after CSV/PDF succeeded.
        fprintf([lang.errors.json_save_error_details '\n'], ME.message);
    end
end
