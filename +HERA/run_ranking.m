function results = run_ranking(userInput)
% RUN_RANKING - Main controller for the entire ranking analysis.
%
% Syntax:
%   HERA.run_ranking(userInput)           Run analysis, save files only
%   results = HERA.run_ranking(userInput) Run analysis, return results struct
%
% Description:
%   This function controls the algorithm (HERA) for evaluating and comparing data across quality metrics.
%   It is called by the 'start_ranking.m' and receives all necessary parameters in the 'userInput' structure.
%   It loads all external data, performs a complete statistical analysis, and saves all results in a dedicated output folder.
%   The entire process is designed to produce reproducible results.
%
%   It can be used in two usage scenarios:
%   1. Standalone/Batch: Called by 'HERA.start_ranking' or manually with file paths. 
%      Loads data from disk and saves reports.
%   2. Integration/Developer: Called directly with data matrices in memory. 
%      Returns a structured results object for further processing in MATLAB.
%
% Workflow:
%   1.  Configuration Setup: 
%       Loads defaults, validates metric names, and adjusts system settings.
%   2.  Environment Initialization: 
%       Creates output directories, sets up the log file, and saves the configuration.
%   3.  Reproducibility Setup: 
%       Configures the random number generator.
%   4.  Parallel Processing: 
%       Initializes the parallel pool for computation.
%   5.  Data Loading: 
%       Imports and validates metric data (1, 2, or 3 metrics) from specified files.
%   6.  Statistical Analysis: 
%       Calculates effect sizes, determines statistical thresholds, and computes BCa confidence intervals for all loaded metrics.
%   7.  Ranking Calculation:
%       Computes the final ranking based on the primary metric hierarchy and the selected ranking_mode (e.g., M1, M1_M2, M1_M3A, or M1_M2_M3). 
%       A sensitivity analysis is performed by repeating the ranking for all selected metric permutations.
%   8.  Consensus Ranking: 
%       If sensitivity analysis is active, a Borda count is used to determine a consensus rank.
%   9.  Stability Analysis: 
%       Assesses the rank stability of the primary hierarchy using a cluster bootstrap (which respects the selected ranking_mode).
%   10. Power Analysis: 
%       If enabled, conducts a post-hoc power analysis.
%   11. Result Aggregation & Output: 
%       Bundles all data and calls functions to generate logs, CSV tables, graphics, and PDF reports, all dynamically adapting to the number of metrics.
%   12. JSON Export: 
%       Saves all configurations, statistical calculations, and final results into a JSON file for machine readability and meta-analysis.
%   13. Finalization: 
%       Stops the log (Parallel pool remains active for subsequent runs).
%
% Inputs:
%   userInput - (struct) Configuration structure. Must contain ONE of the following data sources
%               (Note: Higher metric values indicate better performance; invert error/latency metrics prior to input):
%
%       A) File-Based Mode (Standard):
%          .folderPath   - (char) Path to folder containing CSV/XLSX files.
%          .fileType     - (char) File extension (e.g., '.csv').
%          .metric_names - (cell) Names of metrics to analyze (must match filenames).
%
%       B) Direct Injection Mode (Developer):
%          .custom_data   - (cell) {1 x M} or {M x 1} Cell array of [N_Subjects x N_Datasets] matrices.
%          .metric_names  - (cell) Names of metrics (must match number of matrices).
%          .dataset_names - (cell, optional) Names of the columns/datasets.
%
%       Common Settings (Optional overrides):
%          .ranking_mode  - (char) 'M1', 'M1_M2', 'M1_M3A', 'M1_M3B', 'M1_M2_M3', 'M1_M3B_M3B', or 'M1_POOLED' (Default: M1_M2_M3).
%          .output_dir    - (char) Path to save results (Default: current dir).
%          .num_workers   - (int/char) Number of parallel workers or 'auto'.
%          .ci_level      - (double) Confidence level for Intervals (Default: 0.95).
%          .alphas        - (double array) Significance levels per metric (Default: 0.05).
%          .reproducible  - (logical) Enable fixed RNG seeding (Default: true).
%          .seed          - (int) Base RNG seed (Default: 123).
%          .create_reports- (logical) Generate PDF reports and plots (Default: true).
%          .create_csvs   - (logical) Write BCa/Bootstrap CSV tables (Default: ~quiet_mode).
%          .quiet_mode    - (logical) Suppress verbose console output and pauses (Default: false).
%          .manual_B_thr     - (int) Manual bootstrap count for thresholds ([] = auto).
%          .manual_B_ci      - (int) Manual bootstrap count for CIs ([] = auto).
%          .manual_B_rank    - (int) Manual bootstrap count for ranking ([] = auto).
%          .fixed_d_thresh   - (double/cell) Fixed Cliff's Delta threshold(s) in [0, 1] ([]/NaN = dynamic bootstrap).
%          .fixed_rel_thresh - (double/cell) Fixed Relative Difference threshold(s) >= 0 ([]/NaN = dynamic bootstrap).
%          .fixed_rel_sem_cap- (logical) Enforce SEM lower bound on fixed relative thresholds (Default: false).
%          .system           - (struct) Optional internal performance tuning heuristics.
%
% Outputs:
%   results - (Optional) Struct containing detailed analysis results:
%       .dataset_names              - {1 x N} Cell array of dataset names.
%       .final_rank                 - [N x 1] Final rank for each dataset (1 = best).
%       .weak_rank                  - [N x 1] Symmetric weak-order mid-rank for each dataset (1..N).
%       .final_order                - [1 x N] Indices of datasets in ranked order.
%       .final_bootstrap_ranks      - [N x B] Bootstrapped rank distribution for stability analysis.
%       .final_bootstrap_weak_ranks - [N x B] Bootstrapped weak-order mid-rank distribution.
%       .ci_lower_rank         - [N x 1] Lower bound of Rank CI.
%       .ci_upper_rank         - [N x 1] Upper bound of Rank CI.
%       .thresholds            - Struct of effect size thresholds (.d_thresh, .rel_thresh, .rel_thresh_b, .min_rel_thresh).
%
%       .all_sig_matrices      - {1 x M} Cell array of logical matrices (significant wins).
%       .all_p_value_matrices  - {1 x M} Cell array of raw p-values (Wilcoxon).
%       .all_alpha_matrices    - {1 x M} Cell array of Holm-Bonferroni corrected alphas.
%
%       .d_vals_all            - [Pairs x M] Effect sizes (Cliff's Delta).
%       .rel_vals_all          - [Pairs x M] Relative differences.
%       .ci_d_all              - [Pairs x 2 x M] BCa Confidence Intervals for Delta.
%       .ci_r_all              - [Pairs x 2 x M] BCa Confidence Intervals for RelDiff.
%       .z0_d_all              - [Pairs x M] BCa bias-correction factors (z0) for Delta.
%       .a_d_all               - [Pairs x M] BCa acceleration factors (a) for Delta.
%       .z0_r_all              - [Pairs x M] BCa bias-correction factors (z0) for RelDiff.
%       .a_r_all               - [Pairs x M] BCa acceleration factors (a) for RelDiff.
%
%       .swap_details          - Struct containing logs of logic-based rank swaps.
%       .intermediate_orders   - Struct containing rankings after each stage (M1, M2, M3).
%
%       .borda_results         - (If sensitivity active) Struct with consensus ranking scores.
%       .power_results         - (If power active) Struct with post-hoc power estimates.
%       .all_permutation_ranks - [N x Perms] Ranks for all sensitivity permutations.
%       .selected_permutations - [Perms x Metrics] Indices of metric permutations.
%
%       .stats                 - Struct containing descriptive statistics (.mean, .std).
%       .config                - Struct containing the resolved run configuration (system heuristics stripped).
%       .meta                  - Struct containing run metadata (.timestamp, .version, .n_datasets,
%                                .n_subjects, .pair_indices, .metric_list, .stability_analysis, .bootstrap_B).
%
%   Additionally, the function generates the following files in 'userInput.output_dir':
%       - Log file (.txt) with console output.
%       - CSV files with detailed results tables.
%       - JSON file with machine-readable export.
%       - (Optional) PDF Report and high-res figures.
%
% Author: Lukas von Erdmannsdorff

    %% 1-4. Initialization and Setup
    % Call submodule for Steps 1-4
    % Note: setup_environment calls HERA.run.setup_environment if we didn't import HERA.run.
    % We will assume HERA.run package is accessible via HERA.run.* or import.
    % Since run is a package under HERA, we can use HERA.run.<func>.
    import HERA.*
    
    existing_figs = findall(groot, 'Type', 'figure');
    
    t_run = tic; % Handle-scoped timer so caller's active tic timer is never clobbered.
    [userInput, setupData] = HERA.run.setup_environment(userInput);
    
    % Ensure resources (diary, global RandStream, and any leaked invisible figures) are cleaned up automatically on exit.
    % setup_environment enables the diary and may replace the global RandStream. We must ensure both are restored.
    cleanupObj = onCleanup(@() cleanup_run_resources(setupData.orig_stream, existing_figs));

    try
        %% 5. Load and Validate Data
        % Call the data loading function to import and validate the metric data.
        % This function is dynamic and handles 1, 2, or 3 metrics.
        [is_data_valid, all_data, dataset_names, num_subjects, num_datasets, pair_idx_all] = load_data(userInput, setupData.lang);
        
        % Abort if data validation fails (preserve any pre-existing parallel pool).
        if ~is_data_valid
            error('HERA:RunRanking:InvalidData', '%s', setupData.lang.errors.invalid_data_abort);
        end
        
        %% 5b. Define Styles based on User Input
        % Load the color and style settings for all plots based on the selected theme.
        styles = design(userInput.plot_theme, num_datasets, userInput.run_power_analysis);

        %% 6-10. Statistical Analysis and Ranking
        % Call submodule for Steps 6-10
        analysis_results = HERA.run.execute_analysis(all_data, num_subjects, dataset_names, pair_idx_all, userInput, setupData, styles);

        %% 11-12. Results and Export
        % Call submodule for Steps 11-12
        results = HERA.run.export_results(analysis_results, all_data, dataset_names, num_subjects, num_datasets, userInput, setupData, styles);

        %% 13. Finalize
        % Stop the timer and display the total execution time.
        fprintf(['\n' setupData.lang.run_ranking.ranking_finished '\n'], setupData.output_dir);
        total_duration_seconds = toc(t_run);
        minutes = floor(total_duration_seconds / 60);
        seconds = rem(total_duration_seconds, 60);
        fprintf(['\n' setupData.lang.run_ranking.total_execution_time '\n'], minutes, seconds);

        if isfield(setupData.lang, 'run_ranking') && isfield(setupData.lang.run_ranking, 'cite_request')
            if iscell(setupData.lang.run_ranking.cite_request)
                fprintf('%s\n', setupData.lang.run_ranking.cite_request{:});
            else
                fprintf('%s\n', setupData.lang.run_ranking.cite_request);
            end
        end
    catch ME
        % Persist full error details into Ranking_<ts>.txt before cleanupObj closes diary.
        if isfield(setupData, 'log_path') && ~isempty(setupData.log_path)
            log_path_char = char(setupData.log_path);
            if ~strcmpi(get(0, 'Diary'), 'on') || ~strcmp(get(0, 'DiaryFile'), log_path_char)
                try
                    diary(log_path_char);
                catch
                end
            end
            fprintf(['\n' setupData.lang.errors.analysis_aborted '\n']);
            if ~isempty(ME.identifier)
                fprintf('%s [%s]: %s\n', setupData.lang.errors.error_message, ME.identifier, ME.message);
            else
                fprintf('%s: %s\n', setupData.lang.errors.error_message, ME.message);
            end
            fprintf('%s\n', getReport(ME, 'extended', 'hyperlinks', 'off'));
        end
        rethrow(ME);
    end
end

function cleanup_run_resources(orig_stream, existing_figs)
% CLEANUP_RUN_RESOURCES - RAII cleanup restoring diary, global RandStream, and closing leaked off-screen figures.
%
% Inputs:
%   orig_stream   - (RandStream or []) Original global RNG stream captured prior to the run.
%   existing_figs - Array of figure handles open before run_ranking started (preserved on exit).
    diary('off');
    if ~isempty(orig_stream)
        try
            RandStream.setGlobalStream(orig_stream);
        catch
        end
    end
    % Close any invisible figures created during this run that remained open on early abort
    % Restricting to Visible='off' ensures user-opened interactive figures are never closed.
    try
        current_figs = findall(groot, 'Type', 'figure');
        new_figs = setdiff(current_figs, existing_figs);
        for f_idx = 1:numel(new_figs)
            f = new_figs(f_idx);
            if isgraphics(f) && strcmpi(get(f, 'Visible'), 'off')
                close(f);
            end
        end
    catch
    end
end