function [final_bootstrap_ranks, selected_B_final, stability_data_rank, h_figs_rank, h_fig_hist_rank, ci_lower_rank, ci_upper_rank, final_bootstrap_weak_ranks] = bootstrap_ranking(all_data, ...
    thresholds, config, dataset_names, final_rank, pair_idx_all, num_subjects, graphics_dir, csv_dir, manual_B, s, styles, lang, ~)
% BOOTSTRAP_RANKING - Performs a cluster bootstrap analysis to determine rank confidence intervals.
%
% Syntax:
%   [final_bootstrap_ranks, selected_B_final, stability_data_rank, h_figs_rank, h_fig_hist_rank, ci_lower_rank, ci_upper_rank, final_bootstrap_weak_ranks] = bootstrap_ranking(all_data, ...
%    thresholds, config, dataset_names, final_rank, pair_idx_all, num_subjects, graphics_dir, csv_dir, manual_B, s, styles, lang, base_name)
%
% Description:
%   This function evaluates the stability of the dataset ranking using a cluster bootstrap approach.
%   Subjects (as clusters) are drawn with replacement, and for each sample, the complete ranking process (including effect size calculation) is repeated.
%   This process generates a distribution of possible ranks for each dataset, which is then used to assess the robustness of the primary ranking result.
%   This function dynamically handles 1, 2, or 3 metrics and respects the 'ranking_mode' from the 'config' struct when calling 'calculate_ranking'.
%
% Workflow:
%   1.  Dynamic search for the optimal number of bootstrap samples (B):
%       Analyzes stability over multiple trials using parallelized (`parfor`) execution with
%       memory-aware batch sizing. Stability is quantified using the maximum Interquartile Range (IQR).
%   2.  Selection of the final B-value ('selected_B_final'):
%       The optimal B is determined either when stability converges (i.e., the relative improvement falls below a tolerance) -
%       or, if convergence is not reached, through an "elbow analysis" of the stability curve.
%   3.  Visualization (Convergence):
%       Generates and saves the convergence plot showing the stability analysis using 'HERA.plot.rank_convergence'.
%   4.  Final bootstrap analysis:
%       Using the optimal B-value, the function runs a final, comprehensive bootstrap analysis to generate the definitive rank distribution for each dataset.
%       This step is parallelized and uses 'config.system.target_memory' for memory-aware batching.
%   5.  Result Output (Console):
%       Calculates the frequency of each rank for each dataset and prints a formatted table to the console.
%   6.  Result Output (csv):
%       Saves the detailed rank distribution (counts and percentages) for each dataset to a CSV file.
%   7.  Visualization (Distribution):
%       Generates and saves histograms displaying the final rank distribution for each dataset using 'HERA.plot.rank_histograms'.
%   8.  CI Calculation:
%       Computes the user-defined confidence intervals (e.g., 95%) for the final ranks based on the bootstrap distribution.
%
% Generated outputs can be disabled via `config.create_reports`, `config.create_csvs` and `config.quiet_mode`.
%
% Inputs:
%   all_data        - Cell array containing the original data matrices for each metric (1, 2, or 3 cells).
%   thresholds      - Struct with the pre-calculated effect size thresholds (thresholds.d_thresh, thresholds.rel_thresh).
%   config          - Global configuration struct. Uses:
%                       .bootstrap_ranks (settings)
%                       .ranking_mode (logic)
%                       .ci_level (confidence interval width)
%                       .system (optional performance limits & RAM settings)
%   dataset_names   - Cell array of strings with the names of the datasets (required for the 'calculate_ranking' function).
%   final_rank      - Vector of the primary ranking (used for sorting the console output).
%   pair_idx_all    - Matrix of indices for all pairwise comparisons between datasets.
%   num_subjects    - Scalar, the total number of subjects (clusters) in the study.
%   graphics_dir    - Path to the directory where generated plots will be saved.
%   csv_dir         - Path to the directory where CSV outputs will be saved.
%   manual_B        - (Optional) A manually specified number of bootstrap repetitions (B). If provided, the dynamic search is skipped.
%   s               - The random number generator stream to ensure reproducibility.
%   styles          - Struct containing settings for graphical design (colors, fonts, etc.).
%   lang            - Language pack struct loaded from a JSON file for all text outputs.
%   ~               - (Unused, kept for backward compatibility; previously base_name).
%
% Outputs:
%   final_bootstrap_ranks - A matrix of size [num_datasets, selected_B_final] containing the rank distribution from the final analysis.
%                           Each column represents a full ranking result from one bootstrap iteration.
%   selected_B_final      - The optimally determined number of bootstrap samples used for the final analysis.
%   stability_data_rank   - Struct with convergence curve data for JSON export.
%   h_figs_rank           - A vector of figure handles for the convergence graphic.
%   h_fig_hist_rank       - The handle of the histogram graphic showing the final rank distributions.
%   ci_lower_rank              - [num_datasets x 1] Lower bound of the 95% Confidence Interval for the rank.
%   ci_upper_rank              - [num_datasets x 1] Upper bound of the 95% Confidence Interval for the rank.
%   final_bootstrap_weak_ranks - (Optional, 8th output) [num_datasets x selected_B_final] matrix of
%                                symmetric weak-order mid-ranks per bootstrap draw via HERA.stats.compute_weak_rank.
%
% Author: Lukas von Erdmannsdorff

arguments
    all_data (1,:) cell
    thresholds (1,1) struct
    config (1,1) struct
    dataset_names (1,:) cell
    final_rank
    pair_idx_all
    num_subjects (1,1) double
    graphics_dir (1,1) string
    csv_dir (1,1) string
    manual_B
    s
    styles (1,1) struct
    lang (1,1) struct
    ~
end

% Extract system limits safely (pass [] if missing/default)
delta_mat_limit = [];
if isfield(config, 'system') && isfield(config.system, 'delta_mat_limit')
    delta_mat_limit = config.system.delta_mat_limit;
end
% Effective threshold for memory estimation (matches HERA.stats.cliffs_delta default of 30000)
if ~isempty(delta_mat_limit) && isnumeric(delta_mat_limit) && isscalar(delta_mat_limit)
    eff_delta_mat_limit = double(delta_mat_limit);
else
    eff_delta_mat_limit = 30000;
end

% Extract quiet_mode and write_csv flags safely with defaults for backward compatibility.
quiet_mode = isfield(config, 'quiet_mode') && config.quiet_mode;
write_csv = isfield(config, 'create_csvs') && config.create_csvs;
if ~isfield(config, 'create_csvs'), write_csv = ~quiet_mode; end

%% 1. Initialization and Convergence Check for Optimal B
% Iteratively tests increasing B-values until the rank CI widths stabilize.
%
% Workflow:
%   a) Outer loop: Iterates over B-values (B_start:B_step:B_end).
%   b) Parallel stability check: For each B, runs n_trials parallel bootstrap analyses.
%   c) Convergence detection: Uses HERA.stats.check_convergence to detect plateau.
%   d) Fallback: If no convergence, uses HERA.stats.find_elbow_point.
%
% RNG Strategy:
%   - Each trial gets a unique substream: t_b (1..n_trials)
%   - This ensures reproducibility while utilizing all available CPU cores.
%
% Initialization of local variables from input parameters.
if isfield(config, 'timestamp') && ~isempty(config.timestamp)
    ts = config.timestamp;
else
    ts = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
end
% Suppress repeated CycleM2/CycleM3 warnings inside bootstrap loops while preserving caller config.
boot_config = config;
boot_config.quiet_mode = true;
num_datasets_b = size(all_data{1}, 2);
n_subj_b = num_subjects;
num_metrics = numel(all_data); % Get dynamic number of metrics

% Check NaN status once upfront (reused across both stability and final bootstrap phases)
has_nans_all = false;
for mid = 1:num_metrics
    if any(isnan(all_data{mid}), 'all')
        has_nans_all = true;
        break;
    end
end

% Determine user-configured confidence interval bounds (default: 0.95 -> [0.025, 0.975]).
if isfield(config, 'ci_level') && ~isempty(config.ci_level)
    target_ci = config.ci_level;
    if ~isnumeric(target_ci) || ~isscalar(target_ci) || ~isreal(target_ci) || ~isfinite(target_ci) || target_ci <= 0 || target_ci >= 1
        error('HERA:BootstrapRanking:InvalidCILevel', '%s', lang.errors.invalid_ci_level);
    end
    target_ci = double(target_ci);
else
    target_ci = 0.95;
end
alpha = 1 - target_ci;
ci_lower_bound = alpha / 2;
ci_upper_bound = 1 - (alpha / 2);

% Initialize output arrays for figure handles to prevent errors if no plots are generated.
h_figs_rank = gobjects(0);
h_fig_hist_rank = gobjects(0);

% Safely load bootstrap_ranks config when available (optional in manual_B mode).
if isfield(config, 'bootstrap_ranks') && isstruct(config.bootstrap_ranks)
    cfg_rank = config.bootstrap_ranks;
else
    cfg_rank = struct();
end

if ~isempty(manual_B)
    % Validate manual B fail-fast (prevents max(1, NaN) -> 1 silent fallback or Inf crashes).
    if ~isnumeric(manual_B) || ~isscalar(manual_B) || ~isreal(manual_B) || ~isfinite(manual_B) || ...
            manual_B < 1 || manual_B ~= floor(manual_B)
        error('HERA:BootstrapRanking:InvalidManualB', '%s', lang.errors.invalid_manual_b);
    end
    selected_B_final = double(manual_B);
    stability_data_rank = []; % No stability analysis performed
    if ~quiet_mode
        fprintf(['\n' lang.ranking.manual_b_info '\n'], selected_B_final);
    end
    % Skip directly to the final calculation in Section 3.
else
    % If no manual B is given, perform the dynamic search for the optimal B.

    % Inform the user about the start of the search and the criteria being used.
    if ~quiet_mode
        fprintf(['\n' lang.ranking.searching_optimal_b '\n']);
    end

    % Initialize vectors for the stability analysis (fail fast on non-positive, descending, or invalid grid/trials).
    b_s = NaN; b_st = NaN; b_e = NaN;
    if isnumeric(cfg_rank.B_start) && isscalar(cfg_rank.B_start) && isreal(cfg_rank.B_start), b_s = double(cfg_rank.B_start); end
    if isnumeric(cfg_rank.B_step) && isscalar(cfg_rank.B_step) && isreal(cfg_rank.B_step), b_st = double(cfg_rank.B_step); end
    if isnumeric(cfg_rank.B_end) && isscalar(cfg_rank.B_end) && isreal(cfg_rank.B_end), b_e = double(cfg_rank.B_end); end
    if ~isfinite(b_s) || b_s < 1 || b_s ~= floor(b_s) || ...
            ~isfinite(b_st) || b_st <= 0 || b_st ~= floor(b_st) || ...
            ~isfinite(b_e) || b_e < b_s || b_e ~= floor(b_e)
        error('HERA:BootstrapRanking:InvalidBootstrapGrid', lang.errors.invalid_bootstrap_grid, b_s, b_st, b_e);
    end
    if ~isnumeric(cfg_rank.n_trials) || ~isscalar(cfg_rank.n_trials) || ~isreal(cfg_rank.n_trials) || ...
            ~isfinite(cfg_rank.n_trials) || cfg_rank.n_trials < 1 || cfg_rank.n_trials ~= floor(cfg_rank.n_trials)
        error('HERA:BootstrapRanking:InvalidBootstrapTrials', '%s', lang.errors.invalid_bootstrap_trials);
    end
    B_vector_b = b_s:b_st:b_e;
    stability_vector_b = NaN(1, numel(B_vector_b));
    final_b_idx = 0;
    converged = false;
    elbow_idx_rank = [];

    % --- Parallel Worker Limit ---
    % Allows external control of worker count for nested parallelism scenarios.
    % When config.num_workers is set, limits the parfor to that many workers.
    parfor_limit = HERA.run.get_parfor_limit(config);
    n_trials_int = double(int32(round(cfg_rank.n_trials)));

    % Guarded parallel.pool.Constant for large datasets (> 5 MB) across multiple B iterations:
    % Only created on the client with an active multi-worker pool (never inside parfeval workers or serial runs).
    use_const_all_data = false;
    all_data_const = [];
    try
        if parfor_limit > 1 && numel(B_vector_b) > 1 && isempty(getCurrentTask()) && ~isempty(gcp('nocreate'))
            ad_info = whos('all_data');
            if ad_info.bytes > 5 * 1024^2
                all_data_const = parallel.pool.Constant(all_data);
                use_const_all_data = true;
            end
        end
    catch
        use_const_all_data = false;
        all_data_const = [];
    end

    % Resolve Robust vs. Simple convergence logging once before the B-sweep (matches check_convergence).
    [use_robust_rank, ~, streak_req_rank] = HERA.start.Utils.resolve_robust_convergence(cfg_rank);

    % Loop over the different B-values to check for stability.
    for b_idx = 1:numel(B_vector_b)
        Br_b = B_vector_b(b_idx);
        if ~quiet_mode
            fprintf([' -> ' lang.ranking.checking_stability '\n'], Br_b, cfg_rank.n_trials);
        end
        ci_widths_b = zeros(round(cfg_rank.n_trials), num_datasets_b);

        % --- Pre-Calculation of Safety Batching Parameters ---
        % Workflow (Memory Safety):
        %   a) Memory-aware batch sizing: Splits B into chunks if RAM is tight.
        %   b) Vectorized Bootstrap: Each batch computed efficiently.
        %   c) Aggregation: Prevents OOM errors for large N.
        %
        % RNG Strategy:
        %   - Preserves bit-perfect sequences via column-wise randi generation.

        % Estimate memory per iteration (ranking involves 3D arrays [Pairs x Metrics x B]
        % plus temporary 3D logical matrices in cliffs_delta when n^2 < delta_mat_limit)
        bytes_per_double = 8;
        bytes_per_int = 4;
        if n_subj_b * n_subj_b < eff_delta_mat_limit
            % Reserve 2 * n^2 bytes for the two 1-byte logical (n x n x B) comparison masks in cliffs_delta.
            delta_3d_bytes = 2 * n_subj_b * n_subj_b;
        else
            delta_3d_bytes = 0;
        end
        mem_per_iter_bytes = (n_subj_b * bytes_per_int) + ...              % Bootstrap indices
            (n_subj_b * 2 * bytes_per_double) + ...                        % Temp boot_indices_block data
            delta_3d_bytes + ...                                           % 3D cliffs_delta workspace
            (size(pair_idx_all, 1) * num_metrics * 2 * bytes_per_double);  % Result matrix

        % Use helper to determine batch size
        [BATCH_SIZE_PAR, num_batches_par] = HERA.run.get_batch_config(config, Br_b, mem_per_iter_bytes);

        % Perform n_trials to check the stability of the rank confidence intervals for the current B-value.
        % Separate parfor branches ensure 'all_data' is never broadcast when 'all_data_const' is active.
        if use_const_all_data
            parfor (t_b = 1:n_trials_int, parfor_limit)
                ci_widths_b(t_b, :) = run_rank_stability_trial(all_data_const.Value, thresholds, boot_config, ...
                    dataset_names, pair_idx_all, lang, num_datasets_b, n_subj_b, num_metrics, ...
                    Br_b, num_batches_par, BATCH_SIZE_PAR, has_nans_all, delta_mat_limit, ...
                    ci_lower_bound, ci_upper_bound, s, t_b);
            end
        else
            parfor (t_b = 1:n_trials_int, parfor_limit)
                ci_widths_b(t_b, :) = run_rank_stability_trial(all_data, thresholds, boot_config, ... %#ok<PFBNS> Read-only cell array broadcast once per worker across stability trials
                    dataset_names, pair_idx_all, lang, num_datasets_b, n_subj_b, num_metrics, ...
                    Br_b, num_batches_par, BATCH_SIZE_PAR, has_nans_all, delta_mat_limit, ...
                    ci_lower_bound, ci_upper_bound, s, t_b);
            end
        end

        % Calculate the stability metric for the current B-value.
        iqr_widths = iqr(ci_widths_b, 1);

        % The final stability value is the maximum of the IQR widths (absolute stability).
        % Absolute max(IQR) is used instead of IQR/Median because discrete rank CI widths are often 0
        % for stable top/bottom ranks (causing 0/0), and the least-stable dataset governs convergence.
        stability_vector_b(b_idx) = max(iqr_widths, [], 'all', 'omitnan');
        final_b_idx = b_idx; % Keep track of the last executed index.

        % Check convergence using the reusable stats function
        % stability_vector_b(1:b_idx) contains the history up to current step
        [converged, results] = HERA.stats.check_convergence(stability_vector_b(1:b_idx), cfg_rank);

        % Log details from the check (matches check_convergence effective integer streak)
        if ~quiet_mode
            if ~isnan(results.improvement)
                if use_robust_rank
                    if abs(results.improvement) < cfg_rank.convergence_tolerance
                        fprintf(['    ' lang.ranking.convergence_run_info '\n'], results.improvement * 100, results.streak, streak_req_rank);
                    else
                        fprintf(['    ' lang.ranking.stability_change_info '\n'], results.improvement * 100);
                    end
                else
                    % Simple mode logs
                    fprintf(['    ' lang.ranking.stability_change_info '\n'], results.improvement * 100);
                end
            end
        end

        if converged
            if ~quiet_mode
                if use_robust_rank
                    fprintf([lang.ranking.convergence_reached '\n'], results.improvement * 100);
                    fprintf([lang.ranking.stable_runs_info '\n'], streak_req_rank);
                else
                    fprintf([lang.ranking.convergence_reached '\n'], results.improvement * 100);
                end
            end
            break; % Abort the stability check loop as soon as convergence is reached.
        end

    end % End of for-loop for stability check.
    clear all_data_const; % Release worker-side constant before final phase allocation

    %% 2. Selection of the final B-value based on the analysis outcome.
    B_tested_vector_b = B_vector_b(1:final_b_idx);
    stability_vector_b_plotted = stability_vector_b(1:final_b_idx);

    if converged
        % If the process converged, the last tested B-value is selected as the optimal one.
        selected_B_final = B_tested_vector_b(end);
        if ~quiet_mode
            fprintf([lang.ranking.convergence_result '\n'], selected_B_final);
        end
    else
        % If no convergence was reached, perform an "elbow analysis" as a fallback.
        if ~quiet_mode
            fprintf([' ' lang.ranking.elbow_analysis_info '\n']);
        end

        % Use the generic elbow finder
        % It handles the 1-based index return and flat line cases internally
        [~, elbow_idx_rank] = HERA.stats.find_elbow_point(B_tested_vector_b, stability_vector_b_plotted);

        selected_B_final = B_tested_vector_b(elbow_idx_rank);
        if ~quiet_mode
            fprintf([lang.ranking.elbow_result '\n'], selected_B_final);
        end
    end

    % Store stability data for JSON export
    stability_data_rank = struct();
    stability_data_rank.B_vector = B_tested_vector_b;
    stability_data_rank.global_stability = stability_vector_b_plotted;
    stability_data_rank.converged = converged;
    stability_data_rank.elbow_indices = elbow_idx_rank;
    % Rank stability only has one (global) curve, so detailed_stability is empty.
    stability_data_rank.detailed_stability = [];
    % Ensure selected_B_final is a valid integer for parfor
    selected_B_final = round(selected_B_final);

    %% 3. Create and save the convergence graphic.
    if isfield(config, 'create_reports') && config.create_reports
        subfolder_ranking = fullfile(graphics_dir, 'Ranking');
        h_fig_rank = HERA.plot.rank_convergence(B_tested_vector_b, stability_vector_b_plotted, ...
            selected_B_final, converged, elbow_idx_rank, ...
            config, styles, lang);

        if isgraphics(h_fig_rank)
            % Save graphic.
            if ~exist(subfolder_ranking, 'dir'); mkdir(subfolder_ranking); end
            [~, fName, fExt] = fileparts(lang.files.convergence_rank_stability);
            filename = fullfile(subfolder_ranking, [fName, '_', ts, fExt]);
            exportgraphics(h_fig_rank, filename, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
            if ~quiet_mode
                fprintf([lang.ranking.convergence_plot_saved '\n'], filename);
            end

            h_figs_rank(end+1) = h_fig_rank;
        end
    end
end

%% 4. Final Bootstrap Analysis for Rank Distributions
% Generates the final rank distribution using the optimally determined B value.
%
% Workflow:
%   a) Memory-aware batch sizing: Splits B into RAM-safe physical batches aligned to rng_chunk_size.
%   b) Parallel bootstrap over batches: Draws indices via HERA.run.draw_chunked_indices so
%      every bootstrap column maps to a fixed logical RNG chunk independent of batch size or worker count.
%   c) Fast/Robust path: Uses vectorized calculation if no NaNs, otherwise loop-based.
%   d) Aggregation: Flattens batch results into the final [num_datasets x B] matrix.
%
% RNG Strategy:
%   - Fixed substream per logical RNG chunk: OFFSET_BOOTSTRAP + chunk_id
%   - OFFSET_BOOTSTRAP = base_offset + max(1000, n_trials + 10) guarantees zero overlap
%     with Phase 1 (substreams 1..n_trials) and hardware-independent bit-identity.

% Estimate total memory needed per iteration (including 3D cliffs_delta footprint on clean data).
bytes_per_double = 8;
bytes_per_int = 4;
if ~has_nans_all && (n_subj_b * n_subj_b < eff_delta_mat_limit)
    delta_3d_bytes_final = 2 * n_subj_b * n_subj_b;
else
    delta_3d_bytes_final = 0;
end
mem_per_iter_bytes = (n_subj_b * bytes_per_int) + ...              % Bootstrap indices
    (n_subj_b * 2 * bytes_per_double) + ...                        % Temp boot_x/boot_y data
    delta_3d_bytes_final + ...                                     % 3D cliffs_delta workspace
    (size(pair_idx_all, 1) * num_metrics * 2 * bytes_per_double);  % Result matrix

% Use helper to determine RAM-safe, worker-balanced batch size and logical RNG chunk size (Final Phase)
[parfor_limit_final, active_workers_final] = HERA.run.get_parfor_limit(config);
[BATCH_SIZE, num_batches, rng_chunk_size] = HERA.run.get_batch_config(config, selected_B_final, mem_per_iter_bytes, active_workers_final);
eff_parfor_limit_final = parfor_limit_final;
if num_batches <= 1
    % Skip Processes-pool IPC overhead when the entire final bootstrap fits in a single batch
    eff_parfor_limit_final = 0;
end

compute_weak = (nargout >= 8);
rank_batches = cell(1, num_batches);
weak_batches = cell(1, num_batches);

% Determine base offset from config or fallback to 1000
if isfield(config, 'bootstrap_seed_offset') && ~isempty(config.bootstrap_seed_offset)
    base_offset = double(config.bootstrap_seed_offset);
else
    base_offset = 1000;
end

% Use substream offset to avoid overlap with stability analysis phase.
if isfield(cfg_rank, 'n_trials') && ~isempty(cfg_rank.n_trials)
    OFFSET_BOOTSTRAP = base_offset + max(1000, round(double(cfg_rank.n_trials)) + 10);
else
    OFFSET_BOOTSTRAP = base_offset + 1000;
end

parfor (b_idx = 1:num_batches, eff_parfor_limit_final)
    % Determine batch range.
    start_idx = (b_idx - 1) * BATCH_SIZE + 1;
    end_idx = min(b_idx * BATCH_SIZE, selected_B_final);
    current_batch_size = end_idx - start_idx + 1;

    % Generate hardware-independent chunked bootstrap indices [N x BatchSize].
    boot_indices_block = HERA.run.draw_chunked_indices(s, OFFSET_BOOTSTRAP, n_subj_b, start_idx, current_batch_size, rng_chunk_size);

    [d_vals_3d, rel_vals_3d] = compute_batch_effect_sizes( ...
        all_data, boot_indices_block, pair_idx_all, num_metrics, current_batch_size, has_nans_all, delta_mat_limit);

    % Calculate ranking (and optional weak-order mid-ranks via the fast 3-output path) for each bootstrap draw.
    batch_ranks = zeros(num_datasets_b, current_batch_size);
    if compute_weak
        batch_weak = zeros(num_datasets_b, current_batch_size);
    else
        batch_weak = zeros(0, 0);
    end
    for k = 1:current_batch_size
        es_struct = struct('d_vals_all', d_vals_3d(:, :, k), ...
            'rel_vals_all', rel_vals_3d(:, :, k));

        if compute_weak
            [ord_k, rnk, sig_mats_k] = HERA.calculate_ranking(...
                all_data, es_struct, thresholds, boot_config, dataset_names, pair_idx_all, lang, boot_indices_block(:, k), ~has_nans_all);
            batch_ranks(:, k) = rnk;
            batch_weak(:, k) = HERA.stats.compute_weak_rank(ord_k, sig_mats_k, boot_config.ranking_mode, lang);
        else
            [~, rnk] = HERA.calculate_ranking(...
                all_data, es_struct, thresholds, boot_config, dataset_names, pair_idx_all, lang, boot_indices_block(:, k), ~has_nans_all);
            batch_ranks(:, k) = rnk;
        end
    end

    rank_batches{b_idx} = batch_ranks;
    weak_batches{b_idx} = batch_weak;
end

% Flatten results
final_bootstrap_ranks = [rank_batches{:}];
if compute_weak
    final_bootstrap_weak_ranks = [weak_batches{:}];
else
    final_bootstrap_weak_ranks = [];
end

%% 4 and 5. Print & Save Bootstrap Rank Distribution
if ~quiet_mode || write_csv
    HERA.output.save_ranking_table(final_bootstrap_ranks, final_rank, dataset_names, selected_B_final, lang, csv_dir, ts, quiet_mode, write_csv);
end

%% 6. Create and save the histogram distribution of the final ranks
% Only create this plot if reports are enabled
if isfield(config, 'create_reports') && config.create_reports
    subfolder_ranking = fullfile(graphics_dir, 'Ranking');
    h_fig_hist_rank = HERA.plot.rank_histograms(final_bootstrap_ranks, dataset_names, ...
        final_rank, selected_B_final, styles, lang);

    if isgraphics(h_fig_hist_rank)
        % Save the complete histogram figure to a file.
        if ~exist(subfolder_ranking, 'dir'); mkdir(subfolder_ranking); end
        [~, fName, fExt] = fileparts(lang.files.dist_bootstrap_ranks);
        filename = fullfile(subfolder_ranking, [fName, '_', ts, fExt]);
        exportgraphics(h_fig_hist_rank, filename, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
        if ~quiet_mode
            fprintf([lang.ranking.histogram_plot_saved '\n'], filename);
        end
    end
end

%% 7. Calculate Rank Confidence Intervals
% Calculate Rank Confidence Intervals from the bootstrap distribution
% Uses the user-configured confidence level bounds (ci_lower_bound, ci_upper_bound) initialized in Section 1.
ci_final_ranks = quantile(final_bootstrap_ranks, [ci_lower_bound, ci_upper_bound], 2);
ci_lower_rank = ci_final_ranks(:, 1);
ci_upper_rank = ci_final_ranks(:, 2);

end

function ci_width_row = run_rank_stability_trial(trial_all_data, thresholds, config, ...
    dataset_names, pair_idx_all, lang, num_datasets_b, n_subj_b, num_metrics, ...
    Br_b, num_batches_par, BATCH_SIZE_PAR, has_nans_all, delta_mat_limit, ...
    ci_lower_bound, ci_upper_bound, s, t_b)
% RUN_RANK_STABILITY_TRIAL - Executes one cluster-bootstrap stability trial for a candidate B.
%
% Inputs:
%   trial_all_data  - {1 x M} cell array of raw metric matrices [n x N].
%   thresholds      - (struct) Effect-size thresholds (d_thresh, rel_thresh).
%   config          - (struct) Pipeline configuration including ranking_mode.
%   dataset_names   - {1 x N} cell array of dataset labels.
%   pair_idx_all    - [P x 2] dataset pair index matrix.
%   lang            - (struct) Localized language pack.
%   num_datasets_b  - (double) Number of datasets N.
%   n_subj_b        - (double) Number of subjects n.
%   num_metrics     - (double) Number of metrics M.
%   Br_b            - (double) Candidate bootstrap sample count B.
%   num_batches_par - (double) Number of memory-safe inner batches.
%   BATCH_SIZE_PAR  - (double) Resamples processed per inner batch.
%   has_nans_all    - (logical) Selects NaN-aware vs vectorized effect-size path.
%   delta_mat_limit - (double or []) Crossover limit forwarded to HERA.stats.cliffs_delta.
%   ci_lower_bound  - (double) Lower rank CI quantile (alpha / 2).
%   ci_upper_bound  - (double) Upper rank CI quantile (1 - alpha / 2).
%   s               - (RandStream) Substream-capable RNG stream.
%   t_b             - (double) Trial index used as deterministic Substream ID.
%
% Outputs:
%   ci_width_row    - [1 x N] rank confidence interval width per dataset for this trial.
    % Each parallel worker gets its own reproducible substream of the random number generator.
    s_worker = s;
    s_worker.Substream = t_b;
    rank_tmp_b = zeros(num_datasets_b, Br_b);

    for b_loc = 1:num_batches_par
        start_idx_loc = (b_loc - 1) * BATCH_SIZE_PAR + 1;
        end_idx_loc = min(b_loc * BATCH_SIZE_PAR, Br_b);
        current_n_loc = end_idx_loc - start_idx_loc + 1;

        % Inner loop: Vectorized Bootstrap + Ranking (Chunked)
        boot_indices_block = randi(s_worker, n_subj_b, [n_subj_b, current_n_loc], 'int32');
        [d_vals_3d, rel_vals_3d] = compute_batch_effect_sizes( ...
            trial_all_data, boot_indices_block, pair_idx_all, num_metrics, current_n_loc, has_nans_all, delta_mat_limit);

        % Calculate Ranking for each B
        for bb_b = 1:current_n_loc
            es_struct = struct('d_vals_all', d_vals_3d(:, :, bb_b), ...
                'rel_vals_all', rel_vals_3d(:, :, bb_b));

            [~, bootstrap_rank] = HERA.calculate_ranking(...
                trial_all_data, es_struct, thresholds, config, dataset_names, pair_idx_all, lang, boot_indices_block(:, bb_b), ~has_nans_all);

            % Flatten index for result storage
            global_b_idx = start_idx_loc + bb_b - 1;
            rank_tmp_b(:, global_b_idx) = bootstrap_rank;
        end
    end

    % After Br_b iterations, calculate the width of the confidence interval of the ranks for this one trial.
    ci_bounds_b = quantile(rank_tmp_b, [ci_lower_bound, ci_upper_bound], 2);
    ci_width_row = (ci_bounds_b(:, 2) - ci_bounds_b(:, 1))';
end

function [d_vals_3d, rel_vals_3d] = compute_batch_effect_sizes(data_source, boot_indices_block, pair_idx_all, num_metrics, batch_size, has_nans_all, delta_mat_limit)
% COMPUTE_BATCH_EFFECT_SIZES - Computes Cliff's Delta and RelDiff across a bootstrap batch.
%
% Inputs:
%   data_source        - {1 x M} cell array of raw metric matrices [n x N].
%   boot_indices_block - [n x B] int32 bootstrap subject index matrix.
%   pair_idx_all       - [P x 2] dataset pair index matrix.
%   num_metrics        - (double) Number of metrics M.
%   batch_size         - (double) Number of bootstrap samples B in this batch.
%   has_nans_all       - (logical) Selects loop-based pairwise NaN exclusion vs vectorized fast path.
%   delta_mat_limit    - (double) Crossover limit passed to HERA.stats.cliffs_delta.
%
% Outputs:
%   d_vals_3d   - [P x M x B] Cliff's Delta values across pairs, metrics, and resamples.
%   rel_vals_3d - [P x M x B] relative difference values across pairs, metrics, and resamples.
    num_pairs = size(pair_idx_all, 1);
    d_vals_3d = zeros(num_pairs, num_metrics, batch_size);
    rel_vals_3d = zeros(num_pairs, num_metrics, batch_size);

    if ~has_nans_all
        % Fast path: Vectorized calculation across all pairs and metrics.
        for p_idx = 1:num_pairs
            i = pair_idx_all(p_idx, 1);
            j = pair_idx_all(p_idx, 2);
            for metric_idx = 1:num_metrics
                data_i = data_source{metric_idx}(:, i);
                data_j = data_source{metric_idx}(:, j);
                x_mat = data_i(boot_indices_block);
                y_mat = data_j(boot_indices_block);

                d_vals_3d(p_idx, metric_idx, :) = HERA.stats.cliffs_delta(x_mat, y_mat, delta_mat_limit);
                rel_vals_3d(p_idx, metric_idx, :) = HERA.stats.relative_difference(x_mat, y_mat);
            end
        end
    else
        % Robust path: Loop-based calculation with pairwise NaN exclusion.
        for k = 1:batch_size
            current_indices = boot_indices_block(:, k);
            for p_idx = 1:num_pairs
                i = pair_idx_all(p_idx, 1);
                j = pair_idx_all(p_idx, 2);
                for metric_idx = 1:num_metrics
                    col_i = data_source{metric_idx}(current_indices, i);
                    col_j = data_source{metric_idx}(current_indices, j);
                    valid = ~isnan(col_i) & ~isnan(col_j);
                    x = col_i(valid);
                    y = col_j(valid);

                    if ~isempty(x)
                        d_vals_3d(p_idx, metric_idx, k) = HERA.stats.cliffs_delta(x, y, delta_mat_limit);
                        rel_vals_3d(p_idx, metric_idx, k) = HERA.stats.relative_difference(x, y);
                    else
                        d_vals_3d(p_idx, metric_idx, k) = NaN;
                        rel_vals_3d(p_idx, metric_idx, k) = NaN;
                    end
                end
            end
        end
    end
end
