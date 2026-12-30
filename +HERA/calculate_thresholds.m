function [d_thresh, rel_thresh, rel_thresh_b, min_rel_thresh, d_vals_all, rel_vals_all, pair_idx_all, selected_B, stability_data_thr, ...
          h_fig_thr_global, h_fig_thr_detailed, h_fig_hist_thr, h_fig_hist_raw] = ...
          calculate_thresholds(all_data, num_subjects, config, graphics_dir, manual_B, s, styles, lang)
% CALCULATE_THRESHOLDS - Determines statistical thresholds for effect sizes.
% 
% Syntax:
%   [d_thresh, rel_thresh, rel_thresh_b, min_rel_thresh, d_vals_all, rel_vals_all, pair_idx_all, ...
%    selected_B, stability_data_thr, h_fig_thr_global, h_fig_thr_detailed, h_fig_hist_thr, h_fig_hist_raw] = ...
%    calculate_thresholds(all_data, num_subjects, config, graphics_dir, manual_B, s, styles, lang)
%
% Description:
%   This function analyzes data to find robust thresholds for Cliff's Delta and the relative difference.
%
% Workflow:
%   1. Initialization & Initial Statistics: 
%      Calculates effect sizes for all pairwise comparisons (for 1, 2, or 3 metrics).
%   2. SEM-based Minimum Threshold: 
%      Determines a dynamic lower limit for the relative difference based on the SEM (for 1, 2, or 3 metrics).
%   3. Dynamic Determination of Stable Bootstrap Thresholds (for B): 
%      Iteratively checks stability using parallelized trials (`parfor`) with memory-aware 
%      batch sizing. Checks convergence via `check_convergence` or `find_elbow_point`.
%   4. Final Threshold Calculation: 
%      Computes the final thresholds with the optimal B, where the relative threshold is capped by the SEM value.
%   5. Visualization:
%      Delegates the creation of convergence and distribution plots to `HERA.plot.threshold_convergence`
%      and `HERA.plot.threshold_distributions`.
%
% Generated outputs can be disabled via `config.create_reports`, `config.create_csvs` and `config.quiet_mode`.
%
% Inputs:
%   all_data      - Cell array of data matrices for each metric (1, 2, or 3).
%   num_subjects  - Number of subjects.
%   config        - Struct with all configuration parameters (including 'config.bootstrap_thresholds' and optional 'config.system' limits).
%   graphics_dir  - (string) Output folder for threshold convergence and distribution plots.
%   manual_B      - (Optional) Manually set number of bootstrap repetitions (B). 
%   s             - Random number stream for reproducibility.
%   styles        - Struct with plot styling information.
%   lang          - Language package loaded from a JSON file.
%
% Outputs:
%   d_thresh           - Vector of Cliff's Delta thresholds per metric.
%   rel_thresh         - Vector of relative difference thresholds per metric.
%   rel_thresh_b       - Vector of raw bootstrap relative difference thresholds prior to SEM capping (NaN where fixed).
%   min_rel_thresh     - Vector of SEM-based minimum thresholds per metric.
%   d_vals_all         - Matrix of all calculated Cliff's Delta values.
%   rel_vals_all       - Matrix of all calculated relative differences.
%   pair_idx_all       - Indices of all pairwise comparisons.
%   selected_B         - Optimally determined number of bootstrap samples.
%   stability_data_thr - Struct with convergence curve data for JSON export.
%   h_fig_thr_global   - Handle of the global convergence plot.
%   h_fig_thr_detailed - Handle of the detailed convergence plot.
%   h_fig_hist_thr     - Handle of the bootstrap median distribution plot.
%   h_fig_hist_raw     - Handle of the raw effect size distribution plot.
%
% Author: Lukas von Erdmannsdorff

arguments
    all_data (1,:) cell
    num_subjects (1,1) double
    config (1,1) struct
    graphics_dir (1,1) string
    manual_B
    s
    styles (1,1) struct
    lang (1,1) struct
end

% Extract system limits safely (pass [] if missing/default)
delta_mat_limit = [];
if isfield(config, 'system') && isfield(config.system, 'delta_mat_limit')
    delta_mat_limit = config.system.delta_mat_limit;
end

% Extract quiet_mode flag safely with default for backward compatibility.
quiet_mode = isfield(config, 'quiet_mode') && config.quiet_mode;

%% 1. Initialization and Calculation of Initial Statistics
% Extracts parameters from the configuration structure.
metric_names = config.metric_names;
num_metrics = numel(all_data); % Get dynamic metric count
num_datasets = size(all_data{1}, 2);
ci_level = config.ci_level;
if ~isnumeric(ci_level) || ~isscalar(ci_level) || ~isreal(ci_level) || ~isfinite(ci_level) || ci_level <= 0 || ci_level >= 1
    error('HERA:Thresholds:InvalidCILevel', '%s', lang.errors.invalid_ci_level);
end
alpha_level = 1 - double(ci_level);

% Resolve and validate optional user-defined fixed thresholds (scalar, [1 x M], or mixed with NaN).
thr_spec = HERA.run.resolve_fixed_thresholds(config, num_metrics, lang);
is_fixed_eff = [thr_spec.is_fixed_d, thr_spec.is_fixed_rel];

% Generates all possible unique pair combinations of the datasets.
num_pairs = nchoosek(num_datasets, 2);
pair_idx_all = nchoosek(1:num_datasets, 2);

% Preallocation of matrices for effect sizes (Cliff's Delta and Relative Difference).
d_vals_all = zeros(num_pairs, num_metrics); 
rel_vals_all = zeros(num_pairs, num_metrics); 
% Loop over all pairs to calculate the point estimates of the effect sizes.
idx_pair = 0;
for i = 1:(num_datasets - 1)
    for j = (i + 1):num_datasets
        idx_pair = idx_pair + 1;
        % Loop over all metrics (Metric 1, 2 and 3).
        for metric_idx = 1:num_metrics % Dynamic loop
            data_metric = all_data{metric_idx};
            
            % Find valid rows for this pair only (pairwise exclusion).
            valid_rows = ~isnan(data_metric(:, i)) & ~isnan(data_metric(:, j));
            x = data_metric(valid_rows, i);
            y = data_metric(valid_rows, j);
            n_valid = size(x, 1);
            
            if n_valid > 0
                % Calculation of Cliff's Delta with the valid sample size.
                d_vals_all(idx_pair, metric_idx) = HERA.stats.cliffs_delta(x, y, delta_mat_limit);
                
                % Calculation of the relative mean difference.
                rel_vals_all(idx_pair, metric_idx) = HERA.stats.relative_difference(x, y);
            else
                % If no valid pairs exist, store NaN.
                d_vals_all(idx_pair, metric_idx) = NaN;
                rel_vals_all(idx_pair, metric_idx) = NaN;
            end
        end
    end
end

%% 2. SEM-based minimum threshold as a lower bound
% Calculates a dynamic, minimum relative threshold based on the standard error of the mean (SEM).
min_rel_dynamic = zeros(1, num_metrics); 
for metric_idx = 1:num_metrics 
    data_matrix = all_data{metric_idx};
    
    % Calculates the SEM for each dataset, ignoring NaN values.
    % Important: The sample size (n) must be determined individually for each column.
    n_per_dataset = sum(~isnan(data_matrix), 1); 
    sems = std(data_matrix, 0, 1, 'omitnan') ./ sqrt(n_per_dataset);
    % MATLAB's std(..., 0, 1, 'omitnan') returns 0 (not NaN) for single-observation columns (n == 1);
    % mask them to NaN so bogus zeros cannot underestimate or disable the SEM noise floor.
    sems(n_per_dataset < 2) = NaN;
    
    % Determines effective degrees of freedom from columns with valid SEM (n >= 2).
    % On complete data, median_valid_n == num_subjects (identical to num_subjects - 1).
    valid_counts = n_per_dataset(n_per_dataset >= 2);
    if isempty(valid_counts)
        degrees_of_freedom = max(1, num_subjects - 1);
    else
        degrees_of_freedom = max(1, round(median(valid_counts)) - 1);
    end
    multiplier = tinv(1 - alpha_level / 2, degrees_of_freedom); % t-value for the confidence interval.
    
    % Uses the median of the SEMs for robustness and ignores NaN values.
    median_sem = median(sems, 'omitnan'); 
    
    % Calculates the minimum relative difference based on the median SEM.
    % Also ignores NaN values for the grand mean.
    grand_mean = mean(data_matrix(:), 'omitnan');
    zero_tol = 1e-12;

    % Protects against division by zero (or near-zero floating-point noise in zero-centered data)
    % and handles cases where all data are NaN or no column has >= 2 valid observations (median_sem is NaN).
    if abs(grand_mean) <= zero_tol || isnan(grand_mean) || isnan(median_sem)
        min_rel_dynamic(metric_idx) = 0;
    else
        % Relative half-width of the two-sided CI of the mean: differences below this noise floor
        % cannot be reliably distinguished from sampling uncertainty.
        min_rel_dynamic(metric_idx) = (multiplier * median_sem) / abs(grand_mean);
    end
end
min_rel_thresh = min_rel_dynamic; % Assigns the result to the output variable.

%% 3. Dynamic determination of stable bootstrap thresholds (for B)
% Iteratively tests increasing B-values until the threshold estimates stabilize.
%
% Workflow:
%   a) Iterate sequentially over B-values (B_start:B_step:B_end).
%   b) Parallelize flattened (EffectType x Trial) tasks in a single `parfor` per B-step
%      (switching to zero-IPC serial execution below the empirical Processes-pool crossover).
%   c) Aggregate threshold dispersion (IQR / Median) per effect type / metric.
%   d) Convergence detection: Uses HERA.stats.check_convergence.
%   e) Fallback: Uses HERA.stats.find_elbow_point.
%
% RNG Strategy:
%   - Deterministic substream assignment: (m - 1) * trial_stride + trial_idx
%     where trial_stride = max(1000, n_trials + 10) prevents cross-metric collisions.
%   - Ensures reproducibility at the trial level independent of parallel execution order.
%
% Checks whether all thresholds are fixed, a manual B value was passed, or auto-convergence runs.
if thr_spec.all_fixed
    selected_B = 0;
    % Assign empty handles for the convergence plots that are skipped when no bootstrap runs
    h_fig_thr_global = gobjects(0);
    h_fig_thr_detailed = gobjects(0);
    stability_data_thr = []; % No stability analysis performed
    if ~quiet_mode
        fprintf(['\n' lang.thresholds.fixed_all_info '\n']);
    end
elseif ~isempty(manual_B)
    % Validate manual B fail-fast (prevents max(1, NaN) -> 1 silent fallback or Inf crashes).
    if ~isnumeric(manual_B) || ~isscalar(manual_B) || ~isreal(manual_B) || ~isfinite(manual_B) || ...
            manual_B < 1 || manual_B ~= floor(manual_B)
        error('HERA:Thresholds:InvalidManualB', '%s', lang.errors.invalid_manual_b);
    end
    selected_B = double(manual_B);
    % Assign empty handles for the plot outputs that are skipped
    h_fig_thr_global = gobjects(0); 
    h_fig_thr_detailed = gobjects(0);
    stability_data_thr = []; % No stability analysis performed
    if ~quiet_mode
        if thr_spec.any_fixed
            fprintf(['\n' lang.thresholds.fixed_mixed_info '\n']);
        end
        fprintf(['\n' lang.thresholds.manual_b_info '\n'], selected_B);    
    end
    % Jumps directly to the final calculation in Section 5.
else
    if thr_spec.any_fixed && ~quiet_mode
        fprintf(['\n' lang.thresholds.fixed_mixed_info '\n']);
    end
    % Extracts the configuration for this analysis step.
    cfg_thr = config.bootstrap_thresholds;
    % Checks if the robust convergence check (with smoothing) should be used (matches check_convergence).
    use_robust_convergence_thr = isfield(cfg_thr, 'smoothing_window') && ~isempty(cfg_thr.smoothing_window) && ...
        isnumeric(cfg_thr.smoothing_window) && isscalar(cfg_thr.smoothing_window) && ...
        isreal(cfg_thr.smoothing_window) && isfinite(cfg_thr.smoothing_window) && cfg_thr.smoothing_window > 0 && ...
        isfield(cfg_thr, 'convergence_streak_needed') && ~isempty(cfg_thr.convergence_streak_needed) && ...
        isnumeric(cfg_thr.convergence_streak_needed) && isscalar(cfg_thr.convergence_streak_needed) && ...
        isreal(cfg_thr.convergence_streak_needed) && isfinite(cfg_thr.convergence_streak_needed) && ...
        cfg_thr.convergence_streak_needed > 0;
    
    if ~quiet_mode
        fprintf(['\n' lang.thresholds.searching_optimal_b '\n']);
    end
    if ~quiet_mode
        if use_robust_convergence_thr    
            fprintf([lang.thresholds.primary_criterion '\n'])
            fprintf([lang.thresholds.robust_convergence_info '\n'], ...
                cfg_thr.smoothing_window, ...
                cfg_thr.convergence_streak_needed, ...
                cfg_thr.convergence_tolerance * 100, ...
                cfg_thr.min_steps_for_convergence_check, ...
                cfg_thr.B_end);
        else 
            fprintf([lang.thresholds.simple_convergence_info '\n'], ...
            cfg_thr.convergence_tolerance * 100, cfg_thr.min_steps_for_convergence_check, cfg_thr.B_end);
        end
        fprintf([lang.thresholds.secondary_criterion '\n']);
    end
    
    % Initializes vectors and matrices for the stability analysis.
    % Fail fast on invalid, non-positive, descending, or non-integer bootstrap grid / trial settings.
    b_s = NaN; b_st = NaN; b_e = NaN;
    if isnumeric(cfg_thr.B_start) && isscalar(cfg_thr.B_start) && isreal(cfg_thr.B_start), b_s = double(cfg_thr.B_start); end
    if isnumeric(cfg_thr.B_step) && isscalar(cfg_thr.B_step) && isreal(cfg_thr.B_step), b_st = double(cfg_thr.B_step); end
    if isnumeric(cfg_thr.B_end) && isscalar(cfg_thr.B_end) && isreal(cfg_thr.B_end), b_e = double(cfg_thr.B_end); end
    if ~isfinite(b_s) || b_s < 1 || b_s ~= floor(b_s) || ...
            ~isfinite(b_st) || b_st <= 0 || b_st ~= floor(b_st) || ...
            ~isfinite(b_e) || b_e < b_s || b_e ~= floor(b_e)
        error('HERA:Thresholds:InvalidBootstrapGrid', lang.errors.invalid_bootstrap_grid, b_s, b_st, b_e);
    end
    if ~isnumeric(cfg_thr.n_trials) || ~isscalar(cfg_thr.n_trials) || ~isreal(cfg_thr.n_trials) || ...
            ~isfinite(cfg_thr.n_trials) || cfg_thr.n_trials < 1 || cfg_thr.n_trials ~= floor(cfg_thr.n_trials)
        error('HERA:Thresholds:InvalidBootstrapTrials', '%s', lang.errors.invalid_bootstrap_trials);
    end
    B_vector = b_s:b_st:b_e;
    % Dynamic matrix size based on num_metrics
    stability_matrix = NaN(2, num_metrics, numel(B_vector)); % Dimensions: [d/r, metric, B_value]
    final_i = 0;
    converged = false;
    overall_stability_thr = NaN(1, numel(B_vector));
    
    % Total effect types (Metric x [Delta, RelDiff]) and invariant data hoisted outside the B-loop.
    n_effect_types = num_metrics * 2;
    % Extract values once per effect type (reused for all trials and B-steps).
    vals_cell = cell(1, n_effect_types);
    n_vals_vec = zeros(1, n_effect_types);
    for m = 1:n_effect_types
        is_delta = m <= num_metrics;
        actual_metric_idx = mod(m - 1, num_metrics) + 1;
        if is_delta
            all_vals = abs(d_vals_all(:, actual_metric_idx));
        else
            all_vals = rel_vals_all(:, actual_metric_idx);
        end
        vals_cell{m} = all_vals(~isnan(all_vals));
        n_vals_vec(m) = numel(vals_cell{m});
    end

    % --- Parallel Worker Limit ---
    % Limits the number of workers if config.num_workers is set, otherwise utilizes the full pool.
    parfor_limit = HERA.run.get_parfor_limit(config);
    n_trials_int = double(int32(round(cfg_thr.n_trials)));
    trial_stride = max(1000, n_trials_int + 10);
    total_tasks_thr = n_effect_types * n_trials_int;

    % Main loop: Iterates over different numbers of bootstrap samples (B).
    for i = 1:numel(B_vector)
        B_current = B_vector(i);
        if ~quiet_mode
            fprintf([' -> ' lang.ranking.checking_stability '\n'], B_current, cfg_thr.n_trials);
        end
        % Dynamic vector size based on num_metrics
        temp_stability_vector = zeros(1, n_effect_types); % Vector for [d1..dN, r1..rN]

        % --- Pre-Calculation of Safety Batching Parameters per Effect Type ---
        % Workflow (Memory Safety):
        %   a) Memory-aware batch sizing: Splits B into chunks if RAM is tight.
        %   b) Vectorized Bootstrap: Each batch computed efficiently.
        %   c) Aggregation: Prevents OOM errors for large N.
        %
        % RNG Strategy:
        %   - Preserves bit-perfect sequences via column-wise randi generation.
        % Dynamic batch sizing
        bytes_per_double = 8;
        bytes_per_int = 4;
        batch_sz_vec = zeros(1, n_effect_types);
        num_batches_vec = zeros(1, n_effect_types, 'int32');
        total_ops_thr = 0;

        for m = 1:n_effect_types
            n_vals = n_vals_vec(m);
            % Skip calculation if fixed by user or no valid data
            if is_fixed_eff(m) || n_vals < 2
                continue;
            end
            bytes_per_sample = (n_vals * bytes_per_int) + ...    % Bootstrap indices
                               (n_vals * bytes_per_double) + ... % Temp data matrix
                               bytes_per_double;                 % Median result
            % Use helper to determine batch size
            [batch_sz_vec(m), num_batches_vec(m)] = HERA.run.get_batch_config(config, B_current, bytes_per_sample);
            total_ops_thr = total_ops_thr + (n_vals * B_current * n_trials_int);
        end

        % Skip Processes-pool dispatch overhead when total element work is cheaper serially
        % (empirical crossover ~5e7 elements where compiled serial median beats Processes IPC)
        if total_ops_thr < 5e7
            eff_parfor_limit_thr = 0;
        else
            eff_parfor_limit_thr = parfor_limit;
        end

        % --- Coarsened Parallel Loop over (EffectType x Trial) ---
        % Single parfor dispatch per B-step instead of 2 * num_metrics separate dispatches.
        thr_tasks = NaN(total_tasks_thr, 1);
        parfor (task_idx = 1:total_tasks_thr, eff_parfor_limit_thr)
            m = floor((task_idx - 1) / n_trials_int) + 1;
            t = mod(task_idx - 1, n_trials_int) + 1;
            n_vals = n_vals_vec(m); %#ok<PFBNS> Tiny 1D vector of per-metric counts
            if is_fixed_eff(m) || n_vals < 2 %#ok<PFBNS> Tiny 1D logical mask of fixed thresholds
                continue;
            end

            vals = vals_cell{m}; %#ok<PFBNS> Small cell of 1D pair-effect vectors
            BATCH_SIZE_PAR = batch_sz_vec(m); %#ok<PFBNS> Tiny 1D vector of batch sizes
            num_batches_par = num_batches_vec(m); %#ok<PFBNS> Tiny 1D vector of batch counts

            % RNG: Deterministic substream based on EffectType and Trial index.
            s_worker = s;
            s_worker.Substream = (m - 1) * trial_stride + t;

            % Initialize accumulation vector
            bootstat = zeros(1, B_current);

            for b_loc = 1:num_batches_par
                start_idx_loc = (b_loc - 1) * BATCH_SIZE_PAR + 1;
                end_idx_loc = min(b_loc * BATCH_SIZE_PAR, B_current);
                current_n_loc = end_idx_loc - start_idx_loc + 1;

                % Generate indices for this batch [N x Batch]
                boot_indices = randi(s_worker, n_vals, [n_vals, current_n_loc], 'int32');

                % Calculate stats
                bootstat(start_idx_loc:end_idx_loc) = median(vals(boot_indices), 1);
            end

            % Estimate threshold (Lower CI bound)
            % Using the lower alpha/2 quantile of bootstrapped medians yields a conservative
            % data-driven practical-relevance floor rather than an inflated point median.
            ci_tmp = quantile(bootstat, [alpha_level / 2, 1 - alpha_level / 2]);
            thr_tasks(task_idx) = ci_tmp(1);
        end

        % Aggregate stability (IQR / Median) per effect type
        thr_matrix = reshape(thr_tasks, n_trials_int, n_effect_types);
        for m = 1:n_effect_types
            % Fixed effect types are excluded from convergence aggregation via NaN
            if is_fixed_eff(m)
                temp_stability_vector(m) = NaN;
                continue;
            end
            % Skip calculation if no valid data
            if isempty(vals_cell{m}) || n_vals_vec(m) < 2
                temp_stability_vector(m) = 0; % Or handle as needed
                % Insufficient pairs prevent resampling; 0 avoids injecting NaN into overall_stability_thr.
                continue;
            end

            % Calculates stability as a relative measure of dispersion (IQR / Median).
            thr_trials = thr_matrix(:, m);
            med_thr = median(thr_trials);
            iqr_thr = iqr(thr_trials);

            if med_thr == 0
                if iqr_thr == 0
                    % Zero median threshold with zero spread indicates perfectly stable trials.
                    temp_stability_vector(m) = 0;
                else
                    % Zero median threshold with positive spread implies unbounded relative instability (avoids 0/0 NaN).
                    temp_stability_vector(m) = Inf;
                end
            else
                temp_stability_vector(m) = iqr_thr / abs(med_thr);
            end
        end
        
        % Stores the stability values for each metric and effect size in the main matrix.
        % Dynamic slicing based on num_metrics
        stability_matrix(1, :, i) = temp_stability_vector(1:num_metrics); % Cliff's Delta stabilities
        stability_matrix(2, :, i) = temp_stability_vector(num_metrics+1 : end); % Relative Difference stabilities
        final_i = i; % Keep track of the last executed iteration index.
        
        % Calculate a single, overall stability value for the current B by averaging across all metrics.
        % This single value is used to check for convergence.
        overall_stability_thr(i) = mean(stability_matrix(:, :, i), 'all', 'omitnan');
       
        % Convergence check: Determines if the stability has plateaued, indicating a sufficient B value.
        [converged, conv_stats] = HERA.stats.check_convergence(overall_stability_thr(1:i), cfg_thr);
        
        if ~quiet_mode
            if use_robust_convergence_thr
                 % Robust method logging (skip initial NaN steps matching check_convergence's max(2, warmup + window) guard)
                 if ~isnan(conv_stats.improvement)
                     if abs(conv_stats.improvement) < cfg_thr.convergence_tolerance
                         fprintf(['    ' lang.thresholds.convergence_run_info '\n'], conv_stats.improvement * 100, conv_stats.streak, cfg_thr.convergence_streak_needed);
                     else
                         fprintf(['    ' lang.thresholds.stability_change_info '\n'], conv_stats.improvement * 100);
                     end
                     
                     if converged
                         fprintf([lang.thresholds.convergence_reached '\n'], conv_stats.improvement * 100);
                         fprintf([lang.thresholds.stable_runs_info '\n'], cfg_thr.convergence_streak_needed);
                     end
                 end
            else
                 % Simple method logging
                 if i >= cfg_thr.min_steps_for_convergence_check
                     if ~isnan(conv_stats.improvement)
                         fprintf(['    ' lang.thresholds.stability_change_info '\n'], conv_stats.improvement * 100);
                     end
                     if converged
                         fprintf([lang.thresholds.convergence_reached '\n'], conv_stats.improvement * 100);
                     end
                 end
            end
        end

        if converged
            break; % Exit the main for-loop over B values if convergence has been achieved.
        end
    end % End of for-loop for stability check.
    
    % Determination of the final B value based on the analysis outcome.
    B_tested_vector = B_vector(1:final_i);
    stability_matrix = stability_matrix(:, :, 1:final_i); 
    overall_stability_thr_plotted = overall_stability_thr(1:final_i);
    if converged
        % If the process converged, the last tested B value is selected as the optimal one.
        selected_B = B_tested_vector(end);
        if ~quiet_mode
            fprintf([lang.thresholds.convergence_result '\n'], selected_B);
        end
        elbow_indices = [];
    else
        % Otherwise, the "elbow" of the curve is determined as the optimal point.
        if ~quiet_mode
            fprintf([lang.thresholds.elbow_analysis_info '\n']);
        end
        
        % Dynamically build stability_vectors cell array
        stability_vectors = cell(1, num_metrics * 2);
        for k_vec = 1:(num_metrics * 2)
            is_delta = k_vec <= num_metrics;
            actual_metric_idx = mod(k_vec - 1, num_metrics) + 1;
            if is_delta
                stability_vectors{k_vec} = squeeze(stability_matrix(1, actual_metric_idx, :));
            else
                stability_vectors{k_vec} = squeeze(stability_matrix(2, actual_metric_idx, :));
            end
        end
        
        % Use the helper function to find the elbow points (dynamic curves only in mixed mode)
        if ~thr_spec.any_fixed
            [selected_B, elbow_indices] = HERA.stats.find_elbow_point(B_tested_vector, stability_vectors);
        else
            dyn_mask = ~is_fixed_eff;
            [selected_B, dyn_elbows] = HERA.stats.find_elbow_point(B_tested_vector, stability_vectors(dyn_mask));
            elbow_indices = NaN(1, num_metrics * 2);
            elbow_indices(dyn_mask) = dyn_elbows;
        end
        if ~quiet_mode
            fprintf([lang.thresholds.elbow_result '\n'], selected_B);
        end
    end
    % Ensure selected_B is a valid integer for parfor
    selected_B = round(selected_B);
    % Store stability data for JSON export and plotting
    stability_data_thr = struct();
    stability_data_thr.B_vector = B_tested_vector;
    stability_data_thr.global_stability = overall_stability_thr_plotted;
    stability_data_thr.detailed_stability = stability_matrix;
    stability_data_thr.elbow_indices = elbow_indices;
    stability_data_thr.converged = converged;

%% 4. Creates and saves plots to visualize the convergence analysis
% Delegate to the plotting controller
h_fig_thr_global = gobjects(0); 
h_fig_thr_detailed = gobjects(0);

if isfield(config, 'create_reports') && config.create_reports
    [h_fig_thr_global, h_fig_thr_detailed] = HERA.plot.threshold_convergence(...
        B_tested_vector, stability_data_thr, selected_B, config, styles, lang, graphics_dir);
end

end % End of the if/else block for manual vs automatic B-value logic

%% 5. Final calculation of thresholds with the optimal B
% Calculates the final thresholds for Cliff's Delta and relative difference.
%
% Workflow:
%   a) Memory-aware batch sizing: Splits B into RAM-safe physical batches aligned to rng_chunk_size.
%   b) Parallel bootstrap over batches: Draws indices via HERA.run.draw_chunked_indices so
%      every bootstrap column maps to a fixed logical RNG chunk independent of batch size or worker count.
%   c) Aggregation: Flattens batch results and calculates the lower CI bound as threshold.
%
% RNG Strategy:
%   - Fixed substream per (metric, effect_type, logical_chunk): offset_d + chunk_id or offset_rel + chunk_id
%   - Offsets use phase1_span and fixed chunk_stride (100000), ensuring disjoint streams
%     across phases, metrics, and effect types with hardware-independent bit-identity.
%
% Initialization of the output variables.
d_thresh = zeros(1, num_metrics); 
rel_thresh = zeros(1, num_metrics); 
rel_thresh_b = NaN(1, num_metrics);
all_bootstat_d = cell(1, num_metrics); 
all_bootstat_rel = cell(1, num_metrics);

if thr_spec.all_fixed
    % Fast path: all thresholds fixed by user (skip final bootstrap completely).
    d_thresh = thr_spec.fixed_d;
    if thr_spec.fixed_rel_sem_cap
        rel_thresh = max(thr_spec.fixed_rel, min_rel_thresh);
    else
        rel_thresh = thr_spec.fixed_rel;
    end
else
    [parfor_limit_final, active_workers_final] = HERA.run.get_parfor_limit(config);

    % Determine base offset and disjoint substream strides (independent of num_batches / hardware)
    if isfield(config, 'bootstrap_seed_offset') && ~isempty(config.bootstrap_seed_offset)
        base_offset = double(config.bootstrap_seed_offset);
    else
        base_offset = 1000;
    end
    n_trials_thr = 25;
    if isfield(config, 'bootstrap_thresholds') && isfield(config.bootstrap_thresholds, 'n_trials') ...
            && ~isempty(config.bootstrap_thresholds.n_trials)
        n_trials_thr = double(config.bootstrap_thresholds.n_trials);
    end
    % phase1_span clears the maximum substream index used during Phase 1 stability trials;
    % spacing metrics by 2 * chunk_stride and Delta vs RelDiff by chunk_stride prevents collisions.
    phase1_span = 2 * num_metrics * max(1000, round(n_trials_thr) + 10);
    chunk_stride = 100000;

    for metric_idx = 1:num_metrics
        % Substream base offsets for this metric (fixed across all batch sizes and machines)
        offset_d = base_offset + phase1_span + (metric_idx - 1) * 2 * chunk_stride;
        offset_rel = offset_d + chunk_stride;

        % --- Cliff's Delta ---
        if thr_spec.is_fixed_d(metric_idx)
            d_thresh(metric_idx) = thr_spec.fixed_d(metric_idx);
            all_bootstat_d{metric_idx} = [];
        else
            d_vals_metric_raw = d_vals_all(:, metric_idx);
            d_vals_metric_abs = abs(d_vals_metric_raw(~isnan(d_vals_metric_raw)));
            [d_thresh(metric_idx), all_bootstat_d{metric_idx}] = run_final_threshold_bootstrap( ...
                d_vals_metric_abs, offset_d, selected_B, alpha_level, config, parfor_limit_final, active_workers_final, s);
        end

        % --- Relative Difference ---
        if thr_spec.is_fixed_rel(metric_idx)
            rel_thresh_b(metric_idx) = NaN;
            if thr_spec.fixed_rel_sem_cap
                rel_thresh(metric_idx) = max(thr_spec.fixed_rel(metric_idx), min_rel_thresh(metric_idx));
            else
                rel_thresh(metric_idx) = thr_spec.fixed_rel(metric_idx);
            end
            all_bootstat_rel{metric_idx} = [];
        else
            rel_vals_metric_raw = rel_vals_all(:, metric_idx);
            rel_vals_metric = rel_vals_metric_raw(~isnan(rel_vals_metric_raw));
            [boot_rel_val, all_bootstat_rel{metric_idx}] = run_final_threshold_bootstrap( ...
                rel_vals_metric, offset_rel, selected_B, alpha_level, config, parfor_limit_final, active_workers_final, s);
            % Stores the pure bootstrap value before it is possibly corrected by the SEM-based limit.
            rel_thresh_b(metric_idx) = boot_rel_val;
            rel_thresh(metric_idx) = max(boot_rel_val, min_rel_thresh(metric_idx));
        end
    end
end

%% 6. Creates and saves the histogram distribution of the bootstrap thresholds and raw effects
% Delegate to the plotting controller
h_fig_hist_thr = gobjects(0); 
h_fig_hist_raw = gobjects(0);

if isfield(config, 'create_reports') && config.create_reports
    [h_fig_hist_thr, h_fig_hist_raw] = HERA.plot.threshold_distributions(...
        all_bootstat_d, all_bootstat_rel, d_vals_all, rel_vals_all, d_thresh, rel_thresh, rel_thresh_b, ...
        selected_B, metric_names, styles, lang, graphics_dir, config, thr_spec);
end

end

function [thr_val, bootstat] = run_final_threshold_bootstrap(vals_clean, stream_offset, selected_B, alpha_level, config, parfor_limit_final, active_workers_final, s)
% RUN_FINAL_THRESHOLD_BOOTSTRAP - Computes the final chunk-aligned percentile bootstrap threshold.
%
% Inputs:
%   vals_clean           - Clean 1D vector of pairwise effect sizes (empty returns 0 / []).
%   stream_offset        - (double) RNG substream base offset for this metric/effect size.
%   selected_B           - (double) Final bootstrap iteration count B.
%   alpha_level          - (double) Two-sided alpha level (threshold at alpha_level / 2 quantile).
%   config               - (struct) Pipeline config with system RAM/batching heuristics.
%   parfor_limit_final   - (double) Max workers for parfor execution.
%   active_workers_final - (double) Active worker count for wave-splitting above 2e6 elements.
%   s                    - (RandStream) Reproducible random stream handle.
%
% Outputs:
%   thr_val  - (double) Estimated threshold quantile (0 if vals_clean is empty).
%   bootstat - [1 x B] bootstrap median distribution ([] if vals_clean is empty).
    if isempty(vals_clean)
        thr_val = 0;
        bootstat = [];
        return;
    end

    n_data = numel(vals_clean);
    bytes_per_double = 8;
    bytes_per_int = 4;
    bytes_per_sample = (n_data * bytes_per_int) + ...    % Bootstrap indices
                       (n_data * bytes_per_double) + ... % Temp data matrix
                       bytes_per_double;                 % Median result

    % Split across workers only when element work justifies Processes-pool IPC overhead (>= 2e6 elements).
    target_batches = 1;
    if (n_data * selected_B) >= 2e6
        target_batches = active_workers_final;
    end
    [BATCH_SIZE, num_batches, rng_chunk_size] = HERA.run.get_batch_config(config, selected_B, bytes_per_sample, target_batches);
    eff_parfor_limit = parfor_limit_final;
    if num_batches <= 1
        % Skip Processes-pool IPC overhead when the entire final bootstrap fits in a single batch
        eff_parfor_limit = 0;
    end

    results_cell = cell(1, num_batches);
    parfor (b = 1:num_batches, eff_parfor_limit)
        start_idx = (b - 1) * BATCH_SIZE + 1;
        end_idx = min(b * BATCH_SIZE, selected_B);
        current_n = end_idx - start_idx + 1;

        % Generate bit-identical chunked indices independent of BATCH_SIZE / num_workers.
        indices = HERA.run.draw_chunked_indices(s, stream_offset, n_data, start_idx, current_n, rng_chunk_size);
        results_cell{b} = median(vals_clean(indices), 1); %#ok<PFBNS> Single-entry parfor: 1D vector needed for resampling
    end

    bootstat = [results_cell{:}];
    % Lower alpha/2 quantile gives a conservative data-driven practical-relevance threshold.
    thr_val = quantile(bootstat, alpha_level / 2);
end
