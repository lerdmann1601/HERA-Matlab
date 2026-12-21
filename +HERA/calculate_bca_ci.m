function [B_ci, ci_d_all, ci_r_all, z0_d_all, a_d_all, z0_r_all, a_r_all, stability_data_ci, h_fig_bca_global, h_fig_bca_detailed, ...
    h_fig_hist_z0, h_fig_hist_a, h_fig_hist_widths] = ...
    calculate_bca_ci(all_data, d_vals_all, rel_vals_all, pair_idx_all, num_probanden, ...
    config, metric_names, graphics_dir, csv_dir, manual_B, s, styles, lang, ~)
% CALCULATE_BCA_CI - Dynamically finds optimal B and calculates BCa CIs for effect sizes.
%
% Syntax:
%   [B_ci, ci_d_all, ci_r_all, z0_d_all, a_d_all, z0_r_all, a_r_all, stability_data_ci, ...
%    h_fig_bca_global, h_fig_bca_detailed, h_fig_hist_z0, h_fig_hist_a, h_fig_hist_widths] = ...
%   calculate_bca_ci(all_data, d_vals_all, rel_vals_all, pair_idx_all, num_probanden, ...
%   config, metric_names, graphics_dir, csv_dir, manual_B, s, styles, lang, base_name)
%
% Description:
%   This function acts as the main controller for the BCa (Bias-Corrected and Accelerated)
%   Bootstrap confidence interval calculation. It dynamically determines the optimal
%   number of bootstrap samples (B) by analyzing the stability of the CI widths.
%
% Workflow:
%   1. Dynamic determination of the bootstrap count (B):
%      Iterates over B-values sequentially. For each B, stability trials are
%      executed in parallel (`parfor`) with memory-aware batch sizing.
%      checks convergence via `check_convergence` or `find_elbow_point`.
%   2. Creation of the convergence plot:
%      Calls `HERA.plot.bca_convergence` to generate global and detailed stability plots.
%   3. Final calculation of BCa confidence intervals:
%      Calculates the final CIs for Cliff's Delta and the relative difference using the
%      determined optimal B-value. This step is parallelized and uses 'config.system.target_memory'
%      for memory-aware batching.
%   4. Calculation and output of correction factors:
%      Summarizes the bias correction (z0) and skewness correction (a) and exports
%      them to a CSV file.
%   5. Generation of distribution plots:
%      Calls `HERA.plot.bca_distributions` to create histograms for z0, a, and CI widths.
% Generated outputs can be disabled via `config.create_reports`, `config.create_csvs` and `config.quiet_mode`.
%
% BCa Fallback Mechanisms (Numerical Stability):
%   To guarantee uninterrupted execution during extreme bootstrap samples, HERA utilizes a stepwise fallback strategy.
%   - Step 1 (Primary): Bias-Corrected and accelerated (BCa) interval.
%   - Step 2 (Loss of Bias): If bias correction z_0 encounters a singularity, HERA sets z_0 = 0.
%     This safely disables bias correction while preserving the acceleration (a) adjustment.
%   - Step 3 (Full Fallback): If the final percentiles (a_1, a_2) evaluate to NaN,
%     HERA falls back to standard, unadjusted Percentile intervals (\alpha/2 and 1-\alpha/2).
%
% Inputs:
%   all_data      - Cell array with the data matrices for each metric (1, 2, or 3 cells).
%   d_vals_all    - Matrix of the original Cliff's Delta effect sizes.
%   rel_vals_all  - Matrix of the original relative differences.
%   pair_idx_all  - Matrix of the indices for all pairwise comparisons.
%   num_probanden - Number of subjects.
%   config        - Struct containing configuration parameters (esp. config.bootstrap_ci
%                   and optional config.system limits/RAM settings).
%   metric_names  - Cell array with the names of the metrics (1, 2, or 3 names).
%   graphics_dir  - Path to the output folder for graphics.
%   csv_dir       - Path to the output folder for CSV files.
%   manual_B      - (Optional) Manually set number of bootstrap repetitions (B).
%   s             - Random number stream for reproducibility.
%   styles        - Struct with plot styling information.
%   lang          - Language pack struct.
%   ~             - (Unused, kept for backward compatibility; previously base_name).
%
% Outputs:
%   B_ci               - Optimally determined number of bootstrap samples.
%   ci_d_all           - 3D array of the BCa CI for Cliff's Delta.
%   ci_r_all           - 3D array of the BCa CI for the relative difference.
%   z0_d_all, a_d_all  - Matrices of correction factors (z0, a) for Cliff's Delta.
%   z0_r_all, a_r_all  - Matrices of correction factors (z0, a) for Rel. Diff.
%   stability_data_ci  - Struct with convergence curve data for JSON export.
%   h_fig_bca_global   - Handle of the global convergence graphic.
%   h_fig_bca_detailed - Handle of the detailed convergence graphic.
%   h_fig_hist_z0      - Handle of the z0 distribution graphic.
%   h_fig_hist_a       - Handle of the a distribution graphic.
%   h_fig_hist_widths  - Handle of the CI width distribution graphic.
%
% Author: Lukas von Erdmannsdorff

arguments
    all_data (1,:) cell
    d_vals_all
    rel_vals_all
    pair_idx_all
    num_probanden (1,1) double
    config (1,1) struct
    metric_names (1,:) cell
    graphics_dir (1,1) string
    csv_dir (1,1) string
    manual_B
    s
    styles (1,1) struct
    lang (1,1) struct
    ~
end

% Extract system limits safely (pass [] if missing/default)
jack_vec_limit = [];
if isfield(config, 'system') && isfield(config.system, 'jack_vec_limit')
    jack_vec_limit = config.system.jack_vec_limit;
end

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
if ~isfield(config, 'create_csvs'), write_csv = ~quiet_mode; end % Default for backward compatibility

%% 1. Dynamic determination of the optimal bootstrap count (B)
% Iteratively tests increasing B-values until the CI widths stabilize.
%
% Workflow:
%   a) Iterate sequentially over B-values (B_start:B_step:B_end).
%   b) Iterate sequentially over each effect type (Metric x [Delta, RelDiff]).
%   c) Parallelize stability trials: Execute n_trials in parallel using `parfor`.
%      This ensures maximum CPU utilization even with few metrics.
%   d) Convergence detection: Uses HERA.stats.check_convergence to detect plateau.
%   e) Fallback: If no convergence, uses HERA.stats.find_elbow_point.
%
% RNG Strategy:
%   - Deterministic substream assignment: (metric_idx - 1) * trial_stride + trial_idx
%     where trial_stride = max(1000, n_trials + 10) prevents cross-metric collisions.
%   - Ensures reproducibility at the trial level independent of parallel execution order.
%
% Initialization of parameters from the configuration structure.
alpha_level = 1 - config.ci_level;
num_pairs = size(pair_idx_all, 1);
num_metrics = numel(metric_names); % Get dynamic number of metrics
ts = config.timestamp;

% Preparation of variables for the parfor loops
p_pair_idx_all = pair_idx_all;
p_all_data = all_data;
p_d_vals_all = d_vals_all;
p_rel_vals_all = rel_vals_all;
has_precalc_a = false;
precalc_a = [];

if ~isempty(manual_B)
    B_ci = max(1, round(double(manual_B)));
    % Assign empty handles for the plot outputs that are skipped
    h_fig_bca_global = gobjects(0);
    h_fig_bca_detailed = gobjects(0);
    stability_data_ci = []; % No stability analysis performed
    if ~quiet_mode
        fprintf(['\n' lang.bca.manual_b_info '\n'], B_ci);
    end
    % Jumps directly to the final calculation in Section 3.
else
    % Extracts the configuration for this analysis step.
    cfg_ci = config.bootstrap_ci;
    % Checks if the robust convergence check (with smoothing) should be used.
    use_robust_convergence_ci = isfield(cfg_ci, 'smoothing_window') && ~isempty(cfg_ci.smoothing_window) ...
        && isfield(cfg_ci, 'convergence_streak_needed') && ~isempty(cfg_ci.convergence_streak_needed);

    % Console output to inform the user about the process.
    if ~quiet_mode
        fprintf(['\n' lang.bca.searching_optimal_b '\n']);
    end
    if ~quiet_mode
        if use_robust_convergence_ci
            fprintf([lang.bca.primary_criterion '\n'])
            fprintf([lang.bca.robust_convergence_info '\n'], ...
                cfg_ci.smoothing_window, ...
                cfg_ci.convergence_streak_needed, ...
                cfg_ci.convergence_tolerance * 100, ...
                cfg_ci.min_steps_for_convergence_check, ...
                cfg_ci.B_end);
        else
            fprintf([lang.bca.simple_convergence_info '\n'], ...
                cfg_ci.convergence_tolerance * 100, ...
                cfg_ci.min_steps_for_convergence_check, ...
                cfg_ci.B_end);
        end
        fprintf([lang.bca.secondary_criterion '\n']);
    end

    % Preparation of variables for the parfor loop and stability analysis.
    B_vector_ci = cfg_ci.B_start:cfg_ci.B_step:cfg_ci.B_end;
    % Stability matrix is dynamically sized based on num_metrics
    stability_matrix_ci = NaN(2, num_metrics, numel(B_vector_ci));
    final_i_ci = 0;
    converged_ci = false;

    overall_stability_ci = NaN(1, numel(B_vector_ci));

    % temp vector is now sized
    temp_stability_ci_vector = zeros(1, num_metrics * 2);

    % Pre-calculate Jackknife 'a' values for all pairs and metrics to avoid redundancy in B-loop.
    % Dimensions: [num_pairs, num_metrics * 2] (Delta 1..M, Rel 1..M)
    precalc_a = zeros(num_pairs, num_metrics * 2);

    % --- Optimization for Jackknife Calculation ---
    % Empirical benchmark (M1 MBP,Dec 2025) determined N ~ 300-400 as the crossover point
    % where parallel execution becomes faster than serial execution on typical systems.
    % Setting a conservative threshold to ensure overhead does not degrade performance
    % on low-core machines.
    if isfield(config, 'system') && isfield(config.system, 'jack_parfor_thr')
        MIN_N_FOR_PARFOR = config.system.jack_parfor_thr;
    else
        MIN_N_FOR_PARFOR = 300;
    end

    % --- Pre-compute data and Jackknife for all pairs ---
    % Hybrid Parallelization Strategy:
    % - N > MIN_N_FOR_PARFOR: Use parfor (Compute bound, parallelism wins)
    % - N <= MIN_N_FOR_PARFOR: Use for (Overhead bound, serial wins)
    parfor_limit_pre = HERA.run.get_parfor_limit(config);
    if num_probanden > MIN_N_FOR_PARFOR
        % --- Parallel Execution (High Scaling) ---
        % Slice metric matrices directly by m_pre (zero-copy CoW on client) so each worker receives only its matrix.
        pre_metric_data = [p_all_data, p_all_data];
        parfor (m_pre = 1:(num_metrics * 2), parfor_limit_pre)
            is_delta_pre = m_pre <= num_metrics;
            metric_mat_pre = pre_metric_data{m_pre};

            % Check for NaNs once for this metric
            has_nans_metric = any(isnan(metric_mat_pre), 'all');

            col_a = zeros(num_pairs, 1);

            for k_pre = 1:num_pairs
                idx1 = p_pair_idx_all(k_pre, 1); %#ok<PFBNS> Small pair index matrix needed by all tasks
                idx2 = p_pair_idx_all(k_pre, 2);
                data_x = metric_mat_pre(:, idx1);
                data_y = metric_mat_pre(:, idx2);

                % Pairwise NaN exclusion.
                if has_nans_metric
                    valid = ~isnan(data_x) & ~isnan(data_y);
                    data_x_clean = data_x(valid);
                    data_y_clean = data_y(valid);
                    n_valid = sum(valid);
                else
                    data_x_clean = data_x;
                    data_y_clean = data_y;
                    n_valid = num_probanden;
                end

                if n_valid < 3
                    col_a(k_pre) = 0;
                    continue;
                end

                % Pre-compute Jackknife + Acceleration.
                if is_delta_pre
                    [~, a_val] = HERA.stats.jackknife(data_x_clean, data_y_clean, 'delta', jack_vec_limit, delta_mat_limit);
                else
                    [~, a_val] = HERA.stats.jackknife(data_x_clean, data_y_clean, 'rel', jack_vec_limit, delta_mat_limit);
                end
                col_a(k_pre) = a_val;
            end
            precalc_a(:, m_pre) = col_a;
        end

    else
        % --- Serial Execution (Low Overhead) ---
        for m_pre = 1:(num_metrics * 2)
            is_delta_pre = m_pre <= num_metrics;
            actual_metric_pre = mod(m_pre-1, num_metrics) + 1;

            % Check for NaNs once for this metric
            has_nans_metric = any(isnan(p_all_data{actual_metric_pre}), 'all');

            for k_pre = 1:num_pairs
                idx1 = p_pair_idx_all(k_pre, 1);
                idx2 = p_pair_idx_all(k_pre, 2);
                data_x = p_all_data{actual_metric_pre}(:, idx1);
                data_y = p_all_data{actual_metric_pre}(:, idx2);

                % Pairwise NaN exclusion.
                if has_nans_metric
                    valid = ~isnan(data_x) & ~isnan(data_y);
                    data_x_clean = data_x(valid);
                    data_y_clean = data_y(valid);
                    n_valid = sum(valid);
                else
                    data_x_clean = data_x;
                    data_y_clean = data_y;
                    n_valid = num_probanden;
                end

                if n_valid < 3
                    precalc_a(k_pre, m_pre) = 0;
                    continue;
                end

                % Pre-compute Jackknife + Acceleration (using updated API).
                if is_delta_pre
                    [~, a_val] = HERA.stats.jackknife(data_x_clean, data_y_clean, 'delta', jack_vec_limit, delta_mat_limit);
                else
                    [~, a_val] = HERA.stats.jackknife(data_x_clean, data_y_clean, 'rel', jack_vec_limit, delta_mat_limit);
                end
                precalc_a(k_pre, m_pre) = a_val;
            end
        end
    end
    has_precalc_a = true;

    % Main loop: Iterates over different numbers of bootstrap samples (B).
    for i = 1:numel(B_vector_ci)
        B_ci_current = B_vector_ci(i);
        if ~quiet_mode
            fprintf([' -> ' lang.bca.checking_stability '\n'], B_ci_current, cfg_ci.n_trials);
        end
        % Reset temp vector for each B value
        temp_stability_ci_vector(:) = 0;

        % --- Parallel Worker Limit ---
        % Limits the number of workers if config.num_workers is set, otherwise utilizes the full pool.
        parfor_limit = HERA.run.get_parfor_limit(config);

        % Loop over metrics and effect types
        for metric_idx = 1:(num_metrics * 2)

            % Logic to determine effect type and metric index
            is_delta = metric_idx <= num_metrics;
            actual_metric_idx = mod(metric_idx-1, num_metrics) + 1;
            stability_all_pairs = zeros(num_pairs, 1);

            % Loop over all dataset pairs (Sequential)
            for k = 1:num_pairs
                idx1=p_pair_idx_all(k,1); idx2=p_pair_idx_all(k,2);
                % Access data using dynamic index
                data_x_orig=p_all_data{actual_metric_idx}(:,idx1);
                data_y_orig=p_all_data{actual_metric_idx}(:,idx2);

                % Check for NaNs once per pair (checking original data once is enough)
                has_nans = any(isnan(data_x_orig)) || any(isnan(data_y_orig));
                if has_nans
                    % Pairwise pre-filtering before resampling (consistent with Phase 3)
                    valid_mask = ~isnan(data_x_orig) & ~isnan(data_y_orig);
                    data_x_boot = data_x_orig(valid_mask);
                    data_y_boot = data_y_orig(valid_mask);
                    n_boot = sum(valid_mask);
                else
                    data_x_boot = data_x_orig;
                    data_y_boot = data_y_orig;
                    n_boot = num_probanden;
                end

                % Retrieve pre-calculated 'a'
                a = precalc_a(k, metric_idx);

                % Pre-calculate values needed for inner loop to avoid overhead
                % Access effect size using dynamic index
                if is_delta, theta_hat = p_d_vals_all(k, actual_metric_idx);
                else, theta_hat = p_rel_vals_all(k, actual_metric_idx); end

                if n_boot < 2 || isnan(theta_hat)
                    stability_all_pairs(k) = NaN;
                    continue;
                end

                ci_widths_trial = zeros(double(int32(round(cfg_ci.n_trials))), 1);

                % --- Pre-Calculation of Safety Batching Parameters ---
                % Workflow (Memory Safety):
                %   a) Memory-aware batch sizing: Splits B into chunks if RAM is tight.
                %   b) Vectorized Bootstrap: Each batch computed efficiently.
                %   c) Aggregation: Prevents OOM errors for large N.
                %
                % RNG Strategy:
                %   - Preserves bit-perfect sequences via column-wise randi generation.

                % Dynamic batch sizing (accounts for 3D matrix footprint in cliffs_delta when n^2 < delta_mat_limit)
                bytes_per_double = 8;
                bytes_per_int = 4;
                if is_delta && (n_boot * n_boot < eff_delta_mat_limit)
                    delta_3d_bytes = 2 * n_boot * n_boot; % Two logical (n x n x B) arrays in cliffs_delta
                else
                    delta_3d_bytes = 0;
                end
                bytes_per_sample = (n_boot * bytes_per_int) + ... % Bootstrap indices
                    (n_boot * 2 * bytes_per_double) + ...         % Temp boot_x/boot_y
                    delta_3d_bytes + ...                          % 3D cliffs_delta workspace
                    bytes_per_double;                             % boot_stats result

                % Use helper to determine batch size
                [BATCH_SIZE_PAR, num_batches_par] = HERA.run.get_batch_config(config, B_ci_current, bytes_per_sample);

                % --- Inner Parallel Loop (Trials) ---
                % Parallelizes the bootstrap trials to ensure maximum core utilization.
                n_trials_int = double(int32(round(cfg_ci.n_trials)));
                trial_stride = max(1000, n_trials_int + 10);
                parfor (t = 1:n_trials_int, double(int32(round(parfor_limit))))
                    % RNG: Deterministic substream based on EffectType and Trial index.
                    s_worker = s;
                    s_worker.Substream = (metric_idx - 1) * trial_stride + t;

                    % Initialize accumulation vectors
                    boot_stats = zeros(1, B_ci_current);

                    for b_loc = 1:num_batches_par
                        start_idx_loc = (b_loc - 1) * BATCH_SIZE_PAR + 1;
                        end_idx_loc = min(b_loc * BATCH_SIZE_PAR, B_ci_current);
                        current_n_loc = end_idx_loc - start_idx_loc + 1;

                        % Generate bootstrap indices for this batch [n_boot x Batch]
                        boot_indices = randi(s_worker, n_boot, [n_boot, current_n_loc], 'int32');

                        % Direct indexing on pairwise-clean data (bit-identical fast path)
                        boot_x = data_x_boot(boot_indices); %#ok<PFBNS> Full 1D vector required for bootstrap resampling
                        boot_y = data_y_boot(boot_indices); %#ok<PFBNS> Full 1D vector required for bootstrap resampling

                        if is_delta
                            batch_res = HERA.stats.cliffs_delta(boot_x, boot_y, delta_mat_limit);
                        else
                            batch_res = HERA.stats.relative_difference(boot_x, boot_y);
                        end

                        boot_stats(start_idx_loc:end_idx_loc) = batch_res;
                    end

                    % Calculate BCa correction factors (z0 for bias):
                    % If z0 is non-finite (e.g., all samples on one side of theta_hat),
                    % we set z0 = 0 to disable bias correction but retain acceleration (a).
                    z0 = norminv(sum(boot_stats < theta_hat) / B_ci_current);
                    if ~isfinite(z0), z0 = 0; end

                    % Calculate BCa correction factors (a for acceleration):
                    % Guard against pole crossings (1 - a*(z0 + z_k) <= 0), non-finite
                    % values, or inverted quantiles by falling back to standard percentiles.
                    z1 = norminv(alpha_level / 2); z2 = norminv(1 - alpha_level / 2);
                    denom1 = 1 - a * (z0 + z1);
                    denom2 = 1 - a * (z0 + z2);
                    if denom1 <= 0 || ~isfinite(denom1)
                        a1 = alpha_level / 2;
                    else
                        a1 = normcdf(z0 + (z0 + z1) / denom1);
                    end
                    if denom2 <= 0 || ~isfinite(denom2)
                        a2 = 1 - alpha_level / 2;
                    else
                        a2 = normcdf(z0 + (z0 + z2) / denom2);
                    end
                    if isnan(a1) || isnan(a2) || a1 > a2
                        a1 = alpha_level / 2;
                        a2 = 1 - alpha_level / 2;
                    end

                    % Read confidence interval from the sorted bootstrap distribution and save the width.
                    sorted_boots = sort(boot_stats);
                    idx_lo = min(B_ci_current, max(1, floor(B_ci_current * a1)));
                    idx_hi = min(B_ci_current, max(1, ceil(B_ci_current * a2)));
                    ci_lower = sorted_boots(idx_lo);
                    ci_upper = sorted_boots(idx_hi);
                    ci_widths_trial(t) = ci_upper - ci_lower;
                end

                % Calculate stability as a relative dispersion measure (IQR / Median) of the CI widths.
                med_w = median(ci_widths_trial); iqr_w = iqr(ci_widths_trial);
                if med_w == 0
                    if iqr_w == 0
                        stability_all_pairs(k) = 0;
                    else
                        stability_all_pairs(k) = Inf;
                    end
                else
                    stability_all_pairs(k) = iqr_w / abs(med_w);
                end
            end
            % Median of the stability values over all pairs as a measure for the current metric.
            temp_stability_ci_vector(metric_idx) = median(stability_all_pairs, 'omitnan');
        end
        % Save the stability values for each metric and effect size.
        stability_matrix_ci(1, :, i) = temp_stability_ci_vector(1:num_metrics);
        stability_matrix_ci(2, :, i) = temp_stability_ci_vector(num_metrics+1 : num_metrics*2);
        final_i_ci = i;

        % Save the average stability value for the overall convergence check.
        overall_stability_ci(i) = mean(stability_matrix_ci(:, :, i), 'all', 'omitnan');

        % Convergence check via Helper Function
        [converged_ci, stats] = HERA.stats.check_convergence(overall_stability_ci(1:i), cfg_ci);

        rel_imp = stats.improvement;

        % Logging
        if ~quiet_mode
            if use_robust_convergence_ci
                % Only print if enough steps have passed for logic to kick in
                if ~isnan(rel_imp)
                    if abs(rel_imp) < cfg_ci.convergence_tolerance
                        fprintf(['    ' lang.bca.convergence_run_info '\n'],...
                            rel_imp * 100, stats.streak, cfg_ci.convergence_streak_needed);
                    else
                        fprintf(['    ' lang.bca.stability_change_info '\n'], rel_imp * 100);
                    end

                    if converged_ci
                        fprintf([lang.bca.convergence_reached '\n'], rel_imp * 100);
                        fprintf([lang.bca.stable_runs_info '\n'], cfg_ci.convergence_streak_needed);
                    end
                end
            else
                % Simple method
                if i >= cfg_ci.min_steps_for_convergence_check
                    if ~isnan(rel_imp)
                        fprintf(['    ' lang.bca.stability_change_info '\n'], rel_imp * 100);
                    end
                    if converged_ci
                        fprintf([lang.bca.convergence_reached '\n'], rel_imp * 100);
                    end
                end
            end
        end

        if converged_ci
            break; % Break the loop if convergence is reached.
        end
    end % End of the for-loop for stability check.

    % Final B-value determination
    B_tested_vector_ci = B_vector_ci(1:final_i_ci);
    overall_stability_ci_plotted = overall_stability_ci(1:final_i_ci);

    elbow_indices = [];
    if converged_ci
        % If converged, the last tested B-value is used.
        selected_B_ci = B_tested_vector_ci(end);
        if ~quiet_mode
            fprintf([lang.bca.convergence_result '\n'], selected_B_ci);
        end
    else
        % Otherwise, finding 'elbow' via Helper Function
        if ~quiet_mode
            fprintf([lang.bca.elbow_analysis_info '\n']);
        end

        % Prepare curves matrix for the helper (steps x curves)
        num_curves = num_metrics * 2;
        curves_matrix = zeros(final_i_ci, num_curves);
        for k_sv = 1:num_metrics
            curves_matrix(:, k_sv) = squeeze(stability_matrix_ci(1, k_sv, 1:final_i_ci));
            curves_matrix(:, k_sv + num_metrics) = squeeze(stability_matrix_ci(2, k_sv, 1:final_i_ci));
        end

        [selected_B_ci, elbow_indices] = HERA.stats.find_elbow_point(B_tested_vector_ci, curves_matrix);
        if ~quiet_mode
            fprintf([lang.bca.elbow_result '\n'], selected_B_ci);
        end
    end

    % Store stability data for JSON export
    stability_data_ci = struct();
    stability_data_ci.B_vector = B_tested_vector_ci;
    stability_data_ci.global_stability = overall_stability_ci_plotted;
    stability_data_ci.detailed_stability = stability_matrix_ci(:, :, 1:final_i_ci);
    stability_data_ci.converged = converged_ci;
    stability_data_ci.elbow_indices = elbow_indices;
    % Ensure selected_B_ci is a valid integer for parfor
    selected_B_ci = round(selected_B_ci);
    B_ci = selected_B_ci;

    %% 2. Generate graphics to visualize the convergence analysis via Helper
    h_fig_bca_global = gobjects(0);
    h_fig_bca_detailed = gobjects(0);

    if isfield(config, 'create_reports') && config.create_reports
        [h_fig_bca_global, h_fig_bca_detailed] = HERA.plot.bca_convergence(...
            B_tested_vector_ci, overall_stability_ci_plotted, stability_matrix_ci(:, :, 1:final_i_ci), ...
            selected_B_ci, config, metric_names, graphics_dir, styles, lang, elbow_indices);
    end
end

%% 3. Final calculation of BCa confidence intervals with optimal B_ci
% Calculates the final BCa confidence intervals for all pairs and metrics.
%
% Workflow:
%   a) Pre-compute deterministic components: Jackknife and acceleration factor 'a'
%      are calculated once per pair (reproducible, independent of B).
%   b) Memory-aware batch sizing: Splits B into RAM-safe physical batches aligned to rng_chunk_size.
%   c) Parallel bootstrap over batches: Draws indices via HERA.run.draw_chunked_indices so
%      every bootstrap column maps to a fixed logical RNG chunk independent of batch size or worker count.
%   d) Aggregation: Combines batch results and calculates BCa intervals serially.
%
% RNG Strategy:
%   - Fixed substream per (metric, pair, logical_chunk): pair_offset + chunk_id
%   - metric_base_offset = OFFSET_BASE_CI + phase1_span_ci + (metric_idx - 1) * num_pairs * chunk_stride_ci
%   - Fixed chunk_stride_ci (100000) decouples substreams from num_batches and guarantees
%     hardware-independent bit-identity across all batch sizes and worker counts.
%
% Initialization of the output matrices.
ci_d_all = NaN(num_pairs, 2, num_metrics);
ci_r_all = NaN(num_pairs, 2, num_metrics);
z0_d_all = NaN(num_pairs, num_metrics);
a_d_all = NaN(num_pairs, num_metrics);
z0_r_all = NaN(num_pairs, num_metrics);
a_r_all = NaN(num_pairs, num_metrics);

% Determine base offset and disjoint substream strides (independent of num_batches / hardware)
if isfield(config, 'bootstrap_seed_offset') && ~isempty(config.bootstrap_seed_offset)
    OFFSET_BASE_CI = double(config.bootstrap_seed_offset);
else
    OFFSET_BASE_CI = 1000;
end
n_trials_ci = 30;
if isfield(config, 'bootstrap_ci') && isfield(config.bootstrap_ci, 'n_trials') ...
        && ~isempty(config.bootstrap_ci.n_trials)
    n_trials_ci = double(config.bootstrap_ci.n_trials);
end
phase1_span_ci = 2 * num_metrics * max(1000, round(n_trials_ci) + 10);
chunk_stride_ci = 100000;
parfor_limit_final = HERA.run.get_parfor_limit(config);

% --- Optimization for Jackknife Calculation ---
% Empirical benchmark (M1 MBP,Dec 2025) determined N ~ 300-400 as the crossover point
% where parallel execution becomes faster than serial execution on typical systems.
% Setting a conservative threshold to ensure overhead does not degrade performance
% on low-core machines.
if isfield(config, 'system') && isfield(config.system, 'jack_parfor_thr')
    MIN_N_FOR_PARFOR = config.system.jack_parfor_thr;
else
    MIN_N_FOR_PARFOR = 300;
end

% Loop over the metrics for the final calculation.
for metric_idx = 1:num_metrics
    if ~quiet_mode
        fprintf(lang.bca.calculating_final_ci, metric_names{metric_idx});
    end

    % Check for NaNs once for the entire metric (Once before pair loop)
    has_nans_metric = any(isnan(p_all_data{metric_idx}), 'all');

    % --- Pre-compute data and Jackknife for all pairs ---
    % Hybrid Parallelization Strategy:
    % - If precalc_a is available from Section 1 (automatic B mode), reuse acceleration factors directly.
    % - Otherwise (manual B mode):
    %   * N > MIN_N_FOR_PARFOR: Use parfor (Compute bound, parallelism wins)
    %   * N <= MIN_N_FOR_PARFOR: Use for (Overhead bound, serial wins)
    pair_data_x = cell(num_pairs, 1);
    pair_data_y = cell(num_pairs, 1);
    pair_n_valid = zeros(num_pairs, 1);
    pair_theta_hat_d = zeros(num_pairs, 1);
    pair_theta_hat_r = zeros(num_pairs, 1);
    pair_a_d = zeros(num_pairs, 1);
    pair_a_r = zeros(num_pairs, 1);

    % Prepare sliced inputs for parallel/serial execution
    sliced_pair_idx = p_pair_idx_all;
    sliced_d_vals = p_d_vals_all(:, metric_idx);
    sliced_rel_vals = p_rel_vals_all(:, metric_idx);
    sliced_all_data = p_all_data{metric_idx};

    if has_precalc_a
        % --- Reuse Pre-Calculated Jackknife Acceleration (from Stability Phase) ---
        sliced_precalc_a_d = precalc_a(:, metric_idx);
        sliced_precalc_a_r = precalc_a(:, metric_idx + num_metrics);

        for k = 1:num_pairs
            i = sliced_pair_idx(k, 1);
            j = sliced_pair_idx(k, 2);
            data_x_orig = sliced_all_data(:, i);
            data_y_orig = sliced_all_data(:, j);

            % Pairwise NaN exclusion.
            if has_nans_metric
                valid_mask = ~isnan(data_x_orig) & ~isnan(data_y_orig);
                pair_data_x{k} = data_x_orig(valid_mask);
                pair_data_y{k} = data_y_orig(valid_mask);
                pair_n_valid(k) = sum(valid_mask);
            else
                pair_data_x{k} = data_x_orig;
                pair_data_y{k} = data_y_orig;
                pair_n_valid(k) = num_probanden;
            end

            if pair_n_valid(k) >= 3
                % Reuse pre-computed acceleration factor 'a' directly.
                pair_a_d(k) = sliced_precalc_a_d(k);
                pair_a_r(k) = sliced_precalc_a_r(k);
                pair_theta_hat_d(k) = sliced_d_vals(k);
                pair_theta_hat_r(k) = sliced_rel_vals(k);
            elseif pair_n_valid(k) == 2
                % Fallback for edge case n_valid == 2 (skipped in Section 1).
                [~, pair_a_d(k)] = HERA.stats.jackknife(pair_data_x{k}, pair_data_y{k}, 'delta', jack_vec_limit, delta_mat_limit);
                [~, pair_a_r(k)] = HERA.stats.jackknife(pair_data_x{k}, pair_data_y{k}, 'rel', jack_vec_limit, delta_mat_limit);
                pair_theta_hat_d(k) = sliced_d_vals(k);
                pair_theta_hat_r(k) = sliced_rel_vals(k);
            end
        end
    elseif num_probanden > MIN_N_FOR_PARFOR
        % --- Parallel Execution (High Scaling, Manual B Mode) ---
        parfor (k = 1:num_pairs, parfor_limit_final)
            pair_k = sliced_pair_idx(k, :);
            i = pair_k(1);
            j = pair_k(2);
            data_x_orig = sliced_all_data(:, i); %#ok<PFBNS> Single-entry parfor: arbitrary columns accessed per pair
            data_y_orig = sliced_all_data(:, j);

            % Pairwise NaN exclusion.
            if has_nans_metric
                valid_mask = ~isnan(data_x_orig) & ~isnan(data_y_orig);
                pair_data_x{k} = data_x_orig(valid_mask);
                pair_data_y{k} = data_y_orig(valid_mask);
                pair_n_valid(k) = sum(valid_mask);
            else
                pair_data_x{k} = data_x_orig;
                pair_data_y{k} = data_y_orig;
                pair_n_valid(k) = num_probanden;
            end

            if pair_n_valid(k) >= 2
                % Pre-compute Jackknife + Acceleration (using updated API).
                [~, pair_a_d(k)] = HERA.stats.jackknife(pair_data_x{k}, pair_data_y{k}, 'delta', jack_vec_limit, delta_mat_limit);
                [~, pair_a_r(k)] = HERA.stats.jackknife(pair_data_x{k}, pair_data_y{k}, 'rel', jack_vec_limit, delta_mat_limit);

                % Store original effect sizes.
                pair_theta_hat_d(k) = sliced_d_vals(k);
                pair_theta_hat_r(k) = sliced_rel_vals(k);
            end
        end
    else
        % --- Serial Execution (Low Overhead, Manual B Mode) ---
        for k = 1:num_pairs
            i = sliced_pair_idx(k, 1);
            j = sliced_pair_idx(k, 2);
            data_x_orig = sliced_all_data(:, i);
            data_y_orig = sliced_all_data(:, j);

            % Pairwise NaN exclusion.
            if has_nans_metric
                valid_mask = ~isnan(data_x_orig) & ~isnan(data_y_orig);
                pair_data_x{k} = data_x_orig(valid_mask);
                pair_data_y{k} = data_y_orig(valid_mask);
                pair_n_valid(k) = sum(valid_mask);
            else
                pair_data_x{k} = data_x_orig;
                pair_data_y{k} = data_y_orig;
                pair_n_valid(k) = num_probanden;
            end

            if pair_n_valid(k) >= 2
                % Pre-compute Jackknife + Acceleration (using updated API).
                [~, pair_a_d(k)] = HERA.stats.jackknife(pair_data_x{k}, pair_data_y{k}, 'delta', jack_vec_limit, delta_mat_limit);
                [~, pair_a_r(k)] = HERA.stats.jackknife(pair_data_x{k}, pair_data_y{k}, 'rel', jack_vec_limit, delta_mat_limit);

                % Store original effect sizes.
                pair_theta_hat_d(k) = sliced_d_vals(k);
                pair_theta_hat_r(k) = sliced_rel_vals(k);
            end
        end
    end

    % --- Memory-aware batch sizing for bootstrap ---
    max_n_valid = max(pair_n_valid);
    if max_n_valid < 2, max_n_valid = 2; end

    % Use helper to determine RAM-safe batch size and logical RNG chunk size (Final Phase)
    bytes_per_double = 8;
    bytes_per_int = 4;
    if max_n_valid * max_n_valid < eff_delta_mat_limit
        delta_3d_bytes = 2 * max_n_valid * max_n_valid; % Two logical (n x n x B) arrays in cliffs_delta
    else
        delta_3d_bytes = 0;
    end
    bytes_per_sample = (max_n_valid * bytes_per_int) + ...  % Bootstrap indices
        (max_n_valid * 2 * bytes_per_double) + ...          % Temp boot_x/boot_y
        delta_3d_bytes + ...                                % 3D cliffs_delta workspace
        bytes_per_double;                                   % boot_stats result

    [BATCH_SIZE, num_batches, rng_chunk_size] = HERA.run.get_batch_config(config, B_ci, bytes_per_sample);

    % Fixed substream base for this metric (independent of num_batches and hardware)
    metric_base_offset = OFFSET_BASE_CI + phase1_span_ci + (metric_idx - 1) * num_pairs * chunk_stride_ci;

    % --- Parallel bootstrap computation over batches ---
    % Each batch computes a portion of the B bootstrap samples with chunk-aligned RNG.
    boot_d_all = cell(num_pairs, 1);
    boot_r_all = cell(num_pairs, 1);
    for k = 1:num_pairs
        boot_d_all{k} = zeros(1, B_ci);
        boot_r_all{k} = zeros(1, B_ci);
    end

    % Pre-allocate sliced output variables for parfor
    boot_d_all_batch = cell(num_batches, 1);
    boot_r_all_batch = cell(num_batches, 1);

    parfor (b = 1:num_batches, parfor_limit_final)
        % Determine batch range.
        start_idx = (b - 1) * BATCH_SIZE + 1;
        end_idx = min(b * BATCH_SIZE, B_ci);
        batch_B = end_idx - start_idx + 1;

        % Local storage for this batch.
        batch_d = cell(num_pairs, 1);
        batch_r = cell(num_pairs, 1);

        for k = 1:num_pairs
            if pair_n_valid(k) < 2 %#ok<PFBNS> Single-entry batch parfor: each batch processes all pairs
                batch_d{k} = NaN(1, batch_B);
                batch_r{k} = NaN(1, batch_B);
                continue;
            end

            n_valid = pair_n_valid(k);
            data_x = pair_data_x{k}; %#ok<PFBNS> Single-entry batch parfor: each batch processes all pairs
            data_y = pair_data_y{k}; %#ok<PFBNS> Single-entry batch parfor: each batch processes all pairs

            % Generate hardware-independent chunked bootstrap indices for pair k.
            pair_offset = metric_base_offset + (k - 1) * chunk_stride_ci;
            boot_indices = HERA.run.draw_chunked_indices(s, pair_offset, n_valid, start_idx, batch_B, rng_chunk_size);
            boot_x = data_x(boot_indices);
            boot_y = data_y(boot_indices);

            % Serial: Calculate effect sizes for this bootstrap sample.
            batch_d{k} = HERA.stats.cliffs_delta(boot_x, boot_y, delta_mat_limit);
            batch_r{k} = HERA.stats.relative_difference(boot_x, boot_y);
        end

        % Return batch results (will be aggregated outside parfor).
        boot_d_all_batch{b} = batch_d;
        boot_r_all_batch{b} = batch_r;
    end

    % --- Aggregate batch results ---
    for b = 1:num_batches
        start_idx = (b - 1) * BATCH_SIZE + 1;
        end_idx = min(b * BATCH_SIZE, B_ci);
        for k = 1:num_pairs
            boot_d_all{k}(start_idx:end_idx) = boot_d_all_batch{b}{k};
            boot_r_all{k}(start_idx:end_idx) = boot_r_all_batch{b}{k};
        end
    end

    % --- Calculate BCa intervals from aggregated bootstrap distributions ---
    temp_ci_d = NaN(num_pairs, 2);
    temp_ci_r = NaN(num_pairs, 2);
    temp_z0_d = NaN(num_pairs, 1);
    temp_a_d = NaN(num_pairs, 1);
    temp_z0_r = NaN(num_pairs, 1);
    temp_a_r = NaN(num_pairs, 1);

    z1 = norminv(alpha_level / 2);
    z2 = norminv(1 - alpha_level / 2);

    for k = 1:num_pairs
        if pair_n_valid(k) < 2
            continue;
        end

        boot_d = boot_d_all{k};
        boot_r = boot_r_all{k};
        theta_hat_d = pair_theta_hat_d(k);
        theta_hat_r = pair_theta_hat_r(k);
        a_d = pair_a_d(k);
        a_r = pair_a_r(k);

        % --- BCa for Cliff's Delta ---
        % If z0 is non-finite, set z0 = 0 (disables bias correction).
        z0_d = norminv(sum(boot_d < theta_hat_d) / B_ci);
        if ~isfinite(z0_d), z0_d = 0; end

        denom1_d = 1 - a_d * (z0_d + z1);
        denom2_d = 1 - a_d * (z0_d + z2);
        if denom1_d <= 0 || ~isfinite(denom1_d)
            a1_d = alpha_level / 2;
        else
            a1_d = normcdf(z0_d + (z0_d + z1) / denom1_d);
        end
        if denom2_d <= 0 || ~isfinite(denom2_d)
            a2_d = 1 - alpha_level / 2;
        else
            a2_d = normcdf(z0_d + (z0_d + z2) / denom2_d);
        end

        % If a1_d/a2_d are NaN or inverted -> Fallback to standard percentiles.
        if isnan(a1_d) || isnan(a2_d) || a1_d > a2_d
            a1_d = alpha_level / 2;
            a2_d = 1 - alpha_level / 2;
        end

        sorted_d = sort(boot_d);
        idx_lo_d = min(B_ci, max(1, floor(B_ci * a1_d)));
        idx_hi_d = min(B_ci, max(1, ceil(B_ci * a2_d)));
        temp_ci_d(k, :) = [sorted_d(idx_lo_d), sorted_d(idx_hi_d)];
        temp_z0_d(k) = z0_d;
        temp_a_d(k) = a_d;

        % --- BCa for Relative Difference ---
        % If z0 is non-finite, set z0 = 0 (disables bias correction).
        z0_r = norminv(sum(boot_r < theta_hat_r) / B_ci);
        if ~isfinite(z0_r), z0_r = 0; end

        denom1_r = 1 - a_r * (z0_r + z1);
        denom2_r = 1 - a_r * (z0_r + z2);
        if denom1_r <= 0 || ~isfinite(denom1_r)
            a1_r = alpha_level / 2;
        else
            a1_r = normcdf(z0_r + (z0_r + z1) / denom1_r);
        end
        if denom2_r <= 0 || ~isfinite(denom2_r)
            a2_r = 1 - alpha_level / 2;
        else
            a2_r = normcdf(z0_r + (z0_r + z2) / denom2_r);
        end

        % If a1_r/a2_r are NaN or inverted -> Fallback to standard percentiles.
        if isnan(a1_r) || isnan(a2_r) || a1_r > a2_r
            a1_r = alpha_level / 2;
            a2_r = 1 - alpha_level / 2;
        end
        sorted_r = sort(boot_r);
        idx_lo_r = min(B_ci, max(1, floor(B_ci * a1_r)));
        idx_hi_r = min(B_ci, max(1, ceil(B_ci * a2_r)));
        temp_ci_r(k, :) = [sorted_r(idx_lo_r), sorted_r(idx_hi_r)];
        temp_z0_r(k) = z0_r;
        temp_a_r(k) = a_r;
    end

    % Transfer the results from the temporary variables to the final output matrices.
    ci_d_all(:, :, metric_idx) = temp_ci_d;
    ci_r_all(:, :, metric_idx) = temp_ci_r;
    z0_d_all(:, metric_idx) = temp_z0_d;
    a_d_all(:, metric_idx) = temp_a_d;
    z0_r_all(:, metric_idx) = temp_z0_r;
    a_r_all(:, metric_idx) = temp_a_r;
end

%% 4. Output of BCa Correction Factors
% Prints a formatted table with the summarized correction factors to the console and saves it to a CSV file.
if ~quiet_mode || write_csv
    HERA.output.save_bca_table(z0_d_all, a_d_all, z0_r_all, a_r_all, metric_names, lang, num_pairs, csv_dir, ts, quiet_mode, write_csv);
end

%% 5. Generate histogram distributions via Helper Function
h_fig_hist_z0 = gobjects(0);
h_fig_hist_a = gobjects(0);
h_fig_hist_widths = gobjects(0);

if isfield(config, 'create_reports') && config.create_reports
    [h_fig_hist_z0, h_fig_hist_a, h_fig_hist_widths] = HERA.plot.bca_distributions(...
        z0_d_all, a_d_all, z0_r_all, a_r_all, ci_d_all, ci_r_all, metric_names, styles, lang, graphics_dir, ts, B_ci);
end

end


