function [B_ci, ci_d_all, ci_r_all, z0_d_all, a_d_all, z0_r_all, a_r_all, stability_data_ci, h_fig_bca_global, h_fig_bca_detailed, ...
    h_fig_hist_z0, h_fig_hist_a, h_fig_hist_widths] = ...
    calculate_bca_ci(all_data, d_vals_all, rel_vals_all, pair_idx_all, num_subjects, ...
    config, metric_names, graphics_dir, csv_dir, manual_B, s, styles, lang, ~)
% CALCULATE_BCA_CI - Dynamically finds optimal B and calculates BCa CIs for effect sizes.
%
% Syntax:
%   [B_ci, ci_d_all, ci_r_all, z0_d_all, a_d_all, z0_r_all, a_r_all, stability_data_ci, ...
%    h_fig_bca_global, h_fig_bca_detailed, h_fig_hist_z0, h_fig_hist_a, h_fig_hist_widths] = ...
%   HERA.calculate_bca_ci(all_data, d_vals_all, rel_vals_all, pair_idx_all, num_subjects, ...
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
%      Checks convergence via `check_convergence` or `find_elbow_point`.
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
%   Generated outputs can be disabled via `config.create_reports`, `config.create_csvs` and `config.quiet_mode`.
%
% BCa Fallback Mechanisms (Numerical Stability):
%   To guarantee uninterrupted execution during extreme bootstrap samples, HERA utilizes a stepwise fallback strategy.
%   - Step 1 (Primary): Bias-Corrected and accelerated (BCa) interval.
%   - Step 2 (Loss of Bias): If bias correction z_0 encounters a singularity, HERA sets z_0 = 0.
%     This safely disables bias correction while preserving the acceleration (a) adjustment.
%   - Step 3 (Full Two-Tail Fallback): If either denominator crosses a pole (1 - a*(z0 + z_k) <= 0),
%     is non-finite, or the adjusted quantiles evaluate to NaN or invert (a1 > a2), HERA falls back
%     symmetrically on BOTH tails to standard, unadjusted Percentile intervals (\alpha/2 and 1-\alpha/2)
%     to prevent mixed-tail coverage distortion. Observed NaN effect sizes skip BCa interval calculation
%     so CI and correction-factor outputs remain NaN rather than producing spurious z_0 = 0 bounds.
%
% Inputs:
%   all_data      - {1 x M} cell array of [n x N] data matrices for each metric (1..M cells).
%   d_vals_all    - [P x M] matrix of the original Cliff's Delta effect sizes.
%   rel_vals_all  - [P x M] matrix of the original relative differences.
%   pair_idx_all  - [P x 2] matrix of the dataset indices for all pairwise comparisons.
%   num_subjects  - (1,1) double: Number of subjects (n).
%   config        - (struct) Configuration parameters (esp. config.bootstrap_ci, config.ci_level,
%                   and optional config.system limits/RAM settings).
%   metric_names  - {1 x M} cell array with the names of the metrics (1..M names).
%   graphics_dir  - (string/char) Path to the output folder for graphics.
%   csv_dir       - (string/char) Path to the output folder for CSV files.
%   manual_B      - (double or []) Optional manually set number of bootstrap repetitions (B).
%   s             - (RandStream) Random number stream for reproducibility.
%   styles        - (struct) Plot styling information from HERA.design.
%   lang          - (struct) Language pack struct from HERA.get_language.
%   ~             - (Unused, kept for backward compatibility; previously base_name).
%
% Outputs:
%   B_ci               - (1,1) double: Optimally determined number of bootstrap samples.
%   ci_d_all           - [P x 2 x M] 3D array of the BCa CI for Cliff's Delta.
%   ci_r_all           - [P x 2 x M] 3D array of the BCa CI for the relative difference.
%   z0_d_all, a_d_all  - [P x M] matrices of correction factors (z0, a) for Cliff's Delta.
%   z0_r_all, a_r_all  - [P x M] matrices of correction factors (z0, a) for Rel. Diff.
%   stability_data_ci  - (struct or []) Convergence curve data for JSON export ([] in manual B mode).
%   h_fig_bca_global   - (handle) Handle of the global convergence graphic.
%   h_fig_bca_detailed - (handle) Handle of the detailed convergence graphic.
%   h_fig_hist_z0      - (handle) Handle of the z0 distribution graphic.
%   h_fig_hist_a       - (handle) Handle of the a distribution graphic.
%   h_fig_hist_widths  - (handle) Handle of the CI width distribution graphic.
%
% Author: Lukas von Erdmannsdorff

arguments
    all_data (1,:) cell
    d_vals_all
    rel_vals_all
    pair_idx_all
    num_subjects (1,1) double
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

% Empirical benchmark (M1 MBP, Dec 2025) determined N ~ 300-400 as the crossover point
% where parallel Jackknife execution beats serial execution on typical systems.
if isfield(config, 'system') && isfield(config.system, 'jack_parfor_thr')
    MIN_N_FOR_PARFOR = config.system.jack_parfor_thr;
else
    MIN_N_FOR_PARFOR = 300;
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
%   b) Parallelize flattened (Metric x EffectType x Trial) tasks in a single `parfor`
%      per B-step (eliminating fine-grained per-pair dispatch overhead while preserving
%      exact trial-level substream reproducibility and reusing clean-metric indices).
%   c) Aggregate CI width dispersion (IQR / Median) per pair and metric.
%   d) Convergence detection: Uses HERA.stats.check_convergence to detect plateau.
%   e) Fallback: If no convergence, uses HERA.stats.find_elbow_point.
%
% RNG Strategy:
%   - Deterministic substream assignment: (metric_idx - 1) * trial_stride + trial_idx
%     where trial_stride = max(1000, n_trials + 10) prevents cross-metric collisions.
%   - Ensures reproducibility at the trial level independent of parallel execution order.
%
% Initialization of parameters from the configuration structure.
ci_level = config.ci_level;
if ~isnumeric(ci_level) || ~isscalar(ci_level) || ~isreal(ci_level) || ~isfinite(ci_level) || ci_level <= 0 || ci_level >= 1
    error('HERA:BCa:InvalidCILevel', '%s', lang.errors.invalid_ci_level);
end
alpha_level = 1 - double(ci_level);
num_pairs = size(pair_idx_all, 1);
num_metrics = numel(metric_names); % Get dynamic number of metrics
% Fall back to current timestamp when called directly without setup_environment.
if isfield(config, 'timestamp') && ~isempty(config.timestamp)
    ts = config.timestamp;
else
    ts = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
end

% Preparation of variables for the parfor loops
p_pair_idx_all = pair_idx_all;
p_all_data = all_data;
p_d_vals_all = d_vals_all;
p_rel_vals_all = rel_vals_all;
has_precalc_a = false;
precalc_a = [];

if ~isempty(manual_B)
    % Validate manual B fail-fast (prevents max(1, NaN) -> 1 silent fallback or Inf crashes).
    if ~isnumeric(manual_B) || ~isscalar(manual_B) || ~isreal(manual_B) || ~isfinite(manual_B) || ...
            manual_B < 1 || manual_B ~= floor(manual_B)
        error('HERA:BCa:InvalidManualB', '%s', lang.errors.invalid_manual_b);
    end
    B_ci = double(manual_B);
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
    % Checks if the robust convergence check (with smoothing) should be used (matches check_convergence).
    use_robust_convergence_ci = isfield(cfg_ci, 'smoothing_window') && ~isempty(cfg_ci.smoothing_window) && ...
        isnumeric(cfg_ci.smoothing_window) && isscalar(cfg_ci.smoothing_window) && ...
        isreal(cfg_ci.smoothing_window) && isfinite(cfg_ci.smoothing_window) && cfg_ci.smoothing_window > 0 && ...
        isfield(cfg_ci, 'convergence_streak_needed') && ~isempty(cfg_ci.convergence_streak_needed) && ...
        isnumeric(cfg_ci.convergence_streak_needed) && isscalar(cfg_ci.convergence_streak_needed) && ...
        isreal(cfg_ci.convergence_streak_needed) && isfinite(cfg_ci.convergence_streak_needed) && ...
        cfg_ci.convergence_streak_needed > 0;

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
    % Fail fast on invalid, non-positive, descending, or non-integer bootstrap grid / trial settings.
    b_s = NaN; b_st = NaN; b_e = NaN;
    if isnumeric(cfg_ci.B_start) && isscalar(cfg_ci.B_start) && isreal(cfg_ci.B_start), b_s = double(cfg_ci.B_start); end
    if isnumeric(cfg_ci.B_step) && isscalar(cfg_ci.B_step) && isreal(cfg_ci.B_step), b_st = double(cfg_ci.B_step); end
    if isnumeric(cfg_ci.B_end) && isscalar(cfg_ci.B_end) && isreal(cfg_ci.B_end), b_e = double(cfg_ci.B_end); end
    if ~isfinite(b_s) || b_s < 1 || b_s ~= floor(b_s) || ...
            ~isfinite(b_st) || b_st <= 0 || b_st ~= floor(b_st) || ...
            ~isfinite(b_e) || b_e < b_s || b_e ~= floor(b_e)
        error('HERA:BCa:InvalidBootstrapGrid', lang.errors.invalid_bootstrap_grid, b_s, b_st, b_e);
    end
    if ~isnumeric(cfg_ci.n_trials) || ~isscalar(cfg_ci.n_trials) || ~isreal(cfg_ci.n_trials) || ...
            ~isfinite(cfg_ci.n_trials) || cfg_ci.n_trials < 1 || cfg_ci.n_trials ~= floor(cfg_ci.n_trials)
        error('HERA:BCa:InvalidBootstrapTrials', '%s', lang.errors.invalid_bootstrap_trials);
    end
    B_vector_ci = b_s:b_st:b_e;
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

    % --- Pre-compute data and Jackknife for all pairs ---
    % Hybrid Parallelization Strategy:
    % - N > MIN_N_FOR_PARFOR: Use parfor (Compute bound, parallelism wins)
    % - N <= MIN_N_FOR_PARFOR: Use for (Overhead bound, serial wins)
    parfor_limit_pre = HERA.run.get_parfor_limit(config);
    if num_subjects > MIN_N_FOR_PARFOR
        % --- Parallel Execution (High Scaling) ---
        % Slice metric matrices directly by m_pre (zero-copy CoW on client) so each worker receives only its matrix.
        pre_metric_data = [p_all_data, p_all_data];
        parfor (m_pre = 1:(num_metrics * 2), parfor_limit_pre)
            is_delta_pre = m_pre <= num_metrics;
            metric_mat_pre = pre_metric_data{m_pre};
            has_nans_metric = any(isnan(metric_mat_pre), 'all');
            col_a = zeros(num_pairs, 1);

            for k_pre = 1:num_pairs
                idx1 = p_pair_idx_all(k_pre, 1); %#ok<PFBNS> Small pair index matrix needed by all tasks
                idx2 = p_pair_idx_all(k_pre, 2);
                [data_x_clean, data_y_clean, n_valid] = extract_clean_pair( ...
                    metric_mat_pre, idx1, idx2, has_nans_metric, num_subjects);
                % Pass min_n = 3 because for n_valid <= 2 leave-one-out replicates the 3rd central
                % moment is identically 0 (so a = 0 already); Phase 3 still handles n_valid == 2 explicitly.
                col_a(k_pre) = compute_pair_jackknife_a( ...
                    data_x_clean, data_y_clean, n_valid, 3, is_delta_pre, jack_vec_limit, delta_mat_limit);
            end
            precalc_a(:, m_pre) = col_a;
        end
    else
        % --- Serial Execution (Low Overhead) ---
        for m_pre = 1:(num_metrics * 2)
            is_delta_pre = m_pre <= num_metrics;
            metric_mat_pre = p_all_data{mod(m_pre - 1, num_metrics) + 1};
            has_nans_metric = any(isnan(metric_mat_pre), 'all');

            for k_pre = 1:num_pairs
                idx1 = p_pair_idx_all(k_pre, 1);
                idx2 = p_pair_idx_all(k_pre, 2);
                [data_x_clean, data_y_clean, n_valid] = extract_clean_pair( ...
                    metric_mat_pre, idx1, idx2, has_nans_metric, num_subjects);
                % Pass min_n = 3 to skip trivial n_valid == 2 jackknife calls whose acceleration 'a' is 0.
                precalc_a(k_pre, m_pre) = compute_pair_jackknife_a( ...
                    data_x_clean, data_y_clean, n_valid, 3, is_delta_pre, jack_vec_limit, delta_mat_limit);
            end
        end
    end
    has_precalc_a = true;

    % --- Parallel Worker Limit & Pre-Loop Setup ---
    % Limits the number of workers if config.num_workers is set, otherwise utilizes the full pool.
    % Hoist worker limits, RNG parameters, normal quantiles, and pairwise-clean data
    % outside the B-loop so Phase 1 launches a single parfor per B-step instead of
    % 2 * num_metrics * num_pairs fine-grained dispatches (100% bit-identical).
    [parfor_limit, active_workers_p1] = HERA.run.get_parfor_limit(config);
    % Round through int32 to double so parfor task counts and substream strides are exact integers
    % without floating-point remainders while staying double for downstream arithmetic.
    n_trials_int = double(int32(round(cfg_ci.n_trials)));
    trial_stride = max(1000, n_trials_int + 10);
    n_metric_eff = num_metrics * 2;
    total_tasks_p1 = n_metric_eff * n_trials_int;
    z1_p1 = norminv(alpha_level / 2);
    z2_p1 = norminv(1 - alpha_level / 2);
    % Column order [Delta 1..M, RelDiff 1..M] matches pre_metric_data so heavier Cliff's Delta
    % tasks are dispatched first for better dynamic parfor load balancing.
    p1_theta_hat = [p_d_vals_all, p_rel_vals_all];

    % Check for NaNs once per metric (checking original data once is enough) and
    % pre-extract pairwise-clean vectors only for metrics containing missing values.
    has_nans_metric_p1 = false(1, num_metrics);
    p1_clean_x = cell(num_pairs, num_metrics);
    p1_clean_y = cell(num_pairs, num_metrics);
    p1_n_boot = repmat(num_subjects, num_pairs, num_metrics);
    for mid = 1:num_metrics
        mat_mid = p_all_data{mid};
        has_nans_metric_p1(mid) = any(isnan(mat_mid), 'all');
        if has_nans_metric_p1(mid)
            for k_p1 = 1:num_pairs
                idx1 = p_pair_idx_all(k_p1, 1);
                idx2 = p_pair_idx_all(k_p1, 2);
                [p1_clean_x{k_p1, mid}, p1_clean_y{k_p1, mid}, p1_n_boot(k_p1, mid)] = ...
                    extract_clean_pair(mat_mid, idx1, idx2, true, num_subjects);
            end
        end
    end

    % Guarded parallel.pool.Constant for large datasets (> 5 MB) across multiple B iterations:
    % Only created on the client with an active multi-worker pool (never inside parfeval workers or serial runs).
    use_const_p1 = false;
    all_data_const_p1 = [];
    try
        if active_workers_p1 > 1 && numel(B_vector_ci) > 1
            ad_info = whos('p_all_data');
            if ad_info.bytes > 5 * 1024^2
                all_data_const_p1 = parallel.pool.Constant(p_all_data);
                use_const_p1 = true;
            end
        end
    catch
        use_const_p1 = false;
        all_data_const_p1 = [];
    end

    % Main loop: Iterates over different numbers of bootstrap samples (B).
    for i = 1:numel(B_vector_ci)
        B_ci_current = B_vector_ci(i);
        if ~quiet_mode
            fprintf([' -> ' lang.bca.checking_stability '\n'], B_ci_current, cfg_ci.n_trials);
        end
        % Reset temp vector for each B value
        temp_stability_ci_vector(:) = 0;

        % --- Pre-Calculation of Safety Batching Parameters (Clean-Metric Fast Path) ---
        % Workflow (Memory Safety):
        %   a) Memory-aware batch sizing: Splits B into chunks if RAM is tight.
        %   b) Vectorized Bootstrap: Each batch computed efficiently.
        %   c) Aggregation: Prevents OOM errors for large N.
        %
        % RNG Strategy:
        %   - Preserves bit-perfect sequences via column-wise randi generation.
        %   - Substream = (metric_idx - 1) * trial_stride + t is shared across pairs,
        %     so clean metrics reuse identical boot_indices across all pairs without redundant randi calls.
        % Dynamic batch sizing (accounts for 3D matrix footprint in cliffs_delta when n^2 < delta_mat_limit)
        bytes_per_double = 8;
        bytes_per_int = 4;
        if num_subjects * num_subjects < eff_delta_mat_limit
            delta_3d_bytes_clean = 2 * num_subjects * num_subjects; % Two logical (n x n x B) arrays in cliffs_delta
        else
            delta_3d_bytes_clean = 0;
        end
        bytes_per_sample_delta_clean = (num_subjects * bytes_per_int) + ... % Bootstrap indices
            (num_subjects * 2 * bytes_per_double) + ...                     % Temp boot_x/boot_y
            delta_3d_bytes_clean + ...                                      % 3D cliffs_delta workspace
            bytes_per_double;                                               % boot_stats result
        bytes_per_sample_rel_clean = (num_subjects * bytes_per_int) + ...   % Bootstrap indices
            (num_subjects * 2 * bytes_per_double) + ...                     % Temp boot_x/boot_y
            bytes_per_double;                                               % boot_stats result

        % Use helper to determine batch size
        [batch_sz_delta_clean, num_batches_delta_clean] = HERA.run.get_batch_config(config, B_ci_current, bytes_per_sample_delta_clean);
        [batch_sz_rel_clean, num_batches_rel_clean] = HERA.run.get_batch_config(config, B_ci_current, bytes_per_sample_rel_clean);

        % --- Coarsened Parallel Loop over (Metric x EffectType x Trial) ---
        % Single parfor dispatch per B-step (heavy Delta tasks ordered first for dynamic load balancing).
        % Separate parfor branches ensure 'p_all_data' is never broadcast when 'all_data_const_p1' is active.
        ci_widths_tasks = NaN(num_pairs, total_tasks_p1);
        if use_const_p1
            parfor (task_idx = 1:total_tasks_p1, parfor_limit)
                ci_widths_tasks(:, task_idx) = run_bca_stability_task( ...
                    all_data_const_p1.Value, p_pair_idx_all, p1_theta_hat, precalc_a, ...
                    has_nans_metric_p1, p1_clean_x, p1_clean_y, p1_n_boot, ...
                    num_subjects, num_metrics, num_pairs, n_trials_int, trial_stride, ...
                    B_ci_current, batch_sz_delta_clean, num_batches_delta_clean, ...
                    batch_sz_rel_clean, num_batches_rel_clean, ...
                    config, eff_delta_mat_limit, delta_mat_limit, ...
                    alpha_level, z1_p1, z2_p1, s, task_idx);
            end
        else
            parfor (task_idx = 1:total_tasks_p1, parfor_limit)
                ci_widths_tasks(:, task_idx) = run_bca_stability_task( ...
                    p_all_data, p_pair_idx_all, p1_theta_hat, precalc_a, ...
                    has_nans_metric_p1, p1_clean_x, p1_clean_y, p1_n_boot, ...
                    num_subjects, num_metrics, num_pairs, n_trials_int, trial_stride, ...
                    B_ci_current, batch_sz_delta_clean, num_batches_delta_clean, ...
                    batch_sz_rel_clean, num_batches_rel_clean, ...
                    config, eff_delta_mat_limit, delta_mat_limit, ...
                    alpha_level, z1_p1, z2_p1, s, task_idx);
            end
        end

        % Aggregate CI width dispersion (IQR / Median) per pair and metric
        ci_widths_3d = reshape(ci_widths_tasks, num_pairs, n_trials_int, n_metric_eff);
        for metric_idx = 1:n_metric_eff
            actual_metric_idx = mod(metric_idx - 1, num_metrics) + 1;
            stability_all_pairs = NaN(num_pairs, 1);

            for k = 1:num_pairs
                if p1_n_boot(k, actual_metric_idx) < 2 || isnan(p1_theta_hat(k, metric_idx))
                    stability_all_pairs(k) = NaN;
                    continue;
                end

                % Calculate stability as a relative dispersion measure (IQR / Median) of the CI widths.
                % Guard 1-ULP IEEE-754 dust on degenerate constant-ratio CIs (mirroring jackknife.m)
                % so ~1e-16 width jitter never blows up iqr_w / abs(med_w) and prevents auto-B convergence.
                ci_widths_trial = ci_widths_3d(k, :, metric_idx)';
                med_w = median(ci_widths_trial);
                iqr_w = iqr(ci_widths_trial);
                width_tol = 1e-12 * max(1, abs(p1_theta_hat(k, metric_idx)));
                if med_w <= width_tol
                    if iqr_w <= width_tol
                        % Zero (or 1-ULP dust) median width and spread indicates perfectly stable degenerate CIs.
                        stability_all_pairs(k) = 0;
                    else
                        % Zero median width with meaningful positive spread implies unbounded relative dispersion.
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
    clear all_data_const_p1; % Release worker-side constant before final phase allocation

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
% phase1_span_ci strictly bounds the highest Phase-1 substream ID across both effect types and all
% metrics to prevent cross-phase RNG overlap; chunk_stride_ci reserves 100,000 disjoint logical chunks
% per pair (up to 100,000 * rng_chunk_size resamples) independent of batch count or worker topology.
phase1_span_ci = 2 * num_metrics * max(1000, round(n_trials_ci) + 10);
chunk_stride_ci = 100000;
[parfor_limit_final, active_workers_final] = HERA.run.get_parfor_limit(config);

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
            [pair_data_x{k}, pair_data_y{k}, pair_n_valid(k)] = extract_clean_pair( ...
                sliced_all_data, sliced_pair_idx(k, 1), sliced_pair_idx(k, 2), has_nans_metric, num_subjects);

            if pair_n_valid(k) >= 3
                pair_a_d(k) = sliced_precalc_a_d(k);
                pair_a_r(k) = sliced_precalc_a_r(k);
                pair_theta_hat_d(k) = sliced_d_vals(k);
                pair_theta_hat_r(k) = sliced_rel_vals(k);
            elseif pair_n_valid(k) == 2
                % Fallback for edge case n_valid == 2 (skipped in Section 1).
                pair_a_d(k) = compute_pair_jackknife_a(pair_data_x{k}, pair_data_y{k}, 2, 2, true, jack_vec_limit, delta_mat_limit);
                pair_a_r(k) = compute_pair_jackknife_a(pair_data_x{k}, pair_data_y{k}, 2, 2, false, jack_vec_limit, delta_mat_limit);
                pair_theta_hat_d(k) = sliced_d_vals(k);
                pair_theta_hat_r(k) = sliced_rel_vals(k);
            end
        end
    elseif num_subjects > MIN_N_FOR_PARFOR
        % --- Parallel Execution (High Scaling, Manual B Mode) ---
        parfor (k = 1:num_pairs, parfor_limit_final)
            pair_k = sliced_pair_idx(k, :);
            [dx, dy, n_val] = extract_clean_pair( ...
                sliced_all_data, pair_k(1), pair_k(2), has_nans_metric, num_subjects);
            pair_data_x{k} = dx;
            pair_data_y{k} = dy;
            pair_n_valid(k) = n_val;

            if n_val >= 2
                pair_a_d(k) = compute_pair_jackknife_a(dx, dy, n_val, 2, true, jack_vec_limit, delta_mat_limit);
                pair_a_r(k) = compute_pair_jackknife_a(dx, dy, n_val, 2, false, jack_vec_limit, delta_mat_limit);
                pair_theta_hat_d(k) = sliced_d_vals(k);
                pair_theta_hat_r(k) = sliced_rel_vals(k);
            end
        end
    else
        % --- Serial Execution (Low Overhead, Manual B Mode) ---
        for k = 1:num_pairs
            [dx, dy, n_val] = extract_clean_pair( ...
                sliced_all_data, sliced_pair_idx(k, 1), sliced_pair_idx(k, 2), has_nans_metric, num_subjects);
            pair_data_x{k} = dx;
            pair_data_y{k} = dy;
            pair_n_valid(k) = n_val;

            if n_val >= 2
                pair_a_d(k) = compute_pair_jackknife_a(dx, dy, n_val, 2, true, jack_vec_limit, delta_mat_limit);
                pair_a_r(k) = compute_pair_jackknife_a(dx, dy, n_val, 2, false, jack_vec_limit, delta_mat_limit);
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

    [BATCH_SIZE, num_batches, rng_chunk_size] = HERA.run.get_batch_config(config, B_ci, bytes_per_sample, active_workers_final);
    eff_parfor_limit_final = parfor_limit_final;
    if num_batches <= 1
        % Skip Processes-pool IPC overhead when the entire final bootstrap fits in a single batch
        eff_parfor_limit_final = 0;
    end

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

    parfor (b = 1:num_batches, eff_parfor_limit_final)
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

        % Skip BCa when observed point estimates are NaN (e.g., zero-denominator relative difference)
        % so CI and factor outputs stay NaN instead of producing spurious z0 = 0 bounds.
        if ~isnan(pair_theta_hat_d(k))
            [lo_d, hi_d, z0_d] = compute_bca_interval( ...
                boot_d_all{k}, pair_theta_hat_d(k), pair_a_d(k), B_ci, alpha_level, z1, z2);
            temp_ci_d(k, :) = [lo_d, hi_d];
            temp_z0_d(k) = z0_d;
            temp_a_d(k) = pair_a_d(k);
        end

        if ~isnan(pair_theta_hat_r(k))
            [lo_r, hi_r, z0_r] = compute_bca_interval( ...
                boot_r_all{k}, pair_theta_hat_r(k), pair_a_r(k), B_ci, alpha_level, z1, z2);
            temp_ci_r(k, :) = [lo_r, hi_r];
            temp_z0_r(k) = z0_r;
            temp_a_r(k) = pair_a_r(k);
        end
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

function col_widths = run_bca_stability_task(task_all_data, p_pair_idx_all, p1_theta_hat, precalc_a, ...
    has_nans_metric_p1, p1_clean_x, p1_clean_y, p1_n_boot, ...
    num_subjects, num_metrics, num_pairs, n_trials_int, trial_stride, ...
    B_ci_current, batch_sz_delta_clean, num_batches_delta_clean, ...
    batch_sz_rel_clean, num_batches_rel_clean, ...
    config, eff_delta_mat_limit, delta_mat_limit, ...
    alpha_level, z1, z2, s, task_idx)
% RUN_BCA_STABILITY_TASK - Executes one (metric, effect_type, trial) stability task across all pairs.
%
% Inputs:
%   task_all_data           - {1 x M} cell array of metric matrices (raw or Constant.Value).
%   p_pair_idx_all          - [P x 2] dataset pair index matrix.
%   p1_theta_hat            - [P x 2M] observed effect sizes ([Delta 1..M, RelDiff 1..M]).
%   precalc_a               - [P x 2M] precomputed jackknife acceleration factors.
%   has_nans_metric_p1      - [1 x M] logical mask indicating metrics containing NaNs.
%   p1_clean_x, p1_clean_y  - {P x M} cell arrays of pairwise-clean vectors (populated only for NaN metrics).
%   p1_n_boot               - [P x M] valid paired sample counts per pair and metric.
%   num_subjects            - (double) Total subject count n.
%   num_metrics             - (double) Number of metrics M.
%   num_pairs               - (double) Number of unique dataset pairs P.
%   n_trials_int            - (double) Exact integer trial count per B step.
%   trial_stride            - (double) Substream stride separating (metric, effect_type) blocks.
%   B_ci_current            - (double) Candidate bootstrap sample count B for this step.
%   batch_sz_delta_clean    - (double) Batch size for NaN-free Cliff's Delta resampling.
%   num_batches_delta_clean - (double) Batch count for NaN-free Cliff's Delta resampling.
%   batch_sz_rel_clean      - (double) Batch size for NaN-free RelDiff resampling.
%   num_batches_rel_clean   - (double) Batch count for NaN-free RelDiff resampling.
%   config                  - (struct) Pipeline configuration (RAM/batching heuristics).
%   eff_delta_mat_limit     - (double) Effective Cliff's Delta crossover limit for RAM estimation.
%   delta_mat_limit         - (double or []) Crossover limit forwarded to HERA.stats.cliffs_delta.
%   alpha_level             - (double) Two-sided significance level (1 - ci_level).
%   z1, z2                  - (double) Standard normal lower/upper quantiles for alpha_level.
%   s                       - (RandStream) Substream-capable RNG stream.
%   task_idx                - (double) Linear parfor index encoding (metric_idx, trial t).
%
% Outputs:
%   col_widths              - [P x 1] BCa confidence interval widths for this task (NaN for invalid pairs).
    % Logic to determine effect type, metric index, and trial index
    metric_idx = floor((task_idx - 1) / n_trials_int) + 1;
    t = mod(task_idx - 1, n_trials_int) + 1;
    is_delta = metric_idx <= num_metrics;
    actual_metric_idx = mod(metric_idx - 1, num_metrics) + 1;
    % RNG: Deterministic substream based on EffectType and Trial index.
    substream_id = (metric_idx - 1) * trial_stride + t;

    % Retrieve pre-calculated effect sizes and acceleration factors ('a') for this metric/effect type
    theta_hat_vec = p1_theta_hat(:, metric_idx);
    a_vec = precalc_a(:, metric_idx);
    col_widths = NaN(num_pairs, 1);

    if ~has_nans_metric_p1(actual_metric_idx)
        % --- Clean-Metric Fast Path ---
        % All pairs share identical n_boot == num_subjects and identical substream_id,
        % so boot_indices can be drawn once and reused across all pairs (bit-identical).
        if num_subjects < 2
            return;
        end

        data_mat = task_all_data{actual_metric_idx};
        if is_delta
            BATCH_SIZE_PAR = batch_sz_delta_clean;
            num_batches_par = num_batches_delta_clean;
        else
            BATCH_SIZE_PAR = batch_sz_rel_clean;
            num_batches_par = num_batches_rel_clean;
        end

        if num_batches_par == 1
            % Single-batch case (common): draw indices once, compute BCa width per pair with O(B) RAM.
            s_worker = s;
            s_worker.Substream = substream_id;
            % Generate bootstrap indices for all pairs [n_boot x B]
            boot_indices = randi(s_worker, num_subjects, [num_subjects, B_ci_current], 'int32');

            for k = 1:num_pairs
                theta_hat = theta_hat_vec(k);
                if isnan(theta_hat), continue; end

                idx1 = p_pair_idx_all(k, 1);
                idx2 = p_pair_idx_all(k, 2);
                col_x = data_mat(:, idx1);
                col_y = data_mat(:, idx2);
                % Direct indexing on pairwise-clean data (bit-identical fast path)
                boot_x = col_x(boot_indices);
                boot_y = col_y(boot_indices);

                if is_delta
                    boot_stats = HERA.stats.cliffs_delta(boot_x, boot_y, delta_mat_limit);
                else
                    boot_stats = HERA.stats.relative_difference(boot_x, boot_y);
                end
                col_widths(k) = compute_bca_ci_width(boot_stats, theta_hat, a_vec(k), B_ci_current, alpha_level, z1, z2);
            end
        elseif num_pairs * B_ci_current * 8 <= 16 * 1024^2
            % Multi-batch case with modest accumulation buffer (<= 16 MB/worker): reuse indices per batch.
            % Capping [num_pairs x B_ci_current] doubles at 16 MB/worker bounds peak RAM before falling
            % back to the strictly O(B) pair-outer loop below.
            boot_stats_all = NaN(num_pairs, B_ci_current);
            s_worker = s;
            s_worker.Substream = substream_id;

            for b_loc = 1:num_batches_par
                start_idx_loc = (b_loc - 1) * BATCH_SIZE_PAR + 1;
                end_idx_loc = min(b_loc * BATCH_SIZE_PAR, B_ci_current);
                current_n_loc = end_idx_loc - start_idx_loc + 1;

                % Generate bootstrap indices for this batch [n_boot x Batch]
                boot_indices = randi(s_worker, num_subjects, [num_subjects, current_n_loc], 'int32');
                for k = 1:num_pairs
                    if isnan(theta_hat_vec(k)), continue; end

                    idx1 = p_pair_idx_all(k, 1);
                    idx2 = p_pair_idx_all(k, 2);
                    col_x = data_mat(:, idx1);
                    col_y = data_mat(:, idx2);
                    % Direct indexing on pairwise-clean data (bit-identical fast path)
                    boot_x = col_x(boot_indices);
                    boot_y = col_y(boot_indices);

                    if is_delta
                        boot_stats_all(k, start_idx_loc:end_idx_loc) = HERA.stats.cliffs_delta(boot_x, boot_y, delta_mat_limit);
                    else
                        boot_stats_all(k, start_idx_loc:end_idx_loc) = HERA.stats.relative_difference(boot_x, boot_y);
                    end
                end
            end

            for k = 1:num_pairs
                theta_hat = theta_hat_vec(k);
                if isnan(theta_hat), continue; end
                col_widths(k) = compute_bca_ci_width(boot_stats_all(k, :), theta_hat, a_vec(k), B_ci_current, alpha_level, z1, z2);
            end
        else
            % Extreme multi-batch fallback: strictly O(B) memory per worker.
            for k = 1:num_pairs
                theta_hat = theta_hat_vec(k);
                if isnan(theta_hat), continue; end

                idx1 = p_pair_idx_all(k, 1);
                idx2 = p_pair_idx_all(k, 2);
                col_x = data_mat(:, idx1);
                col_y = data_mat(:, idx2);

                % RNG: Deterministic substream based on EffectType and Trial index.
                % Resetting Substream inside the pair loop is mandatory here: loop order is inverted
                % relative to Branches 1 & 2 to stay O(B) in RAM, so each pair must replay the exact
                % same boot_indices stream to remain bit-identical across memory tiers.
                s_worker = s;
                s_worker.Substream = substream_id;
                % Initialize accumulation vector
                boot_stats = zeros(1, B_ci_current);
                for b_loc = 1:num_batches_par
                    start_idx_loc = (b_loc - 1) * BATCH_SIZE_PAR + 1;
                    end_idx_loc = min(b_loc * BATCH_SIZE_PAR, B_ci_current);
                    current_n_loc = end_idx_loc - start_idx_loc + 1;

                    % Generate bootstrap indices for this batch [n_boot x Batch]
                    boot_indices = randi(s_worker, num_subjects, [num_subjects, current_n_loc], 'int32');
                    % Direct indexing on pairwise-clean data (bit-identical fast path)
                    boot_x = col_x(boot_indices);
                    boot_y = col_y(boot_indices);

                    if is_delta
                        boot_stats(start_idx_loc:end_idx_loc) = HERA.stats.cliffs_delta(boot_x, boot_y, delta_mat_limit);
                    else
                        boot_stats(start_idx_loc:end_idx_loc) = HERA.stats.relative_difference(boot_x, boot_y);
                    end
                end
                col_widths(k) = compute_bca_ci_width(boot_stats, theta_hat, a_vec(k), B_ci_current, alpha_level, z1, z2);
            end
        end
    else
        % --- NaN-Aware Robust Path ---
        % Each pair may have a distinct valid sample count n_boot; draw per pair with identical substream.
        bytes_per_double = 8;
        bytes_per_int = 4;
        for k = 1:num_pairs
            n_boot = p1_n_boot(k, actual_metric_idx);
            theta_hat = theta_hat_vec(k);
            if n_boot < 2 || isnan(theta_hat)
                continue;
            end

            data_x_boot = p1_clean_x{k, actual_metric_idx};
            data_y_boot = p1_clean_y{k, actual_metric_idx};

            % Dynamic batch sizing (accounts for 3D matrix footprint in cliffs_delta when n^2 < delta_mat_limit)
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

            % RNG: Deterministic substream based on EffectType and Trial index.
            s_worker = s;
            s_worker.Substream = substream_id;
            % Initialize accumulation vector
            boot_stats = zeros(1, B_ci_current);

            for b_loc = 1:num_batches_par
                start_idx_loc = (b_loc - 1) * BATCH_SIZE_PAR + 1;
                end_idx_loc = min(b_loc * BATCH_SIZE_PAR, B_ci_current);
                current_n_loc = end_idx_loc - start_idx_loc + 1;

                % Generate bootstrap indices for this batch [n_boot x Batch]
                boot_indices = randi(s_worker, n_boot, [n_boot, current_n_loc], 'int32');
                % Direct indexing on pairwise-clean data (bit-identical fast path)
                boot_x = data_x_boot(boot_indices);
                boot_y = data_y_boot(boot_indices);

                if is_delta
                    boot_stats(start_idx_loc:end_idx_loc) = HERA.stats.cliffs_delta(boot_x, boot_y, delta_mat_limit);
                else
                    boot_stats(start_idx_loc:end_idx_loc) = HERA.stats.relative_difference(boot_x, boot_y);
                end
            end
            col_widths(k) = compute_bca_ci_width(boot_stats, theta_hat, a_vec(k), B_ci_current, alpha_level, z1, z2);
        end
    end
end

function [dx, dy, n_valid] = extract_clean_pair(metric_mat, idx1, idx2, has_nans_metric, num_subjects)
% EXTRACT_CLEAN_PAIR - Extracts a pair of columns with pairwise NaN exclusion when needed.
%
% Inputs:
%   metric_mat      - [n x N] metric data matrix.
%   idx1, idx2      - Dataset column indices for the pair.
%   has_nans_metric - (logical) Whether metric_mat contains any NaN entries.
%   num_subjects    - (double) Total subject count n (reused on the NaN-free fast path).
%
% Outputs:
%   dx, dy  - Column vectors of valid paired observations.
%   n_valid - (double) Number of valid paired observations.
    dx = metric_mat(:, idx1);
    dy = metric_mat(:, idx2);
    if has_nans_metric
        valid = ~isnan(dx) & ~isnan(dy);
        dx = dx(valid);
        dy = dy(valid);
        n_valid = sum(valid);
    else
        n_valid = num_subjects;
    end
end

function a_val = compute_pair_jackknife_a(dx, dy, n_valid, min_n, is_delta, jack_vec_limit, delta_mat_limit)
% COMPUTE_PAIR_JACKKNIFE_A - Computes BCa acceleration factor 'a' with minimum sample guard.
%
% Inputs:
%   dx, dy          - Clean paired observation vectors.
%   n_valid         - (double) Count of valid paired observations.
%   min_n           - (double) Minimum sample count required (returns 0 below min_n).
%   is_delta        - (logical) True for Cliff's Delta, false for Relative Difference.
%   jack_vec_limit  - (double) Vectorized jackknife crossover threshold.
%   delta_mat_limit - (double) Cliff's Delta crossover threshold.
%
% Outputs:
%   a_val - (double) Jackknife acceleration factor 'a'.
    if n_valid < min_n
        a_val = 0;
        return;
    end
    if is_delta
        [~, a_val] = HERA.stats.jackknife(dx, dy, 'delta', jack_vec_limit, delta_mat_limit);
    else
        [~, a_val] = HERA.stats.jackknife(dx, dy, 'rel', jack_vec_limit, delta_mat_limit);
    end
end

function [ci_lo, ci_hi, z0] = compute_bca_interval(boot_stats, theta_hat, a, B_ci, alpha_level, z1, z2)
% COMPUTE_BCA_INTERVAL - Computes BCa confidence bounds and bias-correction factor z0 with fallbacks.
%
% Inputs:
%   boot_stats  - [1 x B_ci] bootstrap effect-size distribution.
%   theta_hat   - (double) Observed sample effect size.
%   a           - (double) Jackknife acceleration factor.
%   B_ci        - (double) Number of bootstrap samples.
%   alpha_level - (double) Two-sided significance level (e.g., 0.05).
%   z1, z2      - (double) Standard normal lower/upper quantiles for alpha_level.
%
% Outputs:
%   ci_lo, ci_hi - (double) Lower and upper BCa confidence bounds.
%   z0           - (double) Bias-correction factor (0 if non-finite).
    % Guard 1-ULP IEEE-754 noise on constant bootstrap distributions (e.g., exact constant-ratio y = c*x)
    % so strict '<' never turns ~1e-16 rounding dust into spurious z0 bias (mirrors jackknife.m var_tol).
    spread_tol = 1e-12 * max(1, abs(theta_hat));
    if (max(boot_stats) - min(boot_stats)) <= spread_tol
        z0 = 0;
    else
        % If z0 is non-finite (e.g., all samples on one side of theta_hat),
        % set z0 = 0 to disable bias correction while retaining acceleration (a).
        % Efron & Tibshirani (1993) bias correction z0 = Phi^-1(#{theta*_b < theta_hat} / B) using
        % strict '<'; proportions of 0 or 1 yield norminv(0) = -Inf or norminv(1) = +Inf.
        z0 = norminv(sum(boot_stats < theta_hat) / B_ci);
        if ~isfinite(z0), z0 = 0; end
    end

    % Guard against pole crossings (1 - a*(z0 + z_k) <= 0), non-finite values, or inverted quantiles
    % by falling back BOTH tails symmetrically to standard percentile bounds (avoiding mixed-tail coverage distortion).
    % BCa skewness-adjusted quantiles are Phi(z0 + (z0 + z_k) / (1 - a*(z0 + z_k)));
    % when denom_k <= 0 the adjustment crosses its vertical asymptote and flips into the wrong tail.
    denom1 = 1 - a * (z0 + z1);
    denom2 = 1 - a * (z0 + z2);
    if denom1 <= 0 || ~isfinite(denom1) || denom2 <= 0 || ~isfinite(denom2)
        a1 = alpha_level / 2;
        a2 = 1 - alpha_level / 2;
    else
        a1 = normcdf(z0 + (z0 + z1) / denom1);
        a2 = normcdf(z0 + (z0 + z2) / denom2);
        if isnan(a1) || isnan(a2) || a1 > a2
            a1 = alpha_level / 2;
            a2 = 1 - alpha_level / 2;
        end
    end

    sorted_boots = sort(boot_stats);
    % Use floor() for the lower index and ceil() for the upper index to conservatively widen the
    % discrete empirical interval on finite B (preventing coverage shortfall); clamp to [1, B_ci].
    idx_lo = min(B_ci, max(1, floor(B_ci * a1)));
    idx_hi = min(B_ci, max(1, ceil(B_ci * a2)));
    ci_lo = sorted_boots(idx_lo);
    ci_hi = sorted_boots(idx_hi);
end

function ci_width = compute_bca_ci_width(boot_stats, theta_hat, a, B_ci_current, alpha_level, z1, z2)
% COMPUTE_BCA_CI_WIDTH - Computes BCa confidence interval width from bootstrap distribution.
%
% Inputs:
%   boot_stats   - [1 x B] or [B x 1] bootstrap replicate effect sizes.
%   theta_hat    - (double) Observed sample effect size.
%   a            - (double) Jackknife acceleration constant.
%   B_ci_current - (double) Number of valid bootstrap replicates used.
%   alpha_level  - (double) Two-sided tail significance level (1 - ci_level).
%   z1, z2       - (double) Standard normal quantiles for lower and upper tails.
%
% Outputs:
%   ci_width     - (double) Interval width (ci_hi - ci_lo).
    [ci_lo, ci_hi] = compute_bca_interval(boot_stats, theta_hat, a, B_ci_current, alpha_level, z1, z2);
    ci_width = ci_hi - ci_lo;
end


