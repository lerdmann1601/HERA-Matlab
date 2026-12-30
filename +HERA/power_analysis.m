function power_results = power_analysis(all_data, config, thresholds, num_subjects, num_simulations, pair_idx_all, s, lang)
% POWER_ANALYSIS - Performs a non-parametric post-hoc power analysis.
%
% Syntax:
%   power_results = power_analysis(all_data, config, thresholds, num_subjects, num_simulations, pair_idx_all, s, lang)
%
% Description:
%   This function estimates the two-sided empirical statistical power for each pairwise
%   comparison to detect a "win" (Holm-Bonferroni significant two-sided Wilcoxon test
%   AND exceeding both effect size thresholds). The resulting symmetric pair power is
%   paired with the observed win/loss direction in downstream tables and matrices.
%
% Workflow (per metric):
%   1.  Bootstrap Simulation Loop (Parallelized):
%       - Resample subjects with replacement.
%       - Calculate p-values for ALL pairs in this sample.
%       - Apply Holm-Bonferroni correction (Step-Down) to this sample's p-values.
%       - Check Effect Sizes (Cliff's Delta, RelDiff).
%       - Determine "Wins" for this specific sample.
%   2.  Aggregation:
%       - Count how often each pair "won" across all simulations.
%   3.  Power Calculation:
%       - Power = (Win Count / Num Simulations).
%
% Inputs:
%   all_data           - Original data matrices.
%   config             - Configuration struct (contains alphas).
%   thresholds         - Effect size thresholds.
%   num_subjects       - Number of subjects.
%   num_simulations    - Number of bootstrap repetitions for the estimation.
%   pair_idx_all       - Indices of all pairwise comparisons.
%   s                  - RNG stream for reproducibility.
%   lang               - Language pack structure.
%
% Outputs:
%   power_results    - Structure containing the power matrix for each metric.
%
% Author: Lukas von Erdmannsdorff

arguments
    all_data (1,:) cell
    config (1,1) struct
    thresholds (1,1) struct
    num_subjects (1,1) double
    num_simulations
    pair_idx_all (:,2) double
    s
    lang (1,1) struct
end

    num_metrics = numel(all_data);
    num_pairs = size(pair_idx_all, 1);
    power_matrices = cell(1, num_metrics);
    quiet_mode = isfield(config, 'quiet_mode') && config.quiet_mode;
    if isfield(config, 'system') && isfield(config.system, 'delta_mat_limit') && ~isempty(config.system.delta_mat_limit)
        delta_mat_limit = config.system.delta_mat_limit;
    else
        delta_mat_limit = 30000;
    end
    
    % Fail fast on empty, non-numeric, complex, non-finite, non-positive, or fractional counts
    % (prevents 0/0 NaN power matrices and silent float rounding).
    if isempty(num_simulations) || ~isnumeric(num_simulations) || ~isscalar(num_simulations) || ...
            ~isreal(num_simulations) || ~isfinite(num_simulations) || ...
            num_simulations < 1 || num_simulations ~= floor(num_simulations)
        error('HERA:PowerAnalysis:InvalidSimulations', '%s', lang.errors.invalid_sims_type);
    end
    num_simulations = double(num_simulations);
    if ~quiet_mode
        fprintf(['  ' lang.power.bootstrap_info '\n'], num_simulations);
    end
    parfor_limit = HERA.run.get_parfor_limit(config);

    for m = 1:num_metrics
        % Initialize win counters for all unique pairwise comparisons k = (i,j)
        win_counts = zeros(num_pairs, 1); 
        
        data_metric = all_data{m};
        has_nans_metric = any(isnan(data_metric), 'all');
        alpha_base = config.alphas(m);
        % Subtract 1e-9 boundary tolerance so values equal to the threshold pass despite IEEE-754 rounding (matches calculate_ranking).
        d_thr_eff = thresholds.d_thresh(m) - 1e-9;
        r_thr_eff = thresholds.rel_thresh(m) - 1e-9;
        d_zero_tol = 1e-12; % Floating-point guard so near-zero Cliff's d never counts as a directional win
        
        % Parallelize the Simulations (respecting config.num_workers).
        % This is necessary because Holm-Bonferroni requires all pairs to be calculated together.
        parfor (sim = 1:num_simulations, parfor_limit)
            s_worker = s; % Worker-specific stream for reproducibility
            % Each simulation draws from its own independent substream within a metric; across metrics,
            % reusing Substream = sim implements Common Random Numbers (paired bootstrap resampling).
            s_worker.Substream = sim;
            
            % 1. Draw Bootstrap Sample and gather all dataset columns once
            boot_indices = randi(s_worker, num_subjects, [num_subjects, 1]);
            boot_data = data_metric(boot_indices, :); %#ok<PFBNS> Single-entry parfor: broadcast once per worker
            
            % 2. Calculate P-Values for all pairs in this sample (required jointly for Holm-Bonferroni)
            % Pre-initialized to NaN so unexecuted pairs (< 2 valid observations) are excluded from
            % the Holm-Bonferroni family size m (consistent with calculate_ranking).
            current_p_values = NaN(num_pairs, 1);
            
            if ~has_nans_metric
                if num_subjects >= 2
                    for k = 1:num_pairs
                        idx1 = pair_idx_all(k, 1); %#ok<PFBNS> Single-entry parfor: all pairs required for Holm-Bonferroni
                        idx2 = pair_idx_all(k, 2);
                        % P-Value
                        current_p_values(k) = signrank(boot_data(:, idx1), boot_data(:, idx2));
                    end
                end
            else
                for k = 1:num_pairs
                    idx1 = pair_idx_all(k, 1);
                    idx2 = pair_idx_all(k, 2);
                    
                    boot_x_raw = boot_data(:, idx1);
                    boot_y_raw = boot_data(:, idx2);
                    
                    % Pairwise deletion
                    valid_boot_rows = ~isnan(boot_x_raw) & ~isnan(boot_y_raw);
                    if sum(valid_boot_rows) >= 2
                        % P-Value
                        current_p_values(k) = signrank(boot_x_raw(valid_boot_rows), boot_y_raw(valid_boot_rows));
                    end
                end
            end
            
            % 3. Apply Holm-Bonferroni Correction (Step-Down)
            % Note: Unexecuted pairs (NaN p-values) are excluded from family size m and always return false.
            is_significant = HERA.stats.holm_bonferroni(current_p_values, alpha_base);
            
            % 4. Check Win Conditions (Significance + Short-Circuited Effect Sizes)
            % We accumulate wins for the specific pair index k.
            % Effect sizes are evaluated lazily ONLY for Holm-Bonferroni significant pairs,
            % checking cheap O(N) relative difference before O(N^2)/O(N log N) Cliff's Delta (100% bit-identical).
            current_wins = zeros(num_pairs, 1);
            
            if any(is_significant)
                for k = 1:num_pairs
                    if is_significant(k)
                        idx1 = pair_idx_all(k, 1);
                        idx2 = pair_idx_all(k, 2);
                        if ~has_nans_metric
                            boot_x = boot_data(:, idx1);
                            boot_y = boot_data(:, idx2);
                        else
                            boot_x_raw = boot_data(:, idx1);
                            boot_y_raw = boot_data(:, idx2);
                            valid_boot_rows = ~isnan(boot_x_raw) & ~isnan(boot_y_raw);
                            boot_x = boot_x_raw(valid_boot_rows);
                            boot_y = boot_y_raw(valid_boot_rows);
                        end
                        
                        % Check Effect Size Thresholds (non-zero Cliff's d + 1e-9 threshold epsilon matching calculate_ranking)
                        r_val = HERA.stats.relative_difference(boot_x, boot_y);
                        if r_val >= r_thr_eff
                            d_val = HERA.stats.cliffs_delta(boot_x, boot_y, delta_mat_limit);
                            if abs(d_val) > d_zero_tol && abs(d_val) >= d_thr_eff
                                current_wins(k) = 1;
                            end
                        end
                    end
                end
            end
            
            % Accumulate results from this simulation
            win_counts = win_counts + current_wins;
        end
        
        % Calculate Power
        power_matrix = win_counts / double(num_simulations);
        power_matrices{m} = power_matrix;
    end    
    power_results = struct('power_matrices', {power_matrices});
end
