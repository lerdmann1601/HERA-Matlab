function [final_order, final_rank, all_sig_matrices, all_alpha_matrices, all_p_value_matrices, swap_details, intermediate_orders] = ...
            calculate_ranking(all_data, effect_sizes, thresholds, config, dataset_names, pair_idx_all, lang, subset_indices, is_clean)
% CALCULATE_RANKING - Calculates the ranking of datasets based on a hierarchical metric system.
%
% Syntax:
%   [final_order, final_rank, all_sig_matrices, all_alpha_matrices, all_p_value_matrices, swap_details, intermediate_orders] = ...
%       calculate_ranking(all_data, effect_sizes, thresholds, config, dataset_names, pair_idx_all, lang, [subset_indices], [is_clean])
%
% Description:
%   This function implements a multi-stage ranking algorithm to determine the order of datasets.
%   It dynamically adapts the logic based on the number of metrics (1, 2, or 3) and the 'ranking_mode' provided in the config.
%   Note on Metric Polarity: Higher values are assumed to indicate better performance (e.g., d_val > 0 means x > y).
%   Error or latency metrics where lower values are better must be inverted prior to analysis.
%   Note on Directionality Convention: A pairwise "win" requires conjunctive satisfaction of the two-sided
%   Wilcoxon signed-rank test (p <= alpha_Holm), Cliff's Delta (|d| >= d_thr), and Relative Mean Difference
%   (RelDiff >= r_thr). By design, directional superiority is determined strictly by the sign of Cliff's Delta
%   (stochastic dominance: d_val > 1e-12 means i > j, d_val < -1e-12 means j > i).
%
% Workflow:
%   1. Pre-calculation: 
%      Performs statistical tests (Wilcoxon, Holm-Bonferroni) and effect size checks (Cliff's Delta, RelDiff) for all pairs across all loaded metrics (1, 2, or 3).
%   2. Initial Ranking (Metric 1): 
%      Creates an initial sorted order based on the number of significant and relevant "wins" according to Metric 1. This is always performed.
%   3. Rank Correction (Metric 2 - Optional): 
%      - If 'M1_M2' or 'M1_M2_M3': Iteratively adjusts the Metric 1 ranking by swapping any pair where a lower-ranked dataset beats a higher-ranked one according to Metric 2 (compensatory).
%      - If 'M1_M3B_M3B': Iteratively resolves M1-neutral clusters via adjacent swaps using Metric 2 (strict lexicographic semiorder; never breaks M1 wins).
%   4. Rank Correction (Metric 3 / Tie-break - Optional): 
%      - If 'M1_M3A': Performs a single-pass tie-break using Metric 2's data based on Metric 1 neutrality (Logic 3A).
%      - If 'M1_M3B': Iteratively resolves M1-neutral clusters via adjacent swaps using Metric 2's data (Logic 3B).
%      - If 'M1_M2_M3': Performs a final adjustment based on Metric 3, prioritizing pairs that were "neutral" in previous metrics (Logic 3A and 3B).
%      - If 'M1_M3B_M3B': Iteratively resolves (M1 & M2)-neutral clusters via adjacent swaps using Metric 3 (Logic 3B), preserving both M1 and M2 wins.
%   5. Finalization: 
%      Generates the final rank vector and bundles all intermediate results and swap details for logging.
%
% Ranking Logic:
%   - 'M1':         Initial Sorting (Metric 1) only.
%   - 'M1_M2':      Initial Sorting (Metric 1) -> Iterative Correction (Metric 2).
%   - 'M1_M3A':     Initial Sorting (Metric 1) -> Single Tie-Break (Metric 2, using Logic 3A rules).
%   - 'M1_M3B':     Initial Sorting (Metric 1) -> Iterative Cluster Resolution (Metric 2, using Logic 3B under M1 neutrality).
%   - 'M1_M2_M3':   Initial Sorting (Metric 1) -> Iterative Correction (Metric 2) -> Full Correction (Metric 3, Logic 3A+3B).
%   - 'M1_M3B_M3B': Initial Sorting (Metric 1) -> Iterative Cluster Resolution (Metric 2, Logic 3B) -> Iterative Cluster Resolution (Metric 3, Logic 3B).
%
% Inputs:
%   all_data             - Cell array of data matrices in hierarchical order (1, 2, or 3 cells).
%   effect_sizes         - Struct with effect sizes (d_vals_all, rel_vals_all).
%   thresholds           - Struct with thresholds (d_thresh, rel_thresh).
%   config               - Struct with general configurations (must include 'ranking_mode').
%   dataset_names        - Cell array with the names of the datasets.
%   pair_idx_all         - Indices of all pairwise comparisons.
%   lang                 - Language package struct loaded from a JSON file.
%   subset_indices       - (Optional) Vector of row indices to use from all_data (virtual view).
%   is_clean             - (Optional) Boolean flag. If true, bypasses NaN checks for performance.
%
% Outputs:
%   final_order          - Vector with the final order of dataset indices.
%   final_rank           - Vector assigning each dataset its final rank.
%   all_sig_matrices     - Cell array of significance matrices for each metric.
%   all_alpha_matrices   - Cell array of Holm-Bonferroni corrected alpha values.
%   all_p_value_matrices - Cell array of raw p-values for each comparison.
%   swap_details         - Struct with detailed log information about the swap operations.
%   intermediate_orders  - Struct with the rankings after each stage.
% 
% Author: Lukas von Erdmannsdorff

%% 1. Pre-calculation: Significance for all pairs and metrics
arguments
    all_data (1,:) cell
    effect_sizes (1,1) struct
    thresholds (1,1) struct
    config (1,1) struct
    dataset_names (1,:) cell
    pair_idx_all
    lang (1,1) struct
    subset_indices = []
    is_clean (1,1) logical = false
end

% Extract quiet_mode flag safely with default
quiet_mode = isfield(config, 'quiet_mode') && config.quiet_mode;

% Initialization of basic parameters.
num_metrics = numel(all_data);
m = size(pair_idx_all, 1);
num_datasets = size(all_data{1}, 2);
ranking_mode = config.ranking_mode;
valid_ranking_modes = {'M1', 'M1_M2', 'M1_M3A', 'M1_M3B', 'M1_M2_M3', 'M1_M3B_M3B'};
if ~(ischar(ranking_mode) || (isstring(ranking_mode) && isscalar(ranking_mode))) ...
        || ~any(strcmp(char(ranking_mode), valid_ranking_modes))
    error('HERA:CalculateRanking:InvalidRankingMode', lang.errors.invalid_ranking_mode, strjoin(valid_ranking_modes, ', '));
end
ranking_mode = char(ranking_mode);

% Fail-fast metric-count compatibility check for strict lexicographic modes
if strcmp(ranking_mode, 'M1_M3B') && num_metrics ~= 2
    msg_fmt = 'Ranking mode "%s" requires exactly %d metrics, got %d.';
    if isfield(lang, 'errors') && isfield(lang.errors, 'invalid_ranking_mode_metric_count')
        msg_fmt = lang.errors.invalid_ranking_mode_metric_count;
    end
    error('HERA:CalculateRanking:InvalidRankingMode', msg_fmt, ranking_mode, 2, num_metrics);
elseif strcmp(ranking_mode, 'M1_M3B_M3B') && num_metrics ~= 3
    msg_fmt = 'Ranking mode "%s" requires exactly %d metrics, got %d.';
    if isfield(lang, 'errors') && isfield(lang.errors, 'invalid_ranking_mode_metric_count')
        msg_fmt = lang.errors.invalid_ranking_mode_metric_count;
    end
    error('HERA:CalculateRanking:InvalidRankingMode', msg_fmt, ranking_mode, 3, num_metrics);
end

% Initialization of cell arrays to store the results for each metric.
all_temp_results = cell(1, num_metrics);
all_sig_matrices = cell(1, num_metrics);
all_alpha_matrices = cell(1, num_metrics);
all_p_value_matrices = cell(1, num_metrics);
all_pairwise_swaps = cell(1, num_metrics);

% Initialize cycle detection and optional Stage 2/3B swap tracking to ensure fields always exist.
cycle_detected_m2 = false;
cycle_detected_m3b = false;
metric2_swaps_b = zeros(0, 2);

% Loop over each metric to perform the statistical tests.
for metric_idx = 1:num_metrics
    % Extracts the relevant data and thresholds for the current metric.
    data = all_data{metric_idx};
    d_vals = effect_sizes.d_vals_all(:, metric_idx);
    rel_vals = effect_sizes.rel_vals_all(:, metric_idx);
    d_thr = thresholds.d_thresh(metric_idx);
    r_thr = thresholds.rel_thresh(metric_idx);
    alpha = config.alphas(metric_idx);
    
    if nargout >= 6
        temp_m = cell(m, 7);
    end
    p_values = zeros(m, 1);
    
    % Calculates p-values (Wilcoxon signed-rank test) for all pairs.
    for k = 1:m
        i = pair_idx_all(k, 1);
        j = pair_idx_all(k, 2);
        if isempty(subset_indices)
            % Standard mode: use full columns
            col_i = data(:, i);
            col_j = data(:, j);
        else
            % Optimized mode: use virtual subset
            col_i = data(subset_indices, i);
            col_j = data(subset_indices, j);
        end
        
        % --- Robust Handling of Missing Data (NaN) ---
        if is_clean
            % FAST PATH: No NaNs present and n >= 2 (Guaranteed by caller).
            p = signrank(col_i, col_j);
        else
            % ROBUST PATH: Perform pairwise NaN exclusion.
            valid_rows = ~isnan(col_i) & ~isnan(col_j);
            % Performs the test for paired samples if enough valid pairs are present.
            if sum(valid_rows) >= 2 % signrank needs at least 2 valid pairs
                p = signrank(col_i(valid_rows), col_j(valid_rows));
            else
                p = NaN; % Indicates that the test could not be performed
            end
        end
        p_values(k) = p;
        if nargout >= 6
            % Stores the raw results of the comparison for later logging.
            temp_m(k, :) = {dataset_names{i}, dataset_names{j}, p, d_vals(k), rel_vals(k), i, j};
        end
    end
    if nargout >= 6
        all_temp_results{metric_idx} = temp_m;
    end
    
    % Performs the Holm-Bonferroni correction to control the family-wise error rate.
    % Checks for each p-value if it meets the Holm condition using centralized logic.
    if nargout >= 4
        [is_sig_orig, adjusted_alphas] = HERA.stats.holm_bonferroni(p_values, alpha);
    else
        is_sig_orig = HERA.stats.holm_bonferroni(p_values, alpha);
    end
    
    % Initialization of the result matrices for the current metric (conditioned on requested outputs).
    sig_matrix = false(num_datasets);          % Stores significant "wins" (directional: sig_matrix(i,j)=true -> i beats j).
    if nargout >= 4
        alpha_matrix = NaN(num_datasets);      % Stores the corrected alpha values for each comparison.
    end
    if nargout >= 5
        p_value_matrix = NaN(num_datasets);    % Stores the raw p-values for each comparison.
    end
    if nargout >= 6
        [sorted_p, sort_idx] = sort(p_values); % Sort p-values in ascending order for logging.
        holm_hypothesis = is_sig_orig(sort_idx);
        pairwise_swaps = zeros(m, 5);          % Logs all significant comparisons for output.
        swap_count = 0;
    end
    
    % Fills the result matrices based on the Holm-Bonferroni correction.
    for k = 1:m
        % Stores the corrected alpha value and raw p-value for each comparison (if requested).
        if nargout >= 4
            orig_idx_p = pair_idx_all(k, :);
            alpha_matrix(orig_idx_p(1), orig_idx_p(2)) = adjusted_alphas(k);
            alpha_matrix(orig_idx_p(2), orig_idx_p(1)) = adjusted_alphas(k);
            if nargout >= 5
                p_value_matrix(orig_idx_p(1), orig_idx_p(2)) = p_values(k);
                p_value_matrix(orig_idx_p(2), orig_idx_p(1)) = p_values(k);
            end
        end
        
        % Determines the comparison index and significance status (sorted order only needed for swap logging).
        if nargout >= 6
            is_sig_k = holm_hypothesis(k);
            pair_idx = sort_idx(k);
        else
            is_sig_k = is_sig_orig(k);
            pair_idx = k;
        end
        
        % Checks if a comparison is significant after Holm-Bonferroni.
        if is_sig_k
            i = pair_idx_all(pair_idx, 1);
            j = pair_idx_all(pair_idx, 2);
            d_val = d_vals(pair_idx);
            r_val = rel_vals(pair_idx);
            
            % Additional check if the effect sizes exceed the thresholds (practical relevance).
            % Epsilon (1e-9) handles boundary precision where d_val == d_thr or r_val == r_thr;
            % d_zero_tol (1e-12) ensures floating-point noise around zero never triggers a directional win.
            if abs(d_val) >= (d_thr - 1e-9) && r_val >= (r_thr - 1e-9)
                if d_val > 1e-12 % d_val > 0 means i is better than j (x > y in calculation).
                    sig_matrix(i, j) = true;
                    if nargout >= 6
                        swap_count = swap_count + 1;
                        pairwise_swaps(swap_count, :) = [i, j, sorted_p(k), d_val, r_val];
                    end
                elseif d_val < -1e-12 % d_val < 0 means j is better than i (|d_val| <= 1e-12 is neutral).
                    sig_matrix(j, i) = true;
                    if nargout >= 6
                        swap_count = swap_count + 1;
                        pairwise_swaps(swap_count, :) = [j, i, sorted_p(k), d_val, r_val];
                    end
                end
            end
        end
    end
    
    % Stores the final matrices for the current metric.
    all_sig_matrices{metric_idx} = sig_matrix;
    if nargout >= 4
        all_alpha_matrices{metric_idx} = alpha_matrix;
    end
    if nargout >= 5
        all_p_value_matrices{metric_idx} = p_value_matrix;
    end
    if nargout >= 6
        all_pairwise_swaps{metric_idx} = pairwise_swaps(1:swap_count, :);
    end
end

%% 2. Initial Ranking based on Metric 1
% Flag controlling whether detailed swap logs are collected (skipped in bootstrap hot-path).
collect_details = (nargout >= 6);

% Extracts the results for the first (primary) metric.
sig_metric1_matrix = all_sig_matrices{1};

if is_clean
    if isempty(subset_indices)
        mean_metric1 = mean(all_data{1}, 1)';
    else
        mean_metric1 = mean(all_data{1}(subset_indices, :), 1)';
    end
else
    if isempty(subset_indices)
        mean_metric1 = mean(all_data{1}, 1, 'omitnan')';
    else
        mean_metric1 = mean(all_data{1}(subset_indices, :), 1, 'omitnan')';
    end
end

% Build O(1) symmetric pair lookup matrix to avoid linear find() calls inside sorting loops.
pair_lookup = zeros(num_datasets, num_datasets, 'int32');
for p_idx = 1:m
    u_idx = pair_idx_all(p_idx, 1);
    v_idx = pair_idx_all(p_idx, 2);
    pair_lookup(u_idx, v_idx) = p_idx;
    pair_lookup(v_idx, u_idx) = p_idx;
end

% Counts the number of "wins" (significant comparisons won) for each dataset.
metric1_wins = sum(sig_metric1_matrix, 2); 

% Canonical starting order sorted by (-wins, -mean) so that if tied-win candidates form a
% Condorcet cycle in pairwise Cliff's Delta (multiple adjacent-consistent fixed points),
% convergence selects a unique fixed point independent of arbitrary input column order.
safe_mean_m1 = mean_metric1;
safe_mean_m1(isnan(safe_mean_m1)) = -Inf;
[~, final_order] = sortrows([-metric1_wins, -safe_mean_m1], [1, 2]);

% Iterative sorting algorithm (Bubble-Sort variant) to refine tied-win ordering via Cliff's Delta.
% Adjacent swaps under an asymmetric criterion strictly reduce total pairwise inversions (<= N*(N-1)/2 swaps),
% guaranteeing cycle-free termination; max_stage1_iters serves purely as a defensive loop bound.
d_vals_m1 = effect_sizes.d_vals_all(:, 1);
d_epsilon = 1e-9;
swapped = true;
stage1_iter = 0;
max_stage1_iters = num_datasets^2 + 100;
while swapped && stage1_iter < max_stage1_iters
    swapped = false;
    stage1_iter = stage1_iter + 1;
    % Iterates through the current ranking and compares adjacent datasets.
    for k = 1:(num_datasets - 1)
        i = final_order(k);     % Higher-ranked dataset.
        j = final_order(k + 1); % Lower-ranked dataset.
        should_swap = false;
        
        % Primary criterion: Swap if the lower-ranked dataset has more wins.
        if metric1_wins(i) < metric1_wins(j)
            should_swap = true;
        % Secondary criterion: If the number of wins is equal.
        elseif metric1_wins(i) == metric1_wins(j)
            % Check stochastic dominance (Cliff's Delta) via O(1) lookup.
            row_idx = pair_lookup(i, j);
            if row_idx > 0
                d_val = d_vals_m1(row_idx);
                if isnan(d_val)
                    % Fallback to Metric 1 mean when pairwise Cliff's Delta is unavailable (all-NaN pair).
                    if safe_mean_m1(j) > safe_mean_m1(i)
                        should_swap = true;
                    end
                % Swap if j stochastically dominates i (beyond epsilon).
                elseif (i == pair_idx_all(row_idx, 1) && d_val < -d_epsilon) || (j == pair_idx_all(row_idx, 1) && d_val > d_epsilon)
                    should_swap = true;
                % Swap if Cliff's d is practically identical (within epsilon) but j has a higher mean.
                elseif abs(d_val) <= d_epsilon && safe_mean_m1(j) > safe_mean_m1(i)
                    should_swap = true;
                end
            end
        end
        
        if should_swap
            final_order([k, k + 1]) = final_order([k + 1, k]); % Perform swap.
            swapped = true; % Mark that another iteration of the while loop is needed.
        end
    end
end
final_order = final_order'; % Convert to a row vector.
intermediate_orders.after_metric1 = final_order; % Stores the ranking after stage 1.

%% 3. Rank Swapping based on Metric 2 
% Extracts the significance matrix for the second metric.
% This section only runs if the logic mode includes Metric 2 correction.
if num_metrics >= 2 && (strcmp(ranking_mode, 'M1_M2') || strcmp(ranking_mode, 'M1_M2_M3'))
    sig_metric2_matrix = all_sig_matrices{2};
    if collect_details
        metric2_global_swaps = zeros(m, 2);
        swap_count_metric2 = 0;
    else
        metric2_global_swaps = zeros(0, 2);
    end

    % Backup state for Rollback safety
    backup_order_m2 = final_order;

    % Iterative global sorting process to correct the ranking.
    changed = true;
    iteration_count = 0;
    max_iterations = num_datasets^2 + 100; % Safety limit against intransitive cycles in global non-adjacent swaps
    
    while changed && iteration_count < max_iterations
        changed = false;
        iteration_count = iteration_count + 1;
        
        % Each dataset is compared with every higher-ranked dataset.
        for i = 1:(num_datasets - 1)
            for j = (i + 1):num_datasets
                d1_idx = final_order(i); % Higher-ranked dataset.
                d2_idx = final_order(j); % Lower-ranked dataset.
                
                % Swap if the lower-ranked dataset (d2) significantly beats the higher-ranked one (d1).
                if sig_metric2_matrix(d2_idx, d1_idx)
                    if collect_details
                        % Log the swap for output (skipped during bootstrap hot-path).
                        swap_count_metric2 = swap_count_metric2 + 1;
                        metric2_global_swaps(swap_count_metric2, :) = [d2_idx, d1_idx];
                    end
                    
                    % Perform swap.
                    final_order([i, j]) = final_order([j, i]);
                    changed = true;
                end
            end
        end
    end
    
    if changed && iteration_count >= max_iterations
        % Cycle Detection:
        % If the sorting loop does not converge (cycle), revert to the stable ranking 
        % from the previous stage to ensure determinism.
        if ~quiet_mode
            warning('HERA:CalculateRanking:CycleM2', '%s', lang.warnings.cycle_detected_m2);
        end
        final_order = backup_order_m2;
        if collect_details
            swap_count_metric2 = 0;
            metric2_global_swaps = zeros(0, 2);
        end
        cycle_detected_m2 = true;
    end
    
    if collect_details
        metric2_global_swaps = unique(metric2_global_swaps(1:swap_count_metric2, :), 'rows');
    end
    intermediate_orders.after_metric2 = final_order; % Stores the ranking after stage 2.
elseif num_metrics == 3 && strcmp(ranking_mode, 'M1_M3B_M3B')
    % Strict Lexicographic Semiorder (Stage 3B on Metric 2 under M1 neutrality).
    % Resolves arbitrarily sized M1-neutral clusters via adjacent swaps without breaking any M1 win.
    sig_metric2_matrix = all_sig_matrices{2};
    metric2_global_swaps = zeros(0, 2);
    neutral_m1_mask = ~(sig_metric1_matrix | sig_metric1_matrix');
    [final_order, metric2_swaps_b, cycle_detected_m2] = run_stage3b_swaps( ...
        final_order, sig_metric2_matrix, neutral_m1_mask, num_datasets, collect_details);
    if cycle_detected_m2 && ~quiet_mode
        % Cycle Detection: Warn when reverting to the stable Stage 1 ordering.
        warning('HERA:CalculateRanking:CycleM2', '%s', lang.warnings.cycle_detected_m2);
    end
    intermediate_orders.after_metric2 = final_order; % Stores the ranking after stage 2 (3B).
else
    % If logic 2 is skipped, pass the order from metric 1 and set logs to empty.
    intermediate_orders.after_metric2 = intermediate_orders.after_metric1;
    metric2_global_swaps = zeros(0, 2); % Empty array with correct shape
    
    % Define sig_metric2_matrix as empty or all false for M1_M3A / M1_M3B logic,
    % which checks M1 neutrality using M2 as the tie-breaker.
    if num_metrics >= 2
        sig_metric2_matrix = all_sig_matrices{2}; % Still need this for M1_M3A / M1_M3B
    else
        sig_metric2_matrix = false(num_datasets); % Placeholder if no M2
    end
end
%% 4. Rank Swapping based on Metric 3
% This section is conditional based on the ranking mode.
metric3_swaps_a = zeros(0, 2); % Initialize empty
metric3_swaps_b = zeros(0, 2); % Initialize empty
if num_metrics == 2 && strcmp(ranking_mode, 'M1_M3A')
    % Logic 3A (Tie-Break) using Metric 
    % In this mode, Metric 1 is used for neutrality check, Metric 2 is the tie-breaker.
    sig_metric1_neutrality_matrix = all_sig_matrices{1};
    sig_metric2_tiebreak_matrix = all_sig_matrices{2};
    
    if collect_details
        metric3_swaps_a = zeros(m, 2); % Log for swap logic A.
        swap_count_metric3a = 0;
    end
    has_moved = false(1, num_datasets); % Prevents a dataset from being moved multiple times.
    % Logic 1 (A): One-time swap if Metric 1 was neutral.
    for idx = 1:(num_datasets - 1)
        d1 = final_order(idx);
        d2 = final_order(idx + 1);
        
        % Checks the conditions for a swap.
        if ~has_moved(d1) && ~has_moved(d2) && ...
           ~sig_metric1_neutrality_matrix(d1, d2) && ~sig_metric1_neutrality_matrix(d2, d1) && ... % Metric 1 is neutral.
           sig_metric2_tiebreak_matrix(d2, d1) % Metric 2 (as tiebreaker) shows a significant win for the lower rank d2.
            
            final_order([idx, idx + 1]) = final_order([idx + 1, idx]);
            if collect_details
                swap_count_metric3a = swap_count_metric3a + 1;
                metric3_swaps_a(swap_count_metric3a, :) = [d2, d1];
            end
            has_moved([d1, d2]) = true;
        end
    end
    if collect_details
        metric3_swaps_a = metric3_swaps_a(1:swap_count_metric3a, :);
    end
    % Logic 2 (B) is explicitly skipped in this mode.
    
elseif num_metrics == 2 && strcmp(ranking_mode, 'M1_M3B')
    % Logic 3B (Lexicographic Cluster Resolution) using Metric 2 under strict Metric 1 neutrality.
    % Resolves arbitrarily sized M1-neutral clusters iteratively without ever breaking M1 wins.
    sig_metric2_tiebreak_matrix = all_sig_matrices{2};
    neutral_m1_mask = ~(sig_metric1_matrix | sig_metric1_matrix');
    [final_order, metric3_swaps_b, cycle_detected_m3b] = run_stage3b_swaps( ...
        final_order, sig_metric2_tiebreak_matrix, neutral_m1_mask, num_datasets, collect_details);
    if cycle_detected_m3b && ~quiet_mode
        % Cycle Detection: Warn when reverting to the stable Stage 1 ordering.
        warning('HERA:CalculateRanking:CycleM3', '%s', lang.warnings.cycle_detected_m3);
    end
    % Logic 1 (A) is explicitly skipped in this mode.
    
elseif num_metrics == 3 && strcmp(ranking_mode, 'M1_M2_M3')
    % Logic 3A and 3B using Metric 3 
    sig_metric2_neutrality_matrix = all_sig_matrices{2};
    sig_metric3_matrix = all_sig_matrices{3};
    if collect_details
        metric3_swaps_a = zeros(m, 2); % Log for swap logic A.
        swap_count_metric3a = 0;
    end
    has_moved = false(1, num_datasets); % Prevents a dataset from being moved multiple times.
    % Logic 1 (A): One-time swap if Metric 2 was neutral.
    for idx = 1:(num_datasets - 1)
        d1 = final_order(idx);
        d2 = final_order(idx + 1);
        
        % Checks the conditions for a swap.
        if ~has_moved(d1) && ~has_moved(d2) && ...
           ~sig_metric2_neutrality_matrix(d1, d2) && ~sig_metric2_neutrality_matrix(d2, d1) && ... % Metric 2 is neutral.
           sig_metric3_matrix(d2, d1) % Metric 3 shows a significant win for the lower rank d2.
            
            final_order([idx, idx + 1]) = final_order([idx + 1, idx]);
            if collect_details
                swap_count_metric3a = swap_count_metric3a + 1;
                metric3_swaps_a(swap_count_metric3a, :) = [d2, d1];
            end
            has_moved([d1, d2]) = true;
        end
    end
    if collect_details
        metric3_swaps_a = metric3_swaps_a(1:swap_count_metric3a, :);
    end
    
    % Logic 2 (B): Iterative swap if Metric 1 AND 2 were neutral.
    neutral_m12_mask = ~(sig_metric1_matrix | sig_metric1_matrix' | sig_metric2_matrix | sig_metric2_matrix');
    [final_order, metric3_swaps_b, cycle_detected_m3b] = run_stage3b_swaps( ...
        final_order, sig_metric3_matrix, neutral_m12_mask, num_datasets, collect_details);
    if cycle_detected_m3b && ~quiet_mode
        % Cycle Detection: Warn when reverting to the stable Stage 3A ordering.
        warning('HERA:CalculateRanking:CycleM3', '%s', lang.warnings.cycle_detected_m3);
    end

elseif num_metrics == 3 && strcmp(ranking_mode, 'M1_M3B_M3B')
    % Logic 3B (Strict Lexicographic Refinement) using Metric 3 under M1 AND M2 neutrality.
    % Reuses neutral_m1_mask from Stage 2 (3B) and preserves both M1 and M2 wins, guaranteeing Pareto-monotonicity.
    sig_metric3_matrix = all_sig_matrices{3};
    neutral_m12_mask = neutral_m1_mask & ~(sig_metric2_matrix | sig_metric2_matrix');
    [final_order, metric3_swaps_b, cycle_detected_m3b] = run_stage3b_swaps( ...
        final_order, sig_metric3_matrix, neutral_m12_mask, num_datasets, collect_details);
    if cycle_detected_m3b && ~quiet_mode
        % Cycle Detection: Warn when reverting to the stable Stage 2 (3B) ordering.
        warning('HERA:CalculateRanking:CycleM3', '%s', lang.warnings.cycle_detected_m3);
    end
end
% Always set the final intermediate order, even if M3 logic was skipped.
intermediate_orders.after_metric3 = final_order;

%% 5. Finalization and Preparation for Outputs
% Creates the final rank vector (e.g., final_rank(5) = 1 means dataset 5 is rank 1).
final_rank = zeros(num_datasets, 1);
for r = 1:num_datasets
    final_rank(final_order(r)) = r;
end

% Collects all detail information for output and logging in a struct.
if nargout >= 6
    swap_details = struct();
    swap_details.metric1_wins = metric1_wins;
    swap_details.pairwise_swaps_metric1 = all_pairwise_swaps{1};
    swap_details.results_metric1 = all_temp_results{1};
    
    % Dynamically add details for M2 and M3 if they exist
    if num_metrics >= 2
        swap_details.pairwise_swaps_metric2 = all_pairwise_swaps{2};
        swap_details.results_metric2 = all_temp_results{2};
        swap_details.metric2_global_swaps = metric2_global_swaps;
        swap_details.metric2_swaps_b = metric2_swaps_b;
        swap_details.cycle_m2 = cycle_detected_m2;
    else
        % Add empty placeholders if M2 was not run
        swap_details.pairwise_swaps_metric2 = zeros(0, 5);
        swap_details.results_metric2 = cell(m, 7);
        swap_details.metric2_global_swaps = zeros(0, 2);
        swap_details.metric2_swaps_b = zeros(0, 2);
        swap_details.cycle_m2 = cycle_detected_m2;
    end
    
    if num_metrics == 3
        swap_details.pairwise_swaps_metric3 = all_pairwise_swaps{3};
        swap_details.results_metric3 = all_temp_results{3};
        swap_details.metric3_swaps_a = metric3_swaps_a;
        swap_details.metric3_swaps_b = metric3_swaps_b;
        swap_details.cycle_m3b = cycle_detected_m3b;
    else
        % Add placeholders if M3 was not run (metric3_swaps_a/b may still be populated in M1_M3A / M1_M3B mode)
        swap_details.pairwise_swaps_metric3 = zeros(0, 5);
        swap_details.results_metric3 = cell(m, 7);
        swap_details.metric3_swaps_a = metric3_swaps_a;
        swap_details.metric3_swaps_b = metric3_swaps_b;
        swap_details.cycle_m3b = cycle_detected_m3b;
    end
else
    swap_details = struct(); % Return empty if not requested
end
end

function [final_order, swaps_b, cycle_detected] = run_stage3b_swaps(final_order, sig_active, neutral_mask, num_datasets, collect_details)
% RUN_STAGE3B_SWAPS - Iterative adjacent-swap refinement within neutral clusters (Logic 3B).
%
% Syntax:
%   [final_order, swaps_b, cycle_detected] = run_stage3b_swaps(final_order, sig_active, neutral_mask, num_datasets, collect_details)
%
% Description:
%   Iteratively swaps adjacent candidates (d1, d2) whenever they are mutually neutral
%   according to all higher-priority metrics (neutral_mask(d1, d2) == true) and the
%   active metric demonstrates a significant and relevant win for the lower-ranked
%   candidate (sig_active(d2, d1) == true). Because swaps are strictly adjacent under
%   an asymmetric relation, each swap strictly reduces total pairwise inversions
%   (<= N*(N-1)/2 swaps), guaranteeing both cycle-free termination and preservation of
%   all established higher-priority wins. A defensive iteration cap with deterministic
%   rollback is retained for structural safety.
%
% Inputs:
%   final_order     - [1 x N] Current dataset index ordering entering this stage.
%   sig_active      - [N x N] Logical asymmetric win matrix for the active metric.
%   neutral_mask    - [N x N] Logical symmetric neutrality mask across higher-priority metrics.
%   num_datasets    - (double) Number of datasets N.
%   collect_details - (logical) True to record unique executed [winner, loser] swaps (false in bootstrap hot-path).
%
% Outputs:
%   final_order     - [1 x N] Updated dataset index ordering.
%   swaps_b         - [Swaps x 2] Sorted unique [winner, loser] pairs swapped (zeros(0,2) if none/skipped).
%   cycle_detected  - (logical) True if defensive max_iterations cap triggered rollback.

    if collect_details
        % Fixed-size N x N logical tracker avoids dynamic array growth and unique() overhead.
        swapped_mask = false(num_datasets);
    end
    swaps_b = zeros(0, 2);

    % Backup state for Rollback safety
    backup_order = final_order;
    cycle_detected = false;

    changed = true;
    iteration_count = 0;
    max_iterations = num_datasets^2 + 100; % Defensive loop bound (adjacent asymmetric swaps strictly reduce inversions)

    while changed && iteration_count < max_iterations
        changed = false;
        iteration_count = iteration_count + 1;

        for k = 1:(num_datasets - 1)
            d1 = final_order(k);
            d2 = final_order(k + 1);

            % Swap only if higher-priority metrics are neutral AND active metric shows d2 beats d1.
            if neutral_mask(d1, d2) && sig_active(d2, d1)
                final_order([k, k + 1]) = final_order([k + 1, k]);
                if collect_details
                    swapped_mask(d2, d1) = true;
                end
                changed = true;
            end
        end
    end

    if changed && iteration_count >= max_iterations
        % Defensive Rollback:
        % Revert to the stable ranking from the previous stage if the safety bound is ever hit.
        final_order = backup_order;
        cycle_detected = true;
    elseif collect_details && any(swapped_mask, 'all')
        % Extract sorted unique [winner, loser] swap rows matching legacy unique(..., 'rows') order.
        [r_sw, c_sw] = find(swapped_mask);
        swaps_b = sortrows([r_sw(:), c_sw(:)]);
    end
end