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
%   2. Initial Ranking (Metric 1 / Pooled Multi-Metric Stage 1): 
%      - For hierarchical modes ('M1', 'M1_M2', 'M1_M3A', 'M1_M3B', 'M1_M2_M3', 'M1_M3B_M3B'):
%        Creates an initial sorted order based on the number of significant and relevant "wins" according to Metric 1.
%      - For 'M1_POOLED': Non-hierarchically pools statistically significant and practically relevant wins and losses across all loaded metrics (Copeland net-win
%        score = Wins - Losses) with scale-invariant tie-breaking (mean Cliff's Delta -> mean signed RelDiff), completing
%        the ranking in a single stage (Sections 3 and 4 are skipped).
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
%   - 'M1_POOLED':  Non-Hierarchical Pooled Stage 1 across all loaded metrics (Net-Win / Copeland score = Wins - Losses, scale-invariant tie-breaking).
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
valid_ranking_modes = {'M1', 'M1_M2', 'M1_M3A', 'M1_M3B', 'M1_M2_M3', 'M1_M3B_M3B', 'M1_POOLED'};
if ~(ischar(ranking_mode) || (isstring(ranking_mode) && isscalar(ranking_mode))) ...
        || ~any(strcmp(char(ranking_mode), valid_ranking_modes))
    error('HERA:CalculateRanking:InvalidRankingMode', lang.errors.invalid_ranking_mode, strjoin(valid_ranking_modes, ', '));
end
ranking_mode = char(ranking_mode);

% Fail-fast metric-count compatibility check for 2-metric, strict lexicographic, and pooled multi-metric modes
% (M1_M2_M3 intentionally remains permissive here so shared test configs can call calculate_ranking on 1-2 metrics.)
if (strcmp(ranking_mode, 'M1_M3A') || strcmp(ranking_mode, 'M1_M3B') || strcmp(ranking_mode, 'M1_M2')) && num_metrics ~= 2
    msg_fmt = get_ranking_err_fmt(lang, 'invalid_ranking_mode_metric_count', ...
        'Ranking mode "%s" requires exactly %d metrics, got %d.');
    error('HERA:CalculateRanking:InvalidRankingMode', msg_fmt, ranking_mode, 2, num_metrics);
elseif strcmp(ranking_mode, 'M1_M3B_M3B') && num_metrics ~= 3
    msg_fmt = get_ranking_err_fmt(lang, 'invalid_ranking_mode_metric_count', ...
        'Ranking mode "%s" requires exactly %d metrics, got %d.');
    error('HERA:CalculateRanking:InvalidRankingMode', msg_fmt, ranking_mode, 3, num_metrics);
elseif strcmp(ranking_mode, 'M1_POOLED') && num_metrics < 2
    msg_fmt = get_ranking_err_fmt(lang, 'invalid_ranking_mode_min_metrics', ...
        'Ranking mode "%s" requires at least %d metrics, got %d.');
    error('HERA:CalculateRanking:InvalidRankingMode', msg_fmt, ranking_mode, 2, num_metrics);
end
is_pooled_mode = strcmp(ranking_mode, 'M1_POOLED');

% Initialization of cell arrays to store the results for each metric.
all_temp_results = cell(1, num_metrics);
all_sig_matrices = cell(1, num_metrics);
all_alpha_matrices = cell(1, num_metrics);
all_p_value_matrices = cell(1, num_metrics);
all_pairwise_swaps = cell(1, num_metrics);

% Initialize cycle detection and optional Stage 2/3B/Pooled tracking to ensure fields always exist.
cycle_detected_m2 = false;
cycle_detected_m3b = false;
metric2_swaps_b = zeros(0, 2);
pooled_wins = zeros(0, 1);
pooled_losses = zeros(0, 1);
pooled_net_scores = zeros(0, 1);
wins_per_metric = zeros(0, 0);
losses_per_metric = zeros(0, 0);
pair_diff_means = [];
pair_diff_means_cols = cell(1, num_metrics);
if is_pooled_mode
    mean_metrics_all = zeros(num_datasets, num_metrics);
end

% Loop over each metric to perform the statistical tests.
for metric_idx = 1:num_metrics
    % Extracts the relevant data and thresholds for the current metric.
    if isempty(subset_indices)
        % Standard mode: use full metric matrix directly.
        data = all_data{metric_idx};
    else
        % Optimized mode: gather virtual bootstrap subset once per metric instead of per pair.
        data = all_data{metric_idx}(subset_indices, :);
    end
    if is_pooled_mode
        % Compute per-metric means directly from the pre-sliced view to avoid re-indexing in Stage 1.
        if is_clean
            mean_metrics_all(:, metric_idx) = mean(data, 1)';
        else
            mean_metrics_all(:, metric_idx) = mean(data, 1, 'omitnan')';
        end
    elseif metric_idx == 1
        % Retain Metric 1 view to avoid re-indexing subset_indices in Stage 1 mean calculation.
        data_m1 = data;
    end
    d_vals = effect_sizes.d_vals_all(:, metric_idx);
    rel_vals = effect_sizes.rel_vals_all(:, metric_idx);
    d_thr = thresholds.d_thresh(metric_idx);
    r_thr = thresholds.rel_thresh(metric_idx);
    alpha = config.alphas(metric_idx);
    
    if nargout >= 6
        temp_m = cell(m, 7);
    end
    p_values = zeros(m, 1);
    if is_pooled_mode && ~is_clean
        pdm_col = NaN(m, 1);
    end
    
    % Calculates p-values (Wilcoxon signed-rank test) for all pairs.
    for k = 1:m
        i = pair_idx_all(k, 1);
        j = pair_idx_all(k, 2);
        col_i = data(:, i);
        col_j = data(:, j);
        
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
            if is_pooled_mode && any(valid_rows)
                pdm_col(k) = mean(col_i(valid_rows)) - mean(col_j(valid_rows));
            end
        end
        p_values(k) = p;
        if nargout >= 6
            % Stores the raw results of the comparison for later logging.
            temp_m(k, :) = {dataset_names{i}, dataset_names{j}, p, d_vals(k), rel_vals(k), i, j};
        end
    end
    if is_pooled_mode && ~is_clean
        pair_diff_means_cols{metric_idx} = pdm_col;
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
if is_pooled_mode && ~is_clean
    % Track pairwise valid-row mean differences so M1_POOLED signed_rel matches pairwise rel_vals_all under NaNs.
    pair_diff_means = [pair_diff_means_cols{:}];
end

%% 2. Initial Ranking based on Metric 1 (or Non-Hierarchical Pooled Stage 1)
% Flag controlling whether detailed swap logs are collected (skipped in bootstrap hot-path).
collect_details = (nargout >= 6);

% Extracts the results for the first (primary) metric.
sig_metric1_matrix = all_sig_matrices{1};

% Build O(1) symmetric pair lookup matrix to avoid linear find() calls inside sorting loops.
pair_lookup = zeros(num_datasets, num_datasets, 'int32');
for p_idx = 1:m
    u_idx = pair_idx_all(p_idx, 1);
    v_idx = pair_idx_all(p_idx, 2);
    pair_lookup(u_idx, v_idx) = p_idx;
    pair_lookup(v_idx, u_idx) = p_idx;
end

if is_pooled_mode
    % Non-hierarchical pooled Stage 1 across all loaded metrics (Copeland Net-Wins = Wins - Losses).
    [final_order, pooled_wins, pooled_losses, pooled_net_scores, wins_per_metric, losses_per_metric] = ...
        run_stage1_pooled(all_sig_matrices, effect_sizes, mean_metrics_all, pair_diff_means, ...
                          pair_idx_all, pair_lookup, num_datasets, num_metrics);
    metric1_wins = wins_per_metric(:, 1); % Preserve legacy swap_details.metric1_wins contract
    intermediate_orders.after_metric1 = final_order; % Single-stage pooled ranking
else
    if is_clean
        mean_metric1 = mean(data_m1, 1)';
    else
        mean_metric1 = mean(data_m1, 1, 'omitnan')';
    end

    % Counts the number of "wins" (significant comparisons won) for each dataset.
    metric1_wins = sum(sig_metric1_matrix, 2);

    % Canonical starting order sorted by (-wins, -mean) so that if tied-win candidates form a
    % Condorcet cycle in pairwise Cliff's Delta (multiple adjacent-consistent fixed points),
    % convergence selects a unique fixed point independent of arbitrary input column order.
    safe_mean_m1 = mean_metric1;
    % Map NaN means to -Inf so all-NaN datasets deterministically sort last under descending sortrows.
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
                    % d_val is oriented as (col 1 vs col 2) in pair_idx_all, so j beats i when d_val < -eps (i is col 1) or d_val > +eps (j is col 1).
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
end

%% 3. Rank Swapping based on Metric 2 
% Extracts the significance matrix for the second metric.
% This section only runs if the logic mode includes Metric 2 correction.
if num_metrics >= 2 && (strcmp(ranking_mode, 'M1_M2') || strcmp(ranking_mode, 'M1_M2_M3'))
    sig_metric2_matrix = all_sig_matrices{2};
    if collect_details
        % Fixed-size N x N logical tracker avoids dynamic array growth on cycles and unique() overhead.
        swapped_m2_mask = false(num_datasets);
    end
    metric2_global_swaps = zeros(0, 2);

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
                        swapped_m2_mask(d2_idx, d1_idx) = true;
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
        cycle_detected_m2 = true;
    elseif collect_details && any(swapped_m2_mask, 'all')
        % Extract sorted unique [winner, loser] swap rows matching legacy unique(..., 'rows') order.
        [r_sw, c_sw] = find(swapped_m2_mask);
        metric2_global_swaps = sortrows([r_sw(:), c_sw(:)]);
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
    % Logic 3A (Tie-Break) using Metric 2 under Metric 1 neutrality.
    [final_order, metric3_swaps_a] = run_stage3a_swaps( ...
        final_order, all_sig_matrices{1}, all_sig_matrices{2}, num_datasets, m, collect_details);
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
    % Logic 3A (one-time swap if Metric 2 was neutral) followed by Logic 3B using Metric 3.
    sig_metric3_matrix = all_sig_matrices{3};
    [final_order, metric3_swaps_a] = run_stage3a_swaps( ...
        final_order, all_sig_matrices{2}, sig_metric3_matrix, num_datasets, m, collect_details);
    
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
final_rank(final_order) = 1:num_datasets;

% Collects all detail information for output and logging in a struct.
if nargout >= 6
    swap_details = struct();
    swap_details.metric1_wins = metric1_wins;
    swap_details.pooled_wins = pooled_wins;
    swap_details.pooled_losses = pooled_losses;
    swap_details.pooled_net_scores = pooled_net_scores;
    swap_details.wins_per_metric = wins_per_metric;
    swap_details.losses_per_metric = losses_per_metric;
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
    
    if num_metrics >= 3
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

function msg_fmt = get_ranking_err_fmt(lang, key, fallback)
% GET_RANKING_ERR_FMT - Returns localized error format string from lang.errors with fallback.
%
% Inputs:
%   lang     - (struct) Localized language pack.
%   key      - (char) Error key to look up under lang.errors.
%   fallback - (char) Default English format string if key is absent.
%
% Outputs:
%   msg_fmt  - (char) Resolved format string.
    msg_fmt = fallback;
    if isfield(lang, 'errors') && isfield(lang.errors, key)
        msg_fmt = lang.errors.(key);
    end
end

function [final_order, swaps_a] = run_stage3a_swaps(final_order, sig_neutral_ref, sig_active, num_datasets, m, collect_details)
% RUN_STAGE3A_SWAPS - One-time adjacent tie-break swaps under reference neutrality (Logic 3A).
%
% Inputs:
%   final_order     - [1 x N] current dataset ranking order (best to worst).
%   sig_neutral_ref - [N x N] logical win matrix whose neutral pairs permit tie-breaking.
%   sig_active      - [N x N] logical win matrix for the active tie-break metric.
%   num_datasets    - (double) Number of datasets N.
%   m               - (double) Upper bound on pairwise swaps for preallocation.
%   collect_details - (logical) Skips swap-log allocation when false (hot path).
%
% Outputs:
%   final_order - [1 x N] updated ranking order after one-time adjacent swaps.
%   swaps_a     - [K x 2] performed [winner, loser] dataset index pairs.
    if collect_details
        swaps_a = zeros(m, 2);
        swap_count = 0;
    else
        swaps_a = zeros(0, 2);
    end
    % Logic 3A is a strictly one-pass, single-step local tie-break (unlike iterative Logic 3B) to prevent multi-rank cascades.
    has_moved = false(1, num_datasets); % Prevents a dataset from being moved multiple times.
    for idx = 1:(num_datasets - 1)
        d1 = final_order(idx);
        d2 = final_order(idx + 1);
        if ~has_moved(d1) && ~has_moved(d2) && ...
                ~sig_neutral_ref(d1, d2) && ~sig_neutral_ref(d2, d1) && ...
                sig_active(d2, d1)
            final_order([idx, idx + 1]) = final_order([idx + 1, idx]);
            if collect_details
                swap_count = swap_count + 1;
                swaps_a(swap_count, :) = [d2, d1];
            end
            has_moved([d1, d2]) = true;
        end
    end
    if collect_details
        swaps_a = swaps_a(1:swap_count, :);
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

function [final_order, total_wins, total_losses, net_scores, wins_per_metric, losses_per_metric] = ...
    run_stage1_pooled(all_sig_matrices, effect_sizes, mean_metrics_all, pair_diff_means, pair_idx_all, pair_lookup, num_datasets, num_metrics)
% RUN_STAGE1_POOLED - Non-hierarchical multi-metric Stage 1 ranking via pooled effect-size-gated Copeland scores.
%
% Syntax:
%   [final_order, total_wins, total_losses, net_scores, wins_per_metric, losses_per_metric] = ...
%       run_stage1_pooled(all_sig_matrices, effect_sizes, mean_metrics_all, pair_diff_means, pair_idx_all, pair_lookup, num_datasets, num_metrics)
%
% Description:
%   Pools statistically significant and practically relevant pairwise wins and losses equally
%   across all loaded metrics (loop-based over 1:num_metrics for future extensibility) into a
%   symmetric net-win (Copeland) score:
%       net_score(i) = sum_k (wins_k(i) - losses_k(i)).
%   Candidates are canonically initialized in descending order of net score and scale-invariant
%   field averages (mean Cliff's Delta, mean signed RelDiff) so convergence selects a unique
%   fixed point independent of input column order even under Condorcet cycles. Equal net-score
%   ties are refined via adjacent swaps using a strictly asymmetric, scale-invariant hierarchy:
%     1. Mean pairwise Cliff's Delta across valid metrics (|d_bar| > 1e-9).
%     2. Mean pairwise signed Relative Mean Difference across valid metrics (|r_bar| > 1e-9).
%     3. Field-level scale-invariant averages (handles all-NaN pairs or exact zero ties).
%   Because swaps are strictly adjacent under an asymmetric criterion, each swap strictly reduces
%   total pairwise inversions (<= N*(N-1)/2 swaps), guaranteeing cycle-free termination.
%
% Inputs:
%   all_sig_matrices - {1 x M} Cell array of [N x N] logical asymmetric win matrices.
%   effect_sizes     - (struct) Contains d_vals_all [m x M] and rel_vals_all [m x M].
%   mean_metrics_all - [N x M] Per-dataset metric means (used on the NaN-free fast path).
%   pair_diff_means  - [m x M] Pairwise valid-row mean differences (empty on NaN-free fast path).
%   pair_idx_all     - [m x 2] Pairwise dataset index table.
%   pair_lookup      - [N x N] int32 O(1) symmetric lookup table into pair_idx_all.
%   num_datasets     - (double) Number of datasets N.
%   num_metrics      - (double) Number of loaded metrics M (>= 2).
%
% Outputs:
%   final_order       - [1 x N] Ranked dataset indices (Rank 1 .. Rank N).
%   total_wins        - [N x 1] Total statistically significant and practically relevant wins summed across all metrics.
%   total_losses      - [N x 1] Total statistically significant and practically relevant losses summed across all metrics.
%   net_scores        - [N x 1] Pooled Copeland net-win score (total_wins - total_losses).
%   wins_per_metric   - [N x M] Statistically significant and practically relevant win counts per dataset and metric.
%   losses_per_metric - [N x M] Statistically significant and practically relevant loss counts per dataset and metric.

    m = size(pair_idx_all, 1);

    % 1. Aggregate directional wins and losses across all loaded metrics (loop-based over 1:M).
    wins_per_metric   = zeros(num_datasets, num_metrics);
    losses_per_metric = zeros(num_datasets, num_metrics);
    for metric_idx = 1:num_metrics
        sig_mat = all_sig_matrices{metric_idx};
        wins_per_metric(:, metric_idx)   = sum(sig_mat, 2);
        losses_per_metric(:, metric_idx) = sum(sig_mat, 1)';
    end
    total_wins   = sum(wins_per_metric, 2);
    total_losses = sum(losses_per_metric, 2);
    net_scores   = total_wins - total_losses;

    % 2. Compute scale-invariant pairwise tie-break aggregates across valid metrics (NaN-safe).
    % Positive values favor pair_idx_all(k, 1) over pair_idx_all(k, 2).
    mean_d_pairs = mean(effect_sizes.d_vals_all, 2, 'omitnan');
    if isempty(pair_diff_means)
        diff_means = mean_metrics_all(pair_idx_all(:, 1), :) - mean_metrics_all(pair_idx_all(:, 2), :);
    else
        % Pairwise valid-row differences match pairwise rel_vals_all when missing data is non-overlapping.
        diff_means = pair_diff_means;
    end
    diff_means(abs(diff_means) <= 1e-12) = 0; % Guard floating-point noise around zero mean difference
    signed_rel   = sign(diff_means) .* effect_sizes.rel_vals_all;
    mean_r_pairs = mean(signed_rel, 2, 'omitnan');

    % 3. Build field-level scale-invariant averages for canonical, column-order-invariant initialization.
    d_sum_field = zeros(num_datasets, 1);
    d_cnt_field = zeros(num_datasets, 1);
    r_sum_field = zeros(num_datasets, 1);
    r_cnt_field = zeros(num_datasets, 1);
    for k = 1:m
        u = pair_idx_all(k, 1);
        v = pair_idx_all(k, 2);
        dk = mean_d_pairs(k);
        if ~isnan(dk)
            d_sum_field(u) = d_sum_field(u) + dk;
            d_sum_field(v) = d_sum_field(v) - dk;
            d_cnt_field(u) = d_cnt_field(u) + 1;
            d_cnt_field(v) = d_cnt_field(v) + 1;
        end
        rk = mean_r_pairs(k);
        if ~isnan(rk)
            r_sum_field(u) = r_sum_field(u) + rk;
            r_sum_field(v) = r_sum_field(v) - rk;
            r_cnt_field(u) = r_cnt_field(u) + 1;
            r_cnt_field(v) = r_cnt_field(v) + 1;
        end
    end

    safe_d_field = -Inf(num_datasets, 1);
    valid_d = d_cnt_field > 0;
    safe_d_field(valid_d) = d_sum_field(valid_d) ./ d_cnt_field(valid_d);

    safe_r_field = -Inf(num_datasets, 1);
    valid_r = r_cnt_field > 0;
    safe_r_field(valid_r) = r_sum_field(valid_r) ./ r_cnt_field(valid_r);

    % Round finite field averages to 12 digits in the canonical sort key so 1e-16 IEEE-754
    % summation-order drift across permuted columns cannot break column-order invariance.
    d_sort_key = safe_d_field;
    d_sort_key(valid_d) = round(d_sort_key(valid_d), 12);
    r_sort_key = safe_r_field;
    r_sort_key(valid_r) = round(r_sort_key(valid_r), 12);
    [~, final_order] = sortrows([-net_scores, -d_sort_key, -r_sort_key], [1, 2, 3]);

    % 4. Iterative adjacent-swap refinement for equal net-score ties (strictly asymmetric -> cycle-free).
    eps_tol = 1e-9;
    swapped = true;
    iter_count = 0;
    max_iters = num_datasets^2 + 100; % Defensive bound (<= N*(N-1)/2 total inversions)
    while swapped && iter_count < max_iters
        swapped = false;
        iter_count = iter_count + 1;
        for k = 1:(num_datasets - 1)
            i = final_order(k);     % Higher-ranked dataset
            j = final_order(k + 1); % Lower-ranked dataset
            should_swap = false;

            if net_scores(i) < net_scores(j)
                should_swap = true;
            elseif net_scores(i) == net_scores(j)
                row_idx = pair_lookup(i, j);
                if row_idx > 0
                    % Orient pairwise aggregates so positive values indicate j outperforms i.
                    if i == pair_idx_all(row_idx, 1)
                        d_ji = -mean_d_pairs(row_idx);
                        r_ji = -mean_r_pairs(row_idx);
                    else
                        d_ji =  mean_d_pairs(row_idx);
                        r_ji =  mean_r_pairs(row_idx);
                    end

                    if ~isnan(d_ji) && abs(d_ji) > eps_tol
                        % Tie-Break A: Stochastic dominance (mean Cliff's Delta across valid metrics).
                        should_swap = (d_ji > eps_tol);
                    elseif ~isnan(r_ji) && abs(r_ji) > eps_tol
                        % Tie-Break B: Practical magnitude (mean signed RelDiff across valid metrics).
                        should_swap = (r_ji > eps_tol);
                    else
                        % Tie-Break C: Deterministic field-level fallback (all-NaN pair or exact tie).
                        if safe_d_field(j) > safe_d_field(i) + eps_tol
                            should_swap = true;
                        elseif abs(safe_d_field(j) - safe_d_field(i)) <= eps_tol && ...
                               safe_r_field(j) > safe_r_field(i) + eps_tol
                            should_swap = true;
                        end
                    end
                end
            end

            if should_swap
                final_order([k, k + 1]) = final_order([k + 1, k]);
                swapped = true;
            end
        end
    end

    final_order = final_order'; % Convert to a [1 x N] row vector matching Stage 1 contract
end