function passed = t11_MissingData(default_config, thresholds, ~, styles, lang)
% T11_MISSINGDATA - Test Case 11: Systematic Missing Data Handling
%
% Description:
%   Tests the robustness of the ranking framework against varying levels of
%   missing data (NaN injection) across two complementary validation stages:
%   - Step 1 (Fixed Thresholds): Isolates pairwise deletion inside
%     calculate_ranking across 20%-80% missingness using fixed thresholds.
%   - Step 2 (Dynamic Bootstrapped Thresholds, B = 2000): Validates the full
%     calculate_thresholds -> calculate_ranking pipeline including dynamic
%     SEM lower bounds, effective degrees of freedom, bootstrap quantiles,
%     and a zero-overlap (disjoint) pair edge case (effective n = 0).
%
% Inputs:
%   default_config - (struct) Base configuration
%   thresholds     - (struct) Base fixed thresholds (used in Step 1)
%   ~              - (unused) n_subj override
%   styles         - (struct) Plot styles struct (used for calculate_thresholds)
%   lang           - (struct) Language struct
%
% Returns:
%   passed - (logical) True if both Step 1 and Step 2 pass
%
% Author: Lukas von Erdmannsdorff

    import HERA.test.TestHelper
    import HERA.*

    if nargin < 4 || isempty(styles)
        [~, styles] = TestHelper.get_test_resources();
    end
    if nargin < 5 || isempty(lang)
        lang = HERA.get_language();
    end

    % Preserve global RNG state so local rng() calls do not leak into later tests.
    old_stream = RandStream.getGlobalStream();
    cleanup_stream = onCleanup(@() RandStream.setGlobalStream(old_stream));

    passed = false;
    global_seed = 123;

    title_str = 'Test 11: Systematic Missing Data (NaN) Handling';
    fprintf('\n%s\n', title_str);
    fprintf('%s\n', repmat('-', 1, strlength(title_str)));

    ds_names_5 = {'D1', 'D2', 'D3', 'D4', 'D5'};
    n_test11 = 200;
    % Base data: non-monotonic derangement [2, 10, 4, 8, 6] so no candidate sits at its
    % true rank index in the input matrix (eliminates input-order bias; true order: [2 4 5 3 1]).
    signal_means = [2, 10, 4, 8, 6];
    expected_order = [2, 4, 5, 3, 1];
    m1_full = TestHelper.generate_exact_data(n_test11, signal_means, 2.0);
    config = default_config;
    config.ranking_mode = 'M1';
    config.metric_names = {'M1'};
    pairs_5 = nchoosek(1:5, 2);
    missing_levels = [0.20, 0.40, 0.60, 0.80];

    %% Step 1: Fixed-Threshold Ranking Robustness (Isolated Ranking Logic)
    fprintf('[Test] Step 1: Fixed-threshold ranking robustness under systematic missing data (NaN).\n');

    % Reference Run (Full Data, Fixed Thresholds)
    eff_full = TestHelper.calculate_real_effects({m1_full}, 1);
    [order_ref, ~] = calculate_ranking({m1_full}, eff_full, thresholds, config, ds_names_5, pairs_5, lang);

    % Setup Table (Step 1)
    fprintf('[Setup]\n');
    h_set = {'Parameter', 'Description'};
    d_align = {'l', 'l'};
    h_align = {'c', 'c'};
    table_data = {
        'Data Structure',      sprintf('5 Candidates (D1-D5), n=%d per group', n_test11);
        'Missing Data Levels', '20%, 40%, 60%, 80% (MCAR cell-wise NaN injection)';
        'd_thresh (M1)',       sprintf('%.2f (Fixed)', thresholds.d_thresh(1));
        'rel_thresh (M1)',     sprintf('%.2f (Fixed)', thresholds.rel_thresh(1))
    };
    TestHelper.print_auto_table(h_set, table_data, d_align, h_align);

    % Input Table (Step 1)
    fprintf('\n[Input]\n');
    h_in = {'Parameter', 'Description'};
    table_data = {
        'Signal Profile (M1)', 'Means: [2, 10, 4, 8, 6], SD: 2.0 (Permuted / zero fixed points)';
        'Total Data Points',   sprintf('%d (Matrix: %dx5)', numel(m1_full), n_test11);
        'Expected True Order', mat2str(expected_order);
        'Reference Order',     mat2str(order_ref)
    };
    TestHelper.print_auto_table(h_in, table_data, d_align, h_align);

    step1_passed = isequal(order_ref, expected_order);

    % Result Table (Step 1)
    fprintf('\n[Result]\n');
    h_nan = {'Missing %', 'Mean Pair n', 'Order Match', 'Status'};
    d_align_s1 = {'c', 'c', 'l', 'l'};
    h_align_s1 = {'c', 'c', 'c', 'c'};

    table_data = cell(numel(missing_levels), 4);
    for idx_row = 1:numel(missing_levels)
        lvl = missing_levels(idx_row);
        m1_nan = inject_missing_cells(m1_full, lvl, global_seed + round(lvl * 100));
        mean_pair_n = compute_mean_pair_n(m1_nan, pairs_5);

        % Recalculate with missing data using fixed thresholds
        eff_nan = TestHelper.calculate_real_effects({m1_nan}, 1);
        [order_nan, ~] = calculate_ranking({m1_nan}, eff_nan, thresholds, config, ds_names_5, pairs_5, lang);

        match = isequal(order_nan, order_ref);
        status_str = 'PASS';
        if ~match
            % At 80% missing data (~4% paired overlap), degradation is expected/allowed
            if lvl >= 0.80
                status_str = 'INFO: Degradation Exp.';
            else
                status_str = 'FAIL: Unexpected';
                step1_passed = false;
            end
        end

        table_data(idx_row, :) = { ...
            sprintf('%d%%', round(lvl * 100)), ...
            sprintf('%.1f', mean_pair_n), ...
            mat2str(order_nan), ...
            status_str ...
        };
    end
    TestHelper.print_auto_table(h_nan, table_data, d_align_s1, h_align_s1);

    if step1_passed
        fprintf('\n[Status] Step 1 PASS: Fixed-threshold ranking works robustly with missing data.\n');
    else
        fprintf('\n[Status] Step 1 FAIL: Unexpected ranking degradation under fixed thresholds.\n');
    end

    %% Step 2: Dynamic Bootstrapped Thresholds (B = 2000) & Ranking under Missing Data
    fprintf('\n[Test] Step 2: Dynamic bootstrapped thresholds (B = 2000) & ranking under missing data (NaN).\n');

    manual_B_thr = 2000;
    config_dyn = config;
    config_dyn.create_reports = false;
    config_dyn.quiet_mode = true;

    % Setup Table (Step 2)
    fprintf('[Setup]\n');
    table_data_s2_setup = {
        'Data Structure',       sprintf('5 Candidates (D1-D5), n=%d per group (10 pairs)', n_test11);
        'Signal Profile (M1)',  'Means: [2, 10, 4, 8, 6], SD: 2.0 (True order: [2 4 5 3 1])';
        'Threshold Estimation', sprintf('Dynamic via HERA.calculate_thresholds (manual_B = %d, CI = %.0f%%)', manual_B_thr, config_dyn.ci_level * 100);
        'Missing Data Levels',  '0% (Ref), 20%, 40%, 60%, 80% (MCAR cell-wise NaN injection)';
        'Disjoint Pair Guard',  'D1 (mean 2) missing 1..100, D3 (mean 4) missing 101..200 (0-win tie, reversed input order)'
    };
    TestHelper.print_auto_table(h_set, table_data_s2_setup, d_align, h_align);

    dyn_levels = [0.00, missing_levels];
    num_dyn_rows = numel(dyn_levels) + 1; % 5 missingness levels + 1 disjoint-pair edge case
    table_data_s2 = cell(num_dyn_rows, 8);
    sem_bounds = NaN(1, numel(dyn_levels));

    step2_passed = true;
    order_dyn_ref = [];

    for idx_row = 1:numel(dyn_levels)
        lvl = dyn_levels(idx_row);
        if lvl == 0
            m1_case = m1_full;
            lvl_label = '0% (Ref)';
        else
            m1_case = inject_missing_cells(m1_full, lvl, global_seed + round(lvl * 100));
            lvl_label = sprintf('%d%%', round(lvl * 100));
        end
        mean_pair_n = compute_mean_pair_n(m1_case, pairs_5);

        % Deterministic isolated stream per level for threshold bootstrapping
        s_thr = RandStream('mlfg6331_64', 'Seed', global_seed + 1000 + round(lvl * 100));
        [d_thr, rel_thr, rel_thr_b, min_rel_thr, d_vals_all, rel_vals_all, pair_idx_out, selected_B] = ...
            calculate_thresholds({m1_case}, n_test11, config_dyn, "", manual_B_thr, s_thr, styles, lang);

        sem_bounds(idx_row) = min_rel_thr(1);

        % Validate threshold integrity (finite, bounded, SEM lower bound respected, B honored)
        thr_valid = (selected_B == manual_B_thr) && ...
                    isfinite(d_thr(1)) && (d_thr(1) >= 0) && (d_thr(1) <= 1) && ...
                    isfinite(rel_thr(1)) && isfinite(rel_thr_b(1)) && isfinite(min_rel_thr(1)) && ...
                    (min_rel_thr(1) > 0) && (rel_thr(1) >= min_rel_thr(1) - 1e-12);

        eff_dyn = struct('d_vals_all', d_vals_all, 'rel_vals_all', rel_vals_all);
        thr_dyn = struct('d_thresh', d_thr, 'rel_thresh', rel_thr, ...
                         'rel_thresh_b', rel_thr_b, 'min_rel_thresh', min_rel_thr);
        [order_dyn, ~] = calculate_ranking({m1_case}, eff_dyn, thr_dyn, config_dyn, ds_names_5, pair_idx_out, lang);

        if lvl == 0
            order_dyn_ref = order_dyn;
            if thr_valid && isequal(order_dyn_ref, order_ref)
                status_str = 'REF (PASS)';
            else
                status_str = 'FAIL: Ref Invalid';
                step2_passed = false;
            end
        else
            match_dyn = isequal(order_dyn, order_dyn_ref);
            if ~thr_valid
                status_str = 'FAIL: Invalid Thr.';
                step2_passed = false;
            elseif match_dyn
                status_str = 'PASS';
            elseif lvl >= 0.80
                status_str = 'INFO: Degradation Exp.';
            else
                status_str = 'FAIL: Unexpected';
                step2_passed = false;
            end
        end

        table_data_s2(idx_row, :) = { ...
            lvl_label, ...
            sprintf('%.1f', mean_pair_n), ...
            sprintf('%.4f', d_thr(1)), ...
            sprintf('%.4f', rel_thr(1)), ...
            sprintf('%.4f', rel_thr_b(1)), ...
            sprintf('%.4f', min_rel_thr(1)), ...
            mat2str(order_dyn), ...
            status_str ...
        };
    end

    % Disjoint-Pair Edge Case: D1 (col 1, mean 2) and D3 (col 3, mean 4) have zero overlapping
    % valid rows (effective n = 0) and tie at 0 wins, forcing the NaN mean fallback to actively
    % overcome the reversed input column order (D3 must rank ahead of D1).
    m1_disjoint = m1_full;
    m1_disjoint(1:100, 1) = NaN;
    m1_disjoint(101:200, 3) = NaN;
    mean_pair_n_disj = compute_mean_pair_n(m1_disjoint, pairs_5);

    s_disj = RandStream('mlfg6331_64', 'Seed', global_seed + 2000);
    [d_thr_d, rel_thr_d, rel_thr_bd, min_rel_d, d_vals_d, rel_vals_d, pair_idx_d, selected_B_d] = ...
        calculate_thresholds({m1_disjoint}, n_test11, config_dyn, "", manual_B_thr, s_disj, styles, lang);

    pair_1_3 = find(pair_idx_d(:, 1) == 1 & pair_idx_d(:, 2) == 3, 1);
    disjoint_nan_triggered = ~isempty(pair_1_3) && isnan(d_vals_d(pair_1_3, 1)) && isnan(rel_vals_d(pair_1_3, 1));
    thr_disj_valid = (selected_B_d == manual_B_thr) && ...
                     isfinite(d_thr_d(1)) && (d_thr_d(1) > 0) && (d_thr_d(1) <= 1) && ...
                     isfinite(rel_thr_d(1)) && isfinite(rel_thr_bd(1)) && isfinite(min_rel_d(1)) && ...
                     (min_rel_d(1) > 0) && (rel_thr_d(1) >= min_rel_d(1) - 1e-12);

    eff_disj = struct('d_vals_all', d_vals_d, 'rel_vals_all', rel_vals_d);
    thr_disj = struct('d_thresh', d_thr_d, 'rel_thresh', rel_thr_d, ...
                      'rel_thresh_b', rel_thr_bd, 'min_rel_thresh', min_rel_d);
    [order_disj, ~] = calculate_ranking({m1_disjoint}, eff_disj, thr_disj, config_dyn, ds_names_5, pair_idx_d, lang);
    order_disj_valid = isequal(order_disj, expected_order);

    if disjoint_nan_triggered && thr_disj_valid && order_disj_valid
        disj_status = 'PASS (NaN Filtered)';
    else
        disj_status = 'FAIL: Disjoint Guard';
        step2_passed = false;
    end

    table_data_s2(num_dyn_rows, :) = { ...
        'Disjoint (D1-D3)', ...
        sprintf('%.1f', mean_pair_n_disj), ...
        sprintf('%.4f', d_thr_d(1)), ...
        sprintf('%.4f', rel_thr_d(1)), ...
        sprintf('%.4f', rel_thr_bd(1)), ...
        sprintf('%.4f', min_rel_d(1)), ...
        mat2str(order_disj), ...
        disj_status ...
    };

    % Verify SEM lower bound responds plausibly to substantial effective-n loss (60% > 0%)
    sem_responsive = (sem_bounds(4) > sem_bounds(1));
    if ~sem_responsive
        step2_passed = false;
    end

    % Result Table (Step 2)
    fprintf('\n[Result]\n');
    h_dyn = {'Missing %', 'Mean Pair n', 'd_thresh', 'rel_thresh', 'rel_thr (Boot)', 'min_rel (SEM)', 'Order', 'Status'};
    d_align_s2 = {'l', 'c', 'c', 'c', 'c', 'c', 'l', 'l'};
    h_align_s2 = {'c', 'c', 'c', 'c', 'c', 'c', 'c', 'c'};
    TestHelper.print_auto_table(h_dyn, table_data_s2, d_align_s2, h_align_s2);

    % Summary Diagnostics Table (Step 2 Checks)
    fprintf('\n[Diagnostics]\n');
    h_diag = {'Validation Criterion', 'Observed', 'Expected', 'Status'};
    d_diag = {'l', 'l', 'l', 'c'};
    h_diag_a = {'c', 'c', 'c', 'c'};
    diag_data = {
        'SEM Lower Bound Scaling (60% vs 0%)', sprintf('%.4f > %.4f', sem_bounds(4), sem_bounds(1)), 'Increase with NaN loss', char(string(sem_responsive));
        'Disjoint Pair NaN Detection (D1-D3)', sprintf('d=%g, rel=%g', d_vals_d(pair_1_3, 1), rel_vals_d(pair_1_3, 1)), 'NaN in pair effect', char(string(disjoint_nan_triggered));
        'Disjoint Pair Threshold Filtering',   sprintf('d_thr=%.4f, rel_thr=%.4f', d_thr_d(1), rel_thr_d(1)), 'Finite > 0', char(string(thr_disj_valid));
        'Disjoint Pair Reversed Order Check',  mat2str(order_disj), mat2str(expected_order), char(string(order_disj_valid))
    };
    TestHelper.print_auto_table(h_diag, diag_data, d_diag, h_diag_a);

    if step2_passed
        fprintf('\n[Status] Step 2 PASS: Dynamic thresholds (B = %d) and ranking handle missing data robustly.\n', manual_B_thr);
    else
        fprintf('\n[Status] Step 2 FAIL: Dynamic threshold or ranking validation failed under missing data.\n');
    end

    if step1_passed && step2_passed
        fprintf('\n[Status] PASS: Missing data robustness verified for both fixed and dynamic (B = %d) thresholds.\n', manual_B_thr);
        passed = true;
    else
        fprintf('\n[Status] FAIL: One or more missing data robustness checks failed.\n');
    end
end

function m_nan = inject_missing_cells(m_full, missing_fraction, seed_val)
% INJECT_MISSING_CELLS - Deterministically masks a fraction of matrix cells as NaN (MCAR).
%
% Inputs:
%   m_full           - (double matrix) Complete source data matrix.
%   missing_fraction - (double) Fraction of total elements in [0, 1] to set to NaN.
%   seed_val         - (double) Seed for the local twister RNG stream.
%
% Outputs:
%   m_nan            - (double matrix) Copy of m_full with deterministically injected NaNs.
    m_nan = m_full;
    num_missing = round(numel(m_nan) * missing_fraction);
    s_local = RandStream('twister', 'Seed', seed_val);
    m_nan(randperm(s_local, numel(m_nan), num_missing)) = NaN;
end

function mean_pair_n = compute_mean_pair_n(data_mat, pair_idx)
% COMPUTE_MEAN_PAIR_N - Returns the mean valid paired sample size across all candidate pairs.
%
% Inputs:
%   data_mat    - [n x N] double matrix that may contain NaN values.
%   pair_idx    - [P x 2] double matrix of pairwise column index combinations.
%
% Outputs:
%   mean_pair_n - (double) Average count of rows non-NaN in both columns across all pairs.
    num_pairs = size(pair_idx, 1);
    pair_counts = zeros(num_pairs, 1);
    for k = 1:num_pairs
        pair_counts(k) = sum(~isnan(data_mat(:, pair_idx(k, 1))) & ~isnan(data_mat(:, pair_idx(k, 2))));
    end
    mean_pair_n = mean(pair_counts);
end
