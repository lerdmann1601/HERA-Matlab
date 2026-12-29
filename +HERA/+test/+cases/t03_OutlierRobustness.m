function passed = t03_OutlierRobustness(default_config, thresholds, n_subj, ~, lang)
% T03_OUTLIERROBUSTNESS - Test Case 3: Outlier Robustness & Threshold Logic
%
% Description:
%   Tests the "AND" condition in ranking logic:
%   Win = (p <= alpha) AND (|d| >= d_thresh) AND (r >= r_thresh).
%   Verifies that missing just one criterion results in Neutral rank.
%
% Inputs:
%   default_config - (struct) Base configuration
%   thresholds     - (struct) Base thresholds
%   n_subj         - (int)    Sample size
%   ~              - (unused) styles
%   lang           - (struct) Language struct
%
% Returns:
%   passed - (logical) True if test passes
%
% Author: Lukas von Erdmannsdorff

    import HERA.test.TestHelper
    import HERA.*
    
    if nargin < 5 || isempty(lang)
        lang = HERA.get_language();
    end
    
    passed = false;
    tests_passed = 0;
    
    global_seed = 123; % From main script context
    
    title_str = 'Test 3: Outlier Robustness & Threshold Logic (Divergence Check)';
    fprintf('\n%s\n', title_str);
    fprintf('%s\n', repmat('-', 1, strlength(title_str)));
    config = default_config;
    
    alpha_val = config.alphas(1);
    
    fprintf('[Test] Win condition = (p <= alpha) AND (|d| >= d_thr) AND (r >= r_thr).\n');
    fprintf('[Setup] N=4 Candidates, n=%d Subjects, Fixed Thresholds (alpha=%.2f, d_thr=%.2f, r_thr=%.2f).\n', n_subj, alpha_val, 0.20, 0.05);
    fprintf('        Generating synthetic edge cases to test partial criteria matches.\n');
    
    % Case 1: High Delta, but trivial RelDiff (Microscopic difference with 0 variance)
    d1_micro = ones(n_subj, 1) * 1.001;
    d2_micro = ones(n_subj, 1) * 1.000;
    
    % Case 2: High RelDiff AND significant p-value, but low Cliff's Delta
    % A tiny systematic shift (+0.01) yields p < 0.001, while one massive outlier inflates RelDiff >> 0.05,
    % isolating the Cliff's Delta threshold (|d| < 0.20) as the sole failing criterion.
    rng(global_seed);
    d3_noise = randn(n_subj, 1) + 10;
    d4_outlier = d3_noise + 0.01;
    d4_outlier(1) = 1000; % Massive Mean shift due to one value, stochastic dominance remains negligible
    
    data_robust = [d1_micro, d2_micro, d3_noise, d4_outlier];
    names_robust = {'Micro1', 'Micro2', 'Noise', 'Outlier'};
    
    % Set explicit thresholds for verification
    thr_robust = thresholds;
    thr_robust.d_thresh = [0.2, 0.2, 0.2]; % Delta must be > 0.2
    thr_robust.rel_thresh = [0.05, 0.05, 0.05]; % RelDiff must be > 5%
    
    % Input Table 
    fprintf('[Input]\n');
    h_in = {'Comparison', 'Scenario', 'Target Failure'}; 
    d_align = {'l', 'l', 'l'};
    h_align = {'c', 'c', 'c'};
    
    table_data = {
        'Micro1 vs Micro2', 'High Delta (determin.), Trivial RelDiff', 'Fail RelDiff';
        'Noise vs Outlier', 'High Mean Diff, Low Median Diff (d)', 'Fail Delta';
        'Thresholds', 'Delta > 0.20, RelDiff > 0.05', '-'
    };
    TestHelper.print_auto_table(h_in, table_data, d_align, h_align);
    
    eff_robust = TestHelper.calculate_real_effects({data_robust}, 1);
    
    % Analyze Pair 1: Micro1 vs Micro2
    d_p1 = eff_robust.d_vals_all(1, 1); 
    r_p1 = eff_robust.rel_vals_all(1, 1);
    
    % Analyze Pair 2: Noise vs Outlier (Index 3 vs 4)
    d_p2 = eff_robust.d_vals_all(6, 1); 
    r_p2 = eff_robust.rel_vals_all(6, 1);
    
    % Run Ranking
    [~, ~, all_sig_rob, ~, all_p_value_matrices] = calculate_ranking({data_robust}, eff_robust, thr_robust, config, names_robust, nchoosek(1:4, 2), lang);
    
    p_p1 = all_p_value_matrices{1}(1, 2);
    p_p2 = all_p_value_matrices{1}(3, 4);
    
    % Check Results: Did any pair register a "Win"?
    win_micro = all_sig_rob{1}(1, 2) || all_sig_rob{1}(2, 1);
    win_outlier = all_sig_rob{1}(3, 4) || all_sig_rob{1}(4, 3);
    
    % Result Table
    fprintf('\n[Result]\n');
    h_res = {'Pair', 'p-value', 'Delta', 'RelDiff', 'Win (Exp: 0)'}; 
    d_align = {'l', 'c', 'c', 'c', 'c'}; 
    h_align = {'c', 'c', 'c', 'c', 'c'};
        
    table_data = {
        'Micro1 vs Micro2', sprintf('%.3f', p_p1), sprintf('%.2f', abs(d_p1)), sprintf('%.4f', r_p1), sprintf('%d', win_micro);
        'Noise vs Outlier', sprintf('%.3f', p_p2), sprintf('%.2f', abs(d_p2)), sprintf('%.2f', r_p2), sprintf('%d', win_outlier)
    };
    TestHelper.print_auto_table(h_res, table_data, d_align, h_align);
    
    % Validation: Verify each case fails ONLY its intended threshold and yields no win
    isolated_ok = (p_p1 < 0.01 && abs(d_p1) >= 0.20 && r_p1 < 0.05) && ...
                  (p_p2 < 0.01 && abs(d_p2) < 0.20 && r_p2 >= 0.05);
    if ~win_micro && ~win_outlier && isolated_ok
        fprintf('\n[Status] PASS: Partial criteria matches correctly rejected.\n');
        tests_passed = tests_passed + 1;
    else
        fprintf('\n[Status] FAIL: Robustness logic failed. MicroWin: %d, OutlierWin: %d\n', win_micro, win_outlier);
    end
    
    if tests_passed == 1
        passed = true;
    end
end
