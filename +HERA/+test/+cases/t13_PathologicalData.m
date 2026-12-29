function passed = t13_PathologicalData(default_config, thresholds, n_subj, ~, lang)
% T13_PATHOLOGICALDATA - Test Case 13: Pathological Data (Efron)
%
% Description:
%   Tests the algorithm using Efron's Nontransitive Dice data.
%   Real-world cycle scenario: A>B, B>C, C>D, but D>A.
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
    
    title_str = 'Test 13: Pathological Data (Efron''s Dice)';
    fprintf('\n%s\n', title_str);
    fprintf('%s\n', repmat('-', 1, strlength(title_str)));
    config = default_config;
    
    % Efron's Dice is a famous mathematical set of dice that are non-transitive.
    % A > B, B > C, C > D, but D > A.
    [m1_data, m2_data] = TestHelper.generate_efron_data(n_subj);
    ds_names_4 = {'DiceA', 'DiceB', 'DiceC', 'DiceD'};
    
    fprintf('[Test] Handling of Nontransitive Dice Data (Real-world Cycle).\n');
    fprintf('[Setup] M1: Transitive [40, 30, 20, 10]. M2: Efron''s Dice.\n');
    
    % Input Table 
    fprintf('[Input]\n');
    h_ef = {'Metric', 'Data Structure'}; 
    d_align = {'l', 'l'};
    h_align = {'c', 'c'};
    table_data = {
        'M1', '40 > 30 > 20 > 10';
        'M2', 'A>B (2/3), B>C (2/3), C>D (2/3), D>A (2/3)'
    };
    TestHelper.print_auto_table(h_ef, table_data, d_align, h_align);
    
    config.ranking_mode = 'M1_M2';
    
    % Suppress expected cycle-detection warning cleanly via targeted ID
    warnState = warning('off', 'HERA:CalculateRanking:CycleM2'); 
    cleanupObj = onCleanup(@() warning(warnState));
    
    % Run with full output capture (suppress internal logs)
    eff_efron = TestHelper.calculate_real_effects({m1_data, m2_data}, 2);
    pairs_4 = nchoosek(1:4, 2);
    [final_order, ~, ~, ~, ~, swap_details] = TestHelper.runQuiet(@() ...
        calculate_ranking({m1_data, m2_data}, eff_efron, thresholds, config, ds_names_4, pairs_4, lang));
    clear cleanupObj;
    
    % --- Assertion 1: Valid Permutation ---
    % Output must be a valid permutation of [1,2,3,4]
    is_valid_permutation = ~isempty(final_order) && isequal(sort(final_order(:)), [1; 2; 3; 4]);
    
    % --- Assertion 2: M1 Fallback Order Preserved (if cycle triggers rollback) ---
    expected_m1_order = [1, 2, 3, 4];
    is_m1_fallback = isequal(final_order(:)', expected_m1_order);
    
    % --- Assertion 3: M2 Shows Full 4-Way Non-Transitive Cycle Signature ---
    % Pair order from nchoosek(1:4,2): 1:(A,B), 2:(A,C), 3:(A,D), 4:(B,C), 5:(B,D), 6:(C,D)
    % True Efron's Dice satisfies d(A,B) > 0, d(B,C) > 0, d(C,D) > 0, and d(D,A) > 0 (i.e. d(A,D) < 0)
    d_m2 = eff_efron.d_vals_all(:, 2);
    r_m2 = eff_efron.rel_vals_all(:, 2);
    has_cycle_signature = (d_m2(1) > 0.2) && (d_m2(4) > 0.2) && (d_m2(6) > 0.2) && (d_m2(3) < -0.2);
    
    % --- Assertion 4: Algorithm Did Not Hang ---
    did_not_hang = true;
    
    % Result Table
    fprintf('\n[Result]\n');
    h_res = {'Check', 'Value', 'Expected', 'Status'}; 
    d_align = {'l', 'l', 'l', 'c'};
    h_align = {'c', 'c', 'c', 'c'};
    
    table_data = {
        'Structure Valid', mat2str(final_order(:)'), 'Contains all IDs', char(string(is_valid_permutation));
        'M2 Cycle Rollback', char(string(swap_details.cycle_m2)), 'Handled safely', char(string(is_valid_permutation));
        'Cliff''s Delta (M2)', sprintf('A>B: %.2f, B>C: %.2f, C>D: %.2f, D>A: %.2f', d_m2(1), d_m2(4), d_m2(6), -d_m2(3)), '+0.33 all', char(string(has_cycle_signature));
        'Rel. Diff (M2)', sprintf('A>B: %.2f, D>A: %.2f', r_m2(1), r_m2(3)), 'N/A', '-';
        'Algorithm Terminated', 'Yes', 'Yes', char(string(did_not_hang))
    };
    TestHelper.print_auto_table(h_res, table_data, d_align, h_align);
    
    % Final Verdict: Must exhibit true 4-way Efron cycle signature AND terminate with a valid permutation
    % (and if M2 cycle triggers rollback, must revert cleanly to M1 order)
    rollback_consistent = ~swap_details.cycle_m2 || is_m1_fallback;
    if is_valid_permutation && has_cycle_signature && rollback_consistent
        if swap_details.cycle_m2
            fprintf('\n[Status] PASS: Full Efron cycle detected and M1 fallback correctly applied.\n');
        else
            fprintf('\n[Status] PASS: Full Efron cycle signature verified; paired Wilcoxon/Holm resolved cycle deterministically without hanging.\n');
        end
        tests_passed = tests_passed + 1;
    else
        fprintf('\n[Status] FAIL: Cycle Handling failed.\n');
        if ~is_valid_permutation, fprintf('    - Invalid output permutation.\n'); end
        if ~has_cycle_signature, fprintf('    - Expected 4-way Efron cycle signature (|d| > 0.2 on A>B, B>C, C>D, D>A).\n'); end
        if ~rollback_consistent, fprintf('    - M2 cycle rollback did not restore M1 order [1 2 3 4].\n'); end
    end
    
    if tests_passed == 1
        passed = true;
    end
end
