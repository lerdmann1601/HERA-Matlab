classdef OutputReporting
    % OUTPUTREPORTING - Unit Test Cases for Output Logs & Console Logic Reporting
    %
    % Description:
    %   Provides modular unit tests for HERA.output.save_log and
    %   HERA.output.print_logic_steps across all ranking modes, power-analysis
    %   column schemas, and M2 cycle-rollback reporting branches.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - Hierarchical modes: M1_M2_M3 (with power, 15 visible cols) & M1_M3A (without power, 14 cols)
    %   - Cycle, single-metric & pooled modes: M1_M2 cycle rollback, M1, and M1_POOLED
    %   - Table writers: save_bca_table & save_ranking_table verbose/CSV-off contract checks
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_output_logs_and_logic_steps_hierarchical_modes(testCase, lang)
            % Case: Output Log CSV & Console Logic Steps (M1_M2_M3 & M1_M3A)
            % Description: Verifies HERA.output.save_log and print_logic_steps for
            %              M1_M2_M3 (with power analysis -> 15 visible columns) and
            %              M1_M3A (without power analysis -> 14 columns).

            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmp_dir = fixture.Folder;

            [d_m1, d_m2, d_m3, ds_names, pairs, m, thr, base_cfg] = build_output_test_fixture();

            %% 1. Scenario A: M1_M2_M3 with Power Analysis Enabled (15 Visible Columns)
            all_d3 = {d_m1, d_m2, d_m3};
            eff3 = HERA.test.TestHelper.calculate_real_effects(all_d3, 3);
            cfg3 = base_cfg; cfg3.ranking_mode = 'M1_M2_M3'; cfg3.timestamp = 'ModeM1M2M3';
            [f_ord, f_rnk, all_sig, all_p, all_a, sw, inter] = HERA.calculate_ranking( ...
                all_d3, eff3, thr, cfg3, ds_names, pairs, lang);

            res3 = struct('final_order', f_ord, 'final_rank', f_rnk, ...
                'all_sig_matrices', {all_sig}, 'all_p_value_matrices', {all_p}, ...
                'all_alpha_matrices', {all_a}, 'swap_details', sw, ...
                'intermediate_orders', inter, ...
                'ci_d_all', zeros(m, 2, 3), 'ci_r_all', zeros(m, 2, 3), ...
                'power_results', struct('power_matrices', {{0.9 * ones(m, 1), 0.8 * ones(m, 1), 0.7 * ones(m, 1)}}));
            shared3 = struct('lang', lang, 'metric_names', {{'M1', 'M2', 'M3'}}, ...
                'dataset_names', {ds_names}, 'num_datasets', 4, 'pair_idx_all', pairs, ...
                'mean_metrics', [mean(d_m1, 1)', mean(d_m2, 1)', mean(d_m3, 1)'], ...
                'csv_dir', tmp_dir, 'config', cfg3);

            out3 = HERA.test.TestHelper.captureOutput(@() HERA.output.print_logic_steps(res3, thr, cfg3, shared3));
            testCase.verifyTrue(all(contains(out3, {'M1', 'M2', 'M3', 'D1'})), ...
                'M1_M2_M3 console output must report all three metrics and dataset labels');
            HERA.test.TestHelper.runQuiet(@() HERA.output.save_log(res3, thr, cfg3, shared3));

            log3_path = fullfile(tmp_dir, 'log_ModeM1M2M3.csv');
            testCase.verifyTrue(isfile(log3_path), 'M1_M2_M3 log CSV must be created');
            T3 = readtable(log3_path, 'VariableNamingRule', 'preserve');
            testCase.verifyEqual(width(T3), 15, 'Log CSV with power must contain 15 visible columns (excluding sort_key)');
            testCase.verifyEqual(height(T3), 3 * m, 'M1_M2_M3 log must record all pairs for M1, M2, and M3');

            %% 2. Scenario B: M1_M3A Without Power Analysis (2-Metric 3A Log & Console Branch)
            all_d2 = {d_m1, d_m3};
            eff2 = HERA.test.TestHelper.calculate_real_effects(all_d2, 2);
            cfg2 = base_cfg; cfg2.ranking_mode = 'M1_M3A'; cfg2.timestamp = 'ModeM1M3A';
            thr2 = struct('d_thresh', [0.15, 0.15], 'rel_thresh', [0.05, 0.05]);
            [f_ord2, f_rnk2, all_sig2, all_p2, all_a2, sw2, inter2] = HERA.calculate_ranking( ...
                all_d2, eff2, thr2, cfg2, ds_names, pairs, lang);

            res2 = struct('final_order', f_ord2, 'final_rank', f_rnk2, ...
                'all_sig_matrices', {all_sig2}, 'all_p_value_matrices', {all_p2}, ...
                'all_alpha_matrices', {all_a2}, 'swap_details', sw2, ...
                'intermediate_orders', inter2, ...
                'ci_d_all', zeros(m, 2, 2), 'ci_r_all', zeros(m, 2, 2), ...
                'power_results', []);
            shared2 = shared3;
            shared2.metric_names = {'M1', 'M3'};
            shared2.mean_metrics = [mean(d_m1, 1)', mean(d_m3, 1)'];
            shared2.config = cfg2;

            out2 = HERA.test.TestHelper.captureOutput(@() HERA.output.print_logic_steps(res2, thr2, cfg2, shared2));
            testCase.verifyTrue(all(contains(out2, {'M1', 'M3'})), ...
                'M1_M3A console output must report both M1 and M3 stages');
            testCase.verifySubstring(out2, sprintf(lang.output.metric3.swaps_header_3a_2m, 'M3'), ...
                'M1_M3A console output must print Logic 3(1) header, not Logic 3B');
            cfg2b = cfg2; cfg2b.ranking_mode = 'M1_M3B';
            shared2b = shared2; shared2b.config = cfg2b;
            out2b = HERA.test.TestHelper.captureOutput(@() HERA.output.print_logic_steps(res2, thr2, cfg2b, shared2b));
            testCase.verifySubstring(out2b, sprintf(lang.output.metric3.swaps_header_3b_2m, 'M3'), ...
                'M1_M3B console output must print Logic 3(2) header, not Logic 3(1)');
            testCase.verifyEqual(HERA.output.format_text("MethodA", 12, 'l'), 'MethodA     ');
            testCase.verifyEqual(HERA.output.format_text("LongMethod", 4, 'c'), 'LongMethod');
            HERA.test.TestHelper.runQuiet(@() HERA.output.save_log(res2, thr2, cfg2, shared2));

            log2_path = fullfile(tmp_dir, 'log_ModeM1M3A.csv');
            testCase.verifyTrue(isfile(log2_path), 'M1_M3A log CSV must be created');
            T2 = readtable(log2_path, 'VariableNamingRule', 'preserve');
            testCase.verifyEqual(width(T2), 14, 'Log CSV without power must contain 14 columns');

            % Verify print_logic_steps orients d and d CI positively when j > i wins (D4 > D1 in M2),
            % and save_log emits '[NaN, NaN]' (never aliasing row 1) on missing pair lookup and escapes '"' headers.
            res_rev = res3;
            res_rev.ci_d_all = repmat([-0.8, -0.2], [m, 1, 3]);
            out_rev = HERA.test.TestHelper.captureOutput(@() HERA.output.print_logic_steps(res_rev, thr, cfg3, shared3));
            testCase.verifySubstring(out_rev, '[+0.200, +0.800]', ...
                'Reversed swap pair (D4 > D1) must flip negative CI bounds into winner-vs-loser frame');
            testCase.verifyTrue(~isempty(regexp(out_rev, 'D4\s*\|\s*>\s*\|\s*D1\s*\|[^|\n]*\|\s*\+\d\.\d{3}', 'once')), ...
                'Reversed swap pair (D4 > D1) must display positive Cliff''s Delta');
            cfg_miss = cfg2; cfg_miss.timestamp = 'ModeMissPair';
            shared_miss = shared2;
            shared_miss.config = cfg_miss;
            shared_miss.pair_idx_all = pairs(2:end, :); % Drop pair (1, 2)
            shared_miss.lang.output.log.headers_no_power{1} = 'Dataset "1"';
            res_miss = res2;
            res_miss.ci_d_all = repmat([0.111, 0.222], [size(shared_miss.pair_idx_all, 1), 1, 2]);
            res_miss.ci_r_all = repmat([0.333, 0.444], [size(shared_miss.pair_idx_all, 1), 1, 2]);
            testCase.verifyWarning(@() HERA.test.TestHelper.runQuiet( ...
                @() HERA.output.save_log(res_miss, thr2, cfg_miss, shared_miss)), 'HERA:Output:PairIndexNotFound');
            log_miss_path = fullfile(tmp_dir, 'log_ModeMissPair.csv');
            lines_miss = readlines(log_miss_path);
            testCase.verifySubstring(lines_miss(1), '"Dataset ""1"""', 'CSV headers must RFC-4180 escape double quotes');
            testCase.verifyTrue(any(contains(lines_miss, '[NaN, NaN]')), 'Missing pair lookup must emit [NaN, NaN]');
        end

        function test_output_logs_and_logic_steps_cycle_m1_and_pooled(testCase, lang)
            % Case: Output Log CSV & Console Logic Steps (Cycle Rollback, M1 & M1_POOLED)
            % Description: Verifies reason_m2_cycle log handling under injected M2 cycle,
            %              single-metric M1 output, and 3-metric M1_POOLED log/console reporting.

            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmp_dir = fixture.Folder;

            [d_m1, d_m2, d_m3, ds_names, pairs, m, thr, base_cfg] = build_output_test_fixture();
            thr2 = struct('d_thresh', [0.15, 0.15], 'rel_thresh', [0.05, 0.05]);
            n_subj = size(d_m1, 1);

            shared_base = struct('lang', lang, 'metric_names', {{'M1', 'M2', 'M3'}}, ...
                'dataset_names', {ds_names}, 'num_datasets', 4, 'pair_idx_all', pairs, ...
                'mean_metrics', [mean(d_m1, 1)', mean(d_m2, 1)', mean(d_m3, 1)'], ...
                'csv_dir', tmp_dir, 'config', base_cfg);

            %% 1. Scenario C: M1_M2 with Injected M2 Cycle (reason_m2_cycle Log Branch)
            ds3 = {'D1', 'D2', 'D3'};
            p3 = nchoosek(1:3, 2);
            m3_p = size(p3, 1);
            c_m1 = HERA.test.TestHelper.generate_exact_data(n_subj, [30, 20, 10], 1.0);
            c_m2 = HERA.test.TestHelper.generate_exact_data(n_subj, [0, 0, 0], 1.0);
            eff_c = HERA.test.TestHelper.calculate_real_effects({c_m1, c_m2}, 2);
            % [-0.9; 0.9; -0.9] encodes the 3-cycle D2 > D1 > D3 > D2; alpha = 3.0 (> 1.0)
            % unconditionally bypasses Holm-Bonferroni so M2 triggers cycle rollback.
            eff_c.d_vals_all(:, 2) = [-0.9; 0.9; -0.9];
            eff_c.rel_vals_all(:, 2) = [0.9; 0.9; 0.9];
            cfg_c = base_cfg; cfg_c.ranking_mode = 'M1_M2'; cfg_c.alphas = [0.05, 3.0]; cfg_c.timestamp = 'ModeCycle';
            [f_ordc, f_rnkc, all_sigc, all_pc, all_ac, swc, interc] = HERA.calculate_ranking( ...
                {c_m1, c_m2}, eff_c, thr2, cfg_c, ds3, p3, lang);
            testCase.verifyTrue(swc.cycle_m2, 'Injected cycle must set cycle_m2 = true');

            resc = struct('final_order', f_ordc, 'final_rank', f_rnkc, ...
                'all_sig_matrices', {all_sigc}, 'all_p_value_matrices', {all_pc}, ...
                'all_alpha_matrices', {all_ac}, 'swap_details', swc, ...
                'intermediate_orders', interc, ...
                'ci_d_all', zeros(m3_p, 2, 2), 'ci_r_all', zeros(m3_p, 2, 2), ...
                'power_results', []);
            sharedc = struct('lang', lang, 'metric_names', {{'M1', 'M2'}}, ...
                'dataset_names', {ds3}, 'num_datasets', 3, 'pair_idx_all', p3, ...
                'mean_metrics', [mean(c_m1, 1)', mean(c_m2, 1)'], ...
                'csv_dir', tmp_dir, 'config', cfg_c);
            HERA.test.TestHelper.runQuiet(@() HERA.output.save_log(resc, thr2, cfg_c, sharedc));
            logc_path = fullfile(tmp_dir, 'log_ModeCycle.csv');
            testCase.verifyTrue(isfile(logc_path), 'Cycle rollback log CSV must be created');
            Tc = readtable(logc_path, 'VariableNamingRule', 'preserve');
            testCase.verifyEqual(height(Tc), 2 * m3_p, 'M1_M2 cycle log must record all pairs for both metrics');
            testCase.verifyEqual(width(Tc), 14, 'Cycle log without power must contain 14 columns');
            testCase.verifyTrue(any(contains(string(Tc.Reason), lang.output.log.reason_m2_cycle)), ...
                'Cycle log must record the localized M2 cycle rollback reason');

            %% 2. Scenario D: M1-Only Mode (1 Metric)
            eff1 = HERA.test.TestHelper.calculate_real_effects({d_m1}, 1);
            cfg1 = base_cfg; cfg1.ranking_mode = 'M1'; cfg1.timestamp = 'ModeM1';
            thr1 = struct('d_thresh', 0.15, 'rel_thresh', 0.05);
            [f_ord1, f_rnk1, all_sig1, all_p1, all_a1, sw1, inter1] = HERA.calculate_ranking( ...
                {d_m1}, eff1, thr1, cfg1, ds_names, pairs, lang);
            res1 = struct('final_order', f_ord1, 'final_rank', f_rnk1, ...
                'all_sig_matrices', {all_sig1}, 'all_p_value_matrices', {all_p1}, ...
                'all_alpha_matrices', {all_a1}, 'swap_details', sw1, ...
                'intermediate_orders', inter1, ...
                'ci_d_all', zeros(m, 2, 1), 'ci_r_all', zeros(m, 2, 1), ...
                'power_results', []);
            shared1 = shared_base;
            shared1.metric_names = {'M1'};
            shared1.mean_metrics = mean(d_m1, 1)';
            shared1.config = cfg1;
            out1 = HERA.test.TestHelper.captureOutput(@() HERA.output.print_logic_steps(res1, thr1, cfg1, shared1));
            testCase.verifyTrue(all(contains(out1, {'M1', 'D1'})), ...
                'M1 console output must report metric M1 and dataset labels');
            HERA.test.TestHelper.runQuiet(@() HERA.output.save_log(res1, thr1, cfg1, shared1));
            log1_path = fullfile(tmp_dir, 'log_ModeM1.csv');
            testCase.verifyTrue(isfile(log1_path), 'M1 log CSV must be created');
            T1 = readtable(log1_path, 'VariableNamingRule', 'preserve');
            testCase.verifyEqual(height(T1), m, 'M1 log must record all pairs for M1');
            testCase.verifyEqual(width(T1), 14, 'M1 log without power must contain 14 columns');

            %% 3. Scenario E: M1_POOLED Mode (3 Metrics with Power)
            all_d3 = {d_m1, d_m2, d_m3};
            eff3 = HERA.test.TestHelper.calculate_real_effects(all_d3, 3);
            cfg_pool = base_cfg; cfg_pool.ranking_mode = 'M1_POOLED'; cfg_pool.timestamp = 'ModePooled';
            [f_ordp, f_rnkp, all_sigp, all_pp, all_ap, swp, interp] = HERA.calculate_ranking( ...
                all_d3, eff3, thr, cfg_pool, ds_names, pairs, lang);
            resp = struct('final_order', f_ordp, 'final_rank', f_rnkp, ...
                'all_sig_matrices', {all_sigp}, 'all_p_value_matrices', {all_pp}, ...
                'all_alpha_matrices', {all_ap}, 'swap_details', swp, ...
                'intermediate_orders', interp, ...
                'ci_d_all', zeros(m, 2, 3), 'ci_r_all', zeros(m, 2, 3), ...
                'power_results', struct('power_matrices', {{0.9 * ones(m, 1), 0.8 * ones(m, 1), 0.7 * ones(m, 1)}}));
            sharedp = shared_base;
            sharedp.config = cfg_pool;
            outp = HERA.test.TestHelper.captureOutput(@() HERA.output.print_logic_steps(resp, thr, cfg_pool, sharedp));
            testCase.verifyTrue(all(contains(outp, {'M1', 'M2', 'M3'})), ...
                'M1_POOLED console output must report all three metrics');
            testCase.verifySubstring(outp, lang.output.pooled.logic2);
            HERA.test.TestHelper.runQuiet(@() HERA.output.save_log(resp, thr, cfg_pool, sharedp));
            logp_path = fullfile(tmp_dir, 'log_ModePooled.csv');
            testCase.verifyTrue(isfile(logp_path), 'M1_POOLED log CSV must be created');
            Tp = readtable(logp_path, 'VariableNamingRule', 'preserve');
            testCase.verifyEqual(height(Tp), 3 * m, 'M1_POOLED log must record all pairs across all 3 metrics');

            %% 4. Scenario F: save_bca_table & save_ranking_table Smoke/Contract Checks
            z0 = zeros(m, 3);
            a  = zeros(m, 3);
            boot_ranks = repmat((1:4)', 1, 10);

            % Verbose + CSV write enabled
            HERA.test.TestHelper.runQuiet(@() HERA.output.save_bca_table( ...
                z0, a, z0, a, {'M1', 'M2', 'M3'}, lang, m, tmp_dir, 'TblOn', false, true));
            bca_csv = dir(fullfile(tmp_dir, '*TblOn.csv'));
            testCase.verifyEqual(numel(bca_csv), 1, 'save_bca_table must write CSV when write_csv=true');
            Tbca = readtable(fullfile(tmp_dir, bca_csv(1).name), 'VariableNamingRule', 'preserve');
            testCase.verifyEqual(height(Tbca), 3 * 4);
            testCase.verifyEqual(width(Tbca), 7);

            HERA.test.TestHelper.runQuiet(@() HERA.output.save_ranking_table( ...
                boot_ranks, [1; 2; 3; 4], ds_names, 10, lang, tmp_dir, 'RnkOn', false, true));
            rnk_csv = dir(fullfile(tmp_dir, '*RnkOn.csv'));
            testCase.verifyEqual(numel(rnk_csv), 1, 'save_ranking_table must write CSV when write_csv=true');
            Trnk = readtable(fullfile(tmp_dir, rnk_csv(1).name), 'VariableNamingRule', 'preserve');
            testCase.verifyEqual(height(Trnk), 4);

            % Quiet + CSV write disabled
            HERA.test.TestHelper.runQuiet(@() HERA.output.save_bca_table( ...
                z0, a, z0, a, {'M1', 'M2', 'M3'}, lang, m, tmp_dir, 'TblOff', true, false));
            HERA.test.TestHelper.runQuiet(@() HERA.output.save_ranking_table( ...
                boot_ranks, [1; 2; 3; 4], ds_names, 10, lang, tmp_dir, 'RnkOff', true, false));
            testCase.verifyEmpty(dir(fullfile(tmp_dir, '*TblOff.csv')));
            testCase.verifyEmpty(dir(fullfile(tmp_dir, '*RnkOff.csv')));
        end

    end
end

function [d_m1, d_m2, d_m3, ds_names, pairs, m, thr, base_cfg] = build_output_test_fixture()
    % BUILD_OUTPUT_TEST_FIXTURE - Builds deterministic 3-metric fixture for output reporting tests.
    % Builds deterministic 4-candidate, 3-metric data exercising M2 swap and M3 tie-break logs.
    %  M1: D1 > D2 ~ D3 > D4 (neutral middle cluster D2, D3)
    %  M2: D4 > D1 (global M2 swap), D2 ~ D3 (neutral)
    %  M3: D3 > D2 (3A/3B tie-break swap)
    %
    % Outputs:
    %   d_m1, d_m2, d_m3 - (double matrices) [30 x 4] synthetic metric data.
    %   ds_names         - (cellstr) Dataset labels {'D1', 'D2', 'D3', 'D4'}.
    %   pairs            - (double matrix) [6 x 2] pairwise index combinations.
    %   m                - (double) Number of pairs (6).
    %   thr              - (struct) Threshold struct for 3 metrics.
    %   base_cfg         - (struct) Base ranking/logging config with quiet_mode enabled.
    n_subj = 30;
    ds_names = {'D1', 'D2', 'D3', 'D4'};
    pairs = nchoosek(1:4, 2);
    m = size(pairs, 1);

    rng(77);
    d_m1 = HERA.test.TestHelper.generate_exact_data(n_subj, [30, 15, 15, 5], 1.0);
    d_m2 = HERA.test.TestHelper.generate_exact_data(n_subj, [5, 15, 15, 30], 1.0);
    d_m3 = HERA.test.TestHelper.generate_exact_data(n_subj, [10, 5, 25, 10], 1.0);

    thr = struct('d_thresh', [0.15, 0.15, 0.15], 'rel_thresh', [0.05, 0.05, 0.05]);
    base_cfg = struct('alphas', [0.05, 0.05, 0.05], 'ci_level', 0.95, ...
        'timestamp', 'LogTest', 'quiet_mode', true);
end
