classdef DataAndOutput
    % DATAANDOUTPUT - Unit Test Cases for Data Loading, Logging & Convergence Config
    %
    % Description:
    %   Provides modular unit tests for data ingestion validation (+HERA/load_data.m),
    %   localization loading (+HERA/get_language.m), detailed log & console logic output
    %   (+HERA/+output/save_log.m, print_logic_steps.m), and convergence study
    %   configuration validation (+HERA/+analysis/+convergence/config.m).
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - load_data: .xlsx/.csv file loading, cell/string NaN parsing, in-memory guards,
    %     dimension/column/subject consistency, completeness threshold, zero-overlap abort
    %   - get_language: Localization JSON loading integrity
    %   - save_log & print_logic_steps: M1, M1_M3A, M1_M2_M3 (with/without power, swaps, M2 cycle)
    %   - convergence.config: Valid JSON overrides (scenarios, modes, refs, memory) & fail-fast errors
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_load_data_excel_and_validation_guards(testCase, lang)
            % Case: Data Loading (.xlsx, Mixed Cell Parsing) & Validation Guards
            % Description: Exercises valid Excel ingestion, auto-generated dataset names,
            %              in-memory and file-based rejection guards (Inf, non-numeric,
            %              inconsistent dimensions/subjects/columns, < 2 datasets/subjects),
            %              partial NaN completeness warning, and zero-overlap pair abort.

            tmp_dir = tempname;
            mkdir(tmp_dir);
            cleanup_dir = onCleanup(@() rmdir(tmp_dir, 's'));

            % 1. Localization sanity check
            loaded_lang = HERA.get_language();
            testCase.verifyTrue(isfield(loaded_lang, 'load_data') && isfield(loaded_lang, 'output'));

            % 2. Valid Excel (.xlsx) import with 2 metrics and embedded missing value (NaN)
            subj = arrayfun(@(i) sprintf('P%02d', i), (1:10)', 'UniformOutput', false);
            m1 = [(1:10)', (2:11)', (3:12)'];
            m2 = [(10:-1:1)', (11:-1:2)', (12:-1:3)'];
            m1(1, 2) = NaN; % 90% valid pairs -> passes default 80% threshold
            T1 = table(subj, m1(:, 1), m1(:, 2), m1(:, 3), 'VariableNames', {'Subject_ID', 'Alpha', 'Beta', 'Gamma'});
            T2 = table(subj, m2(:, 1), m2(:, 2), m2(:, 3), 'VariableNames', {'Subject_ID', 'Alpha', 'Beta', 'Gamma'});
            writetable(T1, fullfile(tmp_dir, 'M1.xlsx'));
            writetable(T2, fullfile(tmp_dir, 'M2.xlsx'));

            ui_xlsx = struct('folderPath', tmp_dir, 'fileType', '.xlsx', ...
                'metric_names', {{'M1', 'M2'}}, 'non_interactive', true, 'quiet_mode', true);
            [ok, all_d, ds_names, n_sub, n_ds, pairs] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_xlsx, lang));
            testCase.verifyTrue(ok, 'Valid .xlsx files must load cleanly');
            testCase.verifyEqual(numel(all_d), 2);
            testCase.verifyEqual(ds_names, {'Alpha', 'Beta', 'Gamma'});
            testCase.verifyEqual(n_sub, 10);
            testCase.verifyEqual(n_ds, 3);
            testCase.verifyEqual(size(pairs), [3, 2]);

            % 3. CSV with string "NA"/"NaN" tokens (triggers cell-array parsing branch)
            csv_dir = fullfile(tmp_dir, 'mixed_csv');
            mkdir(csv_dir);
            csv_lines = [ ...
                "Subject_ID,A,B,C"; ...
                "S1,10,NA,30"; ...
                "S2,11,21,31"; ...
                "S3,12,22,NaN"; ...
                "S4,13,23,33"; ...
                "S5,14,24,34"; ...
                "S6,15,25,35"];
            writelines(csv_lines, fullfile(csv_dir, 'M1.csv'));
            ui_cell = struct('folderPath', csv_dir, 'fileType', '.csv', ...
                'metric_names', {{'M1'}}, 'non_interactive', true, 'quiet_mode', true, ...
                'min_data_completeness', 0.95); % Triggers low-completeness warning path cleanly
            [ok_cell, d_cell] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_cell, lang));
            testCase.verifyTrue(ok_cell, 'CSV with string NA/NaN cells must parse cleanly');
            testCase.verifyTrue(isnan(d_cell{1}(1, 2)) && isnan(d_cell{1}(3, 3)));

            % 4. CSV with non-numeric text column must fail gracefully (is_valid = false)
            bad_csv_dir = fullfile(tmp_dir, 'bad_csv');
            mkdir(bad_csv_dir);
            writelines(["Subject_ID,A,B"; "S1,10,abc"; "S2,11,def"; "S3,12,ghi"], fullfile(bad_csv_dir, 'M1.csv'));
            ui_bad_str = struct('folderPath', bad_csv_dir, 'fileType', '.csv', ...
                'metric_names', {{'M1'}}, 'non_interactive', true, 'quiet_mode', true);
            [ok_bad_str] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_bad_str, lang));
            testCase.verifyFalse(ok_bad_str, 'Non-numeric CSV column must be rejected');

            % 5. File-based consistency guards: mismatched columns, mismatched subject count, < 2 datasets
            T2_bad_col = table(subj, m2(:, 1), m2(:, 2), m2(:, 3), 'VariableNames', {'Subject_ID', 'Alpha', 'WRONG', 'Gamma'});
            writetable(T2_bad_col, fullfile(tmp_dir, 'M2_BadCol.xlsx'));
            ui_bad_col = ui_xlsx; ui_bad_col.metric_names = {'M1', 'M2_BadCol'};
            [ok_col] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_bad_col, lang));
            testCase.verifyFalse(ok_col, 'Mismatched dataset column names must fail');

            T2_short = T2(1:8, :);
            writetable(T2_short, fullfile(tmp_dir, 'M2_Short.xlsx'));
            ui_short = ui_xlsx; ui_short.metric_names = {'M1', 'M2_Short'};
            [ok_short] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_short, lang));
            testCase.verifyFalse(ok_short, 'Mismatched subject counts across files must fail');

            T_one_col = table(subj, m1(:, 1), 'VariableNames', {'Subject_ID', 'OnlyOne'});
            writetable(T_one_col, fullfile(tmp_dir, 'OneCol.xlsx'));
            ui_one = ui_xlsx; ui_one.metric_names = {'OneCol'};
            [ok_one] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_one, lang));
            testCase.verifyFalse(ok_one, 'File with < 2 datasets must fail');

            % 6. In-memory guards: auto-generated names, metric count mismatch, dimension mismatch,
            %    Inf rejection, dataset_names length mismatch, and zero valid pairs abort
            ui_mem = struct('custom_data', {{rand(8, 3)}}, 'metric_names', {{'M1'}}, 'quiet_mode', true);
            [ok_mem, ~, gen_names] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_mem, lang));
            testCase.verifyTrue(ok_mem);
            testCase.verifyEqual(gen_names, {'D1', 'D2', 'D3'}, 'Missing dataset_names must auto-generate D1..DN');

            ui_mem_inf = ui_mem; ui_mem_inf.custom_data = {{[1 Inf; 2 3]}};
            [ok_inf] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_mem_inf, lang));
            testCase.verifyFalse(ok_inf, 'In-memory Inf values must be rejected');

            ui_mem_mismatch = ui_mem; ui_mem_mismatch.metric_names = {'M1', 'M2'};
            [ok_mm] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_mem_mismatch, lang));
            testCase.verifyFalse(ok_mm, 'In-memory metric count mismatch must be rejected');

            ui_mem_dim = struct('custom_data', {{rand(8, 3), rand(7, 3)}}, 'metric_names', {{'M1', 'M2'}}, 'quiet_mode', true);
            [ok_dim] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_mem_dim, lang));
            testCase.verifyFalse(ok_dim, 'In-memory inconsistent dimensions must be rejected');

            ui_mem_names = ui_mem; ui_mem_names.dataset_names = {'OnlyOne'};
            [ok_names] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_mem_names, lang));
            testCase.verifyFalse(ok_names, 'In-memory dataset_names length mismatch must be rejected');

            % Disjoint NaN pair (zero overlapping subjects between col 1 and col 2) -> must abort
            disjoint = [1 NaN 5; 2 NaN 6; NaN 3 7; NaN 4 8];
            ui_disjoint = struct('custom_data', {{disjoint}}, 'metric_names', {{'M1'}}, 'quiet_mode', true);
            [ok_disjoint] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_disjoint, lang));
            testCase.verifyFalse(ok_disjoint, 'Pair with 0 overlapping non-NaN subjects must abort load_data');

            clear cleanup_dir;
        end

        function test_output_logs_and_logic_steps_all_modes(testCase, lang)
            % Case: Output Log CSV & Console Logic Steps across M1, M1_M3A, M1_M2_M3 & Cycle
            % Description: Verifies HERA.output.save_log and HERA.output.print_logic_steps
            %              across all ranking modes, with and without power analysis, and
            %              under M2 cycle rollback so every reporting branch is validated.

            tmp_dir = tempname;
            mkdir(tmp_dir);
            cleanup_dir = onCleanup(@() rmdir(tmp_dir, 's'));

            n_subj = 30;
            ds_names = {'D1', 'D2', 'D3', 'D4'};
            pairs = nchoosek(1:4, 2);
            m = size(pairs, 1);

            % Construct data where:
            %  M1: D1 > D2 ~ D3 > D4 (neutral middle cluster D2, D3)
            %  M2: D4 > D1 (global M2 swap), D2 ~ D3 (neutral)
            %  M3: D3 > D2 (3A/3B tie-break swap)
            rng(77);
            d_m1 = HERA.test.TestHelper.generate_exact_data(n_subj, [30, 15, 15, 5], 1.0);
            d_m2 = HERA.test.TestHelper.generate_exact_data(n_subj, [5, 15, 15, 30], 1.0);
            d_m3 = HERA.test.TestHelper.generate_exact_data(n_subj, [10, 5, 25, 10], 1.0);

            thr = struct('d_thresh', [0.15, 0.15, 0.15], 'rel_thresh', [0.05, 0.05, 0.05]);
            base_cfg = struct('alphas', [0.05, 0.05, 0.05], 'ci_level', 0.95, ...
                'timestamp', 'LogTest', 'quiet_mode', true);

            % --- Scenario A: M1_M2_M3 with power analysis enabled (16 columns) ---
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

            HERA.test.TestHelper.runQuiet(@() HERA.output.print_logic_steps(res3, thr, cfg3, shared3));
            HERA.test.TestHelper.runQuiet(@() HERA.output.save_log(res3, thr, cfg3, shared3));

            log3_path = fullfile(tmp_dir, 'log_ModeM1M2M3.csv');
            testCase.verifyTrue(isfile(log3_path), 'M1_M2_M3 log CSV must be created');
            T3 = readtable(log3_path, 'VariableNamingRule', 'preserve');
            testCase.verifyEqual(width(T3), 15, 'Log CSV with power must contain 15 visible columns (excluding sort_key)');
            testCase.verifyEqual(height(T3), 3 * m, 'M1_M2_M3 log must record all pairs for M1, M2, and M3');

            % --- Scenario B: M1_M3A without power analysis (exercises 2-metric 3A log & console branch) ---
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

            HERA.test.TestHelper.runQuiet(@() HERA.output.print_logic_steps(res2, thr2, cfg2, shared2));
            HERA.test.TestHelper.runQuiet(@() HERA.output.save_log(res2, thr2, cfg2, shared2));

            log2_path = fullfile(tmp_dir, 'log_ModeM1M3A.csv');
            testCase.verifyTrue(isfile(log2_path), 'M1_M3A log CSV must be created');
            T2 = readtable(log2_path, 'VariableNamingRule', 'preserve');
            testCase.verifyEqual(width(T2), 14, 'Log CSV without power must contain 14 columns');

            % --- Scenario C: M1_M2 with injected M2 cycle (exercises reason_m2_cycle log branch) ---
            ds3 = {'D1', 'D2', 'D3'};
            p3 = nchoosek(1:3, 2);
            m3_p = size(p3, 1);
            c_m1 = HERA.test.TestHelper.generate_exact_data(n_subj, [30, 20, 10], 1.0);
            c_m2 = HERA.test.TestHelper.generate_exact_data(n_subj, [0, 0, 0], 1.0);
            eff_c = HERA.test.TestHelper.calculate_real_effects({c_m1, c_m2}, 2);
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
            testCase.verifyTrue(isfile(fullfile(tmp_dir, 'log_ModeCycle.csv')));

            % --- Scenario D: M1-only mode (1 metric) ---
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
            shared1 = shared3;
            shared1.metric_names = {'M1'};
            shared1.mean_metrics = mean(d_m1, 1)';
            shared1.config = cfg1;
            HERA.test.TestHelper.runQuiet(@() HERA.output.print_logic_steps(res1, thr1, cfg1, shared1));
            HERA.test.TestHelper.runQuiet(@() HERA.output.save_log(res1, thr1, cfg1, shared1));
            testCase.verifyTrue(isfile(fullfile(tmp_dir, 'log_ModeM1.csv')));

            % --- Scenario E: M1_POOLED mode (3 metrics, with and without power) ---
            cfg_pool = base_cfg; cfg_pool.ranking_mode = 'M1_POOLED'; cfg_pool.timestamp = 'ModePooled';
            [f_ordp, f_rnkp, all_sigp, all_pp, all_ap, swp, interp] = HERA.calculate_ranking( ...
                all_d3, eff3, thr, cfg_pool, ds_names, pairs, lang);
            resp = struct('final_order', f_ordp, 'final_rank', f_rnkp, ...
                'all_sig_matrices', {all_sigp}, 'all_p_value_matrices', {all_pp}, ...
                'all_alpha_matrices', {all_ap}, 'swap_details', swp, ...
                'intermediate_orders', interp, ...
                'ci_d_all', zeros(m, 2, 3), 'ci_r_all', zeros(m, 2, 3), ...
                'power_results', struct('power_matrices', {{0.9 * ones(m, 1), 0.8 * ones(m, 1), 0.7 * ones(m, 1)}}));
            sharedp = shared3;
            sharedp.config = cfg_pool;
            HERA.test.TestHelper.runQuiet(@() HERA.output.print_logic_steps(resp, thr, cfg_pool, sharedp));
            HERA.test.TestHelper.runQuiet(@() HERA.output.save_log(resp, thr, cfg_pool, sharedp));
            logp_path = fullfile(tmp_dir, 'log_ModePooled.csv');
            testCase.verifyTrue(isfile(logp_path), 'M1_POOLED log CSV must be created');
            Tp = readtable(logp_path, 'VariableNamingRule', 'preserve');
            testCase.verifyEqual(height(Tp), 3 * m, 'M1_POOLED log must record all pairs across all 3 metrics');

            clear cleanup_dir;
        end

        function test_convergence_config_validation(testCase)
            % Case: Convergence Analysis Config Overrides & Fail-Fast Guards
            % Description: Verifies +HERA/+analysis/+convergence/config.m across valid
            %              custom overrides (N, selected_scenarios, num_scenarios, modes,
            %              methods, partial scenario overrides including Null/Skewed/Likert/Bimodal,
            %              refs, target_memory, num_workers) and invalid config rejections.

            import HERA.analysis.convergence.config

            % 1. Default configuration baseline
            [N, modes, sc, params, refs, limits, cfg_base, colors] = HERA.test.TestHelper.runQuiet(@() config(5));
            testCase.verifyEqual(N, 6);
            testCase.verifyEqual(modes, {'Relaxed', 'Default', 'Strict'});
            testCase.verifyEqual(numel(sc), 8);
            testCase.verifyEqual(size(colors), [3, 3]);
            testCase.verifyTrue(isfield(params, 'thr') && isfield(params, 'bca') && isfield(params, 'rnk'));
            testCase.verifyGreaterThan(refs.thr, 0);
            testCase.verifyGreaterThan(limits.bca, 0);
            testCase.verifyEqual(cfg_base.num_workers, 'auto');

            % 2. Rich valid override covering selected_scenarios, subsetted scenario overrides
            %    (including Null distribution and empty JSON-null Step), selected_modes,
            %    selected_methods, refs, mode params, system.target_memory, and num_workers
            cu = struct();
            cu.N = 4;
            cu.selected_scenarios = [1, 4, 5, 6];
            cu.selected_modes = {'Relaxed', 'Strict'};
            cu.selected_methods = {'thr', 'rnk'};
            cu.scenarios = [ ...
                struct('name', '', 'n', 15, 'Dist', 'Null', 'Base', 5, 'Step', []), ...
                struct('name', 'SkewCustom', 'n', 20, 'Dist', 'Skewed', 'Base', 2, 'Step', 0.2), ...
                struct('name', 'LikertCustom', 'n', 20, 'Dist', 'Likert', 'Base', 3, 'Step', []), ...
                struct('name', 'BimodalCustom', 'n', 4, 'Dist', 'Bimodal', 'Base', 10, 'Step', 1.0)]; % n=4 clamps to 5
            cu.refs = struct('thr', 120, 'bca', 150, 'rnk', 80);
            cu.system = struct('target_memory', 256, 'num_workers', 2);
            cu.simulation_seed = 999;
            cu.bootstrap_seed_offset = 1234;
            cu.scenario_seed_offset = 20000;
            cu.reference_seed_offset = 6000;
            cu.reference_step_offset = 500;
            cu.modes.Relaxed.thr = struct('n', 3, 'sm', 2, 'st', 2, 'tol', 0.05, 'start', 20, 'step', 20, 'end', 80);
            cu.modes.Strict.rnk = struct('n', 3, 'sm', 2, 'st', 2, 'tol', 0.05, 'start', 20, 'step', 20, 'end', 60);

            [N2, modes2, sc2, params2, refs2, limits2, cfg2, col2] = HERA.test.TestHelper.runQuiet(@() config(2, cu));
            testCase.verifyEqual(N2, 4);
            testCase.verifyEqual(modes2, {'Relaxed', 'Strict'});
            testCase.verifyEqual(numel(sc2), 4);
            testCase.verifyEqual(sc2(1).name, 'n = 15', 'Empty scenario name must auto-generate "n = <val>"');
            testCase.verifyTrue(isnan(sc2(1).Step), 'Empty JSON-null Step must become NaN');
            testCase.verifyEqual(sc2(4).n, 5, 'Scenario n < 5 must clamp safely to 5');
            testCase.verifyTrue(isfield(params2, 'thr') && ~isfield(params2, 'bca') && isfield(params2, 'rnk'));
            testCase.verifyTrue(isnan(limits2.bca), 'Unselected method limit must be NaN');
            testCase.verifyEqual(refs2.thr, 120);
            testCase.verifyEqual(cfg2.system.target_memory, 256);
            testCase.verifyEqual(cfg2.num_workers, 2);
            testCase.verifyEqual(size(col2), [2, 3]);

            % 3. Shortcut num_scenarios, advisory N=2 warning & top-level target_memory/num_workers fallback
            cu_short = struct('N', 2, 'num_scenarios', 2, 'target_memory', 300, 'num_workers', 0); % num_workers=0 falls back to auto
            [out_n2, N3, ~, sc3, ~, ~, ~, cfg3] = HERA.test.TestHelper.captureOutput(@() config(2, cu_short));
            testCase.verifyEqual(N3, 2);
            testCase.verifyTrue(contains(out_n2, 'Warning: N = 2'), 'Valid N = 2 must emit advisory recommendation warning');
            testCase.verifyEqual(numel(sc3), 2);
            testCase.verifyEqual(cfg3.system.target_memory, 300);
            testCase.verifyEqual(cfg3.num_workers, 'auto');

            % 4. Fail-fast invalid configuration guards (wrapped in runQuiet to keep test console clean)
            %    Also verify N=1 throws directly without printing an advisory warning beforehand.
            n1_out = evalc('try, config(2, struct(''N'', 1)); catch, end');
            testCase.verifyFalse(contains(n1_out, 'Warning:'), 'Invalid N = 1 must error immediately without advisory warning');
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('N', 1))), 'HERA:Analysis:InvalidConfig');
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('N', NaN))), 'HERA:Analysis:InvalidConfig');
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('N', 'bad'))), 'HERA:Analysis:InvalidConfig');
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('selected_modes', {{'Unknown'}}))), 'HERA:Analysis:InvalidConfig');
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('selected_methods', {{'bad'}}))), 'HERA:Analysis:InvalidConfig');
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('selected_scenarios', [0, 99]))), 'HERA:Analysis:InvalidConfig');
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('num_scenarios', 99))), 'HERA:Analysis:InvalidConfig');
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, struct('target_memory', -10))), 'HERA:Analysis:InvalidConfig');

            cu_bad_range = struct();
            cu_bad_range.modes.Relaxed.thr = struct('start', 100, 'end', 100);
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, cu_bad_range)), 'HERA:Analysis:InvalidConfig');

            cu_bad_step = struct();
            cu_bad_step.modes.Relaxed.thr = struct('step', 0);
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, cu_bad_step)), 'HERA:Analysis:InvalidConfig');

            cu_bad_tol = struct();
            cu_bad_tol.modes.Relaxed.thr = struct('tol', -0.01);
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() config(2, cu_bad_tol)), 'HERA:Analysis:InvalidConfig');
        end

    end
end
