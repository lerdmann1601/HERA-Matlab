classdef UnitTests < matlab.unittest.TestCase
    % UNITTESTS - Component Validation Suite for HERA
    %
    % Description:
    %   This class provides rigorous unit testing for the helper logic and
    %   configuration validators within the HERA framework. It specifically targets
    %   the +start/ConfigValidator.m class to ensure robust handling of user inputs.
    %
    % Scope:
    %   - Main Action Selection (Standard, Manual, Load)
    %   - Yes/No Boolean Parsing
    %   - Numeric Input Validation (Integer, Float, Ranges)
    %   - Metric Count Logic
    %   - Ranking Mode Configuration (M1_M2, M1_M3A, etc.)
    %   - Default Configuration Merging (Utils.fill_defaults)
    %   - Input Sanitization & Type Conversion (Utils.clean_struct)
    %   - Bootstrap Summary Formatting (UserInterface.get_bootstrap_string)
    %   - get_batch_config: Batch sizing logic
    %   - get_target_memory: Memory detection and safety limits
    %   - Ranking Mode Runtime Validation (fail-fast guards in setup_environment and calculate_ranking)
    %   - Detail Comparison Plot Sorting & Edge Cases (effect-size ordering, tie-breaking, NaN/empty guards)
    %   - Final Summary, Win-Loss Matrix, and Threshold Distribution Plot Invariants & Edge Cases
    %
    % Author: Lukas von Erdmannsdorff

    properties
        lang
    end
    
    methods (TestClassSetup)
        function setup(testCase)
            import HERA.test.TestHelper
            [testCase.lang, ~] = TestHelper.get_test_resources();
        end
    end
    
    methods (Test)
        
        %% --- Start Package: Validators ---  
        function validate_main_action(testCase)
            import HERA.start.ConfigValidator
            
            % Valid
            [isValid, err, val] = ConfigValidator.validate_main_action('s', testCase.lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 's');
            
            [isValid, err, val] = ConfigValidator.validate_main_action('M', testCase.lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 'm'); % Should normalize to lower
            
            % Invalid
            [isValid, err, ~] = ConfigValidator.validate_main_action('x', testCase.lang);
            testCase.verifyFalse(isValid);
            testCase.verifyNotEmpty(err);
            
            % Empty (Default)
            [isValid, err, val] = ConfigValidator.validate_main_action('', testCase.lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 's'); 
        end
        
        function validate_yes_no(testCase)
            import HERA.start.ConfigValidator
            
            % Standard yes
            [isValid, ~, val] = ConfigValidator.validate_yes_no('y', true, testCase.lang);
            testCase.verifyTrue(isValid);
            testCase.verifyTrue(val);
            
            % Standard no
            [isValid, ~, val] = ConfigValidator.validate_yes_no('n', true, testCase.lang);
            testCase.verifyTrue(isValid);
            testCase.verifyFalse(val); 
            
            % Invalid
            [isValid, err, ~] = ConfigValidator.validate_yes_no('maybe', true, testCase.lang);
            testCase.verifyFalse(isValid);
            testCase.verifyNotEmpty(err);
        end
        
        function validate_numeric(testCase)
            import HERA.start.ConfigValidator
            
            % Valid Integer
            [isValid, ~, val] = ConfigValidator.validate_numeric('10', 5, true, testCase.lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 10);
            
            % Invalid (Float when integer required)
            [isValid, err, ~] = ConfigValidator.validate_numeric('10.5', 5, true, testCase.lang);
            testCase.verifyFalse(isValid);
            testCase.verifyNotEmpty(err);
            
            % Valid Float
            [isValid, ~, val] = ConfigValidator.validate_numeric('0.05', 0.1, false, testCase.lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 0.05);
            
            % Garbage
            [isValid, err, ~] = ConfigValidator.validate_numeric('abc', 5, true, testCase.lang);
            testCase.verifyFalse(isValid);
            testCase.verifyNotEmpty(err);
        end
        
        function validate_metric_count(testCase)
            import HERA.start.ConfigValidator
            
            % Valid: 1, 2, 3 with max_metrics = 3
            testCase.verifyTrue(ConfigValidator.validate_metric_count('1', 3, testCase.lang));
            testCase.verifyTrue(ConfigValidator.validate_metric_count('2', 3, testCase.lang));
            testCase.verifyTrue(ConfigValidator.validate_metric_count('3', 3, testCase.lang));
            
            % Invalid: 4 with max_metrics = 3
            [isValid, err, ~] = ConfigValidator.validate_metric_count('4', 3, testCase.lang);
            testCase.verifyFalse(isValid);
            testCase.verifyNotEmpty(err);
            
            % Validation for max_metrics = 2
            [isValid, ~, val] = ConfigValidator.validate_metric_count('2', 2, testCase.lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 2);
            
            [isValid, err, ~] = ConfigValidator.validate_metric_count('3', 2, testCase.lang);
            testCase.verifyFalse(isValid);
            testCase.verifyNotEmpty(err);
        end
        
        function validate_ranking_mode(testCase)
            import HERA.start.ConfigValidator
            
            % Mode 2 logic
            [isValid, ~, val] = ConfigValidator.validate_ranking_mode_2_metrics('1', testCase.lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 'M1_M2');
            
            [isValid, ~, val] = ConfigValidator.validate_ranking_mode_2_metrics('2', testCase.lang);
            testCase.verifyTrue(isValid);
            testCase.verifyEqual(val, 'M1_M3A');
            
            % Invalid
            [isValid, err, ~] = ConfigValidator.validate_ranking_mode_2_metrics('3', testCase.lang);
            testCase.verifyFalse(isValid);
        end
        
        function validate_exit_mechanism(testCase)
            import HERA.start.UserInterface
            
            % Should throw error for exit commands
            testCase.verifyError(@() UserInterface.check_exit_command('q', testCase.lang), 'HERA:UserExit');
            testCase.verifyError(@() UserInterface.check_exit_command('exit', testCase.lang), 'HERA:UserExit');
            testCase.verifyError(@() UserInterface.check_exit_command('QUIT', testCase.lang), 'HERA:UserExit');
            
            % Should NOT throw error for normal input
            try
                UserInterface.check_exit_command('y', testCase.lang);
                UserInterface.check_exit_command('123', testCase.lang);
                UserInterface.check_exit_command('', testCase.lang);
            catch
                testCase.verifyFail('Check exit command threw error for valid input.');
            end
        end

        %% --- Start Package: Utilities & Logic ---
        function test_fill_defaults_basic(testCase)
            % Case: Basic flat structure merging
            % Description: Verifies that missing fields are filled with defaults.
            
            import HERA.start.Utils
            
            defaults.a = 1;
            defaults.b = 2;
            
            % Input missing 'b'
            inputStruct.a = 10;
            
            result = Utils.fill_defaults(inputStruct, defaults);
            
            testCase.verifyEqual(result.a, 10, 'Existing value should be preserved');
            testCase.verifyEqual(result.b, 2, 'Missing value should be filled from defaults');
        end
        
        function test_fill_defaults_recursive(testCase)
            % Case: Nested structure merging
            % Description: Verifies traversal into sub-structs.
            
            import HERA.start.Utils
            
            defaults.sub.x = 100;
            defaults.sub.y = 200;
            
            % Input has sub struct but is missing 'y'
            inputStruct.sub.x = 999;
            
            result = Utils.fill_defaults(inputStruct, defaults);
            
            testCase.verifyEqual(result.sub.x, 999);
            testCase.verifyEqual(result.sub.y, 200);
        end
        
        function test_fill_defaults_dynamic_fields(testCase)
            % Case: Dynamic fields (Paths, special configs)
            % Description: 'folderPath', 'output_dir' etc. should NOT be auto-filled if empty,
            % as they require explicit user interaction usually.
            
            import HERA.start.Utils
            
            defaults.folderPath = 'C:/Default/Path';
            defaults.output_dir = 'C:/Default/Out';
            defaults.normal_field = 'default_val';
            
            % Input has empty fields
            inputStruct.folderPath = '';
            inputStruct.output_dir = '';
            inputStruct.normal_field = '';
            
            result = Utils.fill_defaults(inputStruct, defaults);
            
            testCase.verifyEmpty(result.folderPath, 'Dynamic path field should remain empty');
            testCase.verifyEmpty(result.output_dir, 'Dynamic output field should remain empty');
            testCase.verifyEqual(result.normal_field, 'default_val', 'Standard field should be filled');
        end
        
        function test_clean_struct_numeric_conversion(testCase)
            % Case: Numeric strings to Double conversion
            % Description: "3" should become 3. "3.5" should become 3.5.
            
            import HERA.start.Utils
            
            inputStruct.val1 = '3';
            inputStruct.val2 = '4.5';
            inputStruct.val3 = 'not_a_number';
            inputStruct.folderPath = '2026';
            inputStruct.metric_names = {'1', '2'};
            inputStruct.dataset_names = {'01', '02'};
            
            result = Utils.clean_struct(inputStruct);
            
            testCase.verifyEqual(result.val1, 3);
            testCase.verifyClass(result.val1, 'double');
            
            testCase.verifyEqual(result.val2, 4.5);
            
            testCase.verifyEqual(result.val3, 'not_a_number', 'Non-numeric strings should be untouched');
            testCase.verifyEqual(result.folderPath, '2026', 'Numeric-looking paths must stay text');
            testCase.verifyEqual(result.metric_names, {'1', '2'}, 'Numeric-looking metric names must stay text');
            testCase.verifyEqual(result.dataset_names, {'01', '02'}, 'Numeric-looking dataset names must stay text');
        end
        
        function test_clean_struct_recursive_cell(testCase)
            % Case: Nested Cells and Structs
            % Description: Should deep clean complex data structures.
            
            import HERA.start.Utils
            
            % Nested: Struct -> Cell -> Struct
            inputStruct.list = {struct('id', '10'), struct('id', '20')};
            
            result = Utils.clean_struct(inputStruct);
            
            testCase.verifyEqual(result.list{1}.id, 10);
            testCase.verifyEqual(result.list{2}.id, 20);
            testCase.verifyClass(result.list{1}.id, 'double');
        end
        
        function test_bootstrap_summary_strings(testCase)
            % Case: Bootstrap Configuration Formatting
            % Description: Verifies that the summary string correctly reflects the config state.
            
            import HERA.start.UserInterface
            
            % 1. Manual Configuration
            configManual.manual_B_thr = 500;
            str = UserInterface.get_bootstrap_string(configManual, testCase.lang);
            % Expecting something containing the number 500
            testCase.verifySubstring(str, '500');
            
            % 2. Robust (Auto) Configuration
            configRobust.bootstrap_thresholds.smoothing_window = 5; % implies robust
            str = UserInterface.get_bootstrap_string(configRobust, testCase.lang);
            % Expecting 'Robust' (or localized equivalent, but we check key phrase)
            % The lang file usually has "Robust" or similar.
            % We will check that it is NOT empty.
            testCase.verifyNotEmpty(str);
            
            % 3. Simple (Auto) Configuration
            configSimple.bootstrap_thresholds.smoothing_window = []; % implies simple
            % It needs to be a struct though
            configSimple.bootstrap_thresholds.convergence_tolerance = 0.01;
            
            str = UserInterface.get_bootstrap_string(configSimple, testCase.lang);
            testCase.verifyNotEmpty(str);
        end


        %% --- Run Package: Execution Logic ---      
        function test_batch_fits_memory(testCase)
            % Case: Total memory needed is well within effective memory
            % Expectation: 1 batch, batch_size = num_iterations
            
            import HERA.run.get_batch_config
            
            config.system.target_memory = 1000; % 1000 MB
            config.num_workers = 1;
            
            iterations = 100; 
            bytes_per_iter = 1024; % 1 KB per iter -> Total ~0.1 MB
            
            [batch_size, num_batches] = get_batch_config(config, iterations, bytes_per_iter);
            
            testCase.verifyEqual(num_batches, int32(1));
            testCase.verifyEqual(batch_size, double(iterations));
        end
        
        function test_batch_splitting(testCase)
            % Case: Total memory needed exceeds effective memory
            % Expectation: >1 batches, batch_size < iterations
            
            import HERA.run.get_batch_config
            
            target_mem = 10; % 10 MB restricted memory
            config.system.target_memory = target_mem;
            config.num_workers = 1;
            
            % Request ~20 MB total (double the capacity)
            % 20,000 iters * 1024 bytes = ~20 MB
            iterations = 20000;
            bytes_per_iter = 1024; 
            
            [batch_size, num_batches] = get_batch_config(config, iterations, bytes_per_iter);
            
            testCase.verifyGreaterThan(num_batches, int32(1), 'Should require multiple batches');
            testCase.verifyLessThan(batch_size, double(iterations), 'Batch size should be reduced');
            
            % Verify calculated batch size roughly fits in 10MB
            % 10 MB * 1024^2 / 1024 bytes = 10,240 items max
            testCase.verifyLessThanOrEqual(batch_size, 10240, 'Batch size exceeds memory limit calculation');
        end
        
        function test_min_batch_size(testCase)
            % Case: Calculated fit is very small, should respect minimum
            
            import HERA.run.get_batch_config
            
            config.system.target_memory = 1; % 1 MB tiny memory
            config.system.min_batch_size = 50; 
            config.num_workers = 1;
            
            % Huge per-iter size to force small batches
            % 100 KB per iter -> 10 iters = 1 MB. 
            % 'max_items_fitting' would be ~10.
            bytes_per_iter = 100 * 1024; 
            iterations = 100;
            
            [batch_size, ~] = get_batch_config(config, iterations, bytes_per_iter);
            
            testCase.verifyEqual(batch_size, double(50), 'Should clamp to min_batch_size even if it exceeds memory target');
        end
        
        function test_worker_scaling(testCase)
            % Case: More workers reduce effective memory per worker
            
            import HERA.run.get_batch_config
            
            config.system.target_memory = 100; % 100 MB total system RAM target
            
            iterations = 10000;
            bytes_per_iter = 1024; % total 10 MB needed
            
            % 1 Worker: 100 MB effective > 10 MB needed -> 1 batch
            config.num_workers = 1;
            [~, n_b1] = get_batch_config(config, iterations, bytes_per_iter);
            
            % 20 Workers: 5 MB effective < 10 MB needed -> splitting needed
            config.num_workers = 20;
            [~, n_b2] = get_batch_config(config, iterations, bytes_per_iter);
            
            testCase.verifyEqual(n_b1, int32(1));
            testCase.verifyGreaterThan(n_b2, int32(1));
        end
        
        function test_defaults(testCase)
            % Case: Empty config, should use internal defaults (200MB, 100 min)
            
            import HERA.run.get_batch_config
            config = struct();
            
            % Small request should fit
            [bs, nb] = get_batch_config(config, 50, 100);
            
            testCase.verifyEqual(nb, int32(1));
            testCase.verifyEqual(bs, 50);
        end
        
        function test_get_target_memory_execution(testCase)
            % Just ensure it runs on the current platform without crashing
            import HERA.run.get_target_memory
            
            [target, ram, status] = get_target_memory();
            
            testCase.verifyNotEmpty(target);
            testCase.verifyClass(target, 'double');
            
            if isnan(ram)
                % If detection failed, check we have a status message
                testCase.verifyNotEmpty(status);
            else
                testCase.verifyGreaterThan(ram, 0);
            end
        end
        
        function test_target_memory_constraints(testCase)
            % Must always be >= 200 MB
            import HERA.run.get_target_memory
            
            target = get_target_memory();
            
            testCase.verifyGreaterThanOrEqual(target, 200);
        end

        function test_fill_defaults_preserves_simple_mode(testCase)
            % Case: Simple Mode Sentinel Preservation
            % Description: Verifies that explicitly empty smoothing_window and
            %              convergence_streak_needed fields stay empty when filling defaults.
            
            import HERA.start.Utils
            
            defs = HERA.default();
            inp = struct();
            inp.bootstrap_thresholds = struct('smoothing_window', [], 'convergence_streak_needed', []);
            inp.bootstrap_ci = struct('smoothing_window', [], 'convergence_streak_needed', []);
            inp.bootstrap_ranks = struct('smoothing_window', [], 'convergence_streak_needed', []);
            
            merged = Utils.fill_defaults(inp, defs);
            
            testCase.verifyEmpty(merged.bootstrap_thresholds.smoothing_window);
            testCase.verifyEmpty(merged.bootstrap_thresholds.convergence_streak_needed);
            testCase.verifyEmpty(merged.bootstrap_ci.smoothing_window);
            testCase.verifyEmpty(merged.bootstrap_ranks.smoothing_window);
        end

        function test_config_validator_edge_cases(testCase)
            % Case: ConfigValidator Boundary and Safe Parsing Checks
            % Description: Verifies that Inf values, non-literal expressions, and duplicate
            %              permutation indices are rejected while valid order vectors pass.
            
            import HERA.start.ConfigValidator
            
            [ok_inf, ~, ~] = ConfigValidator.validate_numeric('Inf', 10, true, testCase.lang);
            testCase.verifyFalse(ok_inf, 'Inf must be rejected by validate_numeric');

            [ok_eval, ~, ~] = ConfigValidator.validate_metric_order('1+1 2', 2, 3, testCase.lang);
            testCase.verifyFalse(ok_eval, 'Non-literal expressions must be rejected');

            [ok_dup, ~, ~] = ConfigValidator.validate_permutation_choice('1 1', 5, testCase.lang);
            testCase.verifyFalse(ok_dup, 'Duplicate permutation indices must be rejected');

            [ok_valid, ~, val] = ConfigValidator.validate_metric_order('2 1 3', 3, 3, testCase.lang);
            testCase.verifyTrue(ok_valid);
            testCase.verifyEqual(val, [2, 1, 3]);
        end

        function test_borda_single_dataset(testCase)
            % Case: Single-Dataset Borda Score Edge Case
            % Description: Verifies that Borda ranking returns 100 and Rank 1 for a single dataset.
            
            res = HERA.borda_ranking([1, 1], {'OnlyOne'});
            
            testCase.verifyEqual(res.score, 100);
            testCase.verifyEqual(res.rank, 1);
            testCase.verifyFalse(res.has_ties);
        end

        function test_batch_chunk_alignment_and_ram_safety(testCase)
            % Case: Chunk-Aligned Batch Sizing and RAM-Safety Override
            % Description: Verifies that get_batch_config aligns batches to rng_chunk_size,
            %              respects max_batch_size, and enforces effective_memory when
            %              respect_ram_over_min_batch is enabled.
            
            import HERA.run.get_batch_config
            import HERA.run.get_target_memory
            
            % 1. Chunk alignment and max_batch_size override
            cfg = struct();
            cfg.num_workers = 1;
            cfg.system.target_memory = 100;
            cfg.system.rng_chunk_size = 50;
            cfg.system.max_batch_size = 225;
            [bs, nb, chunk] = get_batch_config(cfg, 1000, 100);
            testCase.verifyEqual(chunk, 50);
            testCase.verifyEqual(bs, 200, 'max_batch_size should align down to multiple of rng_chunk_size');
            testCase.verifyEqual(nb, int32(5));

            % 2. RAM-safe mode caps below min_batch_size when memory budget requires it
            cfg_ram = struct();
            cfg_ram.num_workers = 1;
            cfg_ram.system.target_memory = 1; % 1 MB
            cfg_ram.system.min_batch_size = 100;
            cfg_ram.system.rng_chunk_size = 50;
            cfg_ram.system.respect_ram_over_min_batch = true;
            [bs_ram, ~] = get_batch_config(cfg_ram, 500, 100 * 1024); % ~10 items fit in 1 MB
            testCase.verifyLessThanOrEqual(bs_ram, 10, 'RAM-safe mode must stay within effective_memory');
            testCase.verifyGreaterThanOrEqual(bs_ram, 1);

            % 3. Custom get_target_memory heuristic overrides
            cfg_mem = struct();
            cfg_mem.system.mem_per_gb_ram = 50;
            cfg_mem.system.min_target_memory = 512;
            [target_custom, ~, ~] = get_target_memory(cfg_mem);
            testCase.verifyGreaterThanOrEqual(target_custom, 512);
        end

        function test_ranking_mode_validation(testCase)
            % Case: Fail-Fast Validation of ranking_mode
            % Description: Verifies that invalid ranking_mode values (typos, wrong case,
            %              empty) raise explicit errors in both calculate_ranking and
            %              setup_environment instead of silently falling back to Stage 1,
            %              while scalar string modes are accepted seamlessly.

            rng(101);
            n = 20;
            d_m1 = randn(n, 3) + [4, 2, 0];
            d_m2 = randn(n, 3) + [1, 3, 2];
            all_d = {d_m1, d_m2};
            pairs = nchoosek(1:3, 2);
            eff = HERA.test.TestHelper.calculate_real_effects(all_d, 2);
            thr = struct('d_thresh', [0.2, 0.2], 'rel_thresh', [0.05, 0.05]);
            cfg = HERA.default();
            cfg.quiet_mode = true;
            cfg.alphas = [0.05, 0.05];

            % 1. Invalid ranking_mode values must throw in calculate_ranking
            cfg_bad = cfg;
            cfg_bad.ranking_mode = 'M1_M2_M3A';
            testCase.verifyError(@() HERA.calculate_ranking(all_d, eff, thr, cfg_bad, {'A','B','C'}, pairs, testCase.lang), ...
                'HERA:CalculateRanking:InvalidRankingMode', 'Typo in ranking_mode must throw an explicit error');

            cfg_bad_case = cfg;
            cfg_bad_case.ranking_mode = 'm1_m2';
            testCase.verifyError(@() HERA.calculate_ranking(all_d, eff, thr, cfg_bad_case, {'A','B','C'}, pairs, testCase.lang), ...
                'HERA:CalculateRanking:InvalidRankingMode', 'Lowercase ranking_mode must throw an explicit error');

            cfg_bad_empty = cfg;
            cfg_bad_empty.ranking_mode = [];
            testCase.verifyError(@() HERA.calculate_ranking(all_d, eff, thr, cfg_bad_empty, {'A','B','C'}, pairs, testCase.lang), ...
                'HERA:CalculateRanking:InvalidRankingMode', 'Empty ranking_mode must throw an explicit error');

            % 2. Scalar string ranking_mode must match char ranking_mode
            cfg_char = cfg;
            cfg_char.ranking_mode = 'M1_M2';
            [~, r_char] = HERA.calculate_ranking(all_d, eff, thr, cfg_char, {'A','B','C'}, pairs, testCase.lang);

            cfg_str = cfg;
            cfg_str.ranking_mode = "M1_M2";
            [~, r_str] = HERA.calculate_ranking(all_d, eff, thr, cfg_str, {'A','B','C'}, pairs, testCase.lang);
            testCase.verifyEqual(r_str, r_char, 'Scalar string ranking_mode must match char ranking_mode');

            % 3. Early fail-fast validation in setup_environment (before pool/bootstrap startup)
            bad_ui = struct('custom_data', {all_d}, 'metric_names', {{'M1', 'M2'}}, ...
                'ranking_mode', 'M1_M2_M3A', 'output_dir', tempdir, 'quiet_mode', true);
            testCase.verifyError(@() HERA.run.setup_environment(bad_ui), ...
                'HERA:InvalidRankingMode', 'setup_environment must fail fast on invalid ranking_mode');
        end

        function test_detail_comparison_sorting_and_edge_cases(testCase)
            % Case: Detail Comparison Effect-Size-First Sorting and Edge Cases
            % Description: Verifies that HERA.plot.detail_comparison groups significant
            %              (non-neutral) pairs above neutral pairs, orders strictly by
            %              |Cliff's Delta| -> RelDiff -> raw p-value -> pair_idx (decoupled
            %              from the 1e-4 log-axis display floor), handles sign invariance,
            %              1e-16 floating-point ties, untestable/NaN pairs, and empty inputs.

            % Build 5 datasets -> 10 pairs covering every sorting and edge-case path:
            %  1: (D1,D2) sig, |d|=1.0,      rel=0.50, p=1e-5       -> Rank 2 (ceiling tie, higher raw p)
            %  2: (D1,D3) sig, |d|=1.0,      rel=0.50, p=1e-8       -> Rank 1 (ceiling tie, lower raw p < 1e-4)
            %  3: (D1,D4) sig, |d|=0.801,    rel=0.10, p=0.004      -> Rank 3 (real 0.001 delta diff beats reldiff & p)
            %  4: (D1,D5) sig, d=+0.8+2e-16, rel=0.30, p=1e-6       -> Rank 5 (1e-16 tie with pair 5, lower reldiff)
            %  5: (D2,D3) sig, d=-0.80,      rel=0.65, p=0.003      -> Rank 4 (sign-invariant tie with pair 4, higher reldiff)
            %  6: (D2,D4) sig, |d|=0.40,     rel=0.90, p=1e-9       -> Rank 6 (smallest sig |d|, beats all neutral pairs)
            %  7: (D2,D5) neu, |d|=0.95,     rel=0.90, p=0.08       -> Rank 7 (highest tested neutral |d|)
            %  8: (D3,D4) neu, |d|=0.30,     rel=0.20, p=0.25       -> Rank 8 (tested neutral, exact tie with pair 9 -> lower pair_idx)
            %  9: (D3,D5) neu, |d|=0.30,     rel=0.20, p=0.25       -> Rank 9 (tested neutral, exact tie with pair 8 -> higher pair_idx)
            % 10: (D4,D5) neu, |d|=1.0,      rel=0.60, p=NaN        -> Rank 10 (untestable n=1 artifact placed below tested neutral)
            ds_names = {'D1', 'D2', 'D3', 'D4', 'D5', 'D6'};
            pairs = [nchoosek(1:5, 2); 5, 6];
            num_pairs = size(pairs, 1);

            d_vals   = [ 1.0;  -1.0;  0.801;  0.8 + 2e-16; -0.8;  0.4;  0.95;  0.30;  0.30;  1.0;  NaN];
            rel_vals = [0.50;  0.50;  0.10;   0.30;         0.65; 0.90; 0.90;  0.20;  0.20;  0.60;  NaN];
            p_vals   = [1e-5;  1e-8;  0.004;  1e-6;         0.003; 1e-9; 0.08;  0.25;  0.25;  NaN;  NaN];
            is_sig   = [true;  true;  true;   true;         true;  true; false; false; false; false; false];

            n_ds = numel(ds_names);
            p_mat = NaN(n_ds);
            alpha_mat = NaN(n_ds);
            sig_mat = false(n_ds);
            for k = 1:num_pairs
                i = pairs(k, 1);
                j = pairs(k, 2);
                p_mat(i, j) = p_vals(k);
                p_mat(j, i) = p_vals(k);
                if ~isnan(p_vals(k))
                    alpha_mat(i, j) = 0.05 / num_pairs;
                    alpha_mat(j, i) = 0.05 / num_pairs;
                end
                if is_sig(k)
                    if d_vals(k) >= 0
                        sig_mat(i, j) = true;
                    else
                        sig_mat(j, i) = true;
                    end
                end
            end

            results = struct();
            results.all_p_value_matrices = {p_mat};
            results.all_alpha_matrices = {alpha_mat};
            results.all_sig_matrices = {sig_mat};
            results.d_vals_all = d_vals;
            results.rel_vals_all = rel_vals;
            results.ci_d_all = cat(2, d_vals - 0.05, d_vals + 0.05);
            results.ci_r_all = cat(2, max(0, rel_vals - 0.05), rel_vals + 0.05);

            thresholds = struct('d_thresh', 0.2, 'rel_thresh', 0.05);
            shared_info = struct();
            shared_info.metric_names = {'MetricA'};
            shared_info.dataset_names = ds_names;
            shared_info.pair_idx_all = pairs;
            shared_info.config = struct('ci_level', 0.95, 'timestamp', 'TestSort');

            styles = HERA.design('light', n_ds, false);

            tmp_dir = tempname;
            mkdir(tmp_dir);
            cleanup_dir = onCleanup(@() rmdir(tmp_dir, 's'));

            [~, handles] = evalc('HERA.plot.detail_comparison(1, results, thresholds, shared_info, styles, testCase.lang, tmp_dir);');
            cleanup_fig = onCleanup(@() close(handles(isgraphics(handles))));

            testCase.verifyEqual(numel(handles), 1, 'Expected a single figure page for 11 pairs');
            testCase.verifyTrue(isgraphics(handles(1)), 'Returned figure handle must be valid');

            % Inspect plotted Y-axis labels across all three subplots to verify synchronized order
            ax_all = findall(handles(1), 'Type', 'axes');
            testCase.verifyEqual(numel(ax_all), 3, 'Expected 3 subplots (p-value, Delta, RelDiff)');

            expected_labels = { ...
                'D1 vs D3'; ... % #1: sig, |d|=1.0, rel=0.50, p=1e-8
                'D1 vs D2'; ... % #2: sig, |d|=1.0, rel=0.50, p=1e-5
                'D1 vs D4'; ... % #3: sig, |d|=0.801, rel=0.10, p=0.004
                'D2 vs D3'; ... % #4: sig, |d|=0.80 (-0.80), rel=0.65, p=0.003
                'D1 vs D5'; ... % #5: sig, |d|=0.80 (+0.80+2e-16), rel=0.30, p=1e-6
                'D2 vs D4'; ... % #6: sig, |d|=0.40, rel=0.90, p=1e-9
                'D2 vs D5'; ... % #7: neu, |d|=0.95, rel=0.90, p=0.08
                'D3 vs D4'; ... % #8: neu, |d|=0.30, rel=0.20, p=0.25 (pair_idx 8)
                'D3 vs D5'; ... % #9: neu, |d|=0.30, rel=0.20, p=0.25 (pair_idx 9)
                'D4 vs D5'; ... % #10: neu, untestable p=NaN, |d|=1.0
                'D5 vs D6'  ... % #11: neu, all-NaN disjoint pair
            };
            for a_idx = 1:numel(ax_all)
                testCase.verifyEqual(cellstr(ax_all(a_idx).YTickLabel), expected_labels, ...
                    'Detail comparison plot order must follow sig -> completeness -> |d| -> reldiff -> raw p -> pair_idx');
            end

            % Verify visual p-value floor (1e-4) and NaN preservation on the log p-value subplot
            ax_p = findobj(ax_all, 'XScale', 'log');
            testCase.verifyEqual(numel(ax_p), 1, 'Expected exactly one log-scale p-value subplot');
            bar_p = findobj(ax_p, 'Type', 'Bar');
            testCase.verifyEqual(bar_p.YData(1), 1e-4, 'AbsTol', 1e-8, 'p <= 1e-4 bars must stay clamped to 1e-4 display floor');
            testCase.verifyTrue(isnan(bar_p.YData(10)) && isnan(bar_p.YData(11)), ...
                'Missing p-values must remain NaN on the log p-value subplot');

            % Verify raw signed Cliff's Delta values remain intact (only sort key is rounded/abs)
            ax_d = ax_all(arrayfun(@(a) isequal(a.XLim, [-1.1, 1.1]), ax_all));
            testCase.verifyEqual(numel(ax_d), 1, 'Expected Cliff''s Delta subplot with [-1.1, 1.1] XLim');
            bar_d = findobj(ax_d, 'Type', 'Bar');
            testCase.verifyEqual(bar_d.YData(1), -1.0, 'AbsTol', 1e-12, 'Signed Cliff''s Delta must be preserved on #1');
            testCase.verifyEqual(bar_d.YData(4), -0.8, 'AbsTol', 1e-12, 'Signed Cliff''s Delta must be preserved on #4');
            testCase.verifyEqual(bar_d.YData(5), 0.8 + 2e-16, 'AbsTol', 1e-15, 'Raw Cliff''s Delta must not be mutated by sort tolerance');
            testCase.verifyTrue(isnan(bar_d.YData(11)), 'All-NaN pair must remain NaN on Cliff''s Delta subplot');

            % Verify empty-pair guard returns empty gobjects without throwing
            shared_empty = shared_info;
            shared_empty.pair_idx_all = zeros(0, 2);
            empty_handles = HERA.plot.detail_comparison(1, results, thresholds, shared_empty, styles, testCase.lang, tmp_dir);
            testCase.verifyEmpty(empty_handles, 'Empty pair_idx_all should return empty graphics array');

            clear cleanup_fig cleanup_dir;
        end

        function test_final_summary_bubble_scaling(testCase)
            % Case: Final Summary Global Area-Proportional Bubble Scaling
            % Description: Verifies that bootstrap rank frequency bubbles in HERA.plot.final_summary
            %              are globally normalized by valid bootstrap draws per dataset (matching
            %              borda_consensus.m) so 100% certainty renders strictly larger than 50%
            %              and 5x20% uncertainty, stays within adaptive bounds, and tolerates NaNs.

            ds_names = {'D1', 'D2', 'D3', 'D4', 'D5'};
            num_ds = numel(ds_names);
            B = 100;

            % Scrambled input order so sorting by final_rank is also verified:
            % D2=Rank 1 (100% at 1), D4=Rank 2 (50/50 at 2,3), D1=Rank 3 (5x20% uniform),
            % D5=Rank 4 (NaN-contaminated, 100% of finite draws at 4), D3=Rank 5 (100% at 5).
            boot_ranks = zeros(num_ds, B);
            boot_ranks(2, :) = 1;
            boot_ranks(4, :) = [repmat(2, 1, 50), repmat(3, 1, 50)];
            boot_ranks(1, :) = repmat(1:5, 1, 20);
            boot_ranks(5, :) = [repmat(4, 1, 80), NaN(1, 20)];
            boot_ranks(3, :) = 5;

            results = struct();
            results.final_rank = [3; 1; 5; 2; 4];
            results.final_bootstrap_ranks = boot_ranks;
            results.ci_lower_rank = [1; 1; 5; 2; 4];
            results.ci_upper_rank = [5; 1; 5; 3; 4];

            shared_info = struct();
            shared_info.metric_names = {'M1', 'M2'};
            shared_info.dataset_names = ds_names;
            shared_info.num_datasets = num_ds;
            shared_info.mean_metrics = [(1:5)', (5:-1:1)'];
            shared_info.std_metrics = ones(num_ds, 2) * 0.1;
            shared_info.config = struct('ci_level', 0.95, 'timestamp', 'TestBubbles');

            styles = HERA.design('light', num_ds, false);
            tmp_dir = tempname;
            mkdir(tmp_dir);
            cleanup_dir = onCleanup(@() rmdir(tmp_dir, 's'));

            [~, h_fig] = evalc('HERA.plot.final_summary(results, shared_info, styles, testCase.lang, tmp_dir);');
            cleanup_fig = onCleanup(@() close(h_fig(isgraphics(h_fig))));

            testCase.verifyTrue(isgraphics(h_fig), 'final_summary must return a valid figure handle');

            % Locate the visible rank axes (Tile 2) and inspect scatter bubbles per row
            ax_all = findall(h_fig, 'Type', 'axes');
            ax_rank = ax_all(strcmp({ax_all.Visible}, 'on'));
            testCase.verifyEqual(numel(ax_rank), 1, 'Expected one visible rank plot axes');
            testCase.verifyEqual(cellstr(ax_rank.YTickLabel), {'D2'; 'D4'; 'D1'; 'D5'; 'D3'}, ...
                'Rank plot rows must be ordered by final_rank (1..N)');
            testCase.verifyFalse(contains(ax_rank.XLabel.String, 'log-frequency'), ...
                'X-axis label must reflect linear frequency scaling rather than log-frequency');

            sc_objs = findall(ax_rank, 'Type', 'Scatter');
            testCase.verifyEqual(numel(sc_objs), num_ds, 'Expected one scatter series per dataset row');

            % Map scatter SizeData by row y-coordinate (y=1 -> 100%, y=2 -> 50/50, y=3 -> 5x20%, y=4 -> NaN-filtered 100%)
            max_expected = min(360, max(180, round(2400 / max(num_ds, 6))));
            min_expected = max(25, round(max_expected * 0.12));
            size_by_row = cell(num_ds, 1);
            for k = 1:numel(sc_objs)
                row_y = round(sc_objs(k).YData(1));
                size_by_row{row_y} = sc_objs(k).SizeData;
            end

            testCase.verifyEqual(size_by_row{1}, max_expected, 'AbsTol', 1e-9, ...
                '100% bootstrap certainty must map exactly to max_bubble_size');
            testCase.verifyEqual(size_by_row{2}, repmat(min_expected + 0.5 * (max_expected - min_expected), 1, 2), ...
                'AbsTol', 1e-9, '50/50 split must map linearly to 50% bubble area');
            testCase.verifyEqual(size_by_row{3}, repmat(min_expected + 0.2 * (max_expected - min_expected), 1, 5), ...
                'AbsTol', 1e-9, 'Uniform 5x20% split must scale to 20% area, strictly smaller than 100%');
            testCase.verifyEqual(size_by_row{4}, max_expected, 'AbsTol', 1e-9, ...
                'NaN bootstrap draws must be filtered so remaining finite draws normalize cleanly to 1.0');
            testCase.verifyLessThan(max(size_by_row{3}), size_by_row{1}, ...
                '20% frequency bubbles must be strictly smaller than 100% bubbles across rows');

            clear cleanup_fig cleanup_dir;
        end

        function test_win_loss_matrix_rank_ordering(testCase)
            % Case: Win-Loss Matrix Final-Rank Ordering & Synchronization
            % Description: Verifies that HERA.plot.win_loss_matrix orders rows and columns by
            %              final_rank (invariant to input column order), synchronizes directional
            %              wins/losses and power intensities with the reordered axes, and falls
            %              back cleanly when final_rank is absent.

            ds_names = {'D1', 'D2', 'D3', 'D4'};
            num_ds = numel(ds_names);
            pairs = nchoosek(1:num_ds, 2);

            % Final rank order: Rank 1 = D2 (idx 2), Rank 2 = D4 (idx 4), Rank 3 = D1 (idx 1), Rank 4 = D3 (idx 3)
            sig_mat = false(num_ds);
            sig_mat(2, 4) = true; % Rank 1 (D2) beats Rank 2 (D4) -> must appear at (row 1, col 2)
            sig_mat(2, 1) = true; % Rank 1 (D2) beats Rank 3 (D1) -> must appear at (row 1, col 3)
            sig_mat(4, 3) = true; % Rank 2 (D4) beats Rank 4 (D3) -> must appear at (row 2, col 4)

            % Assign distinct power per pair (pair (2,4) is pair #5 -> power 0.90 -> level 4)
            power_vec = [0.10; 0.30; 0.60; 0.15; 0.90; 0.40];

            results = struct();
            results.final_rank = [3; 1; 4; 2];
            results.all_sig_matrices = {sig_mat};
            results.power_results = struct('power_matrices', {{power_vec}});

            shared_info = struct();
            shared_info.metric_names = {'Metric1'};
            shared_info.dataset_names = ds_names;
            shared_info.num_datasets = num_ds;
            shared_info.pair_idx_all = pairs;
            shared_info.config = struct('timestamp', 'TestWinLoss');

            styles = HERA.design('colourblind light', num_ds, true);
            tmp_dir = tempname;
            mkdir(tmp_dir);
            cleanup_dir = onCleanup(@() rmdir(tmp_dir, 's'));

            [~, h_fig] = evalc('HERA.plot.win_loss_matrix(results, shared_info, styles, testCase.lang, tmp_dir);');
            cleanup_fig = onCleanup(@() close(h_fig(isgraphics(h_fig))));

            ax_all = findall(h_fig, 'Type', 'axes');
            ax_mat = ax_all(strcmp({ax_all.Visible}, 'on'));
            testCase.verifyEqual(numel(ax_mat), 1);

            expected_names = {'D2'; 'D4'; 'D1'; 'D3'};
            testCase.verifyEqual(cellstr(ax_mat.XTickLabel), expected_names, 'X-axis must follow final_rank order');
            testCase.verifyEqual(cellstr(ax_mat.YTickLabel), expected_names, 'Y-axis must follow final_rank order');

            img = findall(ax_mat, 'Type', 'Image');
            cdata = img.CData;
            % Cell (1,2) is D2 vs D4 (Win, power=0.90 -> intensity level 4)
            testCase.verifyEqual(squeeze(cdata(1, 2, :))', styles.colors.win * styles.win_loss.intensities(4), ...
                'AbsTol', 1e-9, 'Upper-triangle (Rank 1 vs Rank 2) cell must encode Win with level-4 power');
            % Cell (2,1) is D4 vs D2 (Loss, power=0.90 -> intensity level 4)
            testCase.verifyEqual(squeeze(cdata(2, 1, :))', styles.colors.loss * styles.win_loss.intensities(4), ...
                'AbsTol', 1e-9, 'Lower-triangle (Rank 2 vs Rank 1) cell must encode Loss with level-4 power');
            % Cell (3,4) is D1 vs D3 (Neutral, pair (1,3) -> power=0.30 -> level 2)
            testCase.verifyEqual(squeeze(cdata(3, 4, :))', ones(1, 3) * styles.win_loss.gray_values(2), ...
                'AbsTol', 1e-9, 'Neutral cell must encode neutral gray at its synchronized power level');
            % Diagonal cell (1,1)
            testCase.verifyEqual(squeeze(cdata(1, 1, :))', styles.win_loss.diag_color, 'AbsTol', 1e-9);

            % Fallback guard: missing final_rank preserves input order without error
            results_no_rank = rmfield(results, 'final_rank');
            [~, h_fig_fb] = evalc('HERA.plot.win_loss_matrix(results_no_rank, shared_info, styles, testCase.lang, tmp_dir);');
            cleanup_fb = onCleanup(@() close(h_fig_fb(isgraphics(h_fig_fb))));
            ax_fb = findall(h_fig_fb, 'Type', 'axes');
            ax_fb = ax_fb(strcmp({ax_fb.Visible}, 'on'));
            testCase.verifyEqual(cellstr(ax_fb.YTickLabel), ds_names(:), ...
                'Missing final_rank must safely fall back to input order');

            clear cleanup_fb cleanup_fig cleanup_dir;
        end

        function test_threshold_distributions_invariance_and_edge_cases(testCase)
            % Case: Threshold Distributions |Cliff's Delta| Sign-Invariance, Flush Domain Bins, and NaN Guards
            % Description: Verifies that HERA.plot.threshold_distributions Plot 2 uses order-invariant
            %              |Cliff's Delta| in [0, 1] (identical under sign reversal of d_vals_all),
            %              constructs flush equal-width domain-aligned bins without KDE smoothing
            %              or impossible-region overhangs (< 0 or > 1), preserves exact boundary
            %              observations (0 and 1), and handles constant/NaN metrics gracefully.

            d_vals = [-1.0; -0.8; -0.4; 0.0; 0.25; 0.6; 0.8; 1.0; NaN];
            rel_vals = [0.0; 0.12; 0.35; 0.55; 0.90; 1.40; 1.85; 2.0; NaN];
            boot_d = {[0.35; 0.40; 0.45; 0.50; NaN], [1.0; 1.0; 1.0], NaN(5, 1)};
            boot_r = {[0.10; 0.15; 0.20; 0.25; NaN], [0.0; 0.0; 0.0], NaN(5, 1)};

            d_mat = [d_vals, ones(size(d_vals)), NaN(size(d_vals))];
            r_mat = [rel_vals, zeros(size(rel_vals)), NaN(size(rel_vals))];
            d_thr = [0.30, 1.0, NaN];
            r_thr = [0.18, 0.0, NaN];
            r_thr_b = [0.12, 0.0, NaN];

            metric_names = {'MetricValid', 'MetricConstBoundary', 'MetricAllNaN'};
            styles = HERA.design('light', 4, false);
            cfg = struct('timestamp', 'TestThrDist');

            tmp_dir = tempname;
            mkdir(tmp_dir);
            cleanup_dir = onCleanup(@() rmdir(tmp_dir, 's'));

            % Run 1: Original signs
            [~, h_thr_1, h_raw_1] = evalc( ...
                'HERA.plot.threshold_distributions(boot_d, boot_r, d_mat, r_mat, d_thr, r_thr, r_thr_b, 100, metric_names, styles, testCase.lang, tmp_dir, cfg);');
            cleanup_1 = onCleanup(@() close([h_thr_1(isgraphics(h_thr_1)), h_raw_1(isgraphics(h_raw_1))]));

            % Run 2: Flipped signs (-d_mat) simulating reversed input column order
            [~, h_thr_2, h_raw_2] = evalc( ...
                'HERA.plot.threshold_distributions(boot_d, boot_r, -d_mat, r_mat, d_thr, r_thr, r_thr_b, 100, metric_names, styles, testCase.lang, tmp_dir, cfg);');
            cleanup_2 = onCleanup(@() close([h_thr_2(isgraphics(h_thr_2)), h_raw_2(isgraphics(h_raw_2))]));

            testCase.verifyTrue(isgraphics(h_thr_1) && isgraphics(h_raw_1), 'Both figures must render with constant and NaN metrics');

            % Locate MetricValid and MetricConstBoundary subplots on both raw figures
            ax_raw_1 = findall(h_raw_1, 'Type', 'axes');
            ax_raw_2 = findall(h_raw_2, 'Type', 'axes');
            ax_d1 = ax_raw_1(arrayfun(@(a) strcmp(a.Title.String, 'MetricValid - Cliff''s Delta'), ax_raw_1));
            ax_d2 = ax_raw_2(arrayfun(@(a) strcmp(a.Title.String, 'MetricValid - Cliff''s Delta'), ax_raw_2));
            ax_r1 = ax_raw_1(arrayfun(@(a) strcmp(a.Title.String, 'MetricValid - Rel Diff'), ax_raw_1));
            ax_dc = ax_raw_1(arrayfun(@(a) strcmp(a.Title.String, 'MetricConstBoundary - Cliff''s Delta'), ax_raw_1));

            testCase.verifyEqual(ax_d1.XLabel.String, '|Cliff''s Delta|', ...
                'Raw Cliff''s Delta histogram must label X-axis as |Cliff''s Delta|');

            % Histogram values and bin edges must be bit-identical under sign flip (column-order invariance)
            hist_d1 = findall(ax_d1, 'Type', 'Histogram');
            hist_d2 = findall(ax_d2, 'Type', 'Histogram');
            hist_r1 = findall(ax_r1, 'Type', 'Histogram');
            hist_dc = findall(ax_dc, 'Type', 'Histogram');

            testCase.verifyEqual(hist_d1.Values, hist_d2.Values, 'AbsTol', 1e-12, ...
                '|Cliff''s Delta| histogram must be invariant to dataset column order / sign reversal');
            testCase.verifyEqual(hist_d1.BinEdges, hist_d2.BinEdges, 'AbsTol', 1e-12);

            % Flush domain-aligned equal-width bins: strictly within [0, 1] / [0, 2], all points captured, no KDE
            testCase.verifyEqual(sum(hist_d1.Values), 1.0, 'AbsTol', 1e-12, 'All finite |Cliff''s Delta| values incl. 0 and 1 must be binned');
            testCase.verifyEqual(sum(hist_r1.Values), 1.0, 'AbsTol', 1e-12, 'All finite RelDiff values incl. 0 and 2 must be binned');
            testCase.verifyGreaterThanOrEqual(hist_d1.BinEdges(1), 0, '|Cliff''s Delta| bins must not extend below 0');
            testCase.verifyLessThanOrEqual(hist_d1.BinEdges(end), 1, '|Cliff''s Delta| bins must not extend above 1');
            testCase.verifyGreaterThanOrEqual(hist_r1.BinEdges(1), 0, 'RelDiff bins must not extend below 0');
            testCase.verifyLessThanOrEqual(hist_r1.BinEdges(end), 2, 'RelDiff bins must not extend above 2');
            testCase.verifyEqual(diff(hist_d1.BinEdges), repmat(hist_d1.BinEdges(2) - hist_d1.BinEdges(1), 1, numel(hist_d1.Values)), ...
                'AbsTol', 1e-12, 'All |Cliff''s Delta| bins must have strictly equal width');
            testCase.verifyEqual(ax_d1.XLim, [hist_d1.BinEdges(1), hist_d1.BinEdges(end)], 'AbsTol', 1e-12);
            testCase.verifyEqual(ax_r1.XLim, [hist_r1.BinEdges(1), hist_r1.BinEdges(end)], 'AbsTol', 1e-12);

            % Constant boundary data (all |d| = 1) must remain strictly inside [0, 1]
            testCase.verifyGreaterThanOrEqual(hist_dc.BinEdges(1), 0);
            testCase.verifyLessThanOrEqual(hist_dc.BinEdges(end), 1);
            testCase.verifyEqual(sum(hist_dc.Values), 1.0, 'AbsTol', 1e-12);

            % Plot 1 (Bootstrap Thresholds) must likewise use flush domain-aligned bins without >1 overhang
            ax_thr_1 = findall(h_thr_1, 'Type', 'axes');
            ax_td1 = ax_thr_1(arrayfun(@(a) strcmp(a.Title.String, 'MetricValid - Cliff''s Delta'), ax_thr_1));
            ax_tdc = ax_thr_1(arrayfun(@(a) strcmp(a.Title.String, 'MetricConstBoundary - Cliff''s Delta'), ax_thr_1));
            ax_tr1 = ax_thr_1(arrayfun(@(a) strcmp(a.Title.String, 'MetricValid - Rel Diff'), ax_thr_1));
            hist_td1 = findall(ax_td1, 'Type', 'Histogram');
            hist_tdc = findall(ax_tdc, 'Type', 'Histogram');
            hist_tr1 = findall(ax_tr1, 'Type', 'Histogram');

            testCase.verifyGreaterThanOrEqual(hist_td1.BinEdges(1), 0);
            testCase.verifyLessThanOrEqual(hist_td1.BinEdges(end), 1);
            testCase.verifyEqual(sum(hist_td1.Values), 1.0, 'AbsTol', 1e-12);
            testCase.verifyLessThanOrEqual(hist_tdc.BinEdges(end), 1, 'Plot 1 constant |d|=1 bar must not extend past 1');
            testCase.verifyGreaterThanOrEqual(hist_tr1.BinEdges(1), 0);
            testCase.verifyLessThanOrEqual(hist_tr1.BinEdges(end), 2);
            testCase.verifyEqual(sum(hist_tr1.Values), 1.0, 'AbsTol', 1e-12);

            % Pure probability histogram: no KDE overlay line
            testCase.verifyEmpty(findall(ax_d1, 'Type', 'Line'), 'Raw |Cliff''s Delta| histogram must not draw a KDE overlay');
            testCase.verifyEmpty(findall(ax_r1, 'Type', 'Line'), 'Raw RelDiff histogram must not draw a KDE overlay');

            clear cleanup_2 cleanup_1 cleanup_dir;
        end
        
    end
end
