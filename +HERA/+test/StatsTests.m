classdef StatsTests < matlab.unittest.TestCase
    % STATSTESTS - Validation of low-level statistical functions and performance heuristics
    %
    % Description:
    %   This class verifies that the core statistical functions (jackknife, cliffs_delta)
    %   correctly accept and respect the new system configuration parameters
    %   (vec_limit, mat_limit). It ensures that limiting the sample size forces
    %   the algorithm to switch between vectorized and loop-based implementations,
    %   while producing bit-identical results.
    %
    % Scope:
    %   - Jackknife: Verifies switch between Vectorized (O(N^2)) and Loop (O(N)) modes.
    %   - Cliff's Delta: Verifies switch between Matrix (O(N^2)) and Rank-based (O(N log N)) modes.
    %   - Parameter Propagation: Ensures vec_limit and mat_limit are respected.
    %   - BCA Parallel Logic: Verifies that switching between serial and parallel (parfor) pre-computation
    %     in calculate_bca_ci produces identical results.
    %   - Fallback Logic: Verifies that missing configuration fields trigger correct internal defaults.
    %   - Safety Batching: Verifies that memory-aware batching produces results identical to vectorized execution.
    %   - Numerical Edge Cases: Verifies NaN convergence guards, N=2 jackknife, Inf elbow stability,
    %     BCa pole/NaN handling, and zero-effect / cycle-rollback ranking logic.
    %
    % Author: Lukas von Erdmannsdorff
    
    properties
        tempDir
        lang
        styles
    end
    
    methods (TestClassSetup)
        function setup(testCase)
            import HERA.test.TestHelper
            
            % Setup temp directory
            root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            testCase.tempDir = fullfile(root, 'tests', 'TestOutput_Stats');
            if exist(testCase.tempDir, 'dir')
               rmdir(testCase.tempDir, 's');
            end
            mkdir(testCase.tempDir);
            
            % Load resources
            [testCase.lang, testCase.styles] = TestHelper.get_test_resources();
        end
    end
    
    methods (TestClassTeardown)
        function teardown(testCase)
            if exist(testCase.tempDir, 'dir')
                try
                    rmdir(testCase.tempDir, 's');
                    parentDir = fileparts(testCase.tempDir);
                    if exist(parentDir, 'dir') && numel(dir(parentDir)) <= 2
                        rmdir(parentDir);
                    end
                catch
                    % Ignore file locks during test
                end
            end
        end
    end
    
    methods (Test)
        
        function test_jackknife_limits(testCase)
            % Verify that jackknife accepts vec_limit and produces consistent results
            
            % 1. Create Data (N=50)
            rng(123);
            x = randn(50, 1);
            y = randn(50, 1) + 0.5;
            
            % 2. Run with default limit (150) -> Should be Vectorized (N < 150)
            [val_def, a_def] = HERA.stats.jackknife(x, y, 'delta');
            
            % 3. Run with low limit (10) -> Should force Loop Mode (N > 10)
            [val_loop, a_loop] = HERA.stats.jackknife(x, y, 'delta', 10);
            
            % 4. Run with high limit (1000) -> Should be Vectorized (N < 1000)
            [val_vec, a_vec] = HERA.stats.jackknife(x, y, 'delta', 1000);
            
            % 5. Compare Results (Must be identical)
            testCase.verifyEqual(val_loop, val_def, 'AbsTol', 1e-10, 'Loop result differs from default');
            testCase.verifyEqual(val_vec, val_loop, 'AbsTol', 1e-10, 'Vectorized result differs from loop');
            
            % Double check acceleration factor 'a'
            testCase.verifyEqual(a_loop, a_def, 'AbsTol', 1e-10, 'Loop acceleration differs from default');
            testCase.verifyEqual(a_vec, a_loop, 'AbsTol', 1e-10, 'Acceleration factor differs');
        end
        
        function test_cliffs_delta_limits(testCase)
            % Verify that cliffs_delta accepts mat_limit and produces consistent results
            
            % 1. Create Data (nx=30, ny=30 -> prod=900)
            rng(456);
            x = randn(30, 1);
            y = randn(30, 1) + 0.2;
            
            % 2. Run with default limit (30000) -> Should be Matrix Mode (900 < 30000)
            d_def = HERA.stats.cliffs_delta(x, y);
            
            % 3. Run with low limit (100) -> Should force Rank Mode (900 > 100)
            d_rank = HERA.stats.cliffs_delta(x, y, 100);
            
            % 4. Run with high limit (50000) -> Should be Matrix Mode (900 < 50000)
            d_mat = HERA.stats.cliffs_delta(x, y, 50000);
            
            % 5. Compare Results (Must be identical)
            testCase.verifyEqual(d_rank, d_def, 'AbsTol', 1e-10, 'Rank result differs from default');
            testCase.verifyEqual(d_mat, d_rank, 'AbsTol', 1e-10, 'Matrix result differs from rank');
        end
        
        function test_parfor_switch(testCase)
             % Verify that calculate_bca_ci produces identical results whether
             % executing serially (N < limit) or parallel (N > limit).
             % This ensures both branches in the optimization logic are correct.
             
             import HERA.calculate_bca_ci
             
             % 1. Setup minimal input
             % Use N=20 subjects, 2 methods (1 pair)
             % This is small enough to be fast, but we can force it to be "large" by setting thr=0.
             n = 20;
             rng(999);
             d1 = randn(n, 1);
             d2 = randn(n, 1) + 1;
             all_data = { [d1, d2] }; % 1 Metric, 2 Methods
             
             % Required dummy args
             d_vals_all = 0.5;           % Dummy
             rel_vals_all = 0.1;         % Dummy
             pair_idx_all = [1, 2];      % Compare Col 1 vs Col 2
             metric_names = {'M1'};
             graphics_dir = testCase.tempDir;
             csv_dir = testCase.tempDir;
             manual_B = 100; % Small fixed B for speed
             s = RandStream('mlfg6331_64', 'Seed', 12345);
             base_name = 'Test';
             
             % 2. Config A: Force Parallel (Limit = 0 < N)
             cfg_par = HERA.default();
             cfg_par.timestamp = '20250101_000000';
             % Important: Hardcode numeric memory because this unit test calls calculate_bca_ci directly,
             % bypassing 'setup_environment' where the string "auto" is resolved to a number.
             cfg_par.system.target_memory = 2000; 
             cfg_par.system.jack_parfor_thr = 0; % Force parfor
             cfg_par.bootstrap_ci.n_trials = 2;   % Minimal
             cfg_par.bootstrap_ci.B_start = 100;
             cfg_par.bootstrap_ci.B_end = 100;
             
             % 4. Assert Equivalence
             % Results must be IDENTICAL because the Random Stream 's' is controlled 
             % and the logic should be mathematically equivalent.
             % Suppress console output during testing via TestHelper.runQuiet.
             [~, ci_d_par, ~, z0_d_par, a_d_par] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                 all_data, d_vals_all, rel_vals_all, pair_idx_all, n, ...
                 cfg_par, metric_names, graphics_dir, csv_dir, manual_B, s, testCase.styles, testCase.lang, base_name));
                 
             % 3. Config B: Force Serial (Limit = 100 > N)
             cfg_ser = cfg_par;
             cfg_ser.system.jack_parfor_thr = 100; % Force serial
             
             % Reset RNG to ensure bootstrap sampling is identical
             s.reset(); 
             
             [~, ci_d_ser, ~, z0_d_ser, a_d_ser] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                 all_data, d_vals_all, rel_vals_all, pair_idx_all, n, ...
                 cfg_ser, metric_names, graphics_dir, csv_dir, manual_B, s, testCase.styles, testCase.lang, base_name));
             
             testCase.verifyEqual(ci_d_par, ci_d_ser, 'AbsTol', 1e-10, 'Parallel CI differs from Serial CI');
             testCase.verifyEqual(z0_d_par, z0_d_ser, 'AbsTol', 1e-10, 'Parallel z0 differs from Serial z0');
             testCase.verifyEqual(a_d_par, a_d_ser, 'AbsTol', 1e-10, 'Parallel acceleration differs from Serial acceleration');
        end
        
        function test_batching(testCase)
            % Verify that memory-aware batching produces identical results to full vectorization
            % for all three core functions: calculate_thresholds, calculate_bca_ci, bootstrap_ranking.
            % This ensures the "Safety Batching" logic is mathematically equivalent to the fast path.
            
            import HERA.calculate_thresholds
            import HERA.calculate_bca_ci
            import HERA.bootstrap_ranking
            
            % 1. Setup Data & Common Resources
            % Small dataset: N=50.
            n = 50; 
            rng(1001);
            
            % Data for calculate_thresholds / calculate_bca_ci (Cell of matrices)
            d1 = randn(n, 1);
            d2 = randn(n, 1) + 0.5;
            all_data = { [d1, d2] };
            
            % Data for bootstrap_ranking (Matrix: subjects x methods)
            % 4 ranking candidates to make ranking interesting
            ranking_mat = randn(n, 4);
            all_data_rank = { ranking_mat }; % 1 Metric
            
            % Dummies / Common Args
            d_vals_all = 0.5; 
            rel_vals_all = 0.1;
            pair_idx_all = [1, 2];
            metric_names = {'M1'};
            dataset_names = {'MethA', 'MethB', 'MethC', 'MethD'}; 
            final_rank = [1, 2, 3, 4];
            pair_idx_rank = nchoosek(1:4, 2);
            
            graphics_dir = testCase.tempDir;
            csv_dir = testCase.tempDir;
            manual_B = 250; % Exceeds min_batch_size/rng_chunk_size so multi-batch splitting actually triggers
            
            % Shared RNG Stream
            s = RandStream('mlfg6331_64', 'Seed', 9999);
            base_name = 'BatchTest';
            
            % 2. Setup Configs
            % cfg_batch: Tiny target_memory + min_batch_size=50 -> Forces 5 batches (5 x 50)
            cfg_batch = HERA.default();
            cfg_batch.timestamp = '20250101_000000';
            cfg_batch.create_reports = false;
            cfg_batch.create_csvs = false;
            cfg_batch.quiet_mode = true;
            cfg_batch.num_workers = 1;
            cfg_batch.system.target_memory = 0.000001;
            cfg_batch.system.min_batch_size = 50;
            cfg_batch.system.rng_chunk_size = 50;
            cfg_batch.system.respect_ram_over_min_batch = false;
            cfg_batch.bootstrap_ci.n_trials = 2;
            cfg_batch.metric_names = metric_names;
            
            % cfg_vec: Target memory 10 GB + 4 workers -> Forces Single Batch (1 x 250)
            cfg_vec = cfg_batch;
            cfg_vec.num_workers = 4;
            cfg_vec.system.target_memory = 10000;

            % Verify that multi-batch splitting genuinely occurs for cfg_batch vs single-batch for cfg_vec
            [~, nb_batch] = HERA.run.get_batch_config(cfg_batch, manual_B, 1024);
            [~, nb_vec]   = HERA.run.get_batch_config(cfg_vec, manual_B, 1024);
            testCase.verifyGreaterThan(nb_batch, int32(1), 'cfg_batch must exercise genuine multi-batch splitting');
            testCase.verifyEqual(nb_vec, int32(1), 'cfg_vec must run in single-batch mode');
            
            % --- Test 1: calculate_thresholds ---
            s.reset();
            [d_t_b, r_t_b] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_thresholds( ...
                all_data, n, cfg_batch, graphics_dir, manual_B, s, testCase.styles, testCase.lang));
            
            s.reset();
            [d_t_v, r_t_v] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_thresholds( ...
                all_data, n, cfg_vec, graphics_dir, manual_B, s, testCase.styles, testCase.lang));
            
            % Exact bit-identity across hardware/RAM batch configurations
            testCase.verifyEqual(d_t_b, d_t_v, 'AbsTol', 0, 'Thresholds (Delta) must be bit-identical across batch sizes');
            testCase.verifyEqual(r_t_b, r_t_v, 'AbsTol', 0, 'Thresholds (Rel) must be bit-identical across batch sizes');
            
            % --- Test 2: calculate_bca_ci ---
            s.reset();
            [~, ci_batch, ~, z0_batch, a_batch] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                 all_data, d_vals_all, rel_vals_all, pair_idx_all, n, ...
                 cfg_batch, metric_names, graphics_dir, csv_dir, manual_B, s, testCase.styles, testCase.lang, base_name));
             
            s.reset();
            [~, ci_vec, ~, z0_vec, a_vec] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                 all_data, d_vals_all, rel_vals_all, pair_idx_all, n, ...
                 cfg_vec, metric_names, graphics_dir, csv_dir, manual_B, s, testCase.styles, testCase.lang, base_name));
                 
            testCase.verifyEqual(ci_batch, ci_vec, 'AbsTol', 0, 'BCa CI must be bit-identical across batch sizes');
            testCase.verifyEqual(z0_batch, z0_vec, 'AbsTol', 0, 'BCa z0 must be bit-identical across batch sizes');
            testCase.verifyEqual(a_batch, a_vec, 'AbsTol', 0, 'BCa a must be bit-identical across batch sizes');
            
            % --- Test 3: bootstrap_ranking ---
            % Signature: [final_bootstrap_ranks, ...] = bootstrap_ranking(all_data, thresholds, config, dataset_names, final_rank, pair_idx_all, num_probanden, graphics_dir, csv_dir, manual_B, s, styles, lang, base_name)
            
            % Dummy thresholds
            dummy_thresh.d_thresh = 0.5;
            dummy_thresh.rel_thresh = 0.5;
            
            s.reset();
            rank_dist_b = HERA.test.TestHelper.runQuiet(@() HERA.bootstrap_ranking( ...
                all_data_rank, dummy_thresh, cfg_batch, dataset_names, final_rank, pair_idx_rank, n, graphics_dir, csv_dir, manual_B, s, testCase.styles, testCase.lang, base_name));
            
            s.reset();
            rank_dist_v = HERA.test.TestHelper.runQuiet(@() HERA.bootstrap_ranking( ...
                all_data_rank, dummy_thresh, cfg_vec, dataset_names, final_rank, pair_idx_rank, n, graphics_dir, csv_dir, manual_B, s, testCase.styles, testCase.lang, base_name));
                
            testCase.verifyEqual(rank_dist_b, rank_dist_v, 'AbsTol', 0, 'Ranking distribution must be bit-identical across batch sizes');
        end
        
        function test_defaults_fallback(testCase)
            % Verify that missing configuration fields trigger correct fallbacks.
            % This ensures backward compatibility and robustness against partial configs.
            
            import HERA.calculate_bca_ci
            
            % Setup minimal data
            n = 10;
            rng(123);
            all_data = {[randn(n,1), randn(n,1)]};
             d_vals_all = 0.5;
             rel_vals_all = 0.1;
             pair_idx_all = [1, 2];
             metric_names = {'TestMetric'};
             graphics_dir = testCase.tempDir;
             csv_dir = testCase.tempDir;
             manual_B = 10; % Minimal B
             s = RandStream('mlfg6331_64', 'Seed', 123);
             base_name = 'FallbackTest';
             
             % Create a config STRIPPED of 'system' field entirely
             % simulating an old config or incomplete setup.
             % We MUST provide target_memory because calculate_bca_ci relies on it for Batch Size,
             % but we omit the new fields (jack_parfor_thr, limits).
             
             % FIX: Start with full default to get ci_level etc.
             cfg_fallback = HERA.default();
             cfg_fallback.timestamp = '20250101_000000';
             
             % Overwrite 'system' with a minimal struct containing ONLY target_memory
             % This effectively removes 'jack_parfor_thr', 'jack_vec_limit' etc.
             cfg_fallback.system = struct('target_memory', 1000); 
             
             % Execute
             % Should NOT error. Should use internal default (300) for parfor threshold.
             % Since N=10 < 300, it should run serially.
             try
                 HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                     all_data, d_vals_all, rel_vals_all, pair_idx_all, n, ...
                     cfg_fallback, metric_names, graphics_dir, csv_dir, manual_B, s, testCase.styles, testCase.lang, base_name));
             catch ME
                 testCase.verifyFail(['Fallback logic failed: ' ME.message]);
             end
        end

        function test_check_convergence_nan_robust(testCase)
            % Verify that Robust Mode does not treat NaN histories as converged and guards minimum step indices
            
            % 1. Check all-NaN history in Robust Mode
            cfg = struct('min_steps_for_convergence_check', 1, ...
                         'convergence_tolerance', 0.05, ...
                         'smoothing_window', 3, ...
                         'convergence_streak_needed', 2);
            hist_nan = [NaN, NaN, NaN, NaN, NaN];
            [is_conv, st] = HERA.stats.check_convergence(hist_nan, cfg);
            testCase.verifyFalse(is_conv, 'Robust mode must not declare convergence on NaN history');
            testCase.verifyEqual(st.improvement, 1.0, 'AbsTol', 1e-12);

            % 2. Check minimal warmup=0, window=1 boundary (must not index 0)
            cfg_min = struct('min_steps_for_convergence_check', 0, ...
                             'convergence_tolerance', 0.05, ...
                             'smoothing_window', 1, ...
                             'convergence_streak_needed', 1);
            [is_conv_1, ~] = HERA.stats.check_convergence(0.5, cfg_min);
            testCase.verifyFalse(is_conv_1, 'Single-point history cannot converge');
        end

        function test_jackknife_n2(testCase)
            % Verify that jackknife handles the minimal N=2 sample size without dimension collapse
            
            % 1. Cliff's Delta jackknife with N=2
            [vals_d, a_d] = HERA.stats.jackknife([10; 20], [5; 25], 'delta');
            testCase.verifyEqual(numel(vals_d), 2, 'Jackknife N=2 should return 2 LOO estimates');
            testCase.verifyEqual(vals_d, [-1; 1], 'AbsTol', 1e-12);
            testCase.verifyEqual(a_d, 0, 'AbsTol', 1e-12);

            % 2. Relative Difference jackknife with N=2
            [vals_r, a_r] = HERA.stats.jackknife([10; 20], [5; 25], 'rel');
            testCase.verifyEqual(numel(vals_r), 2);
            testCase.verifyTrue(all(isfinite(vals_r)));
            testCase.verifyEqual(a_r, 0, 'AbsTol', 1e-12);

            % 3. Constant-ratio data must yield exact a = 0 (no 1-ULP floating-point cancellation)
            x_const = (1:30)';
            y_const = 2 * x_const;
            [~, a_const] = HERA.stats.jackknife(x_const, y_const, 'rel');
            testCase.verifyEqual(a_const, 0, 'AbsTol', 1e-12, 'Constant-ratio jackknife acceleration must be zero');

            % 4. Direct NaN-containing calls must exclude NaN rows without injecting full-sample copies
            x_clean = [1.0; 2.5; 3.1; 4.8; 6.0; 7.2];
            y_clean = [0.5; 1.2; 2.9; 3.0; 4.5; 5.1];
            [v_clean, a_clean] = HERA.stats.jackknife(x_clean, y_clean, 'rel');
            [v_nan, a_nan] = HERA.stats.jackknife([x_clean; NaN; 9.0], [y_clean; 1.0; NaN], 'rel');
            testCase.verifyEqual(numel(v_nan), numel(v_clean), 'NaN rows must not inflate jackknife sample count');
            testCase.verifyEqual(a_nan, a_clean, 'AbsTol', 1e-12, 'NaN rows must not bias jackknife acceleration');
        end

        function test_relative_difference_empty(testCase)
            % Verify that relative_difference returns NaN on empty inputs (consistent with cliffs_delta)
            
            testCase.verifyTrue(isnan(HERA.stats.relative_difference([], [])));
        end

        function test_find_elbow_point_inf(testCase)
            % Verify that find_elbow_point handles Inf stability values without collapsing to index 1
            
            x = [100, 200, 300, 400, 500];
            
            % 1. Partially infinite stability curve
            y_mixed = [Inf, 0.5, 0.2, 0.19, 0.18];
            [sel_B, idx] = HERA.stats.find_elbow_point(x, y_mixed);
            testCase.verifyGreaterThan(idx, 1, 'Mixed Inf curve should not collapse to index 1');
            testCase.verifyGreaterThan(sel_B, x(1));

            % 2. Completely infinite stability curve -> conservative fallback to max B
            y_all_inf = [Inf, Inf, Inf, Inf, Inf];
            [sel_B_all, idx_all] = HERA.stats.find_elbow_point(x, y_all_inf);
            testCase.verifyEqual(idx_all, numel(x), 'All-Inf curve should conservatively fall back to max B');
            testCase.verifyEqual(sel_B_all, x(end));

            % 3. Single-point multi-curve matrix (e.g., B_start == B_end) must preserve curve count
            [sel_B_one, idx_one] = HERA.stats.find_elbow_point(100, [0.1, 0.2, 0.3, 0.4]);
            testCase.verifyEqual(sel_B_one, 100);
            testCase.verifyEqual(idx_one, [1, 1, 1, 1]);
        end

        function test_bca_pole_and_nan_safety(testCase)
            % Verify that extreme skewed and NaN-containing data yield finite, non-inverted BCa intervals
            
            % 1. Construct highly skewed data with missing entries
            x = [0; 0; 0; 0; 0; 100; NaN; NaN];
            y = [1; 1; 1; 1; 1; 1; 1; NaN];
            all_data = {[x, y]};
            valid = ~isnan(x) & ~isnan(y);
            d_val = HERA.stats.cliffs_delta(x(valid), y(valid));
            r_val = HERA.stats.relative_difference(x(valid), y(valid));
            
            % 2. Configure minimal BCa run
            cfg = HERA.default();
            cfg.timestamp = '20250101_000000';
            cfg.create_reports = false;
            cfg.create_csvs = false;
            cfg.quiet_mode = true;
            cfg.system.target_memory = 500;
            cfg.bootstrap_ci.B_start = 50;
            cfg.bootstrap_ci.B_step = 50;
            cfg.bootstrap_ci.B_end = 100;
            cfg.bootstrap_ci.n_trials = 3;
            s = RandStream('mlfg6331_64', 'Seed', 7);

            % 3. Execute and verify finite, ordered bounds
            [~, ci_d, ci_r] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                all_data, d_val, r_val, [1, 2], numel(x), ...
                cfg, {'M1'}, testCase.tempDir, testCase.tempDir, [], s, testCase.styles, testCase.lang, 'PoleNaN'));
            testCase.verifyTrue(all(isfinite(ci_d(:))), 'Delta BCa CI must be finite');
            testCase.verifyTrue(all(isfinite(ci_r(:))), 'RelDiff BCa CI must be finite');
            testCase.verifyLessThanOrEqual(ci_d(1, 1, 1), ci_d(1, 2, 1), 'Delta BCa CI must not be inverted');
            testCase.verifyLessThanOrEqual(ci_r(1, 1, 1), ci_r(1, 2, 1), 'RelDiff BCa CI must not be inverted');
        end

        function test_ranking_tie_and_cycle_handling(testCase)
            % Verify that zero effect size awards no win and Stage-2 cycles roll back cleanly
            
            % 1. Zero Cliff's Delta must not award a phantom win even with significant p-value
            rng(42);
            n = 30;
            x1 = randn(n, 1) + 10;
            x2 = x1 + 0.1; % Strictly paired significant difference
            cfg = HERA.default();
            cfg.ranking_mode = 'M1';
            cfg.quiet_mode = true;
            cfg.alphas = 0.05;
            eff_zero = struct('d_vals_all', 0, 'rel_vals_all', 0.5);
            thr_zero = struct('d_thresh', 0, 'rel_thresh', 0);
            [~, ~, sig_mats] = HERA.calculate_ranking({[x1, x2]}, eff_zero, thr_zero, cfg, {'A', 'B'}, [1, 2], testCase.lang);
            testCase.verifyFalse(any(sig_mats{1}(:)), 'd_val == 0 must never award a phantom win');

            % 2. Stage-2 non-adjacent cycle rollback and Stage-3B finite termination
            m_neut = HERA.test.TestHelper.generate_exact_data(n, [50, 50, 50], 1.0);
            m_cyc = HERA.test.TestHelper.generate_exact_data(n, [10, 10, 10], 1.0);
            eff_cyc = HERA.test.TestHelper.calculate_real_effects({m_neut, m_cyc, m_cyc}, 3);
            eff_cyc.d_vals_all(:, 1) = 0;
            eff_cyc.rel_vals_all(:, 1) = 0;
            eff_cyc.d_vals_all(:, 2) = [-0.9; 0.9; -0.9];
            eff_cyc.rel_vals_all(:, 2) = [0.9; 0.9; 0.9];
            eff_cyc.d_vals_all(:, 3) = [-0.9; 0.9; -0.9];
            eff_cyc.rel_vals_all(:, 3) = [0.9; 0.9; 0.9];
            cfg3 = HERA.default();
            cfg3.ranking_mode = 'M1_M2_M3';
            cfg3.quiet_mode = true;
            cfg3.alphas = [0.05, 3.0, 3.0];
            thr3 = struct('d_thresh', [0.2, 0.2, 0.2], 'rel_thresh', [0.1, 0.1, 0.1]);
            [fr_cyc, ~, ~, ~, ~, swap_det] = HERA.calculate_ranking({m_neut, m_cyc, m_cyc}, eff_cyc, thr3, cfg3, {'D1','D2','D3'}, nchoosek(1:3, 2), testCase.lang);
            testCase.verifyTrue(swap_det.cycle_m2, 'Stage-2 non-adjacent cycle must be detected and trigger rollback');
            testCase.verifyFalse(swap_det.cycle_m3b, 'Stage-3B adjacent swaps on antisymmetric M3 must converge without false rollback');
            testCase.verifyEqual(sort(fr_cyc(:)), (1:3)', 'Final ranks must remain a valid permutation');

            % 3. Power analysis parity: exclude unexecuted (NaN) pairs from Holm-Bonferroni m and reject d_val == 0
            cfg_pwr = HERA.default();
            cfg_pwr.alphas = 0.05;
            cfg_pwr.power_simulations = 40;
            cfg_pwr.num_workers = 1;
            cfg_pwr.quiet_mode = true;
            d_strong_a = (1:20)';
            d_strong_b = d_strong_a + 1.2;
            d_all_nan = NaN(20, 1);
            thr_pwr = struct('d_thresh', 0.1, 'rel_thresh', 0.01);
            s_p1 = RandStream('mlfg6331_64', 'Seed', 55);
            s_p2 = RandStream('mlfg6331_64', 'Seed', 55);
            res_2 = HERA.power_analysis({[d_strong_a, d_strong_b]}, cfg_pwr, thr_pwr, 20, 40, [1, 2], s_p1, testCase.lang);
            res_3 = HERA.power_analysis({[d_strong_a, d_strong_b, d_all_nan]}, cfg_pwr, thr_pwr, 20, 40, [1, 2; 1, 3; 2, 3], s_p2, testCase.lang);
            testCase.verifyEqual(res_3.power_matrices{1}(1), res_2.power_matrices{1}(1), 'AbsTol', 1e-12, ...
                'Unexecuted NaN pairs must not over-penalize Holm-Bonferroni power');
            testCase.verifyEqual(res_3.power_matrices{1}(2), 0);
            testCase.verifyEqual(res_3.power_matrices{1}(3), 0);
        end

        function test_draw_chunked_indices_invariance(testCase)
            % Verify that draw_chunked_indices yields bit-identical columns across arbitrary batch sizes
            
            s = RandStream('mlfg6331_64', 'Seed', 777);
            n_rows = 30;
            total_B = 137;
            chunk = 50;
            offset = 5000;

            % 1. Full single-batch draw
            idx_full = HERA.run.draw_chunked_indices(s, offset, n_rows, 1, total_B, chunk);

            % 2. Compare against aligned (50) and unaligned (17) multi-batch draws
            for bs = [50, 17, 100]
                idx_split = zeros(n_rows, total_B, 'int32');
                col = 1;
                while col <= total_B
                    len = min(bs, total_B - col + 1);
                    idx_split(:, col:(col + len - 1)) = HERA.run.draw_chunked_indices(s, offset, n_rows, col, len, chunk);
                    col = col + len;
                end
                testCase.verifyEqual(idx_split, idx_full, sprintf('Batch size %d must be bit-identical to full draw', bs));
            end
        end

        function test_ranking_hot_path_and_column_invariance(testCase)
            % Verify that nargout < 6 hot-path matches full output and Stage-1 ties are column-order invariant
            
            % 1. Hot-path parity across M1_M2_M3
            rng(101);
            n = 30;
            d_m1 = randn(n, 4) + [5, 4, 3, 2];
            d_m2 = randn(n, 4) + [2, 6, 3, 2];
            d_m3 = randn(n, 4) + [1, 1, 1, 8];
            all_d = {d_m1, d_m2, d_m3};
            pairs = nchoosek(1:4, 2);
            eff = HERA.test.TestHelper.calculate_real_effects(all_d, 3);
            thr = struct('d_thresh', [0.2, 0.2, 0.2], 'rel_thresh', [0.05, 0.05, 0.05]);
            cfg = HERA.default();
            cfg.ranking_mode = 'M1_M2_M3';
            cfg.quiet_mode = true;
            cfg.alphas = [0.05, 0.05, 0.05];

            [ord_fast, rnk_fast] = HERA.calculate_ranking(all_d, eff, thr, cfg, {'A','B','C','D'}, pairs, testCase.lang);
            [ord_full, rnk_full, ~, ~, ~, ~] = HERA.calculate_ranking(all_d, eff, thr, cfg, {'A','B','C','D'}, pairs, testCase.lang);
            testCase.verifyEqual(ord_fast, ord_full, 'Fast path order must match detailed path');
            testCase.verifyEqual(rnk_fast, rnk_full, 'Fast path ranks must match detailed path');

            % 2. Column-permutation invariance under tied-win Stage-1 Condorcet cycle
            m1_a = randn(n, 1) + 12;
            m1_b = randn(n, 1) + 11;
            m1_c = randn(n, 1) + 10;
            eff1 = struct('d_vals_all', [0.2; -0.2; 0.2], 'rel_vals_all', [0.01; 0.01; 0.01]);
            thr1 = struct('d_thresh', 0.9, 'rel_thresh', 0.9);
            cfg1 = cfg; cfg1.ranking_mode = 'M1'; cfg1.alphas = 0.05;
            [~, r1] = HERA.calculate_ranking({[m1_a, m1_b, m1_c]}, eff1, thr1, cfg1, {'A','B','C'}, [1 2; 1 3; 2 3], testCase.lang);
            % Permute columns to [C, A, B] with matching antisymmetric d_vals
            eff2 = struct('d_vals_all', [0.2; -0.2; 0.2], 'rel_vals_all', [0.01; 0.01; 0.01]);
            [~, r2] = HERA.calculate_ranking({[m1_c, m1_a, m1_b]}, eff2, thr1, cfg1, {'C','A','B'}, [1 2; 1 3; 2 3], testCase.lang);
            testCase.verifyEqual([r2(2); r2(3); r2(1)], r1(:), 'Stage-1 Condorcet tie-break must be invariant to column order');
        end
        
    end
end
