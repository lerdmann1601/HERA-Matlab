classdef HybridSwitching
    % HYBRIDSWITCHING - Statistical Tests for Hybrid Algorithm Switching & Fallbacks
    %
    % Description:
    %   Verifies that core statistical kernels and BCa pre-computation respect
    %   configuration thresholds (vec_limit, mat_limit, jack_parfor_thr) and
    %   fall back cleanly to internal defaults when configuration fields are omitted.
    %   Invoked by the master orchestrator +HERA/+test/StatsTests.m.
    %
    % Scope:
    %   - jackknife: Vectorized O(N^2) vs Loop O(N) equivalence
    %   - cliffs_delta: Matrix O(N^2) vs Rank O(N log N) equivalence
    %   - calculate_bca_ci: Serial vs parallel (parfor) pre-computation equivalence
    %   - Fallback defaults: Missing system configuration subfields
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_jackknife_limits(testCase)
            % Case: Jackknife Vectorized vs Loop Threshold Switching
            % Description: Verifies that jackknife accepts vec_limit and produces
            %              consistent LOO values and acceleration factors across modes.

            %% 1. Create Data (N=50)
            rng(123);
            x = randn(50, 1);
            y = randn(50, 1) + 0.5;

            %% 2. Execute Default (150), Forced Loop (10), and Forced Vectorized (1000)
            [val_def, a_def] = HERA.stats.jackknife(x, y, 'delta');
            [val_loop, a_loop] = HERA.stats.jackknife(x, y, 'delta', 10);
            [val_vec, a_vec] = HERA.stats.jackknife(x, y, 'delta', 1000);

            %% 3. Compare Results (Must be identical)
            testCase.verifyEqual(val_loop, val_def, 'AbsTol', 1e-10, 'Loop result differs from default');
            testCase.verifyEqual(val_vec, val_loop, 'AbsTol', 1e-10, 'Vectorized result differs from loop');

            % Double check acceleration factor 'a'
            testCase.verifyEqual(a_loop, a_def, 'AbsTol', 1e-10, 'Loop acceleration differs from default');
            testCase.verifyEqual(a_vec, a_loop, 'AbsTol', 1e-10, 'Acceleration factor differs');
        end

        function test_cliffs_delta_limits(testCase)
            % Case: Cliff's Delta Matrix vs Rank Threshold Switching
            % Description: Verifies that cliffs_delta accepts mat_limit and produces
            %              consistent results across matrix and rank-based implementations.

            %% 1. Create Data (nx=30, ny=30 -> prod=900)
            rng(456);
            x = randn(30, 1);
            y = randn(30, 1) + 0.2;

            %% 2. Execute Default (30000), Forced Rank (100), and Forced Matrix (50000)
            d_def = HERA.stats.cliffs_delta(x, y);
            d_rank = HERA.stats.cliffs_delta(x, y, 100);
            d_mat = HERA.stats.cliffs_delta(x, y, 50000);

            %% 3. Compare Results (Must be identical)
            testCase.verifyEqual(d_rank, d_def, 'AbsTol', 1e-10, 'Rank result differs from default');
            testCase.verifyEqual(d_mat, d_rank, 'AbsTol', 1e-10, 'Matrix result differs from rank');
        end

        function test_parfor_switch(testCase, tempDir, styles, lang)
            % Case: BCa CI Serial vs Parallel (parfor) Pre-Computation Equivalence
            % Description: Verifies that calculate_bca_ci produces identical results
            %              whether executing serially (N < limit) or in parallel (N > limit).

            %% 1. Setup Minimal Input (N=20 subjects, 2 methods / 1 pair)
            n = 20;
            rng(999);
            d1 = randn(n, 1);
            d2 = randn(n, 1) + 1;
            all_data = {[d1, d2]}; % 1 Metric, 2 Methods

            d_vals_all = 0.5;           % Dummy
            rel_vals_all = 0.1;         % Dummy
            pair_idx_all = [1, 2];      % Compare Col 1 vs Col 2
            metric_names = {'M1'};
            manual_B = 100; % Small fixed B for speed
            s = RandStream('mlfg6331_64', 'Seed', 12345);
            base_name = 'Test';

            %% 2. Config A: Force Parallel (Limit = 0 < N)
            cfg_par = HERA.default();
            cfg_par.timestamp = '20250101_000000';
            cfg_par.create_reports = false;
            cfg_par.create_csvs = false;
            cfg_par.quiet_mode = true;
            % Hardcode numeric memory because this test calls calculate_bca_ci directly,
            % bypassing 'setup_environment' where the string "auto" is resolved to a number.
            cfg_par.system.target_memory = 2000;
            cfg_par.system.jack_parfor_thr = 0; % Force parfor
            cfg_par.bootstrap_ci.n_trials = 2;  % Minimal
            cfg_par.bootstrap_ci.B_start = 100;
            cfg_par.bootstrap_ci.B_end = 100;

            [~, ci_d_par, ~, z0_d_par, a_d_par] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                all_data, d_vals_all, rel_vals_all, pair_idx_all, n, ...
                cfg_par, metric_names, tempDir, tempDir, manual_B, s, styles, lang, base_name));

            %% 3. Config B: Force Serial (Limit = 100 > N)
            cfg_ser = cfg_par;
            cfg_ser.system.jack_parfor_thr = 100; % Force serial
            s.reset(); % Reset RNG to ensure bootstrap sampling is identical

            [~, ci_d_ser, ~, z0_d_ser, a_d_ser] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                all_data, d_vals_all, rel_vals_all, pair_idx_all, n, ...
                cfg_ser, metric_names, tempDir, tempDir, manual_B, s, styles, lang, base_name));

            %% 4. Assert Equivalence (Phase-3 Manual B)
            testCase.verifyEqual(ci_d_par, ci_d_ser, 'AbsTol', 1e-10, 'Parallel CI differs from Serial CI');
            testCase.verifyEqual(z0_d_par, z0_d_ser, 'AbsTol', 1e-10, 'Parallel z0 differs from Serial z0');
            testCase.verifyEqual(a_d_par, a_d_ser, 'AbsTol', 1e-10, 'Parallel acceleration differs from Serial acceleration');

            %% 5. Phase-1 Auto-B precalc_a Equivalence (Parallel vs Serial)
            cfg_par_auto = cfg_par;
            cfg_par_auto.bootstrap_ci.B_start = 30;
            cfg_par_auto.bootstrap_ci.B_step = 30;
            cfg_par_auto.bootstrap_ci.B_end = 60;
            cfg_par_auto.bootstrap_ci.n_trials = 2;
            cfg_ser_auto = cfg_ser;
            cfg_ser_auto.num_workers = 1;
            cfg_ser_auto.bootstrap_ci = cfg_par_auto.bootstrap_ci;

            s.reset();
            [B_auto_par, ci_d_auto_par, ci_r_auto_par, z0_d_auto_par, a_d_auto_par, ~, a_r_auto_par] = ...
                HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                all_data, d_vals_all, rel_vals_all, pair_idx_all, n, ...
                cfg_par_auto, metric_names, tempDir, tempDir, [], s, styles, lang, base_name));

            s.reset();
            [B_auto_ser, ci_d_auto_ser, ci_r_auto_ser, z0_d_auto_ser, a_d_auto_ser, ~, a_r_auto_ser] = ...
                HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                all_data, d_vals_all, rel_vals_all, pair_idx_all, n, ...
                cfg_ser_auto, metric_names, tempDir, tempDir, [], s, styles, lang, base_name));

            testCase.verifyEqual(B_auto_par, B_auto_ser, 'Auto-B selection differs between parallel and serial precalc_a');
            testCase.verifyEqual(ci_d_auto_par, ci_d_auto_ser, 'AbsTol', 1e-10, 'Auto-B parallel Delta CI differs from serial');
            testCase.verifyEqual(ci_r_auto_par, ci_r_auto_ser, 'AbsTol', 1e-10, 'Auto-B parallel RelDiff CI differs from serial');
            testCase.verifyEqual(z0_d_auto_par, z0_d_auto_ser, 'AbsTol', 1e-10, 'Auto-B parallel z0 differs from serial');
            testCase.verifyEqual(a_d_auto_par, a_d_auto_ser, 'AbsTol', 1e-10, 'Auto-B parallel Delta acceleration differs from serial');
            testCase.verifyEqual(a_r_auto_par, a_r_auto_ser, 'AbsTol', 1e-10, 'Auto-B parallel RelDiff acceleration differs from serial');
        end

        function test_defaults_fallback(testCase, tempDir, styles, lang)
            % Case: Missing System Configuration Fallback Logic
            % Description: Verifies that stripped system config structs trigger internal
            %              defaults cleanly and produce finite BCa outputs identical to
            %              an explicit full-default configuration.

            n = 10;
            rng(123);
            all_data = {[randn(n, 1), randn(n, 1)]};
            d_vals_all = 0.5;
            rel_vals_all = 0.1;
            pair_idx_all = [1, 2];
            metric_names = {'TestMetric'};
            manual_B = 10; % Minimal B
            s = RandStream('mlfg6331_64', 'Seed', 123);
            base_name = 'FallbackTest';

            % Start with full default to retain ci_level etc., then strip 'system' to ONLY target_memory
            % (removes 'jack_parfor_thr', 'jack_vec_limit', etc.).
            cfg_fallback = HERA.default();
            cfg_fallback.timestamp = '20250101_000000';
            cfg_fallback.create_reports = false;
            cfg_fallback.create_csvs = false;
            cfg_fallback.quiet_mode = true;
            cfg_fallback.system = struct('target_memory', 1000);

            % Reference configuration with all explicit default system thresholds
            cfg_ref = HERA.default();
            cfg_ref.timestamp = '20250101_000000';
            cfg_ref.create_reports = false;
            cfg_ref.create_csvs = false;
            cfg_ref.quiet_mode = true;
            cfg_ref.system.target_memory = 1000;

            % Should NOT error; should use internal default (300) for parfor threshold (N=10 -> serial).
            [~, ci_d_fb, ci_r_fb, z0_d_fb, a_d_fb] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                all_data, d_vals_all, rel_vals_all, pair_idx_all, n, ...
                cfg_fallback, metric_names, tempDir, tempDir, manual_B, s, styles, lang, base_name));

            s.reset();
            [~, ci_d_ref, ci_r_ref, z0_d_ref, a_d_ref] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                all_data, d_vals_all, rel_vals_all, pair_idx_all, n, ...
                cfg_ref, metric_names, tempDir, tempDir, manual_B, s, styles, lang, base_name));

            testCase.verifyTrue(all(isfinite(ci_d_fb(:))), 'Fallback Delta BCa CI must be finite');
            testCase.verifyTrue(all(isfinite(ci_r_fb(:))), 'Fallback RelDiff BCa CI must be finite');
            testCase.verifyEqual(ci_d_fb, ci_d_ref, 'AbsTol', 1e-12, 'Fallback Delta BCa CI must match full defaults');
            testCase.verifyEqual(ci_r_fb, ci_r_ref, 'AbsTol', 1e-12, 'Fallback RelDiff BCa CI must match full defaults');
            testCase.verifyEqual(z0_d_fb, z0_d_ref, 'AbsTol', 1e-12, 'Fallback z0 must match full defaults');
            testCase.verifyEqual(a_d_fb, a_d_ref, 'AbsTol', 1e-12, 'Fallback acceleration must match full defaults');
        end

    end
end
