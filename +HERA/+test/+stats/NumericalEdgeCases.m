classdef NumericalEdgeCases
    % NUMERICALEDGECASES - Statistical Tests for Numerical Stability & Boundary Cases
    %
    % Description:
    %   Verifies robustness of low-level statistical functions against NaN histories,
    %   minimal sample sizes (N=2), empty inputs, infinite stability curves, and
    %   skewed/NaN-contaminated BCa poles.
    %   Invoked by the master orchestrator +HERA/+test/StatsTests.m.
    %
    % Scope:
    %   - check_convergence: All-NaN Robust Mode guard & minimal warmup=0/window=1 boundary
    %   - jackknife: N=2 non-collapse, constant-ratio zero acceleration, direct NaN filtering
    %   - relative_difference: Empty input NaN return
    %   - find_elbow_point: Mixed/all-Inf stability curves & single-point multi-curve matrix
    %   - calculate_bca_ci: Skewed pole & NaN safety yielding finite, non-inverted CIs
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_check_convergence_nan_robust(testCase)
            % Case: Robust Convergence NaN & Boundary Guard
            % Description: Verifies that Robust Mode does not treat NaN histories as
            %              converged and guards minimum step indices.

            %% 1. All-NaN History in Robust Mode
            cfg = struct('min_steps_for_convergence_check', 1, ...
                         'convergence_tolerance', 0.05, ...
                         'smoothing_window', 3, ...
                         'convergence_streak_needed', 2);
            hist_nan = [NaN, NaN, NaN, NaN, NaN];
            [is_conv, st] = HERA.stats.check_convergence(hist_nan, cfg);
            testCase.verifyFalse(is_conv, 'Robust mode must not declare convergence on NaN history');
            testCase.verifyEqual(st.improvement, 1.0, 'AbsTol', 1e-12);

            %% 2. Minimal Warmup=0, Window=1 Boundary (Must Not Index 0)
            cfg_min = struct('min_steps_for_convergence_check', 0, ...
                             'convergence_tolerance', 0.05, ...
                             'smoothing_window', 1, ...
                             'convergence_streak_needed', 1);
            [is_conv_1, ~] = HERA.stats.check_convergence(0.5, cfg_min);
            testCase.verifyFalse(is_conv_1, 'Single-point history cannot converge');
        end

        function test_jackknife_n2(testCase)
            % Case: Jackknife Minimal N=2, Constant-Ratio & NaN Safety
            % Description: Verifies that jackknife handles N=2 without dimension collapse,
            %              yields exact a=0 for constant ratios, and filters NaN rows cleanly.

            %% 1. Cliff's Delta Jackknife with N=2
            [vals_d, a_d] = HERA.stats.jackknife([10; 20], [5; 25], 'delta');
            testCase.verifyEqual(numel(vals_d), 2, 'Jackknife N=2 should return 2 LOO estimates');
            testCase.verifyEqual(vals_d, [-1; 1], 'AbsTol', 1e-12);
            testCase.verifyEqual(a_d, 0, 'AbsTol', 1e-12);

            %% 2. Relative Difference Jackknife with N=2
            [vals_r, a_r] = HERA.stats.jackknife([10; 20], [5; 25], 'rel');
            testCase.verifyEqual(numel(vals_r), 2);
            testCase.verifyTrue(all(isfinite(vals_r)));
            testCase.verifyEqual(a_r, 0, 'AbsTol', 1e-12);

            %% 3. Constant-Ratio Data (No 1-ULP Floating-Point Cancellation)
            x_const = (1:30)';
            y_const = 2 * x_const;
            [~, a_const] = HERA.stats.jackknife(x_const, y_const, 'rel');
            testCase.verifyEqual(a_const, 0, 'AbsTol', 1e-12, 'Constant-ratio jackknife acceleration must be zero');

            %% 4. Direct NaN-Containing Calls Exclude NaN Rows
            x_clean = [1.0; 2.5; 3.1; 4.8; 6.0; 7.2];
            y_clean = [0.5; 1.2; 2.9; 3.0; 4.5; 5.1];
            [v_clean, a_clean] = HERA.stats.jackknife(x_clean, y_clean, 'rel');
            [v_nan, a_nan] = HERA.stats.jackknife([x_clean; NaN; 9.0], [y_clean; 1.0; NaN], 'rel');
            testCase.verifyEqual(numel(v_nan), numel(v_clean), 'NaN rows must not inflate jackknife sample count');
            testCase.verifyEqual(a_nan, a_clean, 'AbsTol', 1e-12, 'NaN rows must not bias jackknife acceleration');
        end

        function test_relative_difference_empty(testCase)
            % Case: Relative Difference Empty Input Guard
            % Description: Verifies relative_difference returns NaN on empty inputs
            %              (consistent with cliffs_delta).

            testCase.verifyTrue(isnan(HERA.stats.relative_difference([], [])));
        end

        function test_find_elbow_point_inf(testCase)
            % Case: Elbow Detection with Infinite & Single-Point Curves
            % Description: Verifies find_elbow_point handles Inf values without collapsing
            %              to index 1 and preserves curve count for single-point matrices.

            x = [100, 200, 300, 400, 500];

            %% 1. Partially Infinite Stability Curve
            y_mixed = [Inf, 0.5, 0.2, 0.19, 0.18];
            [sel_B, idx] = HERA.stats.find_elbow_point(x, y_mixed);
            testCase.verifyGreaterThan(idx, 1, 'Mixed Inf curve should not collapse to index 1');
            testCase.verifyGreaterThan(sel_B, x(1));

            %% 2. Completely Infinite Stability Curve -> Conservative Fallback to Max B
            y_all_inf = [Inf, Inf, Inf, Inf, Inf];
            [sel_B_all, idx_all] = HERA.stats.find_elbow_point(x, y_all_inf);
            testCase.verifyEqual(idx_all, numel(x), 'All-Inf curve should conservatively fall back to max B');
            testCase.verifyEqual(sel_B_all, x(end));

            %% 3. Single-Point Multi-Curve Matrix (B_start == B_end)
            [sel_B_one, idx_one] = HERA.stats.find_elbow_point(100, [0.1, 0.2, 0.3, 0.4]);
            testCase.verifyEqual(sel_B_one, 100);
            testCase.verifyEqual(idx_one, [1, 1, 1, 1]);
        end

        function test_bca_pole_and_nan_safety(testCase, tempDir, styles, lang)
            % Case: BCa Pole & NaN Safety
            % Description: Verifies that extreme skewed and NaN-containing data yield
            %              finite, non-inverted BCa confidence intervals.

            %% 1. Construct Highly Skewed Data with Missing Entries
            x = [0; 0; 0; 0; 0; 100; NaN; NaN];
            y = [1; 1; 1; 1; 1; 1; 1; NaN];
            all_data = {[x, y]};
            valid = ~isnan(x) & ~isnan(y);
            d_val = HERA.stats.cliffs_delta(x(valid), y(valid));
            r_val = HERA.stats.relative_difference(x(valid), y(valid));

            %% 2. Configure Minimal BCa Run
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

            %% 3. Execute & Verify Finite, Ordered Bounds
            [~, ci_d, ci_r] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                all_data, d_val, r_val, [1, 2], numel(x), ...
                cfg, {'M1'}, tempDir, tempDir, [], s, styles, lang, 'PoleNaN'));
            testCase.verifyTrue(all(isfinite(ci_d(:))), 'Delta BCa CI must be finite');
            testCase.verifyTrue(all(isfinite(ci_r(:))), 'RelDiff BCa CI must be finite');
            testCase.verifyLessThanOrEqual(ci_d(1, 1, 1), ci_d(1, 2, 1), 'Delta BCa CI must not be inverted');
            testCase.verifyLessThanOrEqual(ci_r(1, 1, 1), ci_r(1, 2, 1), 'RelDiff BCa CI must not be inverted');
        end

    end
end
