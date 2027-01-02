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
    %   - jackknife: N=2 non-collapse, N<2 fallback, constant-ratio zero acceleration, NaN & input guards
    %   - relative_difference: Empty input NaN return
    %   - find_elbow_point: Mixed/all-Inf stability curves & single-point multi-curve matrix
    %   - cliffs_delta & relative_difference: Vectorized [n x B] mode, broadcasting & guards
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

            %% 3. Edge Transitions in Simple & Robust Modes (0, Inf, Inf->Inf, Inf->Finite)
            % Sentinel improvements: 0 = exact zero-to-zero stability, -1.0 = regression/growth
            % from zero or non-converging Inf transition, +1.0 = Inf-to-finite drop or NaN guard.
            cfg_s = struct('min_steps_for_convergence_check', 2, 'convergence_tolerance', 0.05);
            [conv_00, st_00] = HERA.stats.check_convergence([0, 0], cfg_s);
            testCase.verifyTrue(conv_00);
            testCase.verifyEqual(st_00.improvement, 0, 'AbsTol', 1e-12);

            [conv_0p, st_0p] = HERA.stats.check_convergence([0, 0.2], cfg_s);
            testCase.verifyFalse(conv_0p);
            testCase.verifyEqual(st_0p.improvement, -1.0, 'AbsTol', 1e-12);

            [conv_if, st_if] = HERA.stats.check_convergence([Inf, 0.2], cfg_s);
            testCase.verifyFalse(conv_if);
            testCase.verifyEqual(st_if.improvement, 1.0, 'AbsTol', 1e-12);

            [conv_fi, st_fi] = HERA.stats.check_convergence([0.2, Inf], cfg_s);
            testCase.verifyFalse(conv_fi);
            testCase.verifyEqual(st_fi.improvement, -1.0, 'AbsTol', 1e-12);

            [conv_ii, st_ii] = HERA.stats.check_convergence([Inf, Inf], cfg_s);
            testCase.verifyFalse(conv_ii);
            testCase.verifyEqual(st_ii.improvement, -1.0, 'AbsTol', 1e-12);

            [conv_nan_s, st_nan_s] = HERA.stats.check_convergence([0.2, NaN], cfg_s);
            testCase.verifyFalse(conv_nan_s);
            testCase.verifyEqual(st_nan_s.improvement, 1.0, 'AbsTol', 1e-12);

            % Robust mode zero-to-zero and zero-to-nonzero transitions
            [conv_r00, st_r00] = HERA.stats.check_convergence([0, 0, 0, 0, 0], cfg);
            testCase.verifyTrue(conv_r00);
            testCase.verifyEqual(st_r00.improvement, 0, 'AbsTol', 1e-12);

            [conv_r0p, st_r0p] = HERA.stats.check_convergence([0, 0, 0, 0, 0.5], cfg);
            testCase.verifyFalse(conv_r0p);
            testCase.verifyEqual(st_r0p.improvement, -1.0, 'AbsTol', 1e-12);

            % Robust mode steady convergence with streak counting
            [conv_r_ok, st_r_ok] = HERA.stats.check_convergence([1.0, 1.0, 1.0, 1.0, 1.0], cfg);
            testCase.verifyTrue(conv_r_ok);
            testCase.verifyGreaterThanOrEqual(st_r_ok.streak, cfg.convergence_streak_needed);

            % Trailing NaN steps in Robust Mode must never declare false convergence from movmean omitnan
            [conv_r_trail_nan, st_r_trail_nan] = HERA.stats.check_convergence([0.10, 0.10, 0.10, 0.10, NaN, NaN], cfg);
            testCase.verifyFalse(conv_r_trail_nan, 'Trailing NaN steps must never trigger Robust convergence');
            testCase.verifyEqual(st_r_trail_nan.improvement, 1.0, 'AbsTol', 1e-12);

            % Non-positive smoothing_window / convergence_streak_needed must fall back cleanly to Simple Mode
            cfg_zero = cfg; cfg_zero.smoothing_window = 0; cfg_zero.convergence_streak_needed = 0;
            [conv_r_zero, ~] = HERA.stats.check_convergence([1.0, 1.0, 1.0], cfg_zero);
            testCase.verifyTrue(conv_r_zero, 'Non-positive Robust parameters must fall back safely to Simple Mode');
        end

        function test_jackknife_n2(testCase)
            % Case: Jackknife Minimal N=2 / N<2, Constant-Ratio, NaN & Input Guards
            % Description: Verifies that jackknife handles N=2 without dimension collapse,
            %              returns a safe zero fallback for N<2, yields exact a=0 for constant
            %              ratios, filters NaN rows cleanly, and rejects invalid inputs fail-fast.

            %% 1. Cliff's Delta Jackknife with N=2
            % Removing row 1 vs row 2 yields antisymmetric LOO values [-1; 1]; symmetric
            % residuals around the mean give zero skewness and exact acceleration a = 0.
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

            %% 5. Degenerate N < 2 Fallback, Logical Parity & Fail-Fast Guards
            [v_lt2, a_lt2] = HERA.stats.jackknife([10; NaN], [5; 8], 'delta');
            testCase.verifyEqual(v_lt2, 0, 'AbsTol', 1e-12, 'N<2 valid pairs must return safe zero fallback');
            testCase.verifyEqual(a_lt2, 0, 'AbsTol', 1e-12, 'N<2 valid pairs must return zero acceleration');

            % Logical metric_type parity with string selector (used on internal BCa hot path)
            [v_bool, a_bool] = HERA.stats.jackknife(x_clean, y_clean, false);
            testCase.verifyEqual(v_bool, v_clean, 'AbsTol', 1e-12, 'Logical metric_type must match string selector');
            testCase.verifyEqual(a_bool, a_clean, 'AbsTol', 1e-12, 'Logical metric_type acceleration must match string selector');

            % Fail-fast guards for mismatched lengths and invalid metric_type inputs
            testCase.verifyError(@() HERA.stats.jackknife([1; 2], [1; 2; 3], 'delta'), ...
                'HERA:Stats:LengthMismatch');
            testCase.verifyError(@() HERA.stats.jackknife(x_clean, y_clean, 'invalid'), ...
                'HERA:Stats:UnknownMetricType');
            testCase.verifyError(@() HERA.stats.jackknife(x_clean, y_clean, 150), ...
                'HERA:Stats:UnknownMetricType');
            testCase.verifyError(@() HERA.stats.jackknife(x_clean, y_clean, [true, false]), ...
                'HERA:Stats:UnknownMetricType');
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

            %% 4. Cell-Array Input, Transposed Matrix, Flat Curve & Empty Guard
            c1 = [1.0; 0.3; 0.15; 0.12; 0.10];
            c2 = [0.5; 0.5; 0.5; 0.5; 0.5]; % Flat curve -> index 1
            [sel_B_cell, idx_cell] = HERA.stats.find_elbow_point(x, {c1, c2});
            testCase.verifyEqual(idx_cell(2), 1, 'Flat curve elbow must default to index 1');
            testCase.verifyGreaterThan(idx_cell(1), 1);
            testCase.verifyEqual(sel_B_cell, x(max(idx_cell)));

            testCase.verifyError(@() HERA.stats.find_elbow_point(x, {c1, [1; 2]}), ...
                'HERA:Elbow:DimensionMismatch');

            % Cell array of row vectors must match column-vector cells (not concatenate horizontally)
            [~, idx_cell_row] = HERA.stats.find_elbow_point(x, {c1', c2'});
            testCase.verifyEqual(idx_cell_row, idx_cell);
            testCase.verifyError(@() HERA.stats.find_elbow_point(x, [c1; 0.05]), ...
                'HERA:Elbow:DimensionMismatch');

            % Transposed [M x N] orientation must match [N x M]
            [~, idx_t] = HERA.stats.find_elbow_point(x, [c1, c2]');
            testCase.verifyEqual(idx_t, idx_cell);

            % Empty input guard
            [sel_B_emp, idx_emp] = HERA.stats.find_elbow_point([], []);
            testCase.verifyTrue(isnan(sel_B_emp));
            testCase.verifyEmpty(idx_emp);
        end

        function test_cliffs_delta_and_reldiff_vectorized_and_edge_cases(testCase)
            % Case: Vectorized Matrix Mode, Broadcasting & Edge Guards for Cliff's Delta and RelDiff
            % Description: Verifies exact equivalence between vectorized [n x B] matrix mode,
            %              1-vs-B broadcasting, large-sample fallback, and scalar calls, plus
            %              empty/NaN/zero-sum/dimension-mismatch guards.

            rng(321);
            n = 15;
            B = 6;
            X = randn(n, B) + (1:B) * 0.3;
            Y = randn(n, B);

            %% 1. Cliff's Delta Vectorized Equivalence, Broadcasting & Guards
            d_ref = arrayfun(@(b) HERA.stats.cliffs_delta(X(:, b), Y(:, b)), 1:B);
            d_vec = HERA.stats.cliffs_delta(X, Y);
            testCase.verifyEqual(d_vec, d_ref, 'AbsTol', 1e-12, ...
                'Vectorized cliffs_delta must match column-by-column scalar computation');

            % Large-sample vectorized fallback (mat_limit < n*n)
            d_vec_rank = HERA.stats.cliffs_delta(X, Y, 10);
            testCase.verifyEqual(d_vec_rank, d_ref, 'AbsTol', 1e-12, ...
                'Large-sample vectorized cliffs_delta fallback must match matrix mode');

            % 1-vs-B and B-vs-1 broadcasting
            x1 = X(:, 1);
            y1 = Y(:, 1);
            d_1vB_ref = arrayfun(@(b) HERA.stats.cliffs_delta(x1, Y(:, b)), 1:B);
            d_Bv1_ref = arrayfun(@(b) HERA.stats.cliffs_delta(X(:, b), y1), 1:B);
            testCase.verifyEqual(HERA.stats.cliffs_delta(x1, Y), d_1vB_ref, 'AbsTol', 1e-12);
            testCase.verifyEqual(HERA.stats.cliffs_delta(X, y1), d_Bv1_ref, 'AbsTol', 1e-12);

            % Empty & dimension-mismatch guards
            testCase.verifyTrue(isnan(HERA.stats.cliffs_delta([], [])));
            d_emp = HERA.stats.cliffs_delta(zeros(0, 3), zeros(0, 3));
            testCase.verifyEqual(size(d_emp), [1, 3]);
            testCase.verifyTrue(all(isnan(d_emp)));
            testCase.verifyError(@() HERA.stats.cliffs_delta(X(:, 1:2), Y(:, 1:3)), ...
                'HERA:Stats:DimensionMismatch');

            %% 2. Relative Difference Zero-Sum Guard, Vectorization & NaN Propagation
            r_ref = arrayfun(@(b) HERA.stats.relative_difference(X(:, b) + 10, Y(:, b) + 10), 1:B);
            r_vec = HERA.stats.relative_difference(X + 10, Y + 10);
            testCase.verifyEqual(r_vec, r_ref, 'AbsTol', 1e-12, ...
                'Vectorized relative_difference must match column-wise scalar computation');

            % Zero-centered opposite means (mean(x) + mean(y) == 0) must safely return 0
            testCase.verifyEqual(HERA.stats.relative_difference([-2; -1; 0], [0; 1; 2]), 0, 'AbsTol', 1e-12);
            % Row-vector parity, 1-vs-B broadcast, [0 x B] shape, [+Inf, -Inf], and [1 x B] vs [n x B]
            testCase.verifyEqual(HERA.stats.relative_difference([10, 12], [8, 10]), ...
                HERA.stats.relative_difference([10; 12], [8; 10]), 'AbsTol', 1e-12);
            r_1vB_ref = arrayfun(@(b) HERA.stats.relative_difference(x1 + 10, Y(:, b) + 10), 1:B);
            testCase.verifyEqual(HERA.stats.relative_difference(x1 + 10, Y + 10), r_1vB_ref, 'AbsTol', 1e-12);
            r_emp = HERA.stats.relative_difference(zeros(0, 3), zeros(0, 3));
            testCase.verifyEqual(size(r_emp), [1, 3]);
            testCase.verifyTrue(all(isnan(r_emp)));
            testCase.verifyTrue(isnan(HERA.stats.relative_difference(Inf, -Inf)));
            d_1row_ref = arrayfun(@(b) HERA.stats.cliffs_delta(1, Y(:, b)), 1:B);
            testCase.verifyEqual(HERA.stats.cliffs_delta(ones(1, B), Y), d_1row_ref, 'AbsTol', 1e-12);
            testCase.verifyTrue(isnan(HERA.stats.relative_difference([1; NaN], [1; 2])));
        end

        function test_bca_pole_and_nan_safety(testCase, tempDir, styles, lang)
            % Case: BCa Pole, Small-Sample (n=2 / n<2) & NaN Safety
            % Description: Verifies that extreme skewed data, n_valid=2 jackknife fallback,
            %              and n_valid<2 skip guards yield expected finite/NaN BCa intervals.

            %% 1. Construct Skewed + NaN Cohort Covering n_valid = 6, 1, and 2
            x = [0; 0; 0; 0; 0; 100; NaN; NaN];       % valid: rows 1..6
            y = [1; 1; 1; 1; 1;   1;   1; NaN];       % valid: rows 1..7
            z = [2; NaN; NaN; NaN; NaN; NaN; 5; 9];   % valid: rows 1, 7, 8
            mat = [x, y, z];
            all_data = {mat};
            pair_idx = [1, 2; 1, 3; 2, 3];            % n_valid: 6, 1 (<2), 2 (exact fallback)
            d_vals = NaN(3, 1);
            r_vals = NaN(3, 1);
            for k = 1:size(pair_idx, 1)
                dx = mat(:, pair_idx(k, 1));
                dy = mat(:, pair_idx(k, 2));
                valid = ~isnan(dx) & ~isnan(dy);
                if sum(valid) >= 2
                    d_vals(k) = HERA.stats.cliffs_delta(dx(valid), dy(valid));
                    r_vals(k) = HERA.stats.relative_difference(dx(valid), dy(valid));
                end
            end

            %% 2. Configure Minimal Auto-B BCa Run
            cfg = HERA.default();
            cfg.timestamp = '20250101_000000';
            cfg.create_reports = false;
            cfg.create_csvs = false;
            cfg.quiet_mode = true;
            cfg.num_workers = 1;
            cfg.system.target_memory = 500;
            cfg.bootstrap_ci.B_start = 50;
            cfg.bootstrap_ci.B_step = 50;
            cfg.bootstrap_ci.B_end = 100;
            cfg.bootstrap_ci.n_trials = 3;
            s = RandStream('mlfg6331_64', 'Seed', 7);

            %% 3. Execute & Verify Finite, Ordered Bounds and n<2 NaN Guards
            [~, ci_d, ci_r] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                all_data, d_vals, r_vals, pair_idx, numel(x), ...
                cfg, {'M1'}, tempDir, tempDir, [], s, styles, lang, 'PoleNaN'));

            % Pair 1 (n_valid = 6, skewed + NaN)
            testCase.verifyTrue(all(isfinite(ci_d(1, :, 1))), 'Pair 1 Delta BCa CI must be finite');
            testCase.verifyTrue(all(isfinite(ci_r(1, :, 1))), 'Pair 1 RelDiff BCa CI must be finite');
            testCase.verifyLessThanOrEqual(ci_d(1, 1, 1), ci_d(1, 2, 1), 'Pair 1 Delta BCa CI must not be inverted');
            testCase.verifyLessThanOrEqual(ci_r(1, 1, 1), ci_r(1, 2, 1), 'Pair 1 RelDiff BCa CI must not be inverted');

            % Pair 2 (n_valid = 1 < 2 skip guard)
            testCase.verifyTrue(all(isnan(ci_d(2, :, 1))), 'Pair 2 (n_valid<2) Delta BCa CI must be NaN');
            testCase.verifyTrue(all(isnan(ci_r(2, :, 1))), 'Pair 2 (n_valid<2) RelDiff BCa CI must be NaN');

            % Pair 3 (n_valid = 2 exact fallback)
            testCase.verifyTrue(all(isfinite(ci_d(3, :, 1))), 'Pair 3 (n_valid=2) Delta BCa CI must be finite');
            testCase.verifyTrue(all(isfinite(ci_r(3, :, 1))), 'Pair 3 (n_valid=2) RelDiff BCa CI must be finite');
            testCase.verifyLessThanOrEqual(ci_d(3, 1, 1), ci_d(3, 2, 1), 'Pair 3 Delta BCa CI must not be inverted');
            testCase.verifyLessThanOrEqual(ci_r(3, 1, 1), ci_r(3, 2, 1), 'Pair 3 RelDiff BCa CI must not be inverted');

            % Single-observation column (std=0 in MATLAB) must not inject spurious SEM=0 into min_rel_thresh
            sem_mat = [10, 5; NaN, 15; NaN, 25];
            cfg_sem = HERA.default();
            cfg_sem.metric_names = {'M1'};
            cfg_sem.create_reports = false;
            cfg_sem.quiet_mode = true;
            cfg_sem.num_workers = 1;
            [~, ~, ~, min_rel_sem] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_thresholds( ...
                {sem_mat}, size(sem_mat, 1), cfg_sem, string(tempDir), 10, s, styles, lang));
            expected_sem = tinv(0.975, 2) * (std([5; 15; 25]) / sqrt(3)) / abs(mean(sem_mat(:), 'omitnan'));
            testCase.verifyEqual(min_rel_sem(1), expected_sem, 'AbsTol', 1e-12, ...
                'Single-observation column must be excluded from median SEM floor');

            % power_analysis must reject zero, fractional, and empty simulations fail-fast
            for bad_psim = {0, 10.5, []}
                testCase.verifyError(@() HERA.power_analysis( ...
                    all_data, cfg, struct('d_thresh', 0.2, 'rel_thresh', 0.05), numel(x), bad_psim{1}, pair_idx, s, lang), ...
                    'HERA:PowerAnalysis:InvalidSimulations');
            end

            % Constant-ratio pair (y = 1.3 * x) must yield exact z0_r == 0 and finite 0 stability (no 1-ULP blow-up)
            x_cr = (1:12)';
            y_cr = 1.3 * x_cr;
            mat_cr = [x_cr, y_cr];
            d_cr = HERA.stats.cliffs_delta(x_cr, y_cr);
            r_cr = HERA.stats.relative_difference(x_cr, y_cr);
            [~, ~, ci_r_cr, ~, ~, z0_r_cr, ~, stab_cr] = HERA.test.TestHelper.runQuiet(@() HERA.calculate_bca_ci( ...
                {mat_cr}, d_cr, r_cr, [1, 2], numel(x_cr), ...
                cfg, {'M1'}, tempDir, tempDir, [], s, styles, lang, 'ConstRatio'));
            testCase.verifyEqual(z0_r_cr(1, 1), 0, 'AbsTol', 1e-12, 'Constant-ratio BCa z0 must not drift from 1-ULP jitter');
            testCase.verifyEqual(ci_r_cr(1, :, 1), [r_cr, r_cr], 'AbsTol', 1e-12);
            testCase.verifyEqual(squeeze(stab_cr.detailed_stability(2, 1, :))', [0, 0], 'AbsTol', 1e-12);

            % Fail-fast domain guards for ci_level, manual_B, bootstrap grid, and n_trials across bootstrap stages
            cfg_bad_ci = cfg; cfg_bad_ci.ci_level = 95;
            testCase.verifyError(@() HERA.calculate_bca_ci( ...
                all_data, d_vals, r_vals, pair_idx, numel(x), cfg_bad_ci, {'M1'}, tempDir, tempDir, 20, s, styles, lang, ''), ...
                'HERA:BCa:InvalidCILevel');
            testCase.verifyError(@() HERA.calculate_bca_ci( ...
                all_data, d_vals, r_vals, pair_idx, numel(x), cfg, {'M1'}, tempDir, tempDir, NaN, s, styles, lang, ''), ...
                'HERA:BCa:InvalidManualB');
            cfg_bad_grid = cfg; cfg_bad_grid.bootstrap_ci.B_start = 0;
            testCase.verifyError(@() HERA.calculate_bca_ci( ...
                all_data, d_vals, r_vals, pair_idx, numel(x), cfg_bad_grid, {'M1'}, tempDir, tempDir, [], s, styles, lang, ''), ...
                'HERA:BCa:InvalidBootstrapGrid');
            cfg_bad_tr = cfg; cfg_bad_tr.bootstrap_ci.n_trials = 0;
            testCase.verifyError(@() HERA.calculate_bca_ci( ...
                all_data, d_vals, r_vals, pair_idx, numel(x), cfg_bad_tr, {'M1'}, tempDir, tempDir, [], s, styles, lang, ''), ...
                'HERA:BCa:InvalidBootstrapTrials');

            cfg_sem_bad = cfg_sem; cfg_sem_bad.ci_level = 1;
            testCase.verifyError(@() HERA.calculate_thresholds( ...
                {sem_mat}, size(sem_mat, 1), cfg_sem_bad, string(tempDir), 10, s, styles, lang), ...
                'HERA:Thresholds:InvalidCILevel');
            testCase.verifyError(@() HERA.calculate_thresholds( ...
                {sem_mat}, size(sem_mat, 1), cfg_sem, string(tempDir), NaN, s, styles, lang), ...
                'HERA:Thresholds:InvalidManualB');
            cfg_sem_grid = cfg_sem; cfg_sem_grid.bootstrap_thresholds.B_step = -10;
            testCase.verifyError(@() HERA.calculate_thresholds( ...
                {sem_mat}, size(sem_mat, 1), cfg_sem_grid, string(tempDir), [], s, styles, lang), ...
                'HERA:Thresholds:InvalidBootstrapGrid');

            cfg_rk_bad = cfg; cfg_rk_bad.ci_level = 0; cfg_rk_bad.ranking_mode = 'M1'; cfg_rk_bad.alphas = 0.05;
            thr_rk = struct('d_thresh', 0.2, 'rel_thresh', 0.05);
            testCase.verifyError(@() HERA.bootstrap_ranking( ...
                {mat_cr}, thr_rk, cfg_rk_bad, {'A', 'B'}, [1; 2], [1, 2], numel(x_cr), tempDir, tempDir, 10, s, styles, lang, ''), ...
                'HERA:BootstrapRanking:InvalidCILevel');
            cfg_rk_ok = cfg_rk_bad; cfg_rk_ok.ci_level = 0.95;
            testCase.verifyError(@() HERA.bootstrap_ranking( ...
                {mat_cr}, thr_rk, cfg_rk_ok, {'A', 'B'}, [1; 2], [1, 2], numel(x_cr), tempDir, tempDir, NaN, s, styles, lang, ''), ...
                'HERA:BootstrapRanking:InvalidManualB');
            cfg_rk_tr = cfg_rk_ok; cfg_rk_tr.bootstrap_ranks.n_trials = 0;
            testCase.verifyError(@() HERA.bootstrap_ranking( ...
                {mat_cr}, thr_rk, cfg_rk_tr, {'A', 'B'}, [1; 2], [1, 2], numel(x_cr), tempDir, tempDir, [], s, styles, lang, ''), ...
                'HERA:BootstrapRanking:InvalidBootstrapTrials');
        end

    end
end
