classdef AggregateMetrics
    % AGGREGATEMETRICS - Unit Tests for HERA.stats.aggregate_metrics Mathematical Kernel
    %
    % Description:
    %   Verifies mathematical axioms, invariance guarantees, edge-case stability,
    %   NaN policies, Spearman collinearity diagnostics, and fail-fast guards for
    %   HERA's weight-free multi-metric aggregation kernel.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - 8 mathematical axioms (metric/column/row permutation, monotone/scale, polarity,
    %     soft-veto protection, 1.000x RelDiff symmetry, large-M log-space bounds)
    %   - Minimal dimensions, ConstantTol, CollinearityThreshold, strict & omitnan policies
    %   - All 11 fail-fast error guards
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_aggregate_metrics_axioms(testCase)
            % Case: Core Mathematical Axioms of HERA.stats.aggregate_metrics
            % Description: Verifies (1) metric-order, (2) candidate-column, and (3) subject-row
            %              permutation invariance, (4) monotone/scale invariance, (5) polarity
            %              symmetry, (6) soft-veto protection, (7) exact 1.000x top-vs-bottom
            %              RelDiff symmetry (N=3, 10), and (8) log-space stability at M=25.

            rng(42);
            n = 30;
            N = 4;
            M = 5;
            all_data = cell(1, M);
            for m = 1:M
                all_data{m} = randn(n, N) * (10^(m - 3)) + (m * 5) + [0.0, 0.8, 1.6, 2.4];
            end

            [C_ref, diag_ref] = HERA.stats.aggregate_metrics(all_data, 'Quiet', true);
            testCase.verifyEqual(size(C_ref), [n, N]);
            testCase.verifyTrue(all(C_ref(:) > exp(-0.5) & C_ref(:) < exp(0.5)), ...
                'Composite values must stay strictly inside (exp(-0.5), exp(0.5))');
            testCase.verifyEqual(diag_ref.num_metrics, M);

            %% 1. Metric Permutation Invariance
            perm_m = [4, 1, 5, 2, 3];
            C_perm_m = HERA.stats.aggregate_metrics(all_data(perm_m), 'Quiet', true);
            testCase.verifyEqual(C_perm_m, C_ref, 'AbsTol', 1e-12, ...
                'Composite score must be strictly invariant to input metric ordering');

            %% 2. Candidate Column Permutation Invariance
            perm_c = [3, 1, 4, 2];
            data_perm_c = cellfun(@(A) A(:, perm_c), all_data, 'UniformOutput', false);
            C_perm_c = HERA.stats.aggregate_metrics(data_perm_c, 'Quiet', true);
            testCase.verifyEqual(C_perm_c, C_ref(:, perm_c), 'AbsTol', 1e-12, ...
                'Composite score must be strictly equivariant to candidate column permutation');

            %% 3. Subject Row Permutation Invariance
            perm_r = randperm(n);
            data_perm_r = cellfun(@(A) A(perm_r, :), all_data, 'UniformOutput', false);
            C_perm_r = HERA.stats.aggregate_metrics(data_perm_r, 'Quiet', true);
            testCase.verifyEqual(C_perm_r, C_ref(perm_r, :), 'AbsTol', 1e-12, ...
                'Composite score must be strictly equivariant to subject row permutation');

            %% 4. Strictly Monotone Transformation & Scale Invariance
            data_mono = { ...
                all_data{1} * 1e6 - 9e5, ...
                asinh(all_data{2} * 3.0), ...
                exp(all_data{3} / 100.0), ...
                (all_data{4} - min(all_data{4}, [], 'all') + 1).^3, ...
                all_data{5} * 1e-4 - 50.0};
            C_mono = HERA.stats.aggregate_metrics(data_mono, 'Quiet', true);
            testCase.verifyEqual(C_mono, C_ref, 'AbsTol', 1e-12, ...
                'Strictly increasing per-metric transformations must leave composite scores identical');

            %% 5. Polarity Symmetry (Numeric and String Tokens)
            data_inv = all_data;
            data_inv{2} = -all_data{2};
            data_inv{4} = -all_data{4};
            [C_pol_num, diag_pol] = HERA.stats.aggregate_metrics(data_inv, 'Direction', [1, -1, 1, -1, 1], 'Quiet', true);
            C_pol_str = HERA.stats.aggregate_metrics(data_inv, 'Direction', {'higher', 'lower', 'higher', 'lower', 'higher'}, 'Quiet', true);
            testCase.verifyEqual(C_pol_num, C_ref, 'AbsTol', 1e-12, ...
                'Direction = -1 on -X must exactly match Direction = +1 on X');
            testCase.verifyEqual(C_pol_str, C_ref, 'AbsTol', 1e-12, ...
                'String direction labels must match numeric polarity flags');
            testCase.verifyEqual(diag_pol.direction, [1, -1, 1, -1, 1]);

            %% 6. Soft-Veto Axiom (N = 3, M = 4)
            % Balanced candidate A outperforms single-metric collapse B even though B dominates 3/4 metrics.
            rng(123);
            n_v = 50;
            X_v = cell(1, 4);
            for m = 1:3
                X_v{m} = [randn(n_v, 1) * 0.5 + 0.8, randn(n_v, 1) * 0.5 + 2.0, randn(n_v, 1) * 0.5 - 0.8];
            end
            X_v{4} = [randn(n_v, 1) * 0.5 + 0.8, randn(n_v, 1) * 0.5 - 2.5, randn(n_v, 1) * 0.5 - 0.2];
            C_veto = HERA.stats.aggregate_metrics(X_v, 'Quiet', true);
            means_veto = mean(C_veto, 1);
            testCase.verifyGreaterThan(means_veto(1), means_veto(2), ...
                'Soft-veto geometric aggregation must prefer balanced candidate A over single-metric-collapse candidate B');
            testCase.verifyGreaterThan(means_veto(2), means_veto(3), ...
                'Trade-off candidate B must still outrank uniformly weak candidate C');

            %% 7. Exact Top-vs-Bottom RelDiff Symmetry for N = 3 and N = 10
            for N_sym = [3, 10]
                n_s = 60;
                base_col = linspace(0.01, 0.99, n_s)';
                mat_sym = zeros(n_s, N_sym);
                for c = 1:N_sym
                    mat_sym(:, c) = (N_sym - c) * 10 + base_col; % Strictly separated rank bands: col 1 highest, col N lowest
                end
                C_sym = HERA.stats.aggregate_metrics({mat_sym, mat_sym, mat_sym, mat_sym}, 'Quiet', true);
                rd_top = HERA.stats.relative_difference(C_sym(:, 1), C_sym(:, 2));
                rd_bot = HERA.stats.relative_difference(C_sym(:, N_sym - 1), C_sym(:, N_sym));
                testCase.verifyEqual(rd_bot / rd_top, 1.0, 'AbsTol', 1e-6, ...
                    sprintf('Top-vs-bottom RelDiff must be 1.000x symmetric at N = %d', N_sym));
            end

            %% 8. Large-M Log-Space Stability (M = 25 -> No Underflow, Finite Strictly Bounded)
            rng(7);
            data_25 = arrayfun(@(~) randn(20, 3) + [0, 1, 2], 1:25, 'UniformOutput', false);
            C_25 = HERA.stats.aggregate_metrics(data_25, 'Quiet', true);
            testCase.verifyTrue(all(isfinite(C_25), 'all'));
            testCase.verifyTrue(all(C_25(:) > exp(-0.5) & C_25(:) < exp(0.5)));
        end

        function test_aggregate_metrics_edge_cases_and_nan_policies(testCase)
            % Case: Edge-Case Stability, Diagnostics & NaN Policies
            % Description: Verifies minimal dimensions (n=2, N=2, M=2), Likert ties,
            %              ConstantTol, CollinearityThreshold + verbose advisory warnings,
            %              strict common-support invariance, and omitnan threshold guards.

            %% 1. Minimal Dimensions (n = 2, N = 2, M = 2) and Discrete Ties (Likert)
            m1_min = [1, 3; 2, 4];
            m2_min = [5, 5; 1, 9];
            [C_min, d_min] = HERA.stats.aggregate_metrics({m1_min, m2_min}, 'Quiet', true);
            testCase.verifyEqual(size(C_min), [2, 2]);
            testCase.verifyTrue(all(isfinite(C_min), 'all'));
            testCase.verifyEqual(d_min.min_pairwise_valid_count, 2);

            %% 2. Constant / Near-Constant Metric under Customizable ConstantTol -> Neutral u = 0.5
            n = 20;
            m_sig = repmat([10, 20, 30], n, 1) + linspace(0, 1, n)';
            m_const = 5.0 + 1e-14 * reshape(1:(n * 3), n, 3); % Within default 1e-12 tolerance
            [C_const, d_const] = HERA.stats.aggregate_metrics({m_sig, m_const}, ...
                'ConstantTol', 1e-12, 'MetricNames', ["Signal", "Flat"], 'Quiet', true);
            testCase.verifyEqual(d_const.constant_metrics, [false, true], ...
                'Near-constant metric within ConstantTol must be flagged constant');
            testCase.verifyTrue(all(isfinite(C_const), 'all'));
            % With strict ConstantTol = 0, tiny noise is treated as non-constant
            [~, d_strict_tol] = HERA.stats.aggregate_metrics({m_sig, m_const}, 'ConstantTol', 0, 'Quiet', true);
            testCase.verifyEqual(d_strict_tol.constant_metrics, [false, false]);

            %% 3. Customizable CollinearityThreshold & Spearman Correlation Matrix
            rng(11);
            base_m = randn(40, 3) + [0, 2, 4];
            dup_m  = base_m + 0.05 * randn(40, 3); % rho ~ 0.99
            orth_m = randn(40, 3);
            [~, d_coll_hi] = HERA.stats.aggregate_metrics({base_m, dup_m, orth_m}, ...
                'CollinearityThreshold', 0.85, 'Quiet', true);
            testCase.verifyEqual(size(d_coll_hi.high_collinearity_pairs, 1), 1);
            testCase.verifyEqual(d_coll_hi.high_collinearity_pairs(1, 1:2), [1, 2]);
            testCase.verifyGreaterThan(d_coll_hi.high_collinearity_pairs(1, 3), 0.95);
            % Raising threshold to 1.0 suppresses the high-collinearity pair
            [~, d_coll_one] = HERA.stats.aggregate_metrics({base_m, dup_m, orth_m}, ...
                'CollinearityThreshold', 1.0, 'Quiet', true);
            testCase.verifyEmpty(d_coll_one.high_collinearity_pairs);

            % Verify non-quiet advisory warnings emit their exact localized warning IDs
            testCase.verifyWarning(@() HERA.stats.aggregate_metrics({m_sig, m_const}, ...
                'ConstantTol', 1e-12, 'Quiet', false), ...
                'HERA:Stats:AggregateMetrics:ConstantMetric', ...
                'Non-quiet mode must warn on constant/near-constant metrics');
            testCase.verifyWarning(@() HERA.stats.aggregate_metrics({base_m, dup_m, orth_m}, ...
                'CollinearityThreshold', 0.85, 'Quiet', false), ...
                'HERA:Stats:AggregateMetrics:HighCollinearity', ...
                'Non-quiet mode must warn on high-collinearity metric pairs');

            %% 4. NaNPolicy = 'strict' (Common-Complete Support Invariance)
            a1 = reshape(1:30, 10, 3);
            a2 = reshape(31:60, 10, 3);
            a2(1, 1) = NaN; % Cell (1,1) drops under strict
            [C_s1, d_s1] = HERA.stats.aggregate_metrics({a1, a2}, 'NaNPolicy', 'strict', 'Quiet', true);
            a1_mod = a1;
            a1_mod(1, 1) = 999999; % Mutating dropped cell in Metric 1 must NOT shift ECDF of remaining cells!
            C_s2 = HERA.stats.aggregate_metrics({a1_mod, a2}, 'NaNPolicy', 'strict', 'Quiet', true);
            testCase.verifyTrue(isnan(C_s1(1, 1)));
            testCase.verifyEqual(C_s1, C_s2, 'AbsTol', 1e-12, ...
                'Strict NaNPolicy must rank all metrics on the exact same common-complete cell support');
            testCase.verifyEqual(d_s1.partial_cell_count, 0);

            %% 5. NaNPolicy = 'omitnan' with Customizable Thresholds
            b1 = reshape(1:30, 10, 3);
            b2 = reshape(11:40, 10, 3);
            b3 = reshape(21:50, 10, 3);
            b2(1, 1) = NaN; % 2 of 3 valid -> kept with MinValidMetrics = 2, dropped with MinValidMetrics = 3
            b3(2, 1) = NaN;
            b2(2, 1) = NaN; % Only 1 of 3 valid -> dropped with MinValidMetrics = 2
            [C_om2, d_om2] = HERA.stats.aggregate_metrics({b1, b2, b3}, ...
                'NaNPolicy', 'omitnan', 'MinValidMetrics', 2, 'MinDataCompleteness', 0.95, ...
                'MinPairwiseSubjects', 10, 'Quiet', true);
            testCase.verifyFalse(isnan(C_om2(1, 1)), 'Cell with 2/3 valid metrics must be kept when MinValidMetrics = 2');
            testCase.verifyTrue(isnan(C_om2(2, 1)), 'Cell with 1/3 valid metrics must be NaN when MinValidMetrics = 2');
            testCase.verifyEqual(d_om2.partial_cell_count, 1);
            testCase.verifyTrue(d_om2.has_low_sample_pairs);
            testCase.verifyTrue(d_om2.has_low_completeness);
            testCase.verifyEqual(d_om2.all_nan_metrics, [false, false, false]);

            %% 6. Strict Policy with Explicit MinValidMetrics < M Warns & Reports Effective M
            [~, d_strict_ign] = testCase.verifyWarning( ...
                @() HERA.stats.aggregate_metrics({b1, b2, b3}, 'NaNPolicy', 'strict', 'MinValidMetrics', 2, 'Quiet', false), ...
                'HERA:Stats:AggregateMetrics:StrictIgnoresMinValid', ...
                'Strict mode must warn when MinValidMetrics < M is supplied');
            testCase.verifyEqual(d_strict_ign.min_valid_metrics, 3, ...
                'Effective diagnostics.min_valid_metrics under strict must equal M');

            %% 7. All-NaN Metric under omitnan Uses all_nan_metrics (Not constant_metrics)
            b_all_nan = NaN(10, 3);
            [~, d_all_nan] = testCase.verifyWarning( ...
                @() HERA.stats.aggregate_metrics({b1, b2, b_all_nan}, ...
                    'NaNPolicy', 'omitnan', 'MinValidMetrics', 2, 'MetricNames', ["M1", "M2", "AllNaN"], 'Quiet', false), ...
                'HERA:Stats:AggregateMetrics:AllNaNMetric', ...
                'All-NaN metric under omitnan must emit AllNaNMetric warning');
            testCase.verifyEqual(d_all_nan.all_nan_metrics, [false, false, true]);
            testCase.verifyEqual(d_all_nan.constant_metrics, [false, false, false], ...
                'All-NaN metric must not be mislabeled as constant/u=0.5');
            testCase.verifyTrue(all(isnan(d_all_nan.spearman_corr(3, 1:2))));
        end

        function test_aggregate_metrics_fail_fast_guards(testCase)
            % Case: Fail-Fast Input Validation Guards for HERA.stats.aggregate_metrics
            % Description: Verifies all 11 fail-fast error identifiers covering metric count,
            %              Inf data, dimensions, directions, NaN policy, thresholds, and empty pairs.

            m1_min = [1, 3; 2, 4];
            m2_min = [5, 5; 1, 9];

            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min}), ...
                'HERA:Stats:AggregateMetrics:MinMetrics');
            m_inf = m1_min; m_inf(1, 1) = Inf;
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m_inf, m2_min}), ...
                'HERA:Stats:AggregateMetrics:InvalidData');
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min, randn(3, 2)}), ...
                'HERA:Stats:AggregateMetrics:InconsistentDimensions');
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min, m2_min}, 'Direction', [1, 0]), ...
                'HERA:Stats:AggregateMetrics:InvalidDirection');
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min, m2_min}, 'NaNPolicy', 'invalid'), ...
                'HERA:Stats:AggregateMetrics:InvalidNaNPolicy');
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min, m2_min}, 'CollinearityThreshold', 1.5), ...
                'HERA:Stats:AggregateMetrics:InvalidThreshold');
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min, m2_min}, 'MinDataCompleteness', -0.1), ...
                'HERA:Stats:AggregateMetrics:InvalidThreshold');
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min, m2_min}, 'MinPairwiseSubjects', 0), ...
                'HERA:Stats:AggregateMetrics:InvalidThreshold');
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min, m2_min}, 'ConstantTol', -1), ...
                'HERA:Stats:AggregateMetrics:InvalidThreshold');
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min, m2_min}, 'MinValidMetrics', 3), ...
                'HERA:Stats:AggregateMetrics:InvalidMinValidMetrics');
            % Empty pair guard (col 1 all NaN -> 0 valid paired subjects)
            m_empty_col = m1_min; m_empty_col(:, 1) = NaN;
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m_empty_col, m2_min}, 'Quiet', true), ...
                'HERA:Stats:AggregateMetrics:EmptyPair');
        end

    end
end
