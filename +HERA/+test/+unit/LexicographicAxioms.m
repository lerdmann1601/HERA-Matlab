classdef LexicographicAxioms
    % LEXICOGRAPHICAXIOMS - Unit Test Cases for M1_M3B and M1_M3B_M3B Axioms
    %
    % Description:
    %   Verifies the scientific and decision-theoretic axioms of HERA's strict
    %   lexicographic semiorder ranking modes (M1_M3B and M1_M3B_M3B).
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - M1_M3B full neutral-cluster resolution vs M1_M3A single-move truncation
    %   - Strict M1-win barrier preservation in M1_M3B vs compensatory M1_M2
    %   - Two-level lexicographic refinement and dual-barrier invariance (M1_M3B_M3B)
    %   - Pareto-monotonicity in M2 (no hierarchical inversion by M3)
    %   - Column-order invariance, NaN pairwise deletion, hot-path parity, and
    %     cycle-free termination on Condorcet 3-cycles
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_m1_m3b_cluster_resolution_and_m1_barrier(testCase, lang)
            % Case: M1_M3B Neutral-Cluster Resolution & Strict M1-Win Barrier
            % Description: Verifies (1) full neutral-cluster resolution in M1_M3B vs
            %              single-move truncation in M1_M3A, and (2) strict M1-win
            %              barrier preservation in M1_M3B vs compensatory override in M1_M2.

            import HERA.test.TestHelper

            n = 25;
            thr2 = struct('d_thresh', [0.2, 0.2], 'rel_thresh', [0.10, 0.10]);
            cfg = HERA.default();
            cfg.quiet_mode = true;

            %% 1. Axiom 1: M1_M3B resolves 3-way M1-neutral cluster completely (unlike M1_M3A)
            m1_neu = TestHelper.generate_exact_data(n, [1.00, 0.99, 0.98], 0.0);
            m2_rev = TestHelper.generate_exact_data(n, [0, 10, 20], 1.0);
            d_2m = {m1_neu, m2_rev};
            eff_2m = TestHelper.calculate_real_effects(d_2m, 2);
            pairs3 = nchoosek(1:3, 2);

            cfg_3a = cfg; cfg_3a.alphas = [0.05, 0.05]; cfg_3a.ranking_mode = 'M1_M3A';
            [ord_3a, ~, ~, ~, ~, sd_3a] = HERA.calculate_ranking(d_2m, eff_2m, thr2, cfg_3a, {'A','B','C'}, pairs3, lang);
            testCase.verifyEqual(ord_3a, [2, 1, 3], 'M1_M3A must stop after 1 move per dataset');
            testCase.verifyNotEmpty(sd_3a.metric3_swaps_a);
            testCase.verifyEmpty(sd_3a.metric3_swaps_b);

            cfg_3b = cfg; cfg_3b.alphas = [0.05, 0.05]; cfg_3b.ranking_mode = 'M1_M3B';
            [ord_3b, ~, ~, ~, ~, sd_3b, inter_3b] = HERA.calculate_ranking(d_2m, eff_2m, thr2, cfg_3b, {'A','B','C'}, pairs3, lang);
            testCase.verifyEqual(ord_3b, [3, 2, 1], 'M1_M3B must fully resolve 3-way M1-neutral cluster by M2');
            testCase.verifyEqual(inter_3b.after_metric1, [1, 2, 3]);
            testCase.verifyEqual(inter_3b.after_metric3, [3, 2, 1]);
            testCase.verifyEmpty(sd_3b.metric3_swaps_a);
            testCase.verifyNotEmpty(sd_3b.metric3_swaps_b);

            %% 2. Axiom 2: M1_M3B strictly protects M1 wins against M2 override (unlike M1_M2)
            m1_win = TestHelper.generate_exact_data(n, [20, 10], 1.0);
            m2_opp = TestHelper.generate_exact_data(n, [10, 20], 1.0);
            d_bar = {m1_win, m2_opp};
            eff_bar = TestHelper.calculate_real_effects(d_bar, 2);
            pairs2 = [1, 2];

            cfg_m2 = cfg; cfg_m2.alphas = [0.05, 0.05]; cfg_m2.ranking_mode = 'M1_M2';
            [ord_m2, ~] = HERA.calculate_ranking(d_bar, eff_bar, thr2, cfg_m2, {'A','B'}, pairs2, lang);
            testCase.verifyEqual(ord_m2, [2, 1], 'Compensatory M1_M2 must allow M2 to override M1');

            [ord_bar, ~, ~, ~, ~, sd_bar] = HERA.calculate_ranking(d_bar, eff_bar, thr2, cfg_3b, {'A','B'}, pairs2, lang);
            testCase.verifyEqual(ord_bar, [1, 2], 'Lexicographic M1_M3B must never override a strict M1 win');
            testCase.verifyEmpty(sd_bar.metric3_swaps_b);
        end

        function test_m1_m3b_m3b_two_level_refinement_and_pareto(testCase, lang)
            % Case: M1_M3B_M3B Two-Level Refinement, Dual Barrier & Pareto-Monotonicity
            % Description: Verifies (1) two-level lexicographic cluster refinement and
            %              dual-barrier invariance in M1_M3B_M3B, and (2) strict
            %              Pareto-monotonicity in M2 (no hierarchical inversion by M3).

            import HERA.test.TestHelper

            n = 25;
            thr3 = struct('d_thresh', [0.2, 0.2, 0.2], 'rel_thresh', [0.10, 0.10, 0.10]);
            cfg_lex3 = HERA.default();
            cfg_lex3.quiet_mode = true;
            cfg_lex3.alphas = [0.05, 0.05, 0.05];
            cfg_lex3.ranking_mode = 'M1_M3B_M3B';

            %% 1. Axiom 3: Two-Level Lexicographic Refinement & Dual-Barrier Invariance
            [d_5, pairs5, names_5] = build_five_candidate_lex_data(n);
            eff_5 = TestHelper.calculate_real_effects(d_5, 3);
            [ord_lex3, ~, ~, ~, ~, sd_lex3, inter_lex3] = HERA.calculate_ranking( ...
                d_5, eff_5, thr3, cfg_lex3, names_5, pairs5, lang);

            testCase.verifyEqual(inter_lex3.after_metric1, [1, 2, 3, 4, 5], 'Stage 1 baseline order');
            testCase.verifyEqual(inter_lex3.after_metric2, [1, 4, 5, 2, 3], ...
                'Stage 2 (3B) must sort {D,E} ahead of {B,C} while keeping A fixed at Rank 1');
            testCase.verifyEqual(ord_lex3, [1, 5, 4, 3, 2], ...
                'Stage 3 (3B) must refine E>D and C>B without breaking M1 (A) or M2 ({D,E}>{B,C}) wins');
            testCase.verifyEqual(inter_lex3.after_metric3, [1, 5, 4, 3, 2]);
            testCase.verifyEmpty(sd_lex3.metric2_global_swaps, 'Global Stage 2 swaps must stay empty in M1_M3B_M3B');
            testCase.verifyNotEmpty(sd_lex3.metric2_swaps_b, 'M2 Stage 3B swaps must be recorded in metric2_swaps_b');
            testCase.verifyEmpty(sd_lex3.metric3_swaps_a, 'Stage 3A swaps must stay empty in M1_M3B_M3B');
            testCase.verifyNotEmpty(sd_lex3.metric3_swaps_b, 'M3 Stage 3B swaps must be recorded in metric3_swaps_b');

            %% 2. Axiom 4: Pareto-Monotonicity in M2 (No Hierarchical Inversion by M3)
            % A beats B on M1, B beats A on M3. Improving B on M2 (neutral -> strict win) must
            % never degrade B's rank, and M3 must never override A's primary M1 win.
            m1_pm = TestHelper.generate_exact_data(n, [20.0, 10.0], 1.0);
            m2_pm_neu = TestHelper.generate_exact_data(n, [10.01, 10.00], 0.0);
            m2_pm_win = TestHelper.generate_exact_data(n, [10.0, 20.0], 1.0);
            m3_pm_win = TestHelper.generate_exact_data(n, [10.0, 20.0], 1.0);
            pairs2 = [1, 2];

            eff_pm_neu = TestHelper.calculate_real_effects({m1_pm, m2_pm_neu, m3_pm_win}, 3);
            eff_pm_win = TestHelper.calculate_real_effects({m1_pm, m2_pm_win, m3_pm_win}, 3);

            [ord_pm_neu, ~] = HERA.calculate_ranking({m1_pm, m2_pm_neu, m3_pm_win}, eff_pm_neu, thr3, cfg_lex3, {'A','B'}, pairs2, lang);
            [ord_pm_win, ~] = HERA.calculate_ranking({m1_pm, m2_pm_win, m3_pm_win}, eff_pm_win, thr3, cfg_lex3, {'A','B'}, pairs2, lang);

            testCase.verifyEqual(ord_pm_neu, [1, 2], 'M3 must not override M1 win when M2 is neutral');
            testCase.verifyEqual(ord_pm_win, [1, 2], 'Improving B on M2 must preserve Pareto-monotonicity');
        end

        function test_lexicographic_column_invariance_nan_hotpath_and_cycle(testCase, lang)
            % Case: Column-Order Invariance, NaN Hot-Path Parity & Cycle-Free Termination
            % Description: Verifies (1) input column permutation invariance on M1_M3B_M3B,
            %              (2) NaN pairwise deletion with nargout=2 vs nargout=6 parity, and
            %              (3) guaranteed cycle-free termination on a Condorcet 3-cycle.

            import HERA.test.TestHelper

            n = 25;
            thr2 = struct('d_thresh', [0.2, 0.2], 'rel_thresh', [0.10, 0.10]);
            thr3 = struct('d_thresh', [0.2, 0.2, 0.2], 'rel_thresh', [0.10, 0.10, 0.10]);
            cfg = HERA.default();
            cfg.quiet_mode = true;

            [d_5, pairs5, names_5] = build_five_candidate_lex_data(n);
            cfg_lex3 = cfg; cfg_lex3.alphas = [0.05, 0.05, 0.05]; cfg_lex3.ranking_mode = 'M1_M3B_M3B';

            %% 1. Edge Case 5: Column-Order Invariance on M1_M3B_M3B
            % Permuting input column order must yield the exact same ranked candidate names.
            perm_cols = [4, 2, 5, 1, 3];
            d_5_perm = {d_5{1}(:, perm_cols), d_5{2}(:, perm_cols), d_5{3}(:, perm_cols)};
            eff_5_perm = TestHelper.calculate_real_effects(d_5_perm, 3);
            [ord_perm, ~] = HERA.calculate_ranking(d_5_perm, eff_5_perm, thr3, cfg_lex3, names_5(perm_cols), pairs5, lang);
            testCase.verifyEqual(names_5(perm_cols(ord_perm)), {'A','E','D','C','B'}, ...
                'M1_M3B_M3B final candidate ranking must be invariant to input column order');

            %% 2. Edge Case 6: NaN Pairwise Deletion & Bootstrap Hot-Path Parity
            % Inject NaNs into 20% of rows; verify full-detail (nargout=6) and bootstrap hot-path (nargout=2) match exactly.
            m1_nan = d_5{1}; m2_nan = d_5{2}; m3_nan = d_5{3};
            m1_nan(1:4, 2) = NaN; m2_nan(5:8, 4) = NaN; m3_nan(9:12, 5) = NaN;
            d_nan = {m1_nan, m2_nan, m3_nan};
            eff_nan = TestHelper.calculate_real_effects(d_nan, 3);
            [ord_nan_full, r_nan_full, ~, ~, ~, ~] = HERA.calculate_ranking(d_nan, eff_nan, thr3, cfg_lex3, names_5, pairs5, lang);
            [ord_nan_fast, r_nan_fast] = HERA.calculate_ranking(d_nan, eff_nan, thr3, cfg_lex3, names_5, pairs5, lang);
            testCase.verifyEqual(ord_nan_fast, ord_nan_full, 'Hot-path nargout=2 must match full nargout=6 under NaNs');
            testCase.verifyEqual(r_nan_fast, r_nan_full);
            testCase.verifyEqual(ord_nan_full, [1, 5, 4, 3, 2], 'M1_M3B_M3B must remain stable under partial NaN missingness');

            %% 3. Edge Case 7: Guaranteed Cycle-Free Termination on Condorcet 3-Cycle
            % Inject an intransitive Cliff's Delta 3-cycle (2>1, 3>2, 1>3) in M2 inside a 3-way M1-neutral cluster.
            % Adjacent swaps strictly reduce pairwise inversions, guaranteeing termination with cycle_m3b == false.
            m1_neu = TestHelper.generate_exact_data(n, [1.00, 0.99, 0.98], 0.0);
            m2_cyc = TestHelper.generate_exact_data(n, [10.0, 20.0, 30.0], 0.0);
            eff_cyc = struct();
            eff_cyc.d_vals_all = [0.05, -0.9; 0.05, 0.9; 0.05, -0.9]; % pairs (1,2): 2>1; (1,3): 1>3; (2,3): 3>2
            eff_cyc.rel_vals_all = [0.01, 0.5; 0.01, 0.5; 0.01, 0.5];
            cfg_3b = cfg; cfg_3b.alphas = [0.05, 0.05]; cfg_3b.ranking_mode = 'M1_M3B';
            [ord_cyc, ~, ~, ~, ~, sd_cyc] = HERA.calculate_ranking({m1_neu, m2_cyc}, eff_cyc, thr2, cfg_3b, {'A','B','C'}, nchoosek(1:3, 2), lang);
            testCase.verifyEqual(sort(ord_cyc), [1, 2, 3], 'M1_M3B must terminate with a valid permutation under a Condorcet cycle');
            testCase.verifyFalse(sd_cyc.cycle_m3b, 'Adjacent swaps under an asymmetric relation must terminate without hitting max_iterations');
        end

    end
end

function [d_5, pairs5, names_5] = build_five_candidate_lex_data(n)
    % BUILD_FIVE_CANDIDATE_LEX_DATA - Builds 5-candidate 3-metric fixture for M1_M3B_M3B tests.
    % Builds deterministic 5-candidate, 3-metric dataset for M1_M3B_M3B axiom checks.
    % A(1) strictly beats {B(2),C(3),D(4),E(5)} on M1 (cluster neutral on M1, deterministic Cliff's d order).
    % On M2, {D,E} beat {B,C} AND beat A (M1 barrier must block overtaking A).
    % On M3, C(70) > B(50) > E(30) > D(10) > A(5): E beats D, C beats B, while M2 barrier blocks {B,C} overtaking {D,E}.
    %
    % Inputs:
    %   n       - (double) Number of observations (subjects) per candidate.
    %
    % Outputs:
    %   d_5     - (cell array) 3 metric matrices ([n x 5] each).
    %   pairs5  - (double matrix) [10 x 2] pairwise index combinations.
    %   names_5 - (cellstr) Candidate labels {'A', 'B', 'C', 'D', 'E'}.
    import HERA.test.TestHelper

    m1_5 = TestHelper.generate_exact_data(n, [30.00, 10.04, 10.03, 10.02, 10.01], 0.001);
    m2_5 = TestHelper.generate_exact_data(n, [ 5.00, 10.02, 10.01, 20.02, 20.01], 0.001);
    m3_5 = TestHelper.generate_exact_data(n, [ 5.00, 50.00, 70.00, 10.00, 30.00], 0.5);
    d_5 = {m1_5, m2_5, m3_5};
    pairs5 = nchoosek(1:5, 2);
    names_5 = {'A', 'B', 'C', 'D', 'E'};
end
