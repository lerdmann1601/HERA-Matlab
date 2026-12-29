classdef RankingKernelInvariants
    % RANKINGKERNELINVARIANTS - Statistical Tests for Ranking Kernel Invariants & Power Parity
    %
    % Description:
    %   Verifies zero-effect phantom-win guards, cycle rollback behavior, Holm-Bonferroni
    %   power-analysis parity for unexecuted NaN pairs, nargout < 6 hot-path equivalence,
    %   and column-order invariance on Stage-1 Condorcet tie-breaks.
    %   Invoked by the master orchestrator +HERA/+test/StatsTests.m.
    %
    % Scope:
    %   - Zero Cliff's Delta guard & Stage-2/Stage-3B cycle handling
    %   - Power analysis Holm-Bonferroni parity when NaN pairs are unexecuted
    %   - Hot-path (nargout=2 vs nargout=6) parity & Stage-1 column-order invariance
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_ranking_zero_delta_and_cycle_rollback(testCase, lang)
            % Case: Zero Cliff's Delta Guard & Stage-2 Cycle Rollback
            % Description: Verifies zero Cliff's Delta never awards a phantom win even
            %              with significant p-value, and Stage-2 non-adjacent cycles roll
            %              back cleanly while Stage-3B adjacent swaps converge.

            %% 1. Zero Cliff's Delta Must Not Award a Phantom Win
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
            [~, ~, sig_mats] = HERA.calculate_ranking({[x1, x2]}, eff_zero, thr_zero, cfg, {'A', 'B'}, [1, 2], lang);
            testCase.verifyFalse(any(sig_mats{1}(:)), 'd_val == 0 must never award a phantom win');

            %% 2. Stage-2 Non-Adjacent Cycle Rollback & Stage-3B Finite Termination
            m_neut = HERA.test.TestHelper.generate_exact_data(n, [50, 50, 50], 1.0);
            m_cyc = HERA.test.TestHelper.generate_exact_data(n, [10, 10, 10], 1.0);
            eff_cyc = HERA.test.TestHelper.calculate_real_effects({m_neut, m_cyc, m_cyc}, 3);
            eff_cyc.d_vals_all(:, 1) = 0;
            eff_cyc.rel_vals_all(:, 1) = 0;
            % [-0.9; 0.9; -0.9] on pairs (1,2),(1,3),(2,3) encodes the 3-cycle D2 > D1 > D3 > D2.
            % alphas = 3.0 (> 1.0) bypasses Holm-Bonferroni unconditionally so Stage 2 detects
            % cycle_m2 = true while Stage 3B adjacent swaps terminate cleanly (cycle_m3b = false).
            eff_cyc.d_vals_all(:, 2) = [-0.9; 0.9; -0.9];
            eff_cyc.rel_vals_all(:, 2) = [0.9; 0.9; 0.9];
            eff_cyc.d_vals_all(:, 3) = [-0.9; 0.9; -0.9];
            eff_cyc.rel_vals_all(:, 3) = [0.9; 0.9; 0.9];
            cfg3 = HERA.default();
            cfg3.ranking_mode = 'M1_M2_M3';
            cfg3.quiet_mode = true;
            cfg3.alphas = [0.05, 3.0, 3.0];
            thr3 = struct('d_thresh', [0.2, 0.2, 0.2], 'rel_thresh', [0.1, 0.1, 0.1]);
            [fr_cyc, ~, ~, ~, ~, swap_det] = HERA.calculate_ranking( ...
                {m_neut, m_cyc, m_cyc}, eff_cyc, thr3, cfg3, {'D1','D2','D3'}, nchoosek(1:3, 2), lang);
            testCase.verifyTrue(swap_det.cycle_m2, 'Stage-2 non-adjacent cycle must be detected and trigger rollback');
            testCase.verifyFalse(swap_det.cycle_m3b, 'Stage-3B adjacent swaps on antisymmetric M3 must converge without false rollback');
            testCase.verifyEqual(sort(fr_cyc(:)), (1:3)', 'Final ranks must remain a valid permutation');
        end

        function test_power_analysis_nan_pair_parity(testCase, lang)
            % Case: Power Analysis Holm-Bonferroni Parity for Unexecuted NaN Pairs
            % Description: Verifies that all-NaN unexecuted pairs do not inflate the
            %              Holm-Bonferroni family size m or yield spurious power.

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
            res_2 = HERA.power_analysis({[d_strong_a, d_strong_b]}, cfg_pwr, thr_pwr, 20, 40, [1, 2], s_p1, lang);
            res_3 = HERA.power_analysis({[d_strong_a, d_strong_b, d_all_nan]}, cfg_pwr, thr_pwr, 20, 40, [1, 2; 1, 3; 2, 3], s_p2, lang);
            testCase.verifyEqual(res_3.power_matrices{1}(1), res_2.power_matrices{1}(1), 'AbsTol', 1e-12, ...
                'Unexecuted NaN pairs must not over-penalize Holm-Bonferroni power');
            testCase.verifyEqual(res_3.power_matrices{1}(2), 0);
            testCase.verifyEqual(res_3.power_matrices{1}(3), 0);
        end

        function test_ranking_hot_path_and_column_invariance(testCase, lang)
            % Case: Ranking Hot-Path Parity & Stage-1 Column-Order Invariance
            % Description: Verifies that nargout < 6 fast path matches full output across
            %              M1_M2_M3 and Stage-1 Condorcet tie-breaks are column-order invariant.

            %% 1. Hot-Path Parity Across M1_M2_M3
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

            [ord_fast, rnk_fast] = HERA.calculate_ranking(all_d, eff, thr, cfg, {'A','B','C','D'}, pairs, lang);
            [ord_full, rnk_full, ~, ~, ~, ~] = HERA.calculate_ranking(all_d, eff, thr, cfg, {'A','B','C','D'}, pairs, lang);
            testCase.verifyEqual(ord_fast, ord_full, 'Fast path order must match detailed path');
            testCase.verifyEqual(rnk_fast, rnk_full, 'Fast path ranks must match detailed path');

            %% 2. Column-Permutation Invariance Under Tied-Win Stage-1 Condorcet Cycle
            m1_a = randn(n, 1) + 12;
            m1_b = randn(n, 1) + 11;
            m1_c = randn(n, 1) + 10;
            eff1 = struct('d_vals_all', [0.2; -0.2; 0.2], 'rel_vals_all', [0.01; 0.01; 0.01]);
            thr1 = struct('d_thresh', 0.9, 'rel_thresh', 0.9);
            cfg1 = cfg; cfg1.ranking_mode = 'M1'; cfg1.alphas = 0.05;
            [~, r1] = HERA.calculate_ranking({[m1_a, m1_b, m1_c]}, eff1, thr1, cfg1, {'A','B','C'}, [1 2; 1 3; 2 3], lang);
            % Permute columns to [C, A, B] with matching antisymmetric d_vals
            % thr1 = 0.9 suppresses all pairwise wins so Stage-1 Condorcet tie-break executes;
            % cyclic shift [C, A, B] maps original cycle signs [0.2; -0.2; 0.2] onto itself.
            eff2 = struct('d_vals_all', [0.2; -0.2; 0.2], 'rel_vals_all', [0.01; 0.01; 0.01]);
            [~, r2] = HERA.calculate_ranking({[m1_c, m1_a, m1_b]}, eff2, thr1, cfg1, {'C','A','B'}, [1 2; 1 3; 2 3], lang);
            testCase.verifyEqual([r2(2); r2(3); r2(1)], r1(:), 'Stage-1 Condorcet tie-break must be invariant to column order');
        end

    end
end
