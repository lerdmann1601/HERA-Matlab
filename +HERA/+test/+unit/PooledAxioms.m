classdef PooledAxioms
    % POOLEDAXIOMS - Unit Test Cases for Non-Hierarchical M1_POOLED Axioms
    %
    % Description:
    %   Verifies the scientific and decision-theoretic axioms of HERA's equal-weight,
    %   non-hierarchical pooled net-win ranking mode (M1_POOLED).
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - Strict metric-order permutation invariance across all 3! = 6 permutations
    %   - Scale invariance under arbitrary positive metric rescaling (10^4 and 10^-3)
    %   - Symmetric loss sensitivity on trade-offs (Net-Wins vs pure win count)
    %   - Pure noise-metric immunity and scale-invariant signed RelDiff tie-break
    %   - Column-order invariance, NaN pairwise deletion, hot-path parity, and
    %     cycle-free termination on Condorcet 3-cycles
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_pooled_metric_permutation_and_scale_invariance(testCase, lang)
            % Case: M1_POOLED Metric-Order Permutation & Scale Invariance
            % Description: Verifies (1) strict invariance across all 6 metric permutations,
            %              and (2) invariance under disparate positive metric units.

            import HERA.test.TestHelper

            n = 25;
            [d_base, pairs4, names4] = build_pooled_baseline_data(n);
            eff_base = TestHelper.calculate_real_effects(d_base, 3);
            thr3 = struct('d_thresh', [0.2, 0.2, 0.2], 'rel_thresh', [0.10, 0.10, 0.10]);
            cfg3 = HERA.default();
            cfg3.quiet_mode = true;
            cfg3.ranking_mode = 'M1_POOLED';
            cfg3.alphas = [0.05, 0.05, 0.05];

            %% 1. Axiom 1: Metric-Order Permutation Invariance (all 3! = 6 permutations)
            [ord_ref, rnk_ref, ~, ~, ~, sd_ref, inter_ref] = HERA.calculate_ranking( ...
                d_base, eff_base, thr3, cfg3, names4, pairs4, lang);
            testCase.verifyEqual(inter_ref.after_metric1, ord_ref);
            testCase.verifyEqual(inter_ref.after_metric2, ord_ref);
            testCase.verifyEqual(inter_ref.after_metric3, ord_ref);
            testCase.verifyEqual(sd_ref.pooled_net_scores, sd_ref.pooled_wins - sd_ref.pooled_losses);

            all_perms = perms(1:3);
            for p_idx = 1:size(all_perms, 1)
                perm = all_perms(p_idx, :);
                d_perm = d_base(perm);
                eff_perm = struct('d_vals_all', eff_base.d_vals_all(:, perm), ...
                                  'rel_vals_all', eff_base.rel_vals_all(:, perm));
                [ord_p, rnk_p, ~, ~, ~, sd_p] = HERA.calculate_ranking( ...
                    d_perm, eff_perm, thr3, cfg3, names4, pairs4, lang);
                testCase.verifyEqual(ord_p, ord_ref, 'M1_POOLED order must be strictly invariant to metric permutations');
                testCase.verifyEqual(rnk_p, rnk_ref);
                testCase.verifyEqual(sd_p.pooled_net_scores, sd_ref.pooled_net_scores);
                testCase.verifyEqual(sd_p.pooled_wins, sd_ref.pooled_wins);
                testCase.verifyEqual(sd_p.pooled_losses, sd_ref.pooled_losses);
            end

            %% 2. Axiom 2: Scale Invariance Under Disparate Metric Units (10^4 and 10^-3)
            d_scaled = {d_base{1}, d_base{2} * 1e4, d_base{3} * 1e-3};
            eff_scaled = TestHelper.calculate_real_effects(d_scaled, 3);
            [ord_sc, rnk_sc, ~, ~, ~, sd_sc] = HERA.calculate_ranking( ...
                d_scaled, eff_scaled, thr3, cfg3, names4, pairs4, lang);
            testCase.verifyEqual(ord_sc, ord_ref, 'M1_POOLED must be strictly invariant to positive metric rescaling');
            testCase.verifyEqual(rnk_sc, rnk_ref);
            testCase.verifyEqual(sd_sc.pooled_net_scores, sd_ref.pooled_net_scores);
        end

        function test_pooled_loss_sensitivity_noise_immunity_and_tiebreak(testCase, lang)
            % Case: M1_POOLED Loss Sensitivity, Noise Immunity & Signed RelDiff Tie-Break
            % Description: Verifies (1) symmetric Net-Wins beats raw win-count on trade-offs,
            %              (2) pure zero-win noise metrics do not alter pooled net scores,
            %              and (3) signed RelDiff breaks ties properly on negative scales.

            import HERA.test.TestHelper

            n = 25;
            pairs4 = nchoosek(1:4, 2);
            names4 = {'A', 'B', 'C', 'D'};
            thr2 = struct('d_thresh', [0.2, 0.2], 'rel_thresh', [0.10, 0.10]);
            thr3 = struct('d_thresh', [0.2, 0.2, 0.2], 'rel_thresh', [0.10, 0.10, 0.10]);
            cfg = HERA.default();
            cfg.quiet_mode = true;
            cfg.ranking_mode = 'M1_POOLED';
            cfg2 = cfg; cfg2.alphas = [0.05, 0.05];
            cfg3 = cfg; cfg3.alphas = [0.05, 0.05, 0.05];

            %% 1. Axiom 3: Symmetric Loss Sensitivity on Trade-Offs (Net-Wins beats Pure Win-Count)
            %   M1: A(50) > B(10) ~ C(10) ~ D(10) -> A: 3W/0L; B,C,D: 0W/1L
            %   M2: B(40) ~ C(39) > D(20) > A(5)  -> B: 2W/0L (beats D,A); C: 2W/0L; D: 1W/2L; A: 0W/3L
            %   Totals: A (3W,3L -> Net 0), B (2W,1L -> Net +1), C (2W,1L -> Net +1), D (1W,3L -> Net -2)
            m1_to = TestHelper.generate_exact_data(n, [50.0, 10.02, 10.01, 10.00], 0.001);
            m2_to = TestHelper.generate_exact_data(n, [ 5.0, 40.02, 40.01, 20.00], 0.001);
            d_to = {m1_to, m2_to};
            eff_to = TestHelper.calculate_real_effects(d_to, 2);
            [ord_to, ~, ~, ~, ~, sd_to] = HERA.calculate_ranking(d_to, eff_to, thr2, cfg2, names4, pairs4, lang);
            testCase.verifyEqual(sd_to.pooled_wins(:)',   [3, 2, 2, 1]);
            testCase.verifyEqual(sd_to.pooled_losses(:)', [3, 1, 1, 3]);
            testCase.verifyEqual(sd_to.pooled_net_scores(:)', [0, 1, 1, -2]);
            testCase.verifyEqual(ord_to(1:2), [2, 3], 'Balanced candidates (Net +1) must outrank trade-off outlier A (3W/3L, Net 0)');
            testCase.verifyEqual(ord_to(3), 1, 'Trade-off candidate A (Net 0) must still outrank D (Net -2)');
            testCase.verifyEqual(ord_to(4), 4);

            %% 2. Axiom 4: Pure Noise-Metric Immunity (Zero-Win Metric Adds Zero Noise)
            % Add a 3rd metric where all candidates are near-identical (0 statistically significant and practically relevant wins/losses);
            % net scores and final ranking must match the 2-metric signal exactly.
            m3_noise = TestHelper.generate_exact_data(n, [10.000, 10.001, 10.002, 10.003], 0.0);
            d_noise = {m1_to, m2_to, m3_noise};
            eff_noise = TestHelper.calculate_real_effects(d_noise, 3);
            [ord_noise, ~, ~, ~, ~, sd_noise] = HERA.calculate_ranking(d_noise, eff_noise, thr3, cfg3, names4, pairs4, lang);
            testCase.verifyEqual(sd_noise.pooled_net_scores, sd_to.pooled_net_scores, ...
                'A noise metric with zero statistically significant and practically relevant wins must leave pooled net scores unchanged');
            testCase.verifyEqual(ord_noise(3:4), ord_to(3:4), ...
                'Adding a noise metric must not invert strictly separated net-score ranks');

            %% 3. Axiom 6: Scale-Invariant Tie-Break B (Mean Signed RelDiff on Negative Scale when mean d == 0)
            % Construct 2 datasets with 0 wins (neutral), d_val = [+0.5, -0.5] -> mean_d == 0,
            % and negative metric means where B is higher (less negative) on Metric 2 with larger RelDiff.
            m1_tb = TestHelper.generate_exact_data(n, [-10.0, -10.5], 0.0);
            m2_tb = TestHelper.generate_exact_data(n, [-20.0,  -5.0], 0.0);
            eff_tb = struct('d_vals_all', [0.5, -0.5], 'rel_vals_all', [0.05, 1.20]);
            thr_hi = struct('d_thresh', [0.99, 0.99], 'rel_thresh', [5.0, 5.0]); % Force neutral -> Net = [0, 0]
            [ord_tb, ~] = HERA.calculate_ranking({m1_tb, m2_tb}, eff_tb, thr_hi, cfg2, {'A', 'B'}, [1, 2], lang);
            testCase.verifyEqual(ord_tb, [2, 1], ...
                'When net scores and mean Cliff''s d tie, signed RelDiff (higher = better on negative scale) must select B');
        end

        function test_pooled_column_invariance_nan_hotpath_and_cycle(testCase, lang)
            % Case: M1_POOLED Column-Order Invariance, NaN Hot-Path & Cycle-Free Termination
            % Description: Verifies (1) candidate column permutation invariance, (2) NaN
            %              pairwise deletion and nargout=2 vs nargout=6 parity, and
            %              (3) clean termination on a Condorcet 3-cycle in mean Cliff's d.

            import HERA.test.TestHelper

            n = 25;
            [d_base, pairs4, names4] = build_pooled_baseline_data(n);
            eff_base = TestHelper.calculate_real_effects(d_base, 3);
            thr3 = struct('d_thresh', [0.2, 0.2, 0.2], 'rel_thresh', [0.10, 0.10, 0.10]);
            thr_hi = struct('d_thresh', [0.99, 0.99], 'rel_thresh', [5.0, 5.0]);
            cfg = HERA.default();
            cfg.quiet_mode = true;
            cfg.ranking_mode = 'M1_POOLED';
            cfg2 = cfg; cfg2.alphas = [0.05, 0.05];
            cfg3 = cfg; cfg3.alphas = [0.05, 0.05, 0.05];

            [ord_ref, ~] = HERA.calculate_ranking(d_base, eff_base, thr3, cfg3, names4, pairs4, lang);

            %% 1. Axiom 5: Column-Order Invariance on M1_POOLED
            perm_cols = [3, 1, 4, 2];
            d_col_perm = {d_base{1}(:, perm_cols), d_base{2}(:, perm_cols), d_base{3}(:, perm_cols)};
            eff_col_perm = TestHelper.calculate_real_effects(d_col_perm, 3);
            [ord_cp, ~] = HERA.calculate_ranking(d_col_perm, eff_col_perm, thr3, cfg3, names4(perm_cols), pairs4, lang);
            testCase.verifyEqual(names4(perm_cols(ord_cp)), names4(ord_ref), ...
                'M1_POOLED candidate ranking must be strictly invariant to input column order');

            %% 2. Axiom 7: NaN Robustness & Bootstrap Hot-Path Parity (nargout=2 vs nargout=6)
            m1_nan = d_base{1}; m2_nan = d_base{2}; m3_nan = d_base{3};
            m1_nan(1:5, 2) = NaN; m2_nan(6:10, 3) = NaN; m3_nan(:, 4) = NaN; % Full-NaN col in M3 only -> M1 & M2 still valid
            m3_nan(1:2, 4) = [10; 11]; % Keep >= 2 valid rows for signrank safety
            d_nan = {m1_nan, m2_nan, m3_nan};
            eff_nan = TestHelper.calculate_real_effects(d_nan, 3);
            [ord_full, rnk_full, ~, ~, ~, ~] = HERA.calculate_ranking(d_nan, eff_nan, thr3, cfg3, names4, pairs4, lang);
            [ord_fast, rnk_fast] = HERA.calculate_ranking(d_nan, eff_nan, thr3, cfg3, names4, pairs4, lang);
            testCase.verifyEqual(ord_fast, ord_full, 'Bootstrap hot-path (nargout=2) must match full output under NaNs');
            testCase.verifyEqual(rnk_fast, rnk_full);
            testCase.verifyEqual(sort(ord_full), 1:4);

            %% 3. Axiom 8: Guaranteed Cycle-Free Termination on Condorcet 3-Cycle in Mean Cliff's Delta
            m_neu = TestHelper.generate_exact_data(n, [10.0, 10.0, 10.0], 0.0);
            eff_cyc = struct( ...
                'd_vals_all',   [-0.6, -0.6; 0.6, 0.6; -0.6, -0.6], ... % 2>1, 1>3, 3>2 cycle
                'rel_vals_all', [ 0.0,  0.0; 0.0, 0.0;  0.0,  0.0]);
            [ord_cyc, ~] = HERA.calculate_ranking({m_neu, m_neu}, eff_cyc, thr_hi, cfg2, {'A', 'B', 'C'}, nchoosek(1:3, 2), lang);
            testCase.verifyEqual(sort(ord_cyc), [1, 2, 3], ...
                'M1_POOLED must terminate cleanly with a valid permutation under a Condorcet cycle');

            % Pairwise vs marginal mean sign under non-overlapping NaNs (D2 beats D1 on shared rows 1:3)
            m_pw1 = [5, 1000; 5, 5; 5, 1; 10000, NaN];
            m_pw2 = [10, 10; 10, 10; 10, 10; 10, 10];
            eff_pw = TestHelper.calculate_real_effects({m_pw1, m_pw2}, 2);
            eff_pw.d_vals_all(:, 1) = 0; % Force RelDiff tie-break
            [ord_pw, ~] = HERA.calculate_ranking({m_pw1, m_pw2}, eff_pw, thr_hi, cfg2, {'D1', 'D2'}, [1, 2], lang);
            testCase.verifyEqual(ord_pw, [2, 1], ...
                'M1_POOLED signed_rel tie-break must use pairwise valid-row means under NaNs');
        end

    end
end

function [d_base, pairs4, names4] = build_pooled_baseline_data(n)
    % BUILD_POOLED_BASELINE_DATA - Builds 4-candidate 3-metric fixture for M1_POOLED tests.
    % Builds deterministic 4-candidate, 3-metric baseline matrices for M1_POOLED tests.
    %
    % Inputs:
    %   n      - (double) Number of observations (subjects) per candidate.
    %
    % Outputs:
    %   d_base - (cell array) 3 metric matrices ([n x 4] each).
    %   pairs4 - (double matrix) [6 x 2] pairwise index combinations.
    %   names4 - (cellstr) Candidate labels {'A', 'B', 'C', 'D'}.
    import HERA.test.TestHelper

    m1_p = TestHelper.generate_exact_data(n, [40.0, 25.0, 20.0, 10.0], 1.0);
    m2_p = TestHelper.generate_exact_data(n, [15.0, 35.0, 20.0, 10.0], 1.0);
    m3_p = TestHelper.generate_exact_data(n, [10.0, 20.0, 45.0, 10.0], 1.0);
    d_base = {m1_p, m2_p, m3_p};
    pairs4 = nchoosek(1:4, 2);
    names4 = {'A', 'B', 'C', 'D'};
end
