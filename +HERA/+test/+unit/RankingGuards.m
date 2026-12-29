classdef RankingGuards
    % RANKINGGUARDS - Unit Test Cases for Core Ranking & Borda Edge-Case Guards
    %
    % Description:
    %   Provides modular unit tests for fail-fast runtime validation and boundary
    %   handling in HERA.borda_ranking, HERA.calculate_ranking, and
    %   HERA.run.setup_environment. Lexicographic and pooled mode axioms reside in
    %   HERA.test.unit.LexicographicAxioms and HERA.test.unit.PooledAxioms.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - Single-Dataset Borda Score Edge Case
    %   - Fail-Fast Runtime Validation of ranking_mode (char/string parity & metric-count guards)
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_borda_single_dataset(testCase)
            % Case: Single-Dataset Borda Score Edge Case
            % Description: Verifies that Borda ranking returns 100 and Rank 1 for a single dataset.

            res = HERA.borda_ranking([1, 1], {'OnlyOne'});

            testCase.verifyEqual(res.score, 100);
            testCase.verifyEqual(res.rank, 1);
            testCase.verifyFalse(res.has_ties);
            testCase.verifyError(@() HERA.borda_ranking([0, 1], {'A', 'B'}), 'HERA:BordaRanking:InvalidInput');
            testCase.verifyError(@() HERA.borda_ranking([1, 1], {'A', 'B'}), 'HERA:BordaRanking:InvalidInput');
        end

        function test_ranking_mode_validation(testCase, lang)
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
            testCase.verifyError(@() HERA.calculate_ranking(all_d, eff, thr, cfg_bad, {'A','B','C'}, pairs, lang), ...
                'HERA:CalculateRanking:InvalidRankingMode', 'Typo in ranking_mode must throw an explicit error');

            cfg_bad_case = cfg;
            cfg_bad_case.ranking_mode = 'm1_m2';
            testCase.verifyError(@() HERA.calculate_ranking(all_d, eff, thr, cfg_bad_case, {'A','B','C'}, pairs, lang), ...
                'HERA:CalculateRanking:InvalidRankingMode', 'Lowercase ranking_mode must throw an explicit error');

            cfg_bad_empty = cfg;
            cfg_bad_empty.ranking_mode = [];
            testCase.verifyError(@() HERA.calculate_ranking(all_d, eff, thr, cfg_bad_empty, {'A','B','C'}, pairs, lang), ...
                'HERA:CalculateRanking:InvalidRankingMode', 'Empty ranking_mode must throw an explicit error');

            % 2. Scalar string ranking_mode must match char ranking_mode (including M1_M3B & M1_POOLED)
            cfg_char = cfg;
            cfg_char.ranking_mode = 'M1_M2';
            [~, r_char] = HERA.calculate_ranking(all_d, eff, thr, cfg_char, {'A','B','C'}, pairs, lang);

            cfg_str = cfg;
            cfg_str.ranking_mode = "M1_M2";
            [~, r_str] = HERA.calculate_ranking(all_d, eff, thr, cfg_str, {'A','B','C'}, pairs, lang);
            testCase.verifyEqual(r_str, r_char, 'Scalar string ranking_mode must match char ranking_mode');

            cfg_m3b_c = cfg; cfg_m3b_c.ranking_mode = 'M1_M3B';
            cfg_m3b_s = cfg; cfg_m3b_s.ranking_mode = "M1_M3B";
            [~, r_m3b_c] = HERA.calculate_ranking(all_d, eff, thr, cfg_m3b_c, {'A','B','C'}, pairs, lang);
            [~, r_m3b_s] = HERA.calculate_ranking(all_d, eff, thr, cfg_m3b_s, {'A','B','C'}, pairs, lang);
            testCase.verifyEqual(r_m3b_s, r_m3b_c, 'Scalar string M1_M3B must match char M1_M3B');

            cfg_pool_c = cfg; cfg_pool_c.ranking_mode = 'M1_POOLED';
            cfg_pool_s = cfg; cfg_pool_s.ranking_mode = "M1_POOLED";
            [~, r_pool_c] = HERA.calculate_ranking(all_d, eff, thr, cfg_pool_c, {'A','B','C'}, pairs, lang);
            [~, r_pool_s] = HERA.calculate_ranking(all_d, eff, thr, cfg_pool_s, {'A','B','C'}, pairs, lang);
            testCase.verifyEqual(r_pool_s, r_pool_c, 'Scalar string M1_POOLED must match char M1_POOLED');

            % 3. Metric-count mismatch guards for strict lexicographic and pooled modes in calculate_ranking
            cfg_m3b3_on_2 = cfg;
            cfg_m3b3_on_2.ranking_mode = 'M1_M3B_M3B';
            testCase.verifyError(@() HERA.calculate_ranking(all_d, eff, thr, cfg_m3b3_on_2, {'A','B','C'}, pairs, lang), ...
                'HERA:CalculateRanking:InvalidRankingMode', 'M1_M3B_M3B with 2 metrics must fail fast');

            all_d3 = {d_m1, d_m2, d_m2};
            eff3 = HERA.test.TestHelper.calculate_real_effects(all_d3, 3);
            thr3 = struct('d_thresh', [0.2, 0.2, 0.2], 'rel_thresh', [0.05, 0.05, 0.05]);
            cfg3 = cfg; cfg3.alphas = [0.05, 0.05, 0.05]; cfg3.ranking_mode = 'M1_M3B';
            testCase.verifyError(@() HERA.calculate_ranking(all_d3, eff3, thr3, cfg3, {'A','B','C'}, pairs, lang), ...
                'HERA:CalculateRanking:InvalidRankingMode', 'M1_M3B with 3 metrics must fail fast');

            cfg3_m3a = cfg3; cfg3_m3a.ranking_mode = 'M1_M3A';
            testCase.verifyError(@() HERA.calculate_ranking(all_d3, eff3, thr3, cfg3_m3a, {'A','B','C'}, pairs, lang), ...
                'HERA:CalculateRanking:InvalidRankingMode', 'M1_M3A with 3 metrics must fail fast');

            cfg3_m2 = cfg3; cfg3_m2.ranking_mode = 'M1_M2';
            testCase.verifyError(@() HERA.calculate_ranking(all_d3, eff3, thr3, cfg3_m2, {'A','B','C'}, pairs, lang), ...
                'HERA:CalculateRanking:InvalidRankingMode', 'M1_M2 with 3 metrics must fail fast');

            all_d1 = {d_m1};
            eff1 = HERA.test.TestHelper.calculate_real_effects(all_d1, 1);
            thr1 = struct('d_thresh', 0.2, 'rel_thresh', 0.05);
            cfg1_pool = cfg; cfg1_pool.alphas = 0.05; cfg1_pool.ranking_mode = 'M1_POOLED';
            testCase.verifyError(@() HERA.calculate_ranking(all_d1, eff1, thr1, cfg1_pool, {'A','B','C'}, pairs, lang), ...
                'HERA:CalculateRanking:InvalidRankingMode', 'M1_POOLED with 1 metric must fail fast');

            % 4. Early fail-fast validation in setup_environment (before pool/bootstrap startup)
            bad_ui = struct('custom_data', {all_d}, 'metric_names', {{'M1', 'M2'}}, ...
                'ranking_mode', 'M1_M2_M3A', 'output_dir', tempdir, 'quiet_mode', true);
            testCase.verifyError(@() HERA.run.setup_environment(bad_ui), ...
                'HERA:InvalidRankingMode', 'setup_environment must fail fast on invalid ranking_mode');

            bad_ui_m3b3 = struct('custom_data', {all_d}, 'metric_names', {{'M1', 'M2'}}, ...
                'ranking_mode', 'M1_M3B_M3B', 'output_dir', tempdir, 'quiet_mode', true);
            testCase.verifyError(@() HERA.run.setup_environment(bad_ui_m3b3), ...
                'HERA:InvalidRankingMode', 'setup_environment must reject M1_M3B_M3B with 2 metrics');

            bad_ui_m3b2 = struct('custom_data', {all_d3}, 'metric_names', {{'M1', 'M2', 'M3'}}, ...
                'ranking_mode', 'M1_M3B', 'output_dir', tempdir, 'quiet_mode', true);
            testCase.verifyError(@() HERA.run.setup_environment(bad_ui_m3b2), ...
                'HERA:InvalidRankingMode', 'setup_environment must reject M1_M3B with 3 metrics');

            bad_ui_pool1 = struct('custom_data', {all_d1}, 'metric_names', {{'M1'}}, ...
                'ranking_mode', 'M1_POOLED', 'output_dir', tempdir, 'quiet_mode', true);
            testCase.verifyError(@() HERA.run.setup_environment(bad_ui_pool1), ...
                'HERA:InvalidRankingMode', 'setup_environment must reject explicit M1_POOLED with 1 metric');

            bad_ui_m3a3 = struct('custom_data', {all_d3}, 'metric_names', {{'M1', 'M2', 'M3'}}, ...
                'ranking_mode', 'M1_M3A', 'output_dir', tempdir, 'quiet_mode', true);
            testCase.verifyError(@() HERA.run.setup_environment(bad_ui_m3a3), ...
                'HERA:InvalidRankingMode', 'setup_environment must reject M1_M3A with 3 metrics');
        end

    end
end
