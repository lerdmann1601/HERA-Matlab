classdef StatsTests < matlab.unittest.TestCase
    % STATSTESTS - Validation Suite for Low-Level Statistical Kernels & Heuristics
    %
    % Description:
    %   Orchestrates the statistical kernel validation suite for the HERA framework.
    %   Manages shared resources (temporary folder via TemporaryFolderFixture, language,
    %   styles) and delegates each test method to focused domain modules under
    %   +HERA/+test/+stats/, mirroring the delegation architecture of UnitTests and
    %   ScientificSuite.
    %
    % Architecture:
    %   - Delegates internal logic to 4 modules under +HERA/+test/+stats/*.m:
    %       * HybridSwitching         : jackknife/cliffs_delta limits, parfor switch & defaults fallback
    %       * BatchingAndRng          : bit-identical batching (thresholds, BCa, ranking) & chunked RNG
    %       * NumericalEdgeCases      : NaN/zero/Inf convergence, N=2 jackknife, vectorized Cliff's d/RelDiff, elbow & BCa poles
    %       * RankingKernelInvariants : zero-delta guard, cycle rollback, power NaN parity, hot-path & order invariance
    %   - Organizes methods with TestTags for selective suite execution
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

            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.tempDir = fixture.Folder;

            % Load production resources (implicit smoke check for get_language & design)
            [testCase.lang, testCase.styles] = TestHelper.get_test_resources();
        end
    end

    methods (TestMethodTeardown)
        function cleanupFigures(~)
            % Ensure no figures from direct function calls persist between tests.
            close('all', 'force');
        end
    end

    methods (Test, TestTags = {'Stats', 'Performance'})

        function test_jackknife_limits(testCase)
            import HERA.test.stats.HybridSwitching
            HybridSwitching.test_jackknife_limits(testCase);
        end

        function test_cliffs_delta_limits(testCase)
            import HERA.test.stats.HybridSwitching
            HybridSwitching.test_cliffs_delta_limits(testCase);
        end

        function test_parfor_switch(testCase)
            import HERA.test.stats.HybridSwitching
            HybridSwitching.test_parfor_switch(testCase, testCase.tempDir, testCase.styles, testCase.lang);
        end

        function test_defaults_fallback(testCase)
            import HERA.test.stats.HybridSwitching
            HybridSwitching.test_defaults_fallback(testCase, testCase.tempDir, testCase.styles, testCase.lang);
        end

    end

    methods (Test, TestTags = {'Stats', 'Batching'})

        function test_batching_thresholds_bit_identity(testCase)
            import HERA.test.stats.BatchingAndRng
            BatchingAndRng.test_batching_thresholds_bit_identity(testCase, testCase.tempDir, testCase.styles, testCase.lang);
        end

        function test_batching_bca_ci_bit_identity(testCase)
            import HERA.test.stats.BatchingAndRng
            BatchingAndRng.test_batching_bca_ci_bit_identity(testCase, testCase.tempDir, testCase.styles, testCase.lang);
        end

        function test_batching_bootstrap_ranking_bit_identity(testCase)
            import HERA.test.stats.BatchingAndRng
            BatchingAndRng.test_batching_bootstrap_ranking_bit_identity(testCase, testCase.tempDir, testCase.styles, testCase.lang);
        end

        function test_draw_chunked_indices_invariance(testCase)
            import HERA.test.stats.BatchingAndRng
            BatchingAndRng.test_draw_chunked_indices_invariance(testCase);
        end

    end

    methods (Test, TestTags = {'Stats', 'EdgeCases'})

        function test_check_convergence_nan_robust(testCase)
            import HERA.test.stats.NumericalEdgeCases
            NumericalEdgeCases.test_check_convergence_nan_robust(testCase);
        end

        function test_jackknife_n2(testCase)
            import HERA.test.stats.NumericalEdgeCases
            NumericalEdgeCases.test_jackknife_n2(testCase);
        end

        function test_relative_difference_empty(testCase)
            import HERA.test.stats.NumericalEdgeCases
            NumericalEdgeCases.test_relative_difference_empty(testCase);
        end

        function test_find_elbow_point_inf(testCase)
            import HERA.test.stats.NumericalEdgeCases
            NumericalEdgeCases.test_find_elbow_point_inf(testCase);
        end

        function test_bca_pole_and_nan_safety(testCase)
            import HERA.test.stats.NumericalEdgeCases
            NumericalEdgeCases.test_bca_pole_and_nan_safety(testCase, testCase.tempDir, testCase.styles, testCase.lang);
        end

        function test_cliffs_delta_and_reldiff_vectorized_and_edge_cases(testCase)
            import HERA.test.stats.NumericalEdgeCases
            NumericalEdgeCases.test_cliffs_delta_and_reldiff_vectorized_and_edge_cases(testCase);
        end

    end

    methods (Test, TestTags = {'Stats', 'RankingKernel'})

        function test_ranking_zero_delta_and_cycle_rollback(testCase)
            import HERA.test.stats.RankingKernelInvariants
            RankingKernelInvariants.test_ranking_zero_delta_and_cycle_rollback(testCase, testCase.lang);
        end

        function test_power_analysis_nan_pair_parity(testCase)
            import HERA.test.stats.RankingKernelInvariants
            RankingKernelInvariants.test_power_analysis_nan_pair_parity(testCase, testCase.lang);
        end

        function test_ranking_hot_path_and_column_invariance(testCase)
            import HERA.test.stats.RankingKernelInvariants
            RankingKernelInvariants.test_ranking_hot_path_and_column_invariance(testCase, testCase.lang);
        end

    end
end
