classdef SystemTests < matlab.unittest.TestCase
    % SYSTEMTESTS - High-Level System Validation Suite for HERA
    %
    % Description:
    %   Orchestrates end-to-end validation of HERA's application entry points
    %   (start_ranking, run_ranking, prepare_data, analysis.convergence_analysis).
    %   Manages isolated per-test temporary folders (TemporaryFolderFixture), figure
    %   cleanup, and outer diary safety guards, and delegates each scenario to
    %   focused domain modules under +HERA/+test/+system/.
    %
    % Architecture:
    %   - Delegates internal logic to 5 modules under +HERA/+test/+system/*.m:
    %       * CoreWorkflows            : Developer Mode, Batch Mode, NaN robustness, Quiet Reports, Subject-ID mismatch
    %       * ThresholdWorkflows       : Fixed/mixed thresholds, SEM cap, auto-B, functional impact & JSON-null batch
    %       * RankingModeWorkflows     : M1_M3B, M1_M3B_M3B & M1_POOLED full-pipeline verification
    %       * DataPreparationWorkflows : HERA.prepare_data -> Stage 1 ('M1') file/JSON & in-memory pipelines
    %       * ConvergenceWorkflows     : convergence_analysis guards, Strategy A/B & auto-B dark-theme reports
    %       * AggregateTasksWorkflow   : HERA.aggregate_tasks End-to-End, Zero-Recompute, Legacy & Strategy A/B/Serial
    %   - Organizes methods with TestTags for selective suite execution
    %
    % Author: Lukas von Erdmannsdorff

    properties
        tempDir
    end

    methods (TestMethodSetup)
        function setupDesc(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.tempDir = fixture.Folder;

            % Ensure outer diary state and figures are restored if a test aborts mid-pipeline.
            origLog = get(0, 'DiaryFile');
            origState = get(0, 'Diary');
            testCase.addTeardown(@() HERA.test.TestHelper.restoreDiary(origState, origLog));
            testCase.addTeardown(@() close('all', 'force'));
        end
    end

    methods (Test, TestTags = {'System', 'Core'})

        function test_DeveloperMode(testCase)
            import HERA.test.system.CoreWorkflows
            CoreWorkflows.test_DeveloperMode(testCase, testCase.tempDir);
        end

        function test_BatchMode(testCase)
            import HERA.test.system.CoreWorkflows
            CoreWorkflows.test_BatchMode(testCase, testCase.tempDir);
        end

        function test_NaN_Robustness(testCase)
            import HERA.test.system.CoreWorkflows
            CoreWorkflows.test_NaN_Robustness(testCase, testCase.tempDir);
        end

        function test_QuietReports_And_OutputIntegrity(testCase)
            import HERA.test.system.CoreWorkflows
            CoreWorkflows.test_QuietReports_And_OutputIntegrity(testCase, testCase.tempDir);
        end

        function test_SubjectIdMismatch(testCase)
            import HERA.test.system.CoreWorkflows
            CoreWorkflows.test_SubjectIdMismatch(testCase, testCase.tempDir);
        end

    end

    methods (Test, TestTags = {'System', 'Thresholds'})

        function test_FixedThresholds_AllFixedAndSemCap(testCase)
            import HERA.test.system.ThresholdWorkflows
            ThresholdWorkflows.test_FixedThresholds_AllFixedAndSemCap(testCase, testCase.tempDir);
        end

        function test_FixedThresholds_MixedAutoConvergence(testCase)
            import HERA.test.system.ThresholdWorkflows
            ThresholdWorkflows.test_FixedThresholds_MixedAutoConvergence(testCase, testCase.tempDir);
        end

        function test_FixedThresholds_FunctionalImpact(testCase)
            import HERA.test.system.ThresholdWorkflows
            ThresholdWorkflows.test_FixedThresholds_FunctionalImpact(testCase, testCase.tempDir);
        end

        function test_FixedThresholds_BatchJsonMode(testCase)
            import HERA.test.system.ThresholdWorkflows
            ThresholdWorkflows.test_FixedThresholds_BatchJsonMode(testCase, testCase.tempDir);
        end

    end

    methods (Test, TestTags = {'System', 'Modes'})

        function test_LexicographicM1M3B_EndToEnd(testCase)
            import HERA.test.system.RankingModeWorkflows
            RankingModeWorkflows.test_LexicographicM1M3B_EndToEnd(testCase, testCase.tempDir);
        end

        function test_LexicographicM1M3BM3B_EndToEnd(testCase)
            import HERA.test.system.RankingModeWorkflows
            RankingModeWorkflows.test_LexicographicM1M3BM3B_EndToEnd(testCase, testCase.tempDir);
        end

        function test_PooledMode_EndToEnd(testCase)
            import HERA.test.system.RankingModeWorkflows
            RankingModeWorkflows.test_PooledMode_EndToEnd(testCase, testCase.tempDir);
        end

    end

    methods (Test, TestTags = {'System', 'DataPrep'})

        function test_PrepareDataToStage1_FileJsonWithReports(testCase)
            import HERA.test.system.DataPreparationWorkflows
            DataPreparationWorkflows.test_PrepareDataToStage1_FileJsonWithReports(testCase, testCase.tempDir);
        end

        function test_PrepareDataToStage1_InMemoryLargeCohort(testCase)
            import HERA.test.system.DataPreparationWorkflows
            DataPreparationWorkflows.test_PrepareDataToStage1_InMemoryLargeCohort(testCase, testCase.tempDir);
        end

    end

    methods (Test, TestTags = {'System', 'Convergence'})

        function test_ConvergenceAnalysis_ArgumentGuards(testCase)
            import HERA.test.system.ConvergenceWorkflows
            ConvergenceWorkflows.test_ConvergenceAnalysis_ArgumentGuards(testCase, testCase.tempDir);
        end

        function test_ConvergenceAnalysis_MiniJsonStrategyA(testCase)
            import HERA.test.system.ConvergenceWorkflows
            ConvergenceWorkflows.test_ConvergenceAnalysis_MiniJsonStrategyA(testCase, testCase.tempDir);
        end

        function test_ConvergenceAnalysis_TailModeStrategyB(testCase)
            import HERA.test.system.ConvergenceWorkflows
            ConvergenceWorkflows.test_ConvergenceAnalysis_TailModeStrategyB(testCase, testCase.tempDir);
        end

        function test_AutoConvergence_WithReports(testCase)
            import HERA.test.system.ConvergenceWorkflows
            ConvergenceWorkflows.test_AutoConvergence_WithReports(testCase, testCase.tempDir);
        end

    end

    methods (Test, TestTags = {'System', 'MultiTask'})

        function test_MultiTask_EndToEnd_ZeroRecompute_LegacyAndReports(testCase)
            import HERA.test.system.AggregateTasksWorkflow
            AggregateTasksWorkflow.test_EndToEnd_ZeroRecompute_LegacyAndReports(testCase, testCase.tempDir);
        end

        function test_MultiTask_SchedulingStrategies_BitIdentity(testCase)
            import HERA.test.system.AggregateTasksWorkflow
            AggregateTasksWorkflow.test_SchedulingStrategies_BitIdentity(testCase, testCase.tempDir);
        end

    end
end
