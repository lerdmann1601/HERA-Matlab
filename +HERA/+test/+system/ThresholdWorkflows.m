classdef ThresholdWorkflows
    % THRESHOLDWORKFLOWS - End-to-End System Tests for Fixed & Mixed Thresholds
    %
    % Description:
    %   Verifies HERA's user-defined fixed and mixed effect-size threshold workflows
    %   end-to-end, including SEM-cap toggling, auto-B convergence for dynamic entries,
    %   ranking/power/sensitivity impact, plot/PDF outputs, and JSON-null batch mode.
    %   Invoked by the master orchestrator +HERA/+test/SystemTests.m.
    %
    % Scope:
    %   - All-fixed thresholds with fixed_rel_sem_cap = false vs true (+ reports/JSON/CSV)
    %   - Mixed JSON-null cell/NaN mode with dynamic auto-B convergence & roundtrip reload
    %   - Functional impact on pairwise wins, empirical power, and sensitivity permutations
    %   - End-to-end JSON Batch Mode via start_ranking('configFile', ...) with JSON nulls
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_FixedThresholds_AllFixedAndSemCap(testCase, tempDir)
            % Case: All-Fixed Thresholds (SEM Cap Off with Reports vs SEM Cap On)
            % Description: Verifies fixed_rel_sem_cap = false skips threshold bootstrap,
            %              preserves exact values, skips threshold bootstrap/convergence plots,
            %              exports data_*.json / log_*.csv / PDFs, and fixed_rel_sem_cap = true
            %              enforces max(fixed_rel_thresh, min_rel_thresh).

            fprintf('\n[SystemTest] Fixed Thresholds (All-Fixed & SEM Cap)...\n');

            [uiA, outA] = build_threshold_test_data(tempDir, 'FixedAllOff');
            uiA.create_reports = true;
            uiA.fixed_d_thresh = [0.25, 0.15];
            uiA.fixed_rel_thresh = [0.001, 0.002]; % Deliberately tiny (< SEM floor) to test SEM bypass
            uiA.fixed_rel_sem_cap = false;

            %% 1. Case A: All-Fixed, fixed_rel_sem_cap = false, Full Reports Enabled
            resA = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.run_ranking(uiA));
            testCase.verifyEqual(resA.thresholds.d_thresh, [0.25, 0.15], 'AbsTol', 0);
            testCase.verifyEqual(resA.thresholds.rel_thresh, [0.001, 0.002], 'AbsTol', 0, ...
                'Fixed rel_thresh must not be SEM-capped when fixed_rel_sem_cap is false');
            testCase.verifyTrue(all(isnan(resA.thresholds.rel_thresh_b)), 'rel_thresh_b must be NaN when fixed');
            testCase.verifyEqual(resA.thresholds.is_fixed_d, [true, true]);
            testCase.verifyEqual(resA.thresholds.is_fixed_rel, [true, true]);
            testCase.verifyFalse(resA.thresholds.fixed_rel_sem_cap);
            testCase.verifyEqual(resA.meta.bootstrap_B.thresholds, 0);
            testCase.verifyEmpty(resA.meta.stability_analysis.thresholds);
            testCase.verifyTrue(all(resA.thresholds.min_rel_thresh > 0.002), 'Test data should have SEM > 0.002');

            % Verify Graphics outputs in Threshold_Analysis
            runDirsA = dir(fullfile(outA, 'Ranking_*'));
            testCase.verifyNotEmpty(runDirsA);
            thrPlotDirA = fullfile(outA, runDirsA(1).name, 'Graphics', 'Threshold_Analysis');
            testCase.verifyNotEmpty(dir(fullfile(thrPlotDirA, 'Distribution_Effect_Sizes_*.png')), ...
                'Raw effect size distribution plot must still be generated in all-fixed mode');
            testCase.verifyEmpty(dir(fullfile(thrPlotDirA, 'Distribution_Bootstrap_Thresholds_*.png')), ...
                'Bootstrap threshold histogram must be skipped in all-fixed mode');
            testCase.verifyEmpty(dir(fullfile(thrPlotDirA, 'Convergence_Thresholds_*.png')), ...
                'Threshold convergence plots must be skipped in all-fixed mode');

            % Verify exported configuration.json, data_*.json, log_*.csv & PDF reports
            runDirA = fullfile(outA, runDirsA(1).name);
            cfgJsonA = jsondecode(fileread(fullfile(runDirA, 'configuration.json')));
            testCase.verifyEqual(cfgJsonA.userInput.fixed_d_thresh(:)', [0.25, 0.15], 'AbsTol', 1e-12);
            testCase.verifyEqual(cfgJsonA.userInput.fixed_rel_thresh(:)', [0.001, 0.002], 'AbsTol', 1e-12);
            testCase.verifyFalse(cfgJsonA.userInput.fixed_rel_sem_cap);

            dataJsonFilesA = dir(fullfile(runDirA, 'Output', 'data_*.json'));
            testCase.verifyNotEmpty(dataJsonFilesA, 'data_*.json must be exported in all-fixed mode');
            dataJsonA = jsondecode(fileread(fullfile(runDirA, 'Output', dataJsonFilesA(1).name)));
            testCase.verifyEqual(dataJsonA.thresholds.d_thresh(:)', [0.25, 0.15], 'AbsTol', 1e-12);
            testCase.verifyEqual(dataJsonA.thresholds.rel_thresh(:)', [0.001, 0.002], 'AbsTol', 1e-12);
            testCase.verifyEqual(logical(dataJsonA.thresholds.is_fixed_d(:)'), [true, true]);
            testCase.verifyEqual(logical(dataJsonA.thresholds.is_fixed_rel(:)'), [true, true]);
            testCase.verifyFalse(dataJsonA.thresholds.fixed_rel_sem_cap);
            testCase.verifyEqual(dataJsonA.meta.bootstrap_B.thresholds, 0);

            logFilesA = dir(fullfile(runDirA, 'Output', 'log_*.csv'));
            testCase.verifyNotEmpty(logFilesA, 'log_*.csv must be exported in all-fixed mode');
            TlogA = readtable(fullfile(runDirA, 'Output', logFilesA(1).name), 'VariableNamingRule', 'preserve');
            m1RowsA = strcmp(string(TlogA.Test), "M1");
            testCase.verifyTrue(any(m1RowsA));
            testCase.verifyEqual(TlogA.("Delta-Thr")(m1RowsA), repmat(0.25, sum(m1RowsA), 1), 'AbsTol', 1e-9);
            testCase.verifyEqual(TlogA.("Rel-Thr")(m1RowsA), repmat(0.001, sum(m1RowsA), 1), 'AbsTol', 1e-9);

            testCase.verifyNotEmpty(dir(fullfile(runDirA, 'PDF', 'Bootstrap_Report_*.pdf')), ...
                'Bootstrap_Report.pdf must still be created (includes raw effect sizes & BCa plots)');
            testCase.verifyEmpty(dir(fullfile(runDirA, 'PDF', 'Convergence_Report_*.pdf')), ...
                'Convergence_Report.pdf must be skipped when thresholds are fixed and BCa/Rank use manual B');

            %% 2. Case B: All-Fixed, fixed_rel_sem_cap = true
            uiB = uiA;
            uiB.output_dir = fullfile(tempDir, 'FixedAllSemOn');
            uiB.create_reports = false;
            uiB.fixed_rel_sem_cap = true;
            resB = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.run_ranking(uiB));
            testCase.verifyEqual(resB.thresholds.rel_thresh, max([0.001, 0.002], resB.thresholds.min_rel_thresh), 'AbsTol', 1e-12, ...
                'fixed_rel_sem_cap = true must enforce SEM floor on fixed rel_thresh');
            testCase.verifyTrue(resB.thresholds.fixed_rel_sem_cap);
        end

        function test_FixedThresholds_MixedAutoConvergence(testCase, tempDir)
            % Case: Mixed Fixed/Dynamic Thresholds with Auto-B Convergence & JSON Reload
            % Description: Verifies JSON-style cell array with empty/NaN + fixed entries
            %              runs bootstrap only for dynamic entries, generates convergence
            %              plots, and round-trips through resolve_fixed_thresholds.

            fprintf('\n[SystemTest] Mixed Thresholds (Auto-B Convergence)...\n');

            [uiC, outC] = build_threshold_test_data(tempDir, 'FixedMixed');
            uiC.create_reports = true;
            uiC.fixed_d_thresh = {0.22, []}; % Metric 1 fixed, Metric 2 dynamic
            uiC.fixed_rel_thresh = [NaN, 0.08]; % Metric 1 dynamic, Metric 2 fixed
            uiC.fixed_rel_sem_cap = false;
            % min_steps_for_convergence_check = 10 intentionally exceeds the 3-step grid (30:30:90)
            % to force a full grid scan and exercise the elbow-point fallback branch.
            uiC.bootstrap_thresholds = struct('B_start', 30, 'B_step', 30, 'B_end', 90, ...
                'n_trials', 3, 'min_steps_for_convergence_check', 10, ...
                'convergence_tolerance', 0.01, 'smoothing_window', [], 'convergence_streak_needed', []);

            resC = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.run_ranking(uiC));
            testCase.verifyEqual(resC.thresholds.d_thresh(1), 0.22, 'AbsTol', 0);
            testCase.verifyEqual(resC.thresholds.rel_thresh(2), 0.08, 'AbsTol', 0);
            testCase.verifyTrue(isfinite(resC.thresholds.d_thresh(2)));
            testCase.verifyTrue(isfinite(resC.thresholds.rel_thresh_b(1)));
            testCase.verifyTrue(isnan(resC.thresholds.rel_thresh_b(2)));
            testCase.verifyEqual(resC.thresholds.is_fixed_d, [true, false]);
            testCase.verifyEqual(resC.thresholds.is_fixed_rel, [false, true]);
            testCase.verifyGreaterThan(resC.meta.bootstrap_B.thresholds, 0);
            testCase.verifyNotEmpty(resC.meta.stability_analysis.thresholds);

            runDirsC = dir(fullfile(outC, 'Ranking_*'));
            thrPlotDirC = fullfile(outC, runDirsC(1).name, 'Graphics', 'Threshold_Analysis');
            testCase.verifyNotEmpty(dir(fullfile(thrPlotDirC, 'Distribution_Bootstrap_Thresholds_*.png')), ...
                'Mixed mode must generate bootstrap threshold histogram');
            testCase.verifyNotEmpty(dir(fullfile(thrPlotDirC, 'Distribution_Effect_Sizes_*.png')), ...
                'Mixed mode must generate raw effect size histogram');
            testCase.verifyNotEmpty(dir(fullfile(thrPlotDirC, 'Convergence_Thresholds_Global_*.png')), ...
                'Mixed auto-B mode must generate convergence plots');

            % Verify roundtrip reload of mixed configuration.json with JSON null entries
            cfgJsonC = jsondecode(fileread(fullfile(outC, runDirsC(1).name, 'configuration.json')));
            specReload = HERA.run.resolve_fixed_thresholds(cfgJsonC.userInput, 2);
            testCase.verifyEqual(specReload.is_fixed_d, [true, false]);
            testCase.verifyEqual(specReload.is_fixed_rel, [false, true]);
            testCase.verifyEqual(specReload.fixed_d(1), 0.22, 'AbsTol', 1e-12);
            testCase.verifyEqual(specReload.fixed_rel(2), 0.08, 'AbsTol', 1e-12);
        end

        function test_FixedThresholds_FunctionalImpact(testCase, tempDir)
            % Case: Functional Impact of Fixed Thresholds on Ranking, Power & Sensitivity
            % Description: Verifies extreme fixed cutoff (0.99) suppresses all M1 wins and
            %              power, while low cutoff (0.05) permits wins and positive power,
            %              and sensitivity executes permutations with permuted thresholds.

            fprintf('\n[SystemTest] Fixed Thresholds (Functional Impact)...\n');

            [uiD, ~, m1] = build_threshold_test_data(tempDir, 'FixedImpact');
            uiD.custom_data = {m1, m1(:, [4, 3, 2, 1])};
            uiD.create_reports = false;
            uiD.run_power_analysis = true;
            uiD.power_simulations = 20;
            uiD.run_sensitivity_analysis = true;
            uiD.fixed_d_thresh = [0.99, 0.05];
            uiD.fixed_rel_thresh = [0.0, 0.0];
            uiD.fixed_rel_sem_cap = false;

            resD = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.run_ranking(uiD));
            testCase.verifyFalse(any(resD.all_sig_matrices{1}, 'all'), ...
                'Fixed d_thresh = 0.99 on M1 must suppress all pairwise wins in M1');
            testCase.verifyTrue(all(resD.power_results.power_matrices{1} == 0), ...
                'Fixed d_thresh = 0.99 on M1 must yield 0 empirical power for M1');
            testCase.verifyTrue(any(resD.all_sig_matrices{2}, 'all'), ...
                'Low fixed threshold (0.05) on M2 must preserve significant wins in M2');
            testCase.verifyTrue(any(resD.power_results.power_matrices{2} > 0), ...
                'Low fixed threshold (0.05) on M2 must yield positive empirical power in M2');
            testCase.verifyEqual(size(resD.all_permutation_ranks), [4, 2], ...
                'Sensitivity analysis must execute both permutations with permuted fixed thresholds');
        end

        function test_FixedThresholds_BatchJsonMode(testCase, tempDir)
            % Case: End-to-End JSON Batch Mode with Mixed JSON-Null Thresholds
            % Description: Verifies HERA.start_ranking('configFile', ...) parses [0.22, null]
            %              and [null, 0.08] mixed threshold arrays cleanly into data_*.json.

            fprintf('\n[SystemTest] Fixed Thresholds (Batch JSON Mode)...\n');

            [~, ~, m1, m2] = build_threshold_test_data(tempDir, 'Unused');

            batchDataDir = fullfile(tempDir, 'FixedBatchData');
            mkdir(batchDataDir);
            subj_ids = arrayfun(@(i) sprintf('S%02d', i), (1:20)', 'UniformOutput', false);
            writetable(table(subj_ids, m1(:,1), m1(:,2), m1(:,3), m1(:,4), 'VariableNames', {'Subject_ID', 'A', 'B', 'C', 'D'}), ...
                fullfile(batchDataDir, 'M1.csv'));
            writetable(table(subj_ids, m2(:,1), m2(:,2), m2(:,3), m2(:,4), 'VariableNames', {'Subject_ID', 'A', 'B', 'C', 'D'}), ...
                fullfile(batchDataDir, 'M2.csv'));

            batchOutDir = fullfile(tempDir, 'FixedBatchOut');
            batchCfg = struct();
            batchCfg.userInput.folderPath = batchDataDir;
            batchCfg.userInput.fileType = '.csv';
            batchCfg.userInput.metric_names = {'M1', 'M2'};
            batchCfg.userInput.ranking_mode = 'M1_M2';
            batchCfg.userInput.output_dir = batchOutDir;
            batchCfg.userInput.create_reports = false;
            batchCfg.userInput.quiet_mode = true;
            batchCfg.userInput.run_power_analysis = false;
            batchCfg.userInput.run_sensitivity_analysis = false;
            batchCfg.userInput.num_workers = 'auto';
            batchCfg.userInput.check_updates = false;
            batchCfg.userInput.manual_B_thr = 30;
            batchCfg.userInput.manual_B_ci = 30;
            batchCfg.userInput.manual_B_rank = 20;
            batchCfg.userInput.fixed_d_thresh = [0.22, NaN];   % Encodes to [0.22, null] in JSON
            batchCfg.userInput.fixed_rel_thresh = [NaN, 0.08]; % Encodes to [null, 0.08] in JSON
            batchCfg.userInput.fixed_rel_sem_cap = false;

            batchJsonPath = fullfile(tempDir, 'fixed_batch_config.json');
            writelines(string(jsonencode(batchCfg, 'PrettyPrint', true)), batchJsonPath);
            HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.start_ranking('configFile', batchJsonPath));

            runDirsE = dir(fullfile(batchOutDir, 'Ranking_*'));
            testCase.verifyNotEmpty(runDirsE, 'Batch mode run folder must be created');
            dataJsonFilesE = dir(fullfile(batchOutDir, runDirsE(1).name, 'Output', 'data_*.json'));
            testCase.verifyNotEmpty(dataJsonFilesE, 'Batch mode must export data_*.json');
            dataJsonE = jsondecode(fileread(fullfile(batchOutDir, runDirsE(1).name, 'Output', dataJsonFilesE(1).name)));
            testCase.verifyEqual(dataJsonE.thresholds.d_thresh(1), 0.22, 'AbsTol', 1e-12);
            testCase.verifyEqual(dataJsonE.thresholds.rel_thresh(2), 0.08, 'AbsTol', 1e-12);
            testCase.verifyEqual(logical(dataJsonE.thresholds.is_fixed_d(:)'), [true, false]);
            testCase.verifyEqual(logical(dataJsonE.thresholds.is_fixed_rel(:)'), [false, true]);
            testCase.verifyEqual(dataJsonE.meta.bootstrap_B.thresholds, 30);
        end

    end
end

function [ui, outDir, m1, m2] = build_threshold_test_data(tempDir, subName)
    % BUILD_THRESHOLD_TEST_DATA - Builds shared 2-metric fixture for threshold system tests.
    % Builds shared deterministic 2-metric, 4-candidate dataset and base userInput struct.
    %
    % Inputs:
    %   tempDir - (char) Root temporary directory for test output artifacts.
    %   subName - (char) Subdirectory name created under tempDir for this test case.
    %
    % Outputs:
    %   ui      - (struct) Base userInput struct configured for M1_M2 quiet execution.
    %   outDir  - (char) Resolved output directory path (fullfile(tempDir, subName)).
    %   m1      - (double matrix) [20 x 4] deterministic primary metric data.
    %   m2      - (double matrix) [20 x 4] deterministic secondary metric data.
    rng(314, 'twister');
    m1 = 10 + randn(20, 4) + [0, 0.8, 1.6, 2.4];
    m2 = 10 + randn(20, 4) + [0, 0.3, 0.6, 0.9];
    outDir = fullfile(tempDir, subName);

    ui = struct();
    ui.custom_data = {m1, m2};
    ui.metric_names = {'M1', 'M2'};
    ui.dataset_names = {'A', 'B', 'C', 'D'};
    ui.ranking_mode = 'M1_M2';
    ui.output_dir = outDir;
    ui.create_reports = true;
    ui.quiet_mode = true;
    ui.run_power_analysis = false;
    ui.run_sensitivity_analysis = false;
    ui.num_workers = 'auto';
    ui.check_updates = false;
    ui.manual_B_ci = 40;
    ui.manual_B_rank = 30;
end
