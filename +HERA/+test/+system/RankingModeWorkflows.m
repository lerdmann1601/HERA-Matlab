classdef RankingModeWorkflows
    % RANKINGMODEWORKFLOWS - End-to-End System Tests for Lexicographic & Pooled Modes
    %
    % Description:
    %   Validates full-pipeline execution (reports, Sankey stages, pooled barplots,
    %   CSV logs, JSON exports, sensitivity permutations, and power analysis) for
    %   M1_M3B, M1_M3B_M3B, and non-hierarchical M1_POOLED.
    %   Invoked by the master orchestrator +HERA/+test/SystemTests.m.
    %
    % Scope:
    %   - 2-Metric Lexicographic Semiorder Mode (M1_M3B)
    %   - 3-Metric Two-Level Lexicographic Mode (M1_M3B_M3B)
    %   - 3-Metric Non-Hierarchical Pooled Stage 1 Mode (M1_POOLED)
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_LexicographicM1M3B_EndToEnd(testCase, tempDir)
            % Case: 2-Metric M1_M3B Full-Pipeline Verification
            % Description: Validates cluster resolution, Stage 3B CSV logs, JSON export,
            %              reports, and 2-stage Sankey handle labels for M1_M3B.

            fprintf('\n[SystemTest] Lexicographic Mode M1_M3B (End-to-End)...\n');

            n = 25;
            m1_a = HERA.test.TestHelper.generate_exact_data(n, [1.00, 0.99, 0.98], 0.0);
            m2_a = HERA.test.TestHelper.generate_exact_data(n, [5.0, 15.0, 25.0], 1.0);
            outA = fullfile(tempDir, 'Lex2M');

            uiA = struct();
            uiA.custom_data = {m1_a, m2_a};
            uiA.metric_names = {'Primary', 'Secondary'};
            uiA.dataset_names = {'A', 'B', 'C'};
            uiA.ranking_mode = 'M1_M3B';
            uiA.output_dir = outA;
            uiA.create_reports = true;
            uiA.quiet_mode = true;
            uiA.run_power_analysis = true;
            uiA.power_simulations = 20;
            uiA.run_sensitivity_analysis = true;
            uiA.num_workers = 1;
            uiA.reproducible = true;
            uiA.seed = 42;
            uiA.check_updates = false;
            uiA.fixed_d_thresh = [0.2, 0.2];
            uiA.fixed_rel_thresh = [0.10, 0.10];
            uiA.manual_B_ci = 50;
            uiA.manual_B_rank = 30;

            resA = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.run_ranking(uiA));
            testCase.verifyEqual(resA.final_order, [3, 2, 1], 'M1_M3B must resolve 3-way M1-neutral cluster');
            testCase.verifyNotEmpty(resA.swap_details.metric3_swaps_b);
            testCase.verifyEqual(size(resA.all_permutation_ranks), [3, 2]);

            runDirsA = dir(fullfile(outA, 'Ranking_*'));
            testCase.verifyNotEmpty(runDirsA);
            runDirA = fullfile(outA, runDirsA(1).name);

            % Verify CSV log covers all m*M = 3*2 = 6 rows with Stage 3B reasons
            logFilesA = dir(fullfile(runDirA, 'Output', 'log_*.csv'));
            testCase.verifyNotEmpty(logFilesA);
            logTblA = readtable(fullfile(runDirA, 'Output', logFilesA(1).name), 'VariableNamingRule', 'preserve');
            testCase.verifyEqual(height(logTblA), 6, 'M1_M3B log must contain all pairs for both M1 and M2');
            m2RowsA = strcmp(string(logTblA.Test), "Secondary");
            testCase.verifyEqual(sum(m2RowsA), 3);
            testCase.verifyTrue(any(contains(string(logTblA.Reason(m2RowsA)), "(2)")));

            % Verify JSON export & reports/plots
            dataFilesA = dir(fullfile(runDirA, 'Output', 'data_*.json'));
            dataJsonA = jsondecode(fileread(fullfile(runDirA, 'Output', dataFilesA(1).name)));
            testCase.verifyEqual(string(dataJsonA.config.ranking_mode), "M1_M3B");
            testCase.verifyNotEmpty(dir(fullfile(runDirA, 'Graphics', 'Ranking', 'Sankey_Rank_Shifts_*.png')));
            testCase.verifyNotEmpty(dir(fullfile(runDirA, 'Graphics', 'Detail_Comparison', 'Correction_Metric3_*.png')));
            testCase.verifyNotEmpty(dir(fullfile(runDirA, 'PDF', 'Ranking_Report_*.pdf')));
            testCase.verifyNotEmpty(dir(fullfile(runDirA, 'Final_Report_*.pdf')));

            % Direct Sankey handle verification for M1_M3B (2 stages)
            lang = HERA.start.Utils.language_code('en');
            stylesA = HERA.design('light', 3, true);
            sharedA = struct('metric_names', {uiA.metric_names}, 'dataset_names', {uiA.dataset_names}, ...
                'num_datasets', 3, 'config', struct('timestamp', 'TestLex2', 'ranking_mode', 'M1_M3B'));
            tmpPlotA = fullfile(tempDir, 'SankeyCheckA'); mkdir(tmpPlotA);
            hSankeyA = HERA.test.TestHelper.runQuiet(@() HERA.plot.sankey_diagram(resA, sharedA, stylesA, lang, tmpPlotA));
            testCase.addTeardown(@() close(hSankeyA(isgraphics(hSankeyA))));
            axA = findall(hSankeyA, 'Type', 'axes');
            testCase.verifyEqual(axA(1).XTick, [1, 2], 'M1_M3B Sankey must render 2 stages');
            testCase.verifyTrue(contains(string(axA(1).XTickLabel{2}), "Cluster Tie-break"));
        end

        function test_LexicographicM1M3BM3B_EndToEnd(testCase, tempDir)
            % Case: 3-Metric M1_M3B_M3B Full-Pipeline Verification
            % Description: Validates two-level lexicographic refinement, all 30 CSV log rows,
            %              JSON export, reports, and 3-stage Sankey handle labels.

            fprintf('\n[SystemTest] Lexicographic Mode M1_M3B_M3B (End-to-End)...\n');

            n = 25;
            m1_b = HERA.test.TestHelper.generate_exact_data(n, [30.00, 10.04, 10.03, 10.02, 10.01], 0.001);
            m2_b = HERA.test.TestHelper.generate_exact_data(n, [ 5.00, 10.02, 10.01, 20.02, 20.01], 0.001);
            m3_b = HERA.test.TestHelper.generate_exact_data(n, [ 5.00, 50.00, 70.00, 10.00, 30.00], 0.5);
            outB = fullfile(tempDir, 'Lex3M');

            uiB = struct();
            uiB.custom_data = {m1_b, m2_b, m3_b};
            uiB.metric_names = {'M1_Acc', 'M2_Prec', 'M3_Speed'};
            uiB.dataset_names = {'A', 'B', 'C', 'D', 'E'};
            uiB.ranking_mode = 'M1_M3B_M3B';
            uiB.output_dir = outB;
            uiB.create_reports = true;
            uiB.quiet_mode = true;
            uiB.run_power_analysis = true;
            uiB.power_simulations = 20;
            uiB.run_sensitivity_analysis = true;
            uiB.num_workers = 1;
            uiB.reproducible = true;
            uiB.seed = 42;
            uiB.check_updates = false;
            uiB.fixed_d_thresh = [0.2, 0.2, 0.2];
            uiB.fixed_rel_thresh = [0.10, 0.10, 0.10];
            uiB.manual_B_ci = 50;
            uiB.manual_B_rank = 30;

            resB = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.run_ranking(uiB));
            testCase.verifyEqual(resB.intermediate_orders.after_metric1, [1, 2, 3, 4, 5]);
            testCase.verifyEqual(resB.intermediate_orders.after_metric2, [1, 4, 5, 2, 3]);
            testCase.verifyEqual(resB.final_order, [1, 5, 4, 3, 2]);
            testCase.verifyNotEmpty(resB.swap_details.metric2_swaps_b);
            testCase.verifyNotEmpty(resB.swap_details.metric3_swaps_b);
            testCase.verifyEqual(size(resB.all_permutation_ranks), [5, 6]);

            runDirsB = dir(fullfile(outB, 'Ranking_*'));
            testCase.verifyNotEmpty(runDirsB);
            runDirB = fullfile(outB, runDirsB(1).name);

            % Verify CSV log covers all m*M = 10*3 = 30 rows across M1, M2, and M3
            logFilesB = dir(fullfile(runDirB, 'Output', 'log_*.csv'));
            testCase.verifyNotEmpty(logFilesB);
            logTblB = readtable(fullfile(runDirB, 'Output', logFilesB(1).name), 'VariableNamingRule', 'preserve');
            testCase.verifyEqual(height(logTblB), 30, 'M1_M3B_M3B log must contain all 10 pairs for all 3 metrics');
            testCase.verifyEqual(sum(strcmp(string(logTblB.Test), "M2_Prec")), 10);
            testCase.verifyEqual(sum(strcmp(string(logTblB.Test), "M3_Speed")), 10);

            % Verify JSON export & all plots/reports
            dataFilesB = dir(fullfile(runDirB, 'Output', 'data_*.json'));
            dataJsonB = jsondecode(fileread(fullfile(runDirB, 'Output', dataFilesB(1).name)));
            testCase.verifyEqual(string(dataJsonB.config.ranking_mode), "M1_M3B_M3B");
            testCase.verifyTrue(isfield(dataJsonB.results.swap_details, 'metric2_swaps_b'));
            testCase.verifyNotEmpty(dir(fullfile(runDirB, 'Graphics', 'Detail_Comparison', 'Correction_Metric2_*.png')));
            testCase.verifyNotEmpty(dir(fullfile(runDirB, 'Graphics', 'Detail_Comparison', 'Correction_Metric3_*.png')));
            testCase.verifyNotEmpty(dir(fullfile(runDirB, 'Graphics', 'Ranking', 'Sankey_Rank_Shifts_*.png')));
            testCase.verifyNotEmpty(dir(fullfile(runDirB, 'PDF', 'Ranking_Report_*.pdf')));
            testCase.verifyNotEmpty(dir(fullfile(runDirB, 'Final_Report_*.pdf')));

            % Direct Sankey handle verification for M1_M3B_M3B (3 stages)
            lang = HERA.start.Utils.language_code('en');
            stylesB = HERA.design('light', 5, true);
            sharedB = struct('metric_names', {uiB.metric_names}, 'dataset_names', {uiB.dataset_names}, ...
                'num_datasets', 5, 'config', struct('timestamp', 'TestLex3', 'ranking_mode', 'M1_M3B_M3B'));
            tmpPlotB = fullfile(tempDir, 'SankeyCheckB'); mkdir(tmpPlotB);
            hSankeyB = HERA.test.TestHelper.runQuiet(@() HERA.plot.sankey_diagram(resB, sharedB, stylesB, lang, tmpPlotB));
            testCase.addTeardown(@() close(hSankeyB(isgraphics(hSankeyB))));
            axB = findall(hSankeyB, 'Type', 'axes');
            testCase.verifyEqual(axB(1).XTick, [1, 2, 3], 'M1_M3B_M3B Sankey must render 3 stages');
            testCase.verifyTrue(contains(string(axB(1).XTickLabel{2}), "Cluster Tie-break"));
            testCase.verifyTrue(contains(string(axB(1).XTickLabel{3}), "Cluster Tie-break"));
        end

        function test_PooledMode_EndToEnd(testCase, tempDir)
            % Case: Non-Hierarchical M1_POOLED Full-Pipeline Verification
            % Description: Validates 3-metric M1_POOLED execution with full reports,
            %              dedicated Pooled_Ranking barplot, auto-disabled sensitivity,
            %              skipped Sankey/Borda, cluster bootstrap, power, CSV, and JSON.

            fprintf('\n[SystemTest] Pooled Mode M1_POOLED (End-to-End)...\n');

            n = 25;
            m1 = HERA.test.TestHelper.generate_exact_data(n, [50.0, 10.02, 10.01, 10.00], 0.001);
            m2 = HERA.test.TestHelper.generate_exact_data(n, [ 5.0, 40.02, 40.01, 20.00], 0.001);
            m3 = HERA.test.TestHelper.generate_exact_data(n, [20.0, 30.00, 10.00,  5.00], 0.5);
            outDir = fullfile(tempDir, 'Pooled3M');

            ui = struct();
            ui.custom_data = {m1, m2, m3};
            ui.metric_names = {'M1_Acc', 'M2_F1', 'M3_Calib'};
            ui.dataset_names = {'A', 'B', 'C', 'D'};
            ui.ranking_mode = 'M1_POOLED';
            ui.output_dir = outDir;
            ui.create_reports = true;
            ui.quiet_mode = true;
            ui.plot_theme = 'light';
            ui.run_power_analysis = true;
            ui.power_simulations = 20;
            ui.run_sensitivity_analysis = true; % Must be auto-disabled by setup_environment for M1_POOLED
            ui.num_workers = 1;
            ui.reproducible = true;
            ui.seed = 99;
            ui.check_updates = false;
            ui.fixed_d_thresh = [0.2, 0.2, 0.2];
            ui.fixed_rel_thresh = [0.10, 0.10, 0.10];
            ui.manual_B_ci = 50;
            ui.manual_B_rank = 30;

            res = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.run_ranking(ui));

            % Verify ranking, pooled swap_details, and auto-disabled sensitivity analysis
            testCase.verifyEqual(res.final_order(1), 2, 'B must achieve Rank 1 via highest pooled Net-Win score');
            testCase.verifyEqual(res.final_order(end), 4, 'D must achieve last place via lowest pooled Net-Win score');
            testCase.verifyEqual(res.swap_details.pooled_net_scores, ...
                res.swap_details.pooled_wins - res.swap_details.pooled_losses);
            testCase.verifyEqual(size(res.swap_details.wins_per_metric), [4, 3]);
            testCase.verifyEmpty(res.borda_results, 'Sensitivity Borda analysis must be auto-disabled for M1_POOLED');
            testCase.verifyEqual(size(res.all_permutation_ranks), [4, 1], 'Only 1 ranking evaluation must execute for M1_POOLED');
            testCase.verifyEqual(size(res.final_bootstrap_ranks), [4, 30], 'Cluster bootstrap must produce full [N x B] distribution');

            % Verify output files, plots, and PDFs
            runDirs = dir(fullfile(outDir, 'Ranking_*'));
            testCase.verifyNotEmpty(runDirs);
            runDir = fullfile(outDir, runDirs(1).name);

            logFiles = dir(fullfile(runDir, 'Output', 'log_*.csv'));
            testCase.verifyNotEmpty(logFiles);
            logTbl = readtable(fullfile(runDir, 'Output', logFiles(1).name), 'VariableNamingRule', 'preserve');
            testCase.verifyEqual(height(logTbl), 18, 'M1_POOLED log must contain all 6 pairs x 3 metrics = 18 rows');
            testCase.verifyEqual(sum(strcmp(string(logTbl.Test), "M1_Acc")), 6);
            testCase.verifyEqual(sum(strcmp(string(logTbl.Test), "M2_F1")), 6);
            testCase.verifyEqual(sum(strcmp(string(logTbl.Test), "M3_Calib")), 6);

            dataFiles = dir(fullfile(runDir, 'Output', 'data_*.json'));
            dataJson = jsondecode(fileread(fullfile(runDir, 'Output', dataFiles(1).name)));
            testCase.verifyEqual(string(dataJson.config.ranking_mode), "M1_POOLED");
            testCase.verifyFalse(dataJson.config.run_sensitivity_analysis);
            testCase.verifyTrue(isfield(dataJson.results.swap_details, 'pooled_net_scores'));

            % Verify dedicated Pooled_Ranking barplot & detail plots exist while Sankey & Borda are skipped
            testCase.verifyNotEmpty(dir(fullfile(runDir, 'Graphics', 'Detail_Comparison', 'Pooled_Ranking_*.png')), ...
                'Dedicated Pooled_Ranking barplot must be saved');
            testCase.verifyEmpty(dir(fullfile(runDir, 'Graphics', 'Detail_Comparison', 'Ranking_Metric1_*.png')), ...
                'Single-metric M1 barplot must not be generated in M1_POOLED mode');
            testCase.verifyEqual(numel(dir(fullfile(runDir, 'Graphics', 'Detail_Comparison', 'Detailplot_*.png'))), 3, ...
                'Detail comparison plots must be generated for all 3 metrics');
            testCase.verifyNotEmpty(dir(fullfile(runDir, 'Graphics', 'Ranking', 'Win_Loss_Matrix_*.png')));
            testCase.verifyEmpty(dir(fullfile(runDir, 'Graphics', 'Ranking', 'Sankey_Rank_Shifts_*.png')), ...
                'Sankey diagram must not be generated for single-stage M1_POOLED');
            testCase.verifyEmpty(dir(fullfile(runDir, 'Graphics', 'Ranking', 'Borda_Plot_*.png')), ...
                'Borda plot must not be generated for permutation-invariant M1_POOLED');
            testCase.verifyNotEmpty(dir(fullfile(runDir, 'PDF', 'Ranking_Report_*.pdf')));
            testCase.verifyNotEmpty(dir(fullfile(runDir, 'Final_Report_*.pdf')));
        end

    end
end
