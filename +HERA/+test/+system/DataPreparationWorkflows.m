classdef DataPreparationWorkflows
    % DATAPREPARATIONWORKFLOWS - End-to-End Tests for Aggregate-then-Rank Pipelines
    %
    % Description:
    %   Verifies the full multi-metric data preparation workflow (HERA.prepare_data
    %   feeding directly into Stage 1 'M1' via HERA.run_ranking) for both file/JSON
    %   cohorts with full reports and larger in-memory cohorts.
    %   Invoked by the master orchestrator +HERA/+test/SystemTests.m.
    %
    % Scope:
    %   - N = 3, M = 5 File/JSON workflow with mixed polarities, reports & power analysis
    %   - N = 6, M = 5 In-memory workflow verifying exact monotonic order recovery
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_PrepareDataToStage1_FileJsonWithReports(testCase, tempDir)
            % Case: Aggregate-then-Rank File/JSON Pipeline (N = 3, M = 5, Full Reports)
            % Description: Verifies HERA.prepare_data JSON config with mixed polarities
            %              and custom thresholds feeding into HERA.run_ranking ('M1')
            %              with bootstrap, BCa CI, power analysis, and PDF reports.

            fprintf('\n[SystemTest] PrepareData -> Stage 1 (File/JSON, N=3, M=5)...\n');

            n = 30;
            rng(2026);
            subj_ids = string(arrayfun(@(k) sprintf('S%02d', k), 1:n, 'UniformOutput', false)');
            names3 = {'Balanced_A', 'TradeOff_B', 'Weak_C'};
            m_names = {'Accuracy', 'F1_Score', 'Calibration', 'Latency_ms', 'Memory_MB'};

            inDir3 = fullfile(tempDir, 'Prep5M_N3_In');
            prepOut3 = fullfile(tempDir, 'Prep5M_N3_Out');
            rankOut3 = fullfile(tempDir, 'Prep5M_N3_Rank');
            mkdir(inDir3);

            % Balanced_A: consistently strong across all 5 metrics
            % TradeOff_B: slightly higher on 3 metrics, severe crash on Latency_ms (lower is better -> high ms!)
            % Weak_C: weakest overall
            mats3 = { ...
                randn(n, 3) * 0.4 + [0.85, 0.92, 0.55], ...   % Accuracy (higher)
                randn(n, 3) * 0.4 + [0.84, 0.90, 0.52], ...   % F1_Score (higher)
                randn(n, 3) * 0.4 + [0.88, 0.91, 0.58], ...   % Calibration (higher)
                randn(n, 3) * 0.4 + [1.0,  5.5,  3.2], ...    % Latency_ms (lower -> TradeOff_B crashes!)
                randn(n, 3) * 0.4 + [1.2,  1.0,  3.5] ...     % Memory_MB (lower)
            };
            for m = 1:5
                T = [table(subj_ids, 'VariableNames', {'Subject_ID'}), array2table(mats3{m}, 'VariableNames', names3)];
                writetable(T, fullfile(inDir3, [m_names{m}, '.csv']));
            end

            prepJson3 = fullfile(tempDir, 'prep_n3.json');
            prepCfg3 = struct( ...
                'folderPath', inDir3, 'fileType', '.csv', 'metric_names', {m_names}, ...
                'directions', [1, 1, 1, -1, -1], 'composite_name', 'Composite_5M', ...
                'output_dir', prepOut3, 'nan_policy', 'strict', 'collinearity_threshold', 0.85, ...
                'min_data_completeness', 0.80, 'min_pairwise_subjects', 5, 'save_reports', true, 'quiet', true);
            writelines(string(jsonencode(struct('prepareConfig', prepCfg3), 'PrettyPrint', true)), prepJson3);

            [C3, diag3, files3] = HERA.prepare_data(prepJson3);
            testCase.verifyEqual(size(C3), [n, 3]);
            testCase.verifyTrue(isfile(files3.data_file));
            testCase.verifyTrue(isfile(files3.report_json));
            testCase.verifyTrue(isfile(files3.report_txt));
            testCase.verifyEqual(diag3.num_metrics, 5);

            ui3 = struct();
            ui3.folderPath = prepOut3;
            ui3.fileType = '.csv';
            ui3.metric_names = {'Composite_5M'};
            ui3.ranking_mode = 'M1';
            ui3.output_dir = rankOut3;
            ui3.create_reports = true;
            ui3.quiet_mode = true;
            ui3.non_interactive = true;
            ui3.plot_theme = 'light';
            ui3.run_power_analysis = true;
            ui3.power_simulations = 20;
            ui3.num_workers = 'auto';
            ui3.reproducible = true;
            ui3.seed = 42;
            ui3.check_updates = false;
            ui3.manual_B_thr = 30;
            ui3.manual_B_ci = 40;
            ui3.manual_B_rank = 30;

            res3 = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.run_ranking(ui3));
            testCase.verifyEqual(res3.final_order(1), 1, 'Balanced_A must achieve Rank 1 via soft-veto composite');
            testCase.verifyEqual(res3.final_order(end), 3, 'Weak_C must achieve Rank 3');
            testCase.verifyTrue(all(isfinite(res3.rel_vals_all), 'all'));
            testCase.verifyTrue(all(isfinite(res3.d_vals_all), 'all'));

            runDirs3 = dir(fullfile(rankOut3, 'Ranking_*'));
            testCase.verifyNotEmpty(runDirs3);
            runDir3 = fullfile(rankOut3, runDirs3(1).name);
            testCase.verifyNotEmpty(dir(fullfile(runDir3, 'PDF', 'Ranking_Report_*.pdf')));
            testCase.verifyNotEmpty(dir(fullfile(runDir3, 'Final_Report_*.pdf')));
        end

        function test_PrepareDataToStage1_InMemoryLargeCohort(testCase, tempDir)
            % Case: Aggregate-then-Rank In-Memory Pipeline (N = 6, M = 5)
            % Description: Verifies inverted polarity handling and exact 1..6 rank
            %              recovery when feeding an in-memory 6-candidate composite into 'M1'.

            fprintf('\n[SystemTest] PrepareData -> Stage 1 (In-Memory, N=6, M=5)...\n');

            rng(2027);
            n6 = 25;
            offsets6 = [5.0, 4.0, 3.0, 2.0, 1.0, 0.0];
            mats6 = arrayfun(@(k) randn(n6, 6) * 0.4 + offsets6, 1:5, 'UniformOutput', false);
            mats6{4} = -mats6{4}; % Invert metric 4 so Direction = -1 restores monotonic ordering
            [C6, diag6] = HERA.prepare_data(struct( ...
                'custom_data', {mats6}, 'directions', [1, 1, 1, -1, 1], 'quiet', true));
            testCase.verifyEqual(size(C6), [n6, 6]);
            testCase.verifyEqual(diag6.num_datasets, 6);

            ui6 = struct();
            ui6.custom_data = {C6};
            ui6.metric_names = {'Composite_6N'};
            ui6.dataset_names = {'M1', 'M2', 'M3', 'M4', 'M5', 'M6'};
            ui6.ranking_mode = 'M1';
            ui6.output_dir = fullfile(tempDir, 'Prep5M_N6_Rank');
            ui6.create_reports = false;
            ui6.quiet_mode = true;
            ui6.non_interactive = true;
            ui6.plot_theme = 'light';
            ui6.run_power_analysis = false;
            ui6.num_workers = 'auto';
            ui6.reproducible = true;
            ui6.seed = 42;
            ui6.check_updates = false;
            ui6.manual_B_thr = 30;
            ui6.manual_B_ci = 40;
            ui6.manual_B_rank = 30;

            res6 = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.run_ranking(ui6));
            testCase.verifyEqual(res6.final_order(:)', 1:6, ...
                'Stage 1 M1 on prepared 6-candidate composite must recover exact order 1..6');
        end

    end
end
