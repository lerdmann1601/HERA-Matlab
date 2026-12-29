classdef ConvergenceWorkflows
    % CONVERGENCEWORKFLOWS - End-to-End Tests for Convergence Analysis & Auto-B Reports
    %
    % Description:
    %   Verifies HERA.analysis.convergence_analysis argument validation, Strategy A
    %   multi-scenario JSON execution, Strategy B tail-mode execution (Bimodal,
    %   paired rho, MCAR NaN), and automatic 3-metric bootstrap convergence with full
    %   dark-theme reports.
    %   Invoked by the master orchestrator +HERA/+test/SystemTests.m.
    %
    % Scope:
    %   - Argument validation guards (missing JSON, invalid arg, invalid sim count)
    %   - Strategy A 2-scenario JSON study (CSVs, Pooled CSV, PNGs, PDFs, JSON)
    %   - Strategy B tail mode (n >= 40, Bimodal, paired rho, MCAR NaN)
    %   - Automatic bootstrap convergence + 3-metric dark-theme reports (M1_M2_M3)
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_ConvergenceAnalysis_ArgumentGuards(testCase, tempDir)
            % Case: Fail-Fast Argument Validation Guards for convergence_analysis
            % Description: Verifies missing config file, non-JSON path, zero sim count,
            %              and non-integer sim count raise explicit errors.

            fprintf('\n[SystemTest] Convergence Analysis (Argument Guards)...\n');

            testCase.verifyError(@() HERA.analysis.convergence_analysis(fullfile(tempDir, 'missing.json')), ...
                'HERA:Convergence:ConfigNotFound');
            testCase.verifyError(@() HERA.analysis.convergence_analysis('not_a_json_file'), ...
                'HERA:Convergence:InvalidFirstArgument');
            testCase.verifyError(@() HERA.analysis.convergence_analysis(0, tempDir), ...
                'HERA:Convergence:InvalidSimCount');
            testCase.verifyError(@() HERA.analysis.convergence_analysis(1.5, tempDir), ...
                'HERA:Convergence:InvalidSimCount');
        end

        function test_ConvergenceAnalysis_MiniJsonStrategyA(testCase, tempDir)
            % Case: Convergence Analysis Strategy A (Compact 2-Scenario JSON Study)
            % Description: Exercises simulate, plot, save_csv, and calc_pooled_csv end-to-end
            %              across Normal and Likert scenarios and verifies all output artifacts.

            fprintf('\n[SystemTest] Convergence Analysis (Mini-JSON Strategy A)...\n');

            convOutDir = fullfile(tempDir, 'ConvMiniOut');
            mkdir(convOutDir);

            mini_mode = build_mini_mode_config();
            cfg = struct();
            cfg.n_sims_per_cond = 2;
            cfg.output_dir = convOutDir;
            cfg.N = 3;
            cfg.selected_scenarios = [1, 5]; % Baseline-S (Normal) + Quantization (Likert)
            cfg.scenarios = [ ...
                struct('n', 15, 'Dist', 'Normal', 'Base', 10.0, 'Step', 1.0, 'End', [],  'SD', 2.0), ...
                struct('n', 15, 'Dist', 'Likert', 'Base', 3.0,  'Step', [],  'End', 5.0, 'SD', 1.2)];
            cfg.selected_modes = {'Relaxed', 'Default'};
            cfg.selected_methods = {'thr', 'bca', 'rnk'};
            cfg.refs = struct('thr', 30, 'bca', 30, 'rnk', 25);
            cfg.num_workers = 'auto'; % Reuses active parallel pool without restart overhead
            cfg.simulation_seed = 123;
            cfg.modes.Relaxed = mini_mode;
            cfg.modes.Default = mini_mode;

            jsonPath = fullfile(tempDir, 'mini_convergence.json');
            writelines(string(jsonencode(cfg, 'PrettyPrint', true)), jsonPath);

            conv_res = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.analysis.convergence_analysis(jsonPath));

            testCase.verifyEqual(numel(conv_res), 2, 'Expected results for both configured scenarios');
            testCase.verifyTrue(all(isfinite([conv_res.eff_median])), 'Scenario median effect sizes must be finite');

            repDirs = dir(fullfile(convOutDir, 'Robustness_Report_*'));
            testCase.verifyNotEmpty(repDirs, 'Robustness_Report_* directory must be created');
            repDir = fullfile(convOutDir, repDirs(1).name);

            testCase.verifyNotEmpty(dir(fullfile(repDir, 'Global_Summary_*.pdf')), 'Global summary PDF must be generated');
            testCase.verifyNotEmpty(dir(fullfile(repDir, 'configuration_*.json')), 'Effective configuration JSON must be saved');
            testCase.verifyNotEmpty(dir(fullfile(repDir, 'conv_log_*.txt')), 'Convergence log file must be saved');
            testCase.verifyNotEmpty(dir(fullfile(repDir, 'CSV', 'Global_Summary_*.csv')), 'Global CSV summary must be saved');
            testCase.verifyNotEmpty(dir(fullfile(repDir, 'CSV', 'Pooled_Results_*.csv')), 'Pooled CSV summary must be saved for multi-scenario runs');
            testCase.verifyNotEmpty(dir(fullfile(repDir, 'CSV', 'Method_Parameters_*.csv')), 'Method parameters CSV must be saved');
            testCase.verifyNotEmpty(dir(fullfile(repDir, 'Graphics', '**', '*.png')), 'Convergence graphics PNGs must be saved');
            testCase.verifyNotEmpty(dir(fullfile(repDir, 'PDF', '*.pdf')), 'Scenario PDF reports must be saved');
        end

        function test_ConvergenceAnalysis_TailModeStrategyB(testCase, tempDir)
            % Case: Convergence Analysis Strategy B (Tail Mode / Client Serial Outer Loop)
            % Description: Uses n = 40 (>= 40 threshold), n_sims = 1, 1 mode (total_batch_tests = 3 < 4 workers)
            %              so both prepare_simulation and run_single_test execute via Strategy B
            %              with Bimodal data, paired correlation rho, and MCAR NaN missingness.

            fprintf('\n[SystemTest] Convergence Analysis (Tail Mode Strategy B)...\n');

            convTailDir = fullfile(tempDir, 'ConvTailOut');
            mkdir(convTailDir);

            cfgB = struct();
            cfgB.n_sims_per_cond = 1;
            cfgB.output_dir = convTailDir;
            cfgB.N = 3;
            cfgB.selected_scenarios = 6; % Bimodality
            cfgB.scenarios = struct('n', 40, 'Dist', 'Bimodal', 'Base', 10.0, 'Step', 1.5, ...
                'Base2', 15.0, 'SD', 1.0, 'rho', 0.25, 'nan_rate', 0.05);
            cfgB.selected_modes = {'Relaxed'};
            cfgB.selected_methods = {'thr', 'bca', 'rnk'};
            cfgB.refs = struct('thr', 25, 'bca', 25, 'rnk', 20);
            cfgB.num_workers = 'auto';
            cfgB.simulation_seed = 456;
            cfgB.modes.Relaxed = build_mini_mode_config();

            jsonPathB = fullfile(tempDir, 'tail_convergence.json');
            writelines(string(jsonencode(cfgB, 'PrettyPrint', true)), jsonPathB);

            conv_res_b = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.analysis.convergence_analysis(jsonPathB));

            testCase.verifyEqual(numel(conv_res_b), 1, 'Expected result for Strategy-B Bimodal scenario');
            testCase.verifyTrue(isfinite(conv_res_b.eff_median), 'Strategy-B median effect size must be finite');

            % Verify single-scenario report artifacts exist and Pooled_Results CSV is skipped
            repDirsB = dir(fullfile(convTailDir, 'Robustness_Report_*'));
            testCase.verifyNotEmpty(repDirsB, 'Robustness_Report_* directory must be created for Strategy B');
            repDirB = fullfile(convTailDir, repDirsB(1).name);

            testCase.verifyNotEmpty(dir(fullfile(repDirB, 'Global_Summary_*.pdf')), 'Global summary PDF must be generated');
            testCase.verifyNotEmpty(dir(fullfile(repDirB, 'configuration_*.json')), 'Effective configuration JSON must be saved');
            testCase.verifyNotEmpty(dir(fullfile(repDirB, 'conv_log_*.txt')), 'Convergence log file must be saved');
            testCase.verifyNotEmpty(dir(fullfile(repDirB, 'CSV', 'Global_Summary_*.csv')), 'Global CSV summary must be saved');
            testCase.verifyEmpty(dir(fullfile(repDirB, 'CSV', 'Pooled_Results_*.csv')), ...
                'Pooled CSV summary must be skipped for single-scenario runs');
            testCase.verifyNotEmpty(dir(fullfile(repDirB, 'CSV', 'Method_Parameters_*.csv')), 'Method parameters CSV must be saved');
            testCase.verifyNotEmpty(dir(fullfile(repDirB, 'Graphics', '**', '*.png')), 'Convergence graphics PNGs must be saved');
            testCase.verifyNotEmpty(dir(fullfile(repDirB, 'PDF', '*.pdf')), 'Scenario PDF report must be saved');
        end

        function test_AutoConvergence_WithReports(testCase, tempDir)
            % Case: Automatic Bootstrap Convergence with Full 3-Metric Reports (M1_M2_M3, Dark Theme)
            % Description: Verifies auto-B convergence loops and report generation across
            %              Thresholds, BCa CI, and Ranking stability (dark theme, power
            %              analysis, and 3-metric sensitivity/reporting pipelines).

            fprintf('\n[SystemTest] Auto-Convergence + Full 3-Metric Reports (Dark Theme)...\n');

            rng(2026);
            n = 20;
            m1 = randn(n, 4) + [0, 3, 3, 6];
            m2 = randn(n, 4) + [6, 3, 3, 0];
            m3 = randn(n, 4) + [1, 1, 5, 1];

            outDir = fullfile(tempDir, 'AutoConvReports');
            ui = struct();
            ui.custom_data = {m1, m2, m3};
            ui.metric_names = {'M1', 'M2', 'M3'};
            ui.dataset_names = {'A', 'B', 'C', 'D'};
            ui.ranking_mode = 'M1_M2_M3';
            ui.output_dir = outDir;
            ui.create_reports = true;
            ui.quiet_mode = true;
            ui.plot_theme = 'dark';
            ui.reproducible = true;
            ui.seed = 2026;
            ui.check_updates = false;
            ui.run_power_analysis = true;
            ui.power_simulations = 20;
            ui.run_sensitivity_analysis = true;
            ui.selected_permutations = [1, 2, 3; 2, 1, 3]; % 2 permutations keep runtime fast while covering Borda/sensitivity
            ui.num_workers = 'auto';

            fast_bs = struct('B_start', 20, 'B_step', 20, 'B_end', 60, ...
                'n_trials', 3, 'min_steps_for_convergence_check', 2, ...
                'smoothing_window', 2, 'convergence_streak_needed', 2, ...
                'convergence_tolerance', 0.05);
            ui.bootstrap_thresholds = fast_bs;
            ui.bootstrap_ci = fast_bs;
            ui.bootstrap_ranks = fast_bs;

            res = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.run_ranking(ui));

            testCase.verifyEqual(numel(res.final_rank), 4);
            testCase.verifyNotEmpty(res.meta.stability_analysis.thresholds, 'Threshold auto-convergence data expected');
            testCase.verifyNotEmpty(res.meta.stability_analysis.ci, 'BCa auto-convergence data expected');
            testCase.verifyNotEmpty(res.meta.stability_analysis.ranks, 'Ranking auto-convergence data expected');

            runDirs = dir(fullfile(outDir, 'Ranking_*'));
            testCase.verifyNotEmpty(runDirs);
            runDir = fullfile(outDir, runDirs(1).name);

            testCase.verifyNotEmpty(dir(fullfile(runDir, 'Final_Report_*.pdf')), 'Consolidated Final Report PDF must exist');
            testCase.verifyNotEmpty(dir(fullfile(runDir, 'PDF', 'Convergence_Report_*.pdf')), 'Convergence Report PDF must exist');
            testCase.verifyNotEmpty(dir(fullfile(runDir, 'PDF', 'Bootstrap_Report_*.pdf')), 'Bootstrap Report PDF must exist');
            testCase.verifyNotEmpty(dir(fullfile(runDir, 'PDF', 'Ranking_Report_*.pdf')), 'Ranking Report PDF must exist');
            testCase.verifyNotEmpty(dir(fullfile(runDir, 'Graphics', 'CI_Histograms', '*Convergence*.png')), ...
                'BCa convergence PNG must be generated');
            testCase.verifyNotEmpty(dir(fullfile(runDir, 'Graphics', 'Ranking', '*Convergence*.png')), ...
                'Rank stability convergence PNG must be generated');
        end

    end
end

function mini_mode = build_mini_mode_config()
    % BUILD_MINI_MODE_CONFIG - Creates minimal convergence settings for fast system tests.
    % Builds compact deterministic mode parameters for fast convergence system tests.
    %
    % Outputs:
    %   mini_mode - (struct) Mode struct with identical compact thr, bca, and rnk settings.
    mini_bs = struct('n', 2, 'sm', 2, 'st', 2, 'tol', 0.05, 'start', 15, 'step', 15, 'end', 30);
    mini_mode = struct('thr', mini_bs, 'bca', mini_bs, 'rnk', mini_bs);
end
