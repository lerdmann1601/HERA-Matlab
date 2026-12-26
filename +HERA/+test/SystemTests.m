classdef SystemTests < matlab.unittest.TestCase
    % SYSTEMTESTS - High-Level System Validation for HERA
    %
    % Description:
    %   Verifies the core usage modes documented in the README:
    %   1. Developer Mode (Direct API call with data matrices)
    %   2. Batch Mode (JSON Configuration)
    %   3. NaN Robustness (Missing Data Handling in Developer Mode)
    %   4. Quiet Report Generation & Output Integrity
    %   5. Subject-ID Alignment Validation Across Metric Files
    %   6. Fixed & Mixed User-Defined Effect-Size Thresholds (with/without SEM cap, Reports & JSON)
    %   7. Convergence Analysis Robustness Study (Mini-JSON End-to-End & Config Guards)
    %   8. Automatic Bootstrap Convergence with Full 3-Metric Reports (M1_M2_M3, Dark Theme)
    %
    %   These tests ensure that the application entry points (start_ranking, run_ranking)
    %   correctly parse inputs and orchestrate the analysis pipeline.
    %
    % Author: Lukas von Erdmannsdorff

    properties
        tempDir
    end

    methods (TestMethodSetup)
        function setupDesc(testCase)
            % Determine project root (3 levels up from +HERA/+test/SystemTests.m)
            root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            testCase.tempDir = fullfile(root, 'tests', 'TestOutput');

            % Ensure we start with a clean slate
            if exist(testCase.tempDir, 'dir')
                HERA.test.SystemTests.safeCleanup(testCase.tempDir);
            end
            mkdir(testCase.tempDir);
        end
    end

    methods (TestMethodTeardown)
        function teardownDesc(testCase)
            HERA.test.SystemTests.safeCleanup(testCase.tempDir);
        end
    end

    methods (Static)
        function safeCleanup(dirPath)
            % SAFECLEANUP - Robust deletion handling
            if exist(dirPath, 'dir')
                try
                    rmdir(dirPath, 's');
                catch
                    pause(0.5); % Wait for locks to release
                    try
                        rmdir(dirPath, 's');
                    catch
                        fprintf('Warning: Could not delete temp dir: %s\n', dirPath);
                    end
                end
                parentDir = fileparts(dirPath);
                if exist(parentDir, 'dir') && numel(dir(parentDir)) <= 2
                    try
                        rmdir(parentDir);
                    catch
                    end
                end
            end
        end

        function restoreDiary(originalState, originalLog)
            % RESTOREDIARY - Restores the global diary state if it was active before a test
            if strcmp(originalState, 'on')
                diary(originalLog);
            end
        end
    end

    methods (Test)

        function test_DeveloperMode(testCase)
            % Test 1: Developer Mode (Direct API Call)
            % Simulates a user calling HERA.run_ranking(userInput) directly with matrices.

            fprintf('\n[SystemTest] Developer Mode (Direct API)...\n');

            % 1. Prepare Mock Data (2 Metrics, 5 Methods, N=20)
            rng(123);
            m1 = randn(20, 5) + [1, 2, 3, 4, 5]; % Clear signal
            m2 = randn(20, 5);                   % Noise
            custom_data = {m1, m2};

            % 2. Setup User Input Struct
            userInput = struct();
            userInput.custom_data = custom_data;
            userInput.metric_names = {'Signal', 'Noise'};
            userInput.dataset_names = {'M1', 'M2', 'M3', 'M4', 'M5'};
            userInput.ranking_mode = 'M1_M2';
            userInput.output_dir = fullfile(testCase.tempDir, 'DevOutput');
            userInput.create_reports = false; % Speed up test
            userInput.reproducible = true;
            userInput.seed = 123;
            userInput.plot_theme = 'light';
            userInput.language = 'en';

            % 3. Run Ranking
            % Save global diary state allowing to restore it automatically
            originalLog = get(0, 'DiaryFile');
            originalState = get(0, 'Diary');
            cleanUpDiary = onCleanup(@() HERA.test.SystemTests.restoreDiary(originalState, originalLog));

            results = HERA.test.TestHelper.runQuiet(@() HERA.run_ranking(userInput));
            clear cleanUpDiary;

            % 4. Verify Output Structure
            testCase.verifyTrue(isfield(results, 'final_rank'), 'Results missing final_rank');
            testCase.verifyTrue(isfield(results, 'd_vals_all'), 'Results missing d_vals_all');

            % Verify internal logic worked (M1 should dictate order due to strong signal)
            expected_order = [5, 4, 3, 2, 1];
            % Verify internal logic: Strong M1 signal dictates order (M2 is noise)
            testCase.verifyEqual(length(results.final_rank), 5, 'Rank length mismatch');
            testCase.verifyEqual(results.final_rank(:), expected_order(:), 'Final rank order does not match expected hierarchy');
        end

        function test_BatchMode(testCase)
            % Test 2: Batch Mode (JSON Config)
            % Simulates HERA.start_ranking('configFile', 'path/to/config.json')

            fprintf('\n[SystemTest] Batch Mode (JSON Config)...\n');

            % 1. Create Dummy Data Files (standard HERA CSV format with shared Subject_ID column)
            dataDir = fullfile(testCase.tempDir, 'Data');
            mkdir(dataDir);
            rng(42);
            subj_ids = arrayfun(@(i) sprintf('S%02d', i), (1:10)', 'UniformOutput', false);
            m1_data = rand(10, 3);
            m2_data = rand(10, 3);
            T1 = table(subj_ids, m1_data(:,1), m1_data(:,2), m1_data(:,3), 'VariableNames', {'Subject_ID', 'D1', 'D2', 'D3'});
            T2 = table(subj_ids, m2_data(:,1), m2_data(:,2), m2_data(:,3), 'VariableNames', {'Subject_ID', 'D1', 'D2', 'D3'});
            writetable(T1, fullfile(dataDir, 'Metric1.csv'));
            writetable(T2, fullfile(dataDir, 'Metric2.csv'));

            outputDir = fullfile(testCase.tempDir, 'BatchOutput');

            % 2. Create JSON Config
            configStruct.userInput.folderPath = dataDir;
            configStruct.userInput.fileType = '.csv';
            configStruct.userInput.metric_names = {'Metric1', 'Metric2'};
            configStruct.userInput.ranking_mode = 'M1_M2';
            configStruct.userInput.output_dir = outputDir;
            configStruct.userInput.create_reports = false;
            configStruct.userInput.num_workers = 1; % Serial for robustness in test
            configStruct.userInput.bootstrap_seed_offset = 5000; % Test override of default offset

            jsonPath = fullfile(testCase.tempDir, 'config.json');
            writelines(string(jsonencode(configStruct)), jsonPath);

            % 3. Call start_ranking in Batch Mode
            % Note: This function has no return, so we check side effects (files created)

            % Save global diary state allowing to restore it automatically
            originalLog = get(0, 'DiaryFile');
            originalState = get(0, 'Diary');
            cleanUpDiary = onCleanup(@() HERA.test.SystemTests.restoreDiary(originalState, originalLog));

            T = HERA.test.TestHelper.captureOutput(@() HERA.start_ranking('configFile', jsonPath));
            clear cleanUpDiary;

            % 4. Verify Output Files
            % HERA creates a timestamped folder inside outputDir. Find it.
            dirs = dir(fullfile(outputDir, 'Ranking_*'));
            testCase.verifyNotEmpty(dirs, 'No results folder created (Ranking_*)');

            if ~isempty(dirs)
                resFolder = fullfile(outputDir, dirs(1).name, 'Output');

                % Check for timestamped result files
                resFiles = dir(fullfile(resFolder, 'results_*.csv'));
                dataFiles = dir(fullfile(resFolder, 'data_*.json'));

                testCase.verifyNotEmpty(resFiles, 'results_*.csv missing');
                testCase.verifyNotEmpty(dataFiles, 'data_*.json missing');

                % Check that the parameter was correctly piped into the final loaded config
                outputConfigPath = fullfile(outputDir, dirs(1).name, 'configuration.json');
                testCase.verifyTrue(isfile(outputConfigPath), 'Output configuration.json missing');

                if isfile(outputConfigPath)
                    savedConfigText = fileread(outputConfigPath);
                    savedConfigStruct = jsondecode(savedConfigText);

                    % Check if it exists and matches
                    testCase.verifyTrue(isfield(savedConfigStruct.userInput, 'bootstrap_seed_offset'), 'bootstrap_seed_offset was not saved to output configuration.json');
                    testCase.verifyEqual(savedConfigStruct.userInput.bootstrap_seed_offset, 5000, 'bootstrap_seed_offset override was not applied correctly');
                end
            else
                % If no folder, print the captured output for debugging
                fprintf('\n[DEBUG] Captured Output from start_ranking:\n%s\n', T);
            end
        end

        function test_NaN_Robustness(testCase)
            % Test 3: NaN Robustness (Developer Mode)
            % Verifies that the pipeline handles missing data (NaNs) gracefully
            % and produces the expected ranking despite data gaps. This ensures
            % the entire stack (bootstrap, effect sizes, ranking) works with dirty data.

            fprintf('\n[SystemTest] NaN Robustness Check...\n');

            % 1. Prepare Mock Data (1 Metric, 3 Methods)
            rng(999);
            n = 50;

            % Method A: Strong Signal (Mean +5), Valid Data -> Rank 1
            mA = randn(n, 1) + 5;

            % Method B: Medium Signal (Mean +2), 20% NaNs -> Rank 2
            mB = randn(n, 1) + 2;
            idx_nan = randperm(n, round(n * 0.2));
            mB(idx_nan) = NaN;

            % Method C: Noise (Mean 0), Valid Data -> Rank 3
            mC = randn(n, 1);

            % Combine into [Subjects x Methods] matrix
            data_mat = [mA, mB, mC];
            custom_data = {data_mat}; % Cell array for metrics

            % 2. Setup User Input
            userInput = struct();
            userInput.custom_data = custom_data;
            userInput.metric_names = {'SignalMetric'};
            userInput.dataset_names = {'MethodA', 'MethodB', 'MethodC'};
            userInput.ranking_mode = 'M1_M2_M3'; % Use full logic to stress test all components
            userInput.output_dir = fullfile(testCase.tempDir, 'NaNOutput');
            userInput.create_reports = false;
            userInput.reproducible = true;
            userInput.seed = 123;
            userInput.language = 'en';

            % 3. Run Ranking (Capture output)
            originalLog = get(0, 'DiaryFile'); % Save diary state
            originalState = get(0, 'Diary');
            cleanUpDiary = onCleanup(@() HERA.test.SystemTests.restoreDiary(originalState, originalLog));

            try
                results = HERA.test.TestHelper.runQuiet(@() HERA.run_ranking(userInput));
            catch ME
                testCase.verifyFail(['Ranking failed with NaNs: ' ME.message]);
                return; % Exit if crashed
            end
            clear cleanUpDiary;

            % 4. Verify Results
            % Expected Order: MethodA (1), MethodB (2), MethodC (3)
            expected_order = [1; 2; 3];

            testCase.verifyEqual(results.final_rank(:), expected_order, 'Ranking order incorrect despite signal strength (NaN handling issue?)');

            % Verify that NaN warnings were triggered/handled (indirectly via success)
            % Verify internal calculations didn't propagate NaNs to final effect sizes
            % (HERA typically filters NaNs before calc, so effect sizes should be numeric)
            testCase.verifyFalse(any(isnan(results.d_vals_all(:))), 'Final effect sizes contain NaNs');
        end

        function test_QuietReports_And_OutputIntegrity(testCase)
            % Test 4: Quiet Report Generation & Output Integrity
            % Verifies that enabling report generation in quiet mode succeeds,
            % primary metric hierarchy is placed in Row 1 of selected_permutations,
            % raw in-memory custom_data is omitted from configuration exports, and
            % log_*.csv has exact header/data column parity without trailing commas.
            
            fprintf('\n[SystemTest] Quiet Reports & Output Integrity...\n');
            
            % 1. Prepare Mock Data (2 Metrics, 3 Methods, N=15)
            rng(77);
            m1 = randn(15, 3) + [3, 2, 1];
            m2 = randn(15, 3) + [1, 2, 3];
            
            % 2. Setup User Input with quiet_mode + create_reports enabled
            userInput = struct();
            userInput.custom_data = {m1, m2};
            userInput.metric_names = {'M1', 'M2'};
            userInput.dataset_names = {'A', 'B', 'C'};
            userInput.ranking_mode = 'M1_M2';
            userInput.output_dir = fullfile(testCase.tempDir, 'QuietReportOut');
            userInput.create_reports = true;
            userInput.quiet_mode = true;
            userInput.create_csvs = true;
            userInput.run_sensitivity_analysis = true;
            userInput.run_power_analysis = false;
            userInput.manual_B_thr = 30;
            userInput.manual_B_ci = 30;
            userInput.manual_B_rank = 20;
            userInput.num_workers = 1;
            userInput.check_updates = false;
            userInput.reproducible = true;
            userInput.seed = 123;

            % 3. Run Ranking (Capture output)
            originalLog = get(0, 'DiaryFile');
            originalState = get(0, 'Diary');
            cleanUpDiary = onCleanup(@() HERA.test.SystemTests.restoreDiary(originalState, originalLog));

            results = HERA.test.TestHelper.runQuiet(@() HERA.run_ranking(userInput));
            clear cleanUpDiary;

            % 4. Verify Output Metadata and CSV Column Parity
            testCase.verifyEqual(results.selected_permutations(1, :), [1, 2], ...
                'selected_permutations(1,:) must be the primary hierarchy [1, 2]');
            testCase.verifyFalse(isfield(results.config, 'custom_data'), ...
                'custom_data must be stripped from results.config');

            dirs = dir(fullfile(userInput.output_dir, 'Ranking_*'));
            testCase.verifyNotEmpty(dirs);
            runDir = fullfile(userInput.output_dir, dirs(1).name);
            cfgJson = jsondecode(fileread(fullfile(runDir, 'configuration.json')));
            testCase.verifyFalse(isfield(cfgJson.userInput, 'custom_data'), ...
                'custom_data must be stripped from configuration.json');

            logFiles = dir(fullfile(runDir, 'Output', 'log_*.csv'));
            testCase.verifyNotEmpty(logFiles, 'log_*.csv must be generated');
            Tlog = readtable(fullfile(runDir, 'Output', logFiles(1).name), 'VariableNamingRule', 'preserve');
            rawLines = splitlines(strtrim(fileread(fullfile(runDir, 'Output', logFiles(1).name))));
            testCase.verifyGreaterThan(numel(rawLines), 1);
            testCase.verifyEqual(width(Tlog), 14, 'log_*.csv must have 14 columns without power (no trailing empty column)');
            testCase.verifyFalse(endsWith(rawLines{2}, ','), 'Data row in log_*.csv must not end with a trailing comma');
        end

        function test_SubjectIdMismatch(testCase)
            % Test 5: Subject-ID Alignment Validation
            % Verifies that metric CSV files with misaligned subject IDs in column 1
            % are rejected cleanly before paired statistical comparisons run.
            
            fprintf('\n[SystemTest] Subject-ID Alignment Validation...\n');
            
            % 1. Create Metric CSVs with Permuted Subject IDs
            dataDir = fullfile(testCase.tempDir, 'MismatchData');
            mkdir(dataDir);
            T1 = table({'S1'; 'S2'; 'S3'; 'S4'; 'S5'}, [1;2;3;4;5], [5;4;3;2;1], 'VariableNames', {'Subject_ID', 'D1', 'D2'});
            T2 = table({'S2'; 'S1'; 'S3'; 'S4'; 'S5'}, [1;2;3;4;5], [5;4;3;2;1], 'VariableNames', {'Subject_ID', 'D1', 'D2'});
            writetable(T1, fullfile(dataDir, 'M1.csv'));
            writetable(T2, fullfile(dataDir, 'M2.csv'));

            % 2. Setup User Input
            userInput = struct();
            userInput.folderPath = dataDir;
            userInput.fileType = '.csv';
            userInput.metric_names = {'M1', 'M2'};
            userInput.ranking_mode = 'M1_M2';
            userInput.output_dir = fullfile(testCase.tempDir, 'MismatchOut');
            userInput.create_reports = false;
            userInput.quiet_mode = true;
            userInput.num_workers = 1;
            userInput.check_updates = false;

            % 3. Verify InvalidData Error Is Raised
            originalLog = get(0, 'DiaryFile');
            originalState = get(0, 'Diary');
            cleanUpDiary = onCleanup(@() HERA.test.SystemTests.restoreDiary(originalState, originalLog));

            testCase.verifyError(@() HERA.test.TestHelper.runQuiet(@() HERA.run_ranking(userInput)), 'HERA:RunRanking:InvalidData');
            clear cleanUpDiary;
        end

        function test_FixedAndMixedThresholds(testCase)
            % Test 6: Fixed & Mixed Effect-Size Thresholds (End-to-End, Plots, JSON, SEM-Cap Toggle)
            % Verifies:
            %   A) All-fixed thresholds with fixed_rel_sem_cap = false skip threshold bootstrap
            %      (meta.bootstrap_B.thresholds == 0), preserve exact user values without SEM override,
            %      skip bootstrap/convergence threshold plots, and still generate Distribution_Effect_Sizes.png.
            %   B) fixed_rel_sem_cap = true enforces max(fixed_rel_thresh, min_rel_thresh).
            %   C) Mixed mode (JSON-style cell array with empty/NaN + fixed entries) runs bootstrap
            %      only for dynamic entries, preserves fixed values, and produces valid plots & JSON.

            fprintf('\n[SystemTest] Fixed & Mixed Effect-Size Thresholds...\n');

            rng(314, 'twister');
            m1 = 10 + randn(20, 4) + [0, 0.8, 1.6, 2.4];
            m2 = 10 + randn(20, 4) + [0, 0.3, 0.6, 0.9];

            originalLog = get(0, 'DiaryFile');
            originalState = get(0, 'Diary');
            cleanUpDiary = onCleanup(@() HERA.test.SystemTests.restoreDiary(originalState, originalLog));

            % --- Case A: All-fixed, fixed_rel_sem_cap = false, full reports enabled ---
            outA = fullfile(testCase.tempDir, 'FixedAllOff');
            uiA = struct();
            uiA.custom_data = {m1, m2};
            uiA.metric_names = {'M1', 'M2'};
            uiA.dataset_names = {'A', 'B', 'C', 'D'};
            uiA.ranking_mode = 'M1_M2';
            uiA.output_dir = outA;
            uiA.create_reports = true;
            uiA.quiet_mode = true;
            uiA.run_power_analysis = false;
            uiA.run_sensitivity_analysis = false;
            uiA.num_workers = 1;
            uiA.check_updates = false;
            uiA.manual_B_ci = 100;
            uiA.manual_B_rank = 50;
            uiA.fixed_d_thresh = [0.25, 0.15];
            uiA.fixed_rel_thresh = [0.001, 0.002]; % Deliberately tiny (< SEM floor) to test SEM bypass
            uiA.fixed_rel_sem_cap = false;

            resA = HERA.test.TestHelper.runQuiet(@() HERA.run_ranking(uiA));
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

            % --- Case B: All-fixed, fixed_rel_sem_cap = true ---
            uiB = uiA;
            uiB.output_dir = fullfile(testCase.tempDir, 'FixedAllSemOn');
            uiB.create_reports = false;
            uiB.fixed_rel_sem_cap = true;
            resB = HERA.test.TestHelper.runQuiet(@() HERA.run_ranking(uiB));
            testCase.verifyEqual(resB.thresholds.rel_thresh, max([0.001, 0.002], resB.thresholds.min_rel_thresh), 'AbsTol', 1e-12, ...
                'fixed_rel_sem_cap = true must enforce SEM floor on fixed rel_thresh');
            testCase.verifyTrue(resB.thresholds.fixed_rel_sem_cap);

            % --- Case C: Mixed mode (JSON-null cell array + NaN + auto-B convergence + plots) ---
            outC = fullfile(testCase.tempDir, 'FixedMixed');
            uiC = uiA;
            uiC.output_dir = outC;
            uiC.create_reports = true;
            uiC.fixed_d_thresh = {0.22, []}; % Metric 1 fixed, Metric 2 dynamic
            uiC.fixed_rel_thresh = [NaN, 0.08]; % Metric 1 dynamic, Metric 2 fixed
            uiC.fixed_rel_sem_cap = false;
            uiC.bootstrap_thresholds = struct('B_start', 50, 'B_step', 50, 'B_end', 150, ...
                'n_trials', 4, 'min_steps_for_convergence_check', 10, ...
                'convergence_tolerance', 0.01, 'smoothing_window', [], 'convergence_streak_needed', []);

            resC = HERA.test.TestHelper.runQuiet(@() HERA.run_ranking(uiC));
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

            % --- Case D: Functional Impact on Ranking, Power & Sensitivity Permutations ---
            % Use identical strong signal in M1 and M2 (reversed columns): extreme fixed cutoff on M1 (0.99)
            % must suppress all M1 wins & power, while low cutoff on M2 (0.05) permits wins & positive power.
            uiD = uiA;
            uiD.custom_data = {m1, m1(:, [4, 3, 2, 1])};
            uiD.output_dir = fullfile(testCase.tempDir, 'FixedImpact');
            uiD.create_reports = false;
            uiD.run_power_analysis = true;
            uiD.power_simulations = 20;
            uiD.run_sensitivity_analysis = true;
            uiD.fixed_d_thresh = [0.99, 0.05];
            uiD.fixed_rel_thresh = [0.0, 0.0];
            uiD.fixed_rel_sem_cap = false;

            resD = HERA.test.TestHelper.runQuiet(@() HERA.run_ranking(uiD));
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

            % --- Case E: End-to-End JSON Batch Mode via start_ranking('configFile', ...) with JSON null ---
            batchDataDir = fullfile(testCase.tempDir, 'FixedBatchData');
            mkdir(batchDataDir);
            subj_ids = arrayfun(@(i) sprintf('S%02d', i), (1:20)', 'UniformOutput', false);
            writetable(table(subj_ids, m1(:,1), m1(:,2), m1(:,3), m1(:,4), 'VariableNames', {'Subject_ID', 'A', 'B', 'C', 'D'}), ...
                fullfile(batchDataDir, 'M1.csv'));
            writetable(table(subj_ids, m2(:,1), m2(:,2), m2(:,3), m2(:,4), 'VariableNames', {'Subject_ID', 'A', 'B', 'C', 'D'}), ...
                fullfile(batchDataDir, 'M2.csv'));

            batchOutDir = fullfile(testCase.tempDir, 'FixedBatchOut');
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
            batchCfg.userInput.num_workers = 1;
            batchCfg.userInput.check_updates = false;
            batchCfg.userInput.manual_B_thr = 50;
            batchCfg.userInput.manual_B_ci = 50;
            batchCfg.userInput.manual_B_rank = 30;
            batchCfg.userInput.fixed_d_thresh = [0.22, NaN];   % Encodes to [0.22, null] in JSON
            batchCfg.userInput.fixed_rel_thresh = [NaN, 0.08]; % Encodes to [null, 0.08] in JSON
            batchCfg.userInput.fixed_rel_sem_cap = false;

            batchJsonPath = fullfile(testCase.tempDir, 'fixed_batch_config.json');
            writelines(string(jsonencode(batchCfg, 'PrettyPrint', true)), batchJsonPath);
            HERA.test.TestHelper.runQuiet(@() HERA.start_ranking('configFile', batchJsonPath));

            runDirsE = dir(fullfile(batchOutDir, 'Ranking_*'));
            testCase.verifyNotEmpty(runDirsE, 'Batch mode run folder must be created');
            dataJsonFilesE = dir(fullfile(batchOutDir, runDirsE(1).name, 'Output', 'data_*.json'));
            testCase.verifyNotEmpty(dataJsonFilesE, 'Batch mode must export data_*.json');
            dataJsonE = jsondecode(fileread(fullfile(batchOutDir, runDirsE(1).name, 'Output', dataJsonFilesE(1).name)));
            testCase.verifyEqual(dataJsonE.thresholds.d_thresh(1), 0.22, 'AbsTol', 1e-12);
            testCase.verifyEqual(dataJsonE.thresholds.rel_thresh(2), 0.08, 'AbsTol', 1e-12);
            testCase.verifyEqual(logical(dataJsonE.thresholds.is_fixed_d(:)'), [true, false]);
            testCase.verifyEqual(logical(dataJsonE.thresholds.is_fixed_rel(:)'), [false, true]);
            testCase.verifyEqual(dataJsonE.meta.bootstrap_B.thresholds, 50);

            clear cleanUpDiary;
        end

        function test_ConvergenceAnalysis_MiniJSON(testCase)
            % Test 7: Convergence Analysis Robustness Study (Mini-JSON End-to-End & Guards)
            % Verifies HERA.analysis.convergence_analysis argument validation and executes a
            % compact 2-scenario JSON study exercising simulate, plot, save_csv, and calc_pooled_csv.

            fprintf('\n[SystemTest] Convergence Analysis (Mini-JSON End-to-End)...\n');

            % 1. Fail-fast argument validation guards
            testCase.verifyError(@() HERA.analysis.convergence_analysis(fullfile(testCase.tempDir, 'missing.json')), ...
                'HERA:Convergence:ConfigNotFound');
            testCase.verifyError(@() HERA.analysis.convergence_analysis('not_a_json_file'), ...
                'HERA:Convergence:InvalidFirstArgument');
            testCase.verifyError(@() HERA.analysis.convergence_analysis(0, testCase.tempDir), ...
                'HERA:Convergence:InvalidSimCount');
            testCase.verifyError(@() HERA.analysis.convergence_analysis(1.5, testCase.tempDir), ...
                'HERA:Convergence:InvalidSimCount');

            % 2. Build compact deterministic JSON study (2 scenarios -> Strategy A + calc_pooled_csv)
            convOutDir = fullfile(testCase.tempDir, 'ConvMiniOut');
            mkdir(convOutDir);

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

            mini_thr = struct('n', 2, 'sm', 2, 'st', 2, 'tol', 0.05, 'start', 15, 'step', 15, 'end', 30);
            mini_bca = struct('n', 2, 'sm', 2, 'st', 2, 'tol', 0.05, 'start', 15, 'step', 15, 'end', 30);
            mini_rnk = struct('n', 2, 'sm', 2, 'st', 2, 'tol', 0.05, 'start', 15, 'step', 15, 'end', 30);
            cfg.modes.Relaxed = struct('thr', mini_thr, 'bca', mini_bca, 'rnk', mini_rnk);
            cfg.modes.Default = struct('thr', mini_thr, 'bca', mini_bca, 'rnk', mini_rnk);

            jsonPath = fullfile(testCase.tempDir, 'mini_convergence.json');
            writelines(string(jsonencode(cfg, 'PrettyPrint', true)), jsonPath);

            originalLog = get(0, 'DiaryFile');
            originalState = get(0, 'Diary');
            cleanUpDiary = onCleanup(@() HERA.test.SystemTests.restoreDiary(originalState, originalLog));
            cleanUpFigs = onCleanup(@() close('all', 'force'));

            conv_res = HERA.test.TestHelper.runQuiet(@() HERA.analysis.convergence_analysis(jsonPath));

            % 3. Strategy B (Tail Mode / Client Serial Outer Loop) + Bimodal, Paired rho & MCAR NaN
            %    Uses n = 40 (>= 40 threshold), n_sims = 1, 1 mode (total_batch_tests = 3 < 4 workers)
            %    so both prepare_simulation and run_single_test execute via Strategy B on 4+ core runners.
            convTailDir = fullfile(testCase.tempDir, 'ConvTailOut');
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
            cfgB.modes.Relaxed = struct('thr', mini_thr, 'bca', mini_bca, 'rnk', mini_rnk);

            jsonPathB = fullfile(testCase.tempDir, 'tail_convergence.json');
            writelines(string(jsonencode(cfgB, 'PrettyPrint', true)), jsonPathB);

            conv_res_b = HERA.test.TestHelper.runQuiet(@() HERA.analysis.convergence_analysis(jsonPathB));
            clear cleanUpFigs cleanUpDiary;

            % 4. Verify returned structs and generated artifacts (CSVs, Pooled CSV, PNGs, PDFs, JSON)
            testCase.verifyEqual(numel(conv_res), 2, 'Expected results for both configured scenarios');
            testCase.verifyTrue(all(isfinite([conv_res.eff_median])), 'Scenario median effect sizes must be finite');
            testCase.verifyEqual(numel(conv_res_b), 1, 'Expected result for Strategy-B Bimodal scenario');
            testCase.verifyTrue(isfinite(conv_res_b.eff_median), 'Strategy-B median effect size must be finite');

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

        function test_AutoConvergence_WithReports(testCase)
            % Test 8: Automatic Bootstrap Convergence with Full 3-Metric Reports (M1_M2_M3, Dark Theme)
            % Verifies auto-B convergence loops and report generation across Thresholds, BCa CI,
            % and Ranking stability (exercising bca_convergence, rank_convergence, dark theme,
            % power analysis, and 3-metric sensitivity/reporting pipelines end-to-end).

            fprintf('\n[SystemTest] Auto-Convergence + Full 3-Metric Reports (Dark Theme)...\n');

            rng(2026);
            n = 20;
            m1 = randn(n, 4) + [0, 3, 3, 6];
            m2 = randn(n, 4) + [6, 3, 3, 0];
            m3 = randn(n, 4) + [1, 1, 5, 1];

            outDir = fullfile(testCase.tempDir, 'AutoConvReports');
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

            originalLog = get(0, 'DiaryFile');
            originalState = get(0, 'Diary');
            cleanUpDiary = onCleanup(@() HERA.test.SystemTests.restoreDiary(originalState, originalLog));
            cleanUpFigs = onCleanup(@() close('all', 'force'));

            res = HERA.test.TestHelper.runQuiet(@() HERA.run_ranking(ui));
            clear cleanUpFigs cleanUpDiary;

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

        function test_LexicographicModesEndToEnd(testCase)
            % TEST_LEXICOGRAPHICMODESENDTOEND - Full-pipeline verification of M1_M3B and M1_M3B_M3B.
            % Validates end-to-end execution with full reports, Sankey stages, CSV logs,
            % JSON export, sensitivity permutations, and power analysis.

            originalLog = get(0, 'DiaryFile');
            originalState = get(0, 'Diary');
            cleanUpDiary = onCleanup(@() HERA.test.SystemTests.restoreDiary(originalState, originalLog));
            n = 25;

            % --- Part A: 2-Metric M1_M3B (Full Cluster Resolution + Reports + CSV/JSON + Sankey) ---
            m1_a = HERA.test.TestHelper.generate_exact_data(n, [1.00, 0.99, 0.98], 0.0);
            m2_a = HERA.test.TestHelper.generate_exact_data(n, [5.0, 15.0, 25.0], 1.0);
            outA = fullfile(testCase.tempDir, 'Lex2M');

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

            resA = HERA.test.TestHelper.runQuiet(@() HERA.run_ranking(uiA));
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
            tmpPlotA = fullfile(testCase.tempDir, 'SankeyCheckA'); mkdir(tmpPlotA);
            hSankeyA = HERA.test.TestHelper.runQuiet(@() HERA.plot.sankey_diagram(resA, sharedA, stylesA, lang, tmpPlotA));
            cleanFigA = onCleanup(@() close(hSankeyA(isgraphics(hSankeyA))));
            axA = findall(hSankeyA, 'Type', 'axes');
            testCase.verifyEqual(axA(1).XTick, [1, 2], 'M1_M3B Sankey must render 2 stages');
            testCase.verifyTrue(contains(string(axA(1).XTickLabel{2}), "Cluster Tie-break"));
            clear cleanFigA;

            % --- Part B: 3-Metric M1_M3B_M3B (Two-Level Lexicographic + Reports + CSV/JSON + Sankey) ---
            m1_b = HERA.test.TestHelper.generate_exact_data(n, [30.00, 10.04, 10.03, 10.02, 10.01], 0.001);
            m2_b = HERA.test.TestHelper.generate_exact_data(n, [ 5.00, 10.02, 10.01, 20.02, 20.01], 0.001);
            m3_b = HERA.test.TestHelper.generate_exact_data(n, [ 5.00, 50.00, 70.00, 10.00, 30.00], 0.5);
            outB = fullfile(testCase.tempDir, 'Lex3M');

            uiB = uiA;
            uiB.custom_data = {m1_b, m2_b, m3_b};
            uiB.metric_names = {'M1_Acc', 'M2_Prec', 'M3_Speed'};
            uiB.dataset_names = {'A', 'B', 'C', 'D', 'E'};
            uiB.ranking_mode = 'M1_M3B_M3B';
            uiB.output_dir = outB;
            uiB.fixed_d_thresh = [0.2, 0.2, 0.2];
            uiB.fixed_rel_thresh = [0.10, 0.10, 0.10];

            resB = HERA.test.TestHelper.runQuiet(@() HERA.run_ranking(uiB));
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
            stylesB = HERA.design('light', 5, true);
            sharedB = struct('metric_names', {uiB.metric_names}, 'dataset_names', {uiB.dataset_names}, ...
                'num_datasets', 5, 'config', struct('timestamp', 'TestLex3', 'ranking_mode', 'M1_M3B_M3B'));
            tmpPlotB = fullfile(testCase.tempDir, 'SankeyCheckB'); mkdir(tmpPlotB);
            hSankeyB = HERA.test.TestHelper.runQuiet(@() HERA.plot.sankey_diagram(resB, sharedB, stylesB, lang, tmpPlotB));
            cleanFigB = onCleanup(@() close(hSankeyB(isgraphics(hSankeyB))));
            axB = findall(hSankeyB, 'Type', 'axes');
            testCase.verifyEqual(axB(1).XTick, [1, 2, 3], 'M1_M3B_M3B Sankey must render 3 stages');
            testCase.verifyTrue(contains(string(axB(1).XTickLabel{2}), "Cluster Tie-break"));
            testCase.verifyTrue(contains(string(axB(1).XTickLabel{3}), "Cluster Tie-break"));
            clear cleanFigB;

            clear cleanUpDiary;
        end

        function test_PooledModeEndToEnd(testCase)
            % TEST_POOLEDMODEENDTOEND - Full-pipeline verification of non-hierarchical M1_POOLED.
            % Validates end-to-end execution across 3 metrics with full reports, dedicated
            % Pooled_Ranking barplot, auto-disabled sensitivity analysis, skipped Sankey,
            % Cluster-Bootstrap rank stability, Power Analysis, CSV logs, and JSON export.

            originalLog = get(0, 'DiaryFile');
            originalState = get(0, 'Diary');
            cleanUpDiary = onCleanup(@() HERA.test.SystemTests.restoreDiary(originalState, originalLog));
            cleanUpFigs = onCleanup(@() close('all', 'force'));

            n = 25;
            m1 = HERA.test.TestHelper.generate_exact_data(n, [50.0, 10.02, 10.01, 10.00], 0.001);
            m2 = HERA.test.TestHelper.generate_exact_data(n, [ 5.0, 40.02, 40.01, 20.00], 0.001);
            m3 = HERA.test.TestHelper.generate_exact_data(n, [20.0, 30.00, 10.00,  5.00], 0.5);
            outDir = fullfile(testCase.tempDir, 'Pooled3M');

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

            res = HERA.test.TestHelper.runQuiet(@() HERA.run_ranking(ui));
            clear cleanUpFigs cleanUpDiary;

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

        function test_PrepareDataToStage1EndToEnd(testCase)
            % TEST_PREPAREDATATOSTAGE1ENDTOEND - Full Aggregate-then-Rank workflow (M = 5 metrics -> Stage 1 'M1').
            % Verifies HERA.prepare_data (JSON batch config with mixed polarities and custom thresholds)
            % feeding directly into HERA.run_ranking(..., 'ranking_mode', 'M1') for both N = 3 and N = 6,
            % including threshold bootstrap, BCa CI, ranking bootstrap, power analysis, and PDF reports.

            originalLog = get(0, 'DiaryFile');
            originalState = get(0, 'Diary');
            cleanUpDiary = onCleanup(@() HERA.test.SystemTests.restoreDiary(originalState, originalLog));
            cleanUpFigs = onCleanup(@() close('all', 'force'));

            % --- Part A: N = 3 candidates across M = 5 metrics (File Mode -> JSON -> Stage 1 'M1' with reports) ---
            n = 30;
            rng(2026);
            subj_ids = string(arrayfun(@(k) sprintf('S%02d', k), 1:n, 'UniformOutput', false)');
            names3 = {'Balanced_A', 'TradeOff_B', 'Weak_C'};
            m_names = {'Accuracy', 'F1_Score', 'Calibration', 'Latency_ms', 'Memory_MB'};

            inDir3 = fullfile(testCase.tempDir, 'Prep5M_N3_In');
            prepOut3 = fullfile(testCase.tempDir, 'Prep5M_N3_Out');
            rankOut3 = fullfile(testCase.tempDir, 'Prep5M_N3_Rank');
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

            prepJson3 = fullfile(testCase.tempDir, 'prep_n3.json');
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
            ui3.num_workers = 1;
            ui3.reproducible = true;
            ui3.seed = 42;
            ui3.check_updates = false;
            ui3.manual_B_thr = 30;
            ui3.manual_B_ci = 40;
            ui3.manual_B_rank = 30;

            res3 = HERA.test.TestHelper.runQuiet(@() HERA.run_ranking(ui3));
            testCase.verifyEqual(res3.final_order(1), 1, 'Balanced_A must achieve Rank 1 via soft-veto composite');
            testCase.verifyEqual(res3.final_order(end), 3, 'Weak_C must achieve Rank 3');
            testCase.verifyTrue(all(isfinite(res3.rel_vals_all), 'all'));
            testCase.verifyTrue(all(isfinite(res3.d_vals_all), 'all'));

            runDirs3 = dir(fullfile(rankOut3, 'Ranking_*'));
            testCase.verifyNotEmpty(runDirs3);
            runDir3 = fullfile(rankOut3, runDirs3(1).name);
            testCase.verifyNotEmpty(dir(fullfile(runDir3, 'PDF', 'Ranking_Report_*.pdf')));
            testCase.verifyNotEmpty(dir(fullfile(runDir3, 'Final_Report_*.pdf')));

            % --- Part B: N = 6 candidates across M = 5 metrics (In-Memory -> Stage 1 'M1') ---
            rng(2027);
            n6 = 25;
            offsets6 = [5.0, 4.0, 3.0, 2.0, 1.0, 0.0];
            mats6 = arrayfun(@(k) randn(n6, 6) * 0.4 + offsets6, 1:5, 'UniformOutput', false);
            mats6{4} = -mats6{4}; % Invert metric 4 so Direction = -1 restores monotonic ordering
            [C6, diag6] = HERA.prepare_data(struct( ...
                'custom_data', {mats6}, 'directions', [1, 1, 1, -1, 1], 'quiet', true));
            testCase.verifyEqual(size(C6), [n6, 6]);
            testCase.verifyEqual(diag6.num_datasets, 6);

            ui6 = ui3;
            ui6 = rmfield(ui6, {'folderPath', 'fileType'});
            ui6.custom_data = {C6};
            ui6.metric_names = {'Composite_6N'};
            ui6.dataset_names = {'M1', 'M2', 'M3', 'M4', 'M5', 'M6'};
            ui6.output_dir = fullfile(testCase.tempDir, 'Prep5M_N6_Rank');
            ui6.create_reports = false;
            ui6.run_power_analysis = false;

            res6 = HERA.test.TestHelper.runQuiet(@() HERA.run_ranking(ui6));
            clear cleanUpFigs cleanUpDiary;

            testCase.verifyEqual(res6.final_order(:)', 1:6, 'Stage 1 M1 on prepared 6-candidate composite must recover exact order 1..6');
        end
    end
end
