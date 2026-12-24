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

        function test_LexicographicModesEndToEnd(testCase)
            % TEST_LEXICOGRAPHICMODESENDTOEND - Full-pipeline verification of M1_M3B and M1_M3B_M3B.
            % Validates end-to-end execution with full reports, Sankey stages, CSV logs,
            % JSON export, sensitivity permutations, and power analysis.

            cleanUpDiary = onCleanup(@() diary('off'));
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
    end
end
