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

            [~, results] = evalc('HERA.run_ranking(userInput);');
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
            fid = fopen(jsonPath, 'w');
            fprintf(fid, '%s', jsonencode(configStruct));
            fclose(fid);

            % 3. Call start_ranking in Batch Mode
            % Note: This function has no return, so we check side effects (files created)

            % Save global diary state allowing to restore it automatically
            originalLog = get(0, 'DiaryFile');
            originalState = get(0, 'Diary');
            cleanUpDiary = onCleanup(@() HERA.test.SystemTests.restoreDiary(originalState, originalLog));

            [T] = evalc('HERA.start_ranking(''configFile'', jsonPath);');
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
                [~, results] = evalc('HERA.run_ranking(userInput);');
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

            [~, results] = evalc('HERA.run_ranking(userInput);');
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

            testCase.verifyError(@() HERA.test.SystemTests.runRankingQuiet(userInput), 'HERA:RunRanking:InvalidData');
            clear cleanUpDiary;
        end
    end

    methods (Static)
        function runRankingQuiet(ui) %#ok<INUSD>
            evalc('HERA.run_ranking(ui);');
        end
    end
end
