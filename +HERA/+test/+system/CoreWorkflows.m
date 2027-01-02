classdef CoreWorkflows
    % COREWORKFLOWS - End-to-End System Tests for Core HERA Usage Modes
    %
    % Description:
    %   Verifies HERA's foundational end-to-end execution workflows across Developer
    %   Mode (in-memory API), Batch Mode (JSON config), NaN robustness, quiet report
    %   generation / CSV parity, and Subject-ID alignment rejection.
    %   Invoked by the master orchestrator +HERA/+test/SystemTests.m.
    %
    % Scope:
    %   - Developer Mode (Direct API call with matrices)
    %   - Batch Mode (JSON config via HERA.start_ranking)
    %   - NaN Robustness (Missing data handling in Developer Mode)
    %   - Quiet Report Generation & Output Integrity (metadata stripping, CSV parity)
    %   - Subject-ID Alignment Validation across metric CSV files
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_DeveloperMode(testCase, tempDir)
            % Case: Developer Mode (Direct API Call)
            % Description: Simulates a user calling HERA.run_ranking(userInput) directly with matrices.

            fprintf('\n[SystemTest] Developer Mode (Direct API)...\n');

            %% 1. Prepare Mock Data (2 Metrics, 5 Methods, N=20)
            rng(123);
            m1 = randn(20, 5) + [1, 2, 3, 4, 5]; % Clear signal
            m2 = randn(20, 5);                   % Noise
            custom_data = {m1, m2};

            %% 2. Setup User Input Struct
            userInput = struct();
            userInput.custom_data = custom_data;
            userInput.metric_names = {'Signal', 'Noise'};
            userInput.dataset_names = {'M1', 'M2', 'M3', 'M4', 'M5'};
            userInput.ranking_mode = 'M1_M2';
            userInput.output_dir = fullfile(tempDir, 'DevOutput');
            userInput.create_reports = false; % Speed up test
            userInput.reproducible = true;
            userInput.seed = 123;
            userInput.plot_theme = 'light';
            userInput.language = 'en';
            userInput.check_updates = false;
            userInput.num_workers = 'auto';
            userInput.manual_B_thr = 30;
            userInput.manual_B_ci = 30;
            userInput.manual_B_rank = 20;

            %% 3. Run Ranking (Preserving Outer Diary)
            results = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.run_ranking(userInput));

            %% 4. Verify Output Structure & Expected Hierarchy
            testCase.verifyTrue(isfield(results, 'final_rank'), 'Results missing final_rank');
            testCase.verifyTrue(isfield(results, 'd_vals_all'), 'Results missing d_vals_all');

            % Strong M1 signal dictates order (M2 is noise)
            expected_order = [5, 4, 3, 2, 1];
            testCase.verifyEqual(length(results.final_rank), 5, 'Rank length mismatch');
            testCase.verifyEqual(results.final_rank(:), expected_order(:), 'Final rank order does not match expected hierarchy');
        end

        function test_BatchMode(testCase, tempDir)
            % Case: Batch Mode (JSON Config)
            % Description: Simulates HERA.start_ranking('configFile', 'path/to/config.json')
            %              and verifies exported CSV/JSON outputs and config overrides.

            fprintf('\n[SystemTest] Batch Mode (JSON Config)...\n');

            %% 1. Create Dummy Data Files (Standard HERA CSV with Shared Subject_ID & Clear Signal)
            dataDir = fullfile(tempDir, 'Data');
            mkdir(dataDir);
            rng(42);
            subj_ids = arrayfun(@(i) sprintf('S%02d', i), (1:20)', 'UniformOutput', false);
            m1_data = randn(20, 3) + [1, 4, 8]; % Clear D3 > D2 > D1 signal
            m2_data = randn(20, 3);             % Pure noise
            T1 = table(subj_ids, m1_data(:,1), m1_data(:,2), m1_data(:,3), 'VariableNames', {'Subject_ID', 'D1', 'D2', 'D3'});
            T2 = table(subj_ids, m2_data(:,1), m2_data(:,2), m2_data(:,3), 'VariableNames', {'Subject_ID', 'D1', 'D2', 'D3'});
            writetable(T1, fullfile(dataDir, 'Metric1.csv'));
            writetable(T2, fullfile(dataDir, 'Metric2.csv'));

            outputDir = fullfile(tempDir, 'BatchOutput');

            %% 2. Create JSON Config
            configStruct.userInput.folderPath = dataDir;
            configStruct.userInput.fileType = '.csv';
            configStruct.userInput.metric_names = {'Metric1', 'Metric2'};
            configStruct.userInput.ranking_mode = 'M1_M2';
            configStruct.userInput.output_dir = outputDir;
            configStruct.userInput.create_reports = false;
            configStruct.userInput.reproducible = true;
            configStruct.userInput.seed = 42;
            configStruct.userInput.num_workers = 'auto'; % Reuse active parallel pool
            configStruct.userInput.check_updates = false;
            configStruct.userInput.manual_B_thr = 30;
            configStruct.userInput.manual_B_ci = 30;
            configStruct.userInput.manual_B_rank = 20;
            configStruct.userInput.bootstrap_seed_offset = 5000; % Test override of default offset

            jsonPath = fullfile(tempDir, 'config.json');
            writelines(string(jsonencode(configStruct)), jsonPath);

            %% 3. Call start_ranking in Batch Mode
            T = HERA.test.TestHelper.captureOutputPreserveDiary(@() HERA.start_ranking('configFile', jsonPath));

            %% 4. Verify Output Files, Ranking Correctness & Config Override Persistence
            dirs = dir(fullfile(outputDir, 'Ranking_*'));
            testCase.verifyNotEmpty(dirs, 'No results folder created (Ranking_*)');

            if ~isempty(dirs)
                resFolder = fullfile(outputDir, dirs(1).name, 'Output');
                resFiles = dir(fullfile(resFolder, 'results_*.csv'));
                dataFiles = dir(fullfile(resFolder, 'data_*.json'));

                testCase.verifyNotEmpty(resFiles, 'results_*.csv missing');
                testCase.verifyNotEmpty(dataFiles, 'data_*.json missing');

                if ~isempty(dataFiles)
                    dataJson = jsondecode(fileread(fullfile(resFolder, dataFiles(1).name)));
                    testCase.verifyEqual(dataJson.results.final_rank(:), [3; 2; 1], ...
                        'Batch mode data_*.json final_rank must match D3 > D2 > D1 signal hierarchy');
                end

                if ~isempty(resFiles)
                    Tres = readtable(fullfile(resFolder, resFiles(1).name), 'VariableNamingRule', 'preserve');
                    testCase.verifyEqual(height(Tres), 3, 'results_*.csv must contain all 3 candidates');
                    testCase.verifyEqual(string(Tres{:, 2}), ["D3"; "D2"; "D1"], ...
                        'results_*.csv must list ranked candidates in D3, D2, D1 order');
                end

                outputConfigPath = fullfile(outputDir, dirs(1).name, 'configuration.json');
                testCase.verifyTrue(isfile(outputConfigPath), 'Output configuration.json missing');

                if isfile(outputConfigPath)
                    savedConfigText = fileread(outputConfigPath);
                    savedConfigStruct = jsondecode(savedConfigText);

                    testCase.verifyTrue(isfield(savedConfigStruct.userInput, 'bootstrap_seed_offset'), ...
                        'bootstrap_seed_offset was not saved to output configuration.json');
                    testCase.verifyEqual(savedConfigStruct.userInput.bootstrap_seed_offset, 5000, ...
                        'bootstrap_seed_offset override was not applied correctly');
                end
            else
                fprintf('\n[DEBUG] Captured Output from start_ranking:\n%s\n', T);
            end
        end

        function test_NaN_Robustness(testCase, tempDir)
            % Case: NaN Robustness (Developer Mode)
            % Description: Verifies that the pipeline handles missing data (NaNs) gracefully
            %              and produces the expected ranking without NaN effect sizes.

            fprintf('\n[SystemTest] NaN Robustness Check...\n');

            %% 1. Prepare Mock Data (1 Metric, 3 Methods)
            rng(999);
            n = 50;

            mA = randn(n, 1) + 5; % Method A: Strong Signal (Mean +5), Valid Data -> Rank 1
            mB = randn(n, 1) + 2; % Method B: Medium Signal (Mean +2), 20% NaNs -> Rank 2
            idx_nan = randperm(n, round(n * 0.2));
            mB(idx_nan) = NaN;
            mC = randn(n, 1);     % Method C: Noise (Mean 0), Valid Data -> Rank 3

            custom_data = {[mA, mB, mC]};

            %% 2. Setup User Input
            userInput = struct();
            userInput.custom_data = custom_data;
            userInput.metric_names = {'SignalMetric'};
            userInput.dataset_names = {'MethodA', 'MethodB', 'MethodC'};
            userInput.ranking_mode = 'M1'; % Single-metric run
            userInput.output_dir = fullfile(tempDir, 'NaNOutput');
            userInput.create_reports = false;
            userInput.reproducible = true;
            userInput.seed = 123;
            userInput.language = 'en';
            userInput.check_updates = false;
            userInput.num_workers = 'auto';
            userInput.manual_B_thr = 30;
            userInput.manual_B_ci = 30;
            userInput.manual_B_rank = 20;

            %% 3. Run Ranking
            try
                results = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.run_ranking(userInput));
            catch ME
                testCase.verifyFail(['Ranking failed with NaNs: ' ME.message]);
                return;
            end

            %% 4. Verify Results
            expected_order = [1; 2; 3];
            testCase.verifyEqual(results.final_rank(:), expected_order, ...
                'Ranking order incorrect despite signal strength (NaN handling issue?)');
            testCase.verifyFalse(any(isnan(results.d_vals_all(:))), 'Final effect sizes contain NaNs');
        end

        function test_QuietReports_And_OutputIntegrity(testCase, tempDir)
            % Case: Quiet Report Generation & Output Integrity
            % Description: Verifies quiet report generation, Row 1 primary hierarchy in
            %              selected_permutations, stripping of in-memory custom_data from
            %              config exports, and exact log_*.csv column parity.

            fprintf('\n[SystemTest] Quiet Reports & Output Integrity...\n');

            %% 1. Prepare Mock Data (2 Metrics, 3 Methods, N=15)
            rng(77);
            m1 = randn(15, 3) + [3, 2, 1];
            m2 = randn(15, 3) + [1, 2, 3];

            %% 2. Setup User Input with quiet_mode + create_reports Enabled
            userInput = struct();
            userInput.custom_data = {m1, m2};
            userInput.metric_names = {'M1', 'M2'};
            userInput.dataset_names = {'A', 'B', 'C'};
            userInput.ranking_mode = 'M1_M2';
            userInput.output_dir = fullfile(tempDir, 'QuietReportOut');
            userInput.create_reports = true;
            userInput.quiet_mode = true;
            userInput.create_csvs = true;
            userInput.run_sensitivity_analysis = true;
            userInput.run_power_analysis = false;
            userInput.manual_B_thr = 30;
            userInput.manual_B_ci = 30;
            userInput.manual_B_rank = 20;
            userInput.num_workers = 'auto';
            userInput.check_updates = false;
            userInput.reproducible = true;
            userInput.seed = 123;

            %% 3. Run Ranking
            results = HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.run_ranking(userInput));

            %% 4. Verify Output Metadata & CSV Column Parity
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

        function test_SubjectIdMismatch(testCase, tempDir)
            % Case: Subject-ID Alignment Validation
            % Description: Verifies that metric CSV files with misaligned subject IDs in
            %              column 1 are rejected cleanly before paired statistical tests run.

            fprintf('\n[SystemTest] Subject-ID Alignment Validation...\n');

            %% 1. Create Metric CSVs with Permuted Subject IDs
            dataDir = fullfile(tempDir, 'MismatchData');
            mkdir(dataDir);
            T1 = table({'S1'; 'S2'; 'S3'; 'S4'; 'S5'}, [1;2;3;4;5], [5;4;3;2;1], 'VariableNames', {'Subject_ID', 'D1', 'D2'});
            T2 = table({'S2'; 'S1'; 'S3'; 'S4'; 'S5'}, [1;2;3;4;5], [5;4;3;2;1], 'VariableNames', {'Subject_ID', 'D1', 'D2'});
            writetable(T1, fullfile(dataDir, 'M1.csv'));
            writetable(T2, fullfile(dataDir, 'M2.csv'));

            %% 2. Setup User Input
            userInput = struct();
            userInput.folderPath = dataDir;
            userInput.fileType = '.csv';
            userInput.metric_names = {'M1', 'M2'};
            userInput.ranking_mode = 'M1_M2';
            userInput.output_dir = fullfile(tempDir, 'MismatchOut');
            userInput.create_reports = false;
            userInput.quiet_mode = true;
            userInput.num_workers = 'auto';
            userInput.check_updates = false;

            %% 3. Verify InvalidData Error Is Raised and Logged Before Diary Close
            [mismatch_txt, mismatch_err] = HERA.test.TestHelper.captureOutputPreserveDiary( ...
                @() run_expecting_error(@() HERA.run_ranking(userInput)));
            testCase.verifyNotEmpty(mismatch_err, 'Subject-ID mismatch must raise an error');
            if ~isempty(mismatch_err)
                testCase.verifyEqual(mismatch_err.identifier, 'HERA:RunRanking:InvalidData');
            end
            testCase.verifyTrue(contains(mismatch_txt, 'HERA:RunRanking:InvalidData'), ...
                'run_ranking must log the error details into its active diary before cleanup');
        end

    end
end

function err_out = run_expecting_error(fn)
% RUN_EXPECTING_ERROR - Invokes fn and returns the caught MException without unwinding evalc.
    err_out = [];
    try
        fn();
    catch ME
        err_out = ME;
    end
end
