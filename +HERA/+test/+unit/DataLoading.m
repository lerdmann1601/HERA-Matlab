classdef DataLoading
    % DATALOADING - Unit Test Cases for HERA.load_data and Localization Loading
    %
    % Description:
    %   Provides modular unit tests for data ingestion (.xlsx/.csv, mixed cell/string
    %   NaN parsing), localization loading (HERA.get_language), and file-based /
    %   in-memory validation guards.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - get_language: Localization JSON loading integrity
    %   - load_data: .xlsx import with NaN, mixed CSV NA/NaN string token parsing
    %   - load_data guards: Non-numeric CSV, column/subject/dataset count mismatches,
    %     in-memory Inf/dimension/name guards, and disjoint zero-overlap pair abort
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_load_data_excel_and_mixed_csv(testCase, lang)
            % Case: Data Loading (.xlsx & Mixed Cell CSV Parsing) + Localization Check
            % Description: Verifies HERA.get_language integrity, valid Excel ingestion with
            %              embedded NaN, and CSV parsing with string "NA"/"NaN" tokens.

            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmp_dir = fixture.Folder;

            %% 1. Localization Sanity Check
            loaded_lang = HERA.get_language();
            testCase.verifyTrue(isfield(loaded_lang, 'load_data') && isfield(loaded_lang, 'output'));

            %% 2. Valid Excel (.xlsx) Import with Embedded Missing Value (NaN)
            subj = arrayfun(@(i) sprintf('P%02d', i), (1:10)', 'UniformOutput', false);
            m1 = [(1:10)', (2:11)', (3:12)'];
            m2 = [(10:-1:1)', (11:-1:2)', (12:-1:3)'];
            m1(1, 2) = NaN; % 90% valid pairs -> passes default 80% threshold
            T1 = table(subj, m1(:, 1), m1(:, 2), m1(:, 3), 'VariableNames', {'Subject_ID', 'Alpha', 'Beta', 'Gamma'});
            T2 = table(subj, m2(:, 1), m2(:, 2), m2(:, 3), 'VariableNames', {'Subject_ID', 'Alpha', 'Beta', 'Gamma'});
            writetable(T1, fullfile(tmp_dir, 'M1.xlsx'));
            writetable(T2, fullfile(tmp_dir, 'M2.xlsx'));

            ui_xlsx = struct('folderPath', tmp_dir, 'fileType', '.xlsx', ...
                'metric_names', {{'M1', 'M2'}}, 'non_interactive', true, 'quiet_mode', true);
            [ok, all_d, ds_names, n_sub, n_ds, pairs] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_xlsx, lang));
            testCase.verifyTrue(ok, 'Valid .xlsx files must load cleanly');
            testCase.verifyEqual(numel(all_d), 2);
            testCase.verifyEqual(ds_names, {'Alpha', 'Beta', 'Gamma'});
            testCase.verifyEqual(n_sub, 10);
            testCase.verifyEqual(n_ds, 3);
            testCase.verifyEqual(size(pairs), [3, 2]);

            %% 3. CSV with String "NA"/"N/A"/"NaN" Tokens (Mixed Double+Cell Column Extraction)
            csv_dir = fullfile(tmp_dir, 'mixed_csv');
            mkdir(csv_dir);
            csv_lines = [ ...
                "Subject_ID,A,B,C"; ...
                "S1,10,NA,30"; ...
                "S2,11,21,31"; ...
                "S3,12,22,NaN"; ...
                "S4,13,23,N/A"; ...
                "S5,14,24,34"; ...
                "S6,15,25,35"];
            writelines(csv_lines, fullfile(csv_dir, 'M1.csv'));
            ui_cell = struct('folderPath', csv_dir, 'fileType', '.csv', ...
                'metric_names', {{'M1'}}, 'non_interactive', true, 'quiet_mode', true, ...
                'min_data_completeness', 0.95); % Triggers low-completeness warning path cleanly
            [ok_cell, d_cell] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_cell, lang));
            testCase.verifyTrue(ok_cell, 'CSV with string NA/N/A/NaN cells must parse cleanly');
            testCase.verifyTrue(isnan(d_cell{1}(1, 2)) && isnan(d_cell{1}(3, 3)) && isnan(d_cell{1}(4, 3)));
        end

        function test_load_data_file_and_in_memory_guards(testCase, lang)
            % Case: Data Loading File-Based & In-Memory Validation Guards
            % Description: Exercises rejection guards for non-numeric CSV columns,
            %              inconsistent column names/subject counts/< 2 datasets,
            %              auto-generated names, Inf, metric/dimension/name mismatches,
            %              and zero-overlap disjoint NaN pairs.

            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmp_dir = fixture.Folder;

            subj = arrayfun(@(i) sprintf('P%02d', i), (1:10)', 'UniformOutput', false);
            m1 = [(1:10)', (2:11)', (3:12)'];
            m2 = [(10:-1:1)', (11:-1:2)', (12:-1:3)'];
            T1 = table(subj, m1(:, 1), m1(:, 2), m1(:, 3), 'VariableNames', {'Subject_ID', 'Alpha', 'Beta', 'Gamma'});
            T2 = table(subj, m2(:, 1), m2(:, 2), m2(:, 3), 'VariableNames', {'Subject_ID', 'Alpha', 'Beta', 'Gamma'});
            writetable(T1, fullfile(tmp_dir, 'M1.xlsx'));

            ui_xlsx = struct('folderPath', tmp_dir, 'fileType', '.xlsx', ...
                'metric_names', {{'M1', 'M2'}}, 'non_interactive', true, 'quiet_mode', true);

            %% 1. CSV with Non-Numeric Text Column (Both All-String & Mixed Double+Cell) Must Fail Gracefully
            bad_csv_dir = fullfile(tmp_dir, 'bad_csv');
            mkdir(bad_csv_dir);
            writelines(["Subject_ID,A,B"; "S1,10,abc"; "S2,11,def"; "S3,12,ghi"], fullfile(bad_csv_dir, 'M1.csv'));
            ui_bad_str = struct('folderPath', bad_csv_dir, 'fileType', '.csv', ...
                'metric_names', {{'M1'}}, 'non_interactive', true, 'quiet_mode', true);
            [ok_bad_str] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_bad_str, lang));
            testCase.verifyFalse(ok_bad_str, 'Non-numeric CSV column must be rejected');

            writelines(["Subject_ID,A,B"; "S1,10,bad_text"; "S2,11,21"; "S3,12,22"], fullfile(bad_csv_dir, 'M1_mixed.csv'));
            ui_bad_mixed = struct('folderPath', bad_csv_dir, 'fileType', '.csv', ...
                'metric_names', {{'M1_mixed'}}, 'non_interactive', true, 'quiet_mode', true);
            [ok_bad_mixed] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_bad_mixed, lang));
            testCase.verifyFalse(ok_bad_mixed, 'Mixed numeric + bad_text CSV column must be rejected cleanly');

            %% 2. File-Based Consistency Guards (Columns, Subject Count, < 2 Datasets)
            T2_bad_col = table(subj, m2(:, 1), m2(:, 2), m2(:, 3), 'VariableNames', {'Subject_ID', 'Alpha', 'WRONG', 'Gamma'});
            writetable(T2_bad_col, fullfile(tmp_dir, 'M2_BadCol.xlsx'));
            ui_bad_col = ui_xlsx; ui_bad_col.metric_names = {'M1', 'M2_BadCol'};
            [ok_col] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_bad_col, lang));
            testCase.verifyFalse(ok_col, 'Mismatched dataset column names must fail');

            T2_short = T2(1:8, :);
            writetable(T2_short, fullfile(tmp_dir, 'M2_Short.xlsx'));
            ui_short = ui_xlsx; ui_short.metric_names = {'M1', 'M2_Short'};
            [ok_short] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_short, lang));
            testCase.verifyFalse(ok_short, 'Mismatched subject counts across files must fail');

            T_one_col = table(subj, m1(:, 1), 'VariableNames', {'Subject_ID', 'OnlyOne'});
            writetable(T_one_col, fullfile(tmp_dir, 'OneCol.xlsx'));
            ui_one = ui_xlsx; ui_one.metric_names = {'OneCol'};
            [ok_one] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_one, lang));
            testCase.verifyFalse(ok_one, 'File with < 2 datasets must fail');

            %% 3. In-Memory Guards & Disjoint NaN Pair Abort
            ui_mem = struct('custom_data', {{rand(8, 3)}}, 'metric_names', {{'M1'}}, 'quiet_mode', true);
            [ok_mem, ~, gen_names] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_mem, lang));
            testCase.verifyTrue(ok_mem);
            testCase.verifyEqual(gen_names, {'D1', 'D2', 'D3'}, 'Missing dataset_names must auto-generate D1..DN');

            ui_mem_inf = ui_mem; ui_mem_inf.custom_data = {{[1 Inf; 2 3]}};
            [ok_inf] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_mem_inf, lang));
            testCase.verifyFalse(ok_inf, 'In-memory Inf values must be rejected');

            ui_mem_mismatch = ui_mem; ui_mem_mismatch.metric_names = {'M1', 'M2'};
            [ok_mm] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_mem_mismatch, lang));
            testCase.verifyFalse(ok_mm, 'In-memory metric count mismatch must be rejected');

            ui_mem_dim = struct('custom_data', {{rand(8, 3), rand(7, 3)}}, 'metric_names', {{'M1', 'M2'}}, 'quiet_mode', true);
            [ok_dim] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_mem_dim, lang));
            testCase.verifyFalse(ok_dim, 'In-memory inconsistent dimensions must be rejected');

            ui_mem_names = ui_mem; ui_mem_names.dataset_names = {'OnlyOne'};
            [ok_names] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_mem_names, lang));
            testCase.verifyFalse(ok_names, 'In-memory dataset_names length mismatch must be rejected');

            % Disjoint NaN pair (zero overlapping subjects between col 1 and col 2) -> must abort
            disjoint = [1 NaN 5; 2 NaN 6; NaN 3 7; NaN 4 8];
            ui_disjoint = struct('custom_data', {{disjoint}}, 'metric_names', {{'M1'}}, 'quiet_mode', true);
            [ok_disjoint] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(ui_disjoint, lang));
            testCase.verifyFalse(ok_disjoint, 'Pair with 0 overlapping non-NaN subjects must abort load_data');
        end

    end
end
