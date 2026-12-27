classdef DataPreparationIO
    % DATAPREPARATIONIO - Unit Tests for HERA.prepare_data I/O, Validators & Localization
    %
    % Description:
    %   Verifies centralized prepare defaults, ConfigValidator prepare helpers,
    %   CSV/XLSX/in-memory round-trips with custom JSON thresholds, HERA.load_data
    %   compatibility, start_ranking('prepare', ...) dispatch, strict boolean/polarity
    %   parsing, fail-fast guards, and en.json localization key integrity.
    %   Invoked by the master orchestrator +HERA/+test/UnitTests.m.
    %
    % Scope:
    %   - Centralized defaults.prepare & fill_defaults empty sentinel preservation
    %   - ConfigValidator helpers (nan_policy, polarity, metric_selection_multi, composite_name)
    %   - CSV, JSON, XLSX, in-memory & batch dispatch round-trips + collinearity TXT report
    %   - Fail-fast guards, strict boolean parsing & en.json key integrity (if ~isdeployed)
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_prepare_defaults_and_validators(testCase, lang)
            % Case: Centralized Prepare Defaults & ConfigValidator Prepare Helpers
            % Description: Verifies HERA.default().prepare values, empty sentinel
            %              preservation in Utils.fill_defaults, and all 4 ConfigValidator
            %              prepare helper methods.

            import HERA.start.ConfigValidator
            import HERA.start.Utils

            %% 1. Centralized Defaults & fill_defaults Sentinel Preservation
            defs = HERA.default();
            testCase.verifyTrue(isfield(defs, 'prepare'));
            testCase.verifyEqual(defs.prepare.nan_policy, 'strict');
            testCase.verifyEqual(defs.prepare.collinearity_threshold, 0.85);
            testCase.verifyEqual(defs.prepare.min_data_completeness, defs.min_data_completeness);
            testCase.verifyEqual(defs.prepare.min_pairwise_subjects, 2);
            testCase.verifyEqual(defs.prepare.constant_tol, 1e-12);

            merged_p = Utils.fill_defaults(struct('min_valid_metrics', [], 'directions', [], 'output_file_type', ''), defs.prepare);
            testCase.verifyEmpty(merged_p.min_valid_metrics);
            testCase.verifyEmpty(merged_p.directions);
            testCase.verifyEmpty(merged_p.output_file_type);
            testCase.verifyEqual(merged_p.collinearity_threshold, 0.85);

            %% 2. ConfigValidator Prepare Helpers
            [ok, ~, val] = ConfigValidator.validate_nan_policy('', 'strict', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'strict');
            [ok, ~, val] = ConfigValidator.validate_nan_policy('omitnan', 'strict', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'omitnan');
            [ok, ~, ~] = ConfigValidator.validate_nan_policy('bogus', 'strict', lang);
            testCase.verifyFalse(ok);

            [ok, ~, val] = ConfigValidator.validate_polarity('', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 1);
            [ok, ~, val] = ConfigValidator.validate_polarity('lower', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, -1);
            [ok, ~, ~] = ConfigValidator.validate_polarity('sideways', lang);
            testCase.verifyFalse(ok);

            [ok, ~, val] = ConfigValidator.validate_metric_selection_multi('all', 5, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 1:5);
            [ok, ~, val] = ConfigValidator.validate_metric_selection_multi('1, 3, 5', 5, lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, [1, 3, 5]);
            [ok, ~, ~] = ConfigValidator.validate_metric_selection_multi('2', 5, lang); % < 2 metrics rejected
            testCase.verifyFalse(ok);
            [ok, ~, ~] = ConfigValidator.validate_metric_selection_multi('1, 1', 5, lang); % duplicate rejected
            testCase.verifyFalse(ok);

            [ok, ~, val] = ConfigValidator.validate_composite_name('', 'Composite_Metric', lang);
            testCase.verifyTrue(ok); testCase.verifyEqual(val, 'Composite_Metric');
            [ok, ~, ~] = ConfigValidator.validate_composite_name('../escape', 'Composite_Metric', lang);
            testCase.verifyFalse(ok);
        end

        function test_prepare_data_csv_xlsx_memory_and_batch_roundtrip(testCase, lang)
            % Case: CSV, XLSX, In-Memory & Batch-CLI Round-Trips for HERA.prepare_data
            % Description: Verifies wrapped JSON custom thresholds, HERA.load_data
            %              compatibility, XLSX bit-identity, in-memory parity, and
            %              start_ranking('prepare', json) batch dispatch with collinearity report.

            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmpDir = fixture.Folder;

            [~, inXlsxDir, outCsvDir, outXlsxDir, subj_ids, d_names, m_names, raw_mats, cfg_obj] = ...
                build_prepare_io_fixture(tmpDir);

            %% 1. Wrapped JSON Config with Custom Thresholds (CSV Round-Trip)
            prep_json = fullfile(tmpDir, 'prepare_config.json');
            writelines(string(jsonencode(struct('prepareConfig', cfg_obj), 'PrettyPrint', true)), prep_json);

            [C_csv, diag_csv, files_csv] = HERA.prepare_data(prep_json);
            testCase.verifyEqual(size(C_csv), [numel(subj_ids), 3]);
            testCase.verifyTrue(isnan(C_csv(3, 2)));
            testCase.verifyEqual(diag_csv.collinearity_threshold, 0.90);
            testCase.verifyEqual(diag_csv.min_data_completeness, 0.75);
            testCase.verifyEqual(diag_csv.min_pairwise_subjects, 5);
            testCase.verifyEqual(diag_csv.constant_tol, 1e-10);
            testCase.verifyTrue(isfile(files_csv.data_file));
            testCase.verifyTrue(isfile(files_csv.report_json));
            testCase.verifyTrue(isfile(files_csv.report_txt));

            %% 2. Verify Exported CSV Loads Seamlessly via HERA.load_data for Stage 1 ('M1')
            load_in = struct('folderPath', outCsvDir, 'fileType', '.csv', ...
                'metric_names', {{'Benchmark_Composite'}}, 'ranking_mode', 'M1', ...
                'non_interactive', true, 'quiet_mode', true, 'min_data_completeness', 0.5);
            [is_ok, loaded_data, loaded_names, n_sub, n_ds] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(load_in, lang));
            testCase.verifyTrue(is_ok, 'Exported composite CSV must load cleanly into HERA.load_data');
            testCase.verifyEqual(loaded_names, d_names);
            testCase.verifyEqual([n_sub, n_ds], [numel(subj_ids), 3]);
            testCase.verifyEqual(loaded_data{1}, C_csv, 'AbsTol', 1e-10);

            %% 3. Verify XLSX Round-Trip & In-Memory Mode Match CSV Bit-for-Bit
            cfg_xlsx = cfg_obj;
            cfg_xlsx.folderPath = inXlsxDir;
            cfg_xlsx.fileType = '.xlsx';
            cfg_xlsx.output_dir = outXlsxDir;
            [C_xlsx, ~, files_xlsx] = HERA.prepare_data(cfg_xlsx);
            testCase.verifyEqual(C_xlsx, C_csv, 'AbsTol', 1e-12);
            testCase.verifyTrue(endsWith(files_xlsx.data_file, '.xlsx'));

            cfg_mem = struct('custom_data', {raw_mats}, 'metric_names', {m_names}, ...
                'dataset_names', {d_names}, 'directions', [1, 1, 1, -1, -1], 'quiet', true);
            [C_mem, diag_mem, files_mem] = HERA.prepare_data(cfg_mem);
            testCase.verifyEqual(C_mem, C_csv, 'AbsTol', 1e-12);
            testCase.verifyEqual(diag_mem.source_mode, 'in_memory');
            testCase.verifyEmpty(files_mem.data_file);

            %% 4. Verify start_ranking('prepare', jsonPath, 'exitOnComplete', false) Dispatch
            outBatchDir = fullfile(tmpDir, 'batch_out');
            cfg_batch = cfg_obj;
            cfg_batch.output_dir = outBatchDir;
            cfg_batch.quiet = false; % Also exercise verbose console reporting & collinearity TXT summary cleanly
            cfg_batch.collinearity_threshold = 0.50;
            prep_batch_json = fullfile(tmpDir, 'prepare_batch.json');
            writelines(string(jsonencode(cfg_batch, 'PrettyPrint', true)), prep_batch_json);
            warnState = warning('off', 'all');
            cleanWarn = onCleanup(@() warning(warnState));
            HERA.test.TestHelper.runQuietPreserveDiary(@() HERA.start_ranking('prepare', prep_batch_json, 'exitOnComplete', false));
            clear cleanWarn;
            testCase.verifyTrue(isfile(fullfile(outBatchDir, 'Benchmark_Composite.csv')));
            txt_report = fileread(fullfile(outBatchDir, 'Benchmark_Composite_preparation_report.txt'));
            testCase.verifyTrue(contains(txt_report, 'Collinearity Check: WARNING'), ...
                'TXT report must record collinearity warning when |rho| >= configured threshold');
        end

        function test_prepare_data_guards_bool_parsing_and_lang_keys(testCase, lang)
            % Case: Fail-Fast Guards, Strict String-Boolean Parsing & en.json Key Integrity
            % Description: Verifies SubjectIDMismatch, FileNotFound, JSON string polarities
            %              and strict boolean 'false' parsing, InvalidBooleanFlag,
            %              MissingOutputDir, and static en.json key integrity (if ~isdeployed).

            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tmpDir = fixture.Folder;

            [~, ~, ~, ~, subj_ids, d_names, m_names, raw_mats, cfg_obj] = build_prepare_io_fixture(tmpDir);
            prep_json = fullfile(tmpDir, 'prepare_config.json');
            writelines(string(jsonencode(struct('prepareConfig', cfg_obj), 'PrettyPrint', true)), prep_json);
            C_csv = HERA.prepare_data(prep_json);

            %% 1. File-Mode Fail-Fast Guards (Subject-ID Mismatch & Missing File)
            badDir = fullfile(tmpDir, 'bad_ids');
            mkdir(badDir);
            T1 = [table(subj_ids, 'VariableNames', {'ID'}), array2table(raw_mats{1}, 'VariableNames', d_names)];
            T2 = [table(flipud(subj_ids), 'VariableNames', {'ID'}), array2table(raw_mats{2}, 'VariableNames', d_names)];
            writetable(T1, fullfile(badDir, 'M1.csv'));
            writetable(T2, fullfile(badDir, 'M2.csv'));
            bad_cfg = struct('folderPath', badDir, 'fileType', '.csv', 'metric_names', {{'M1', 'M2'}}, 'quiet', true);
            testCase.verifyError(@() HERA.prepare_data(bad_cfg), 'HERA:PrepareData:SubjectIDMismatch');

            miss_cfg = struct('folderPath', badDir, 'fileType', '.csv', 'metric_names', {{'M1', 'Missing'}}, 'quiet', true);
            testCase.verifyError(@() HERA.prepare_data(miss_cfg), 'HERA:PrepareData:FileNotFound');

            %% 2. JSON String Polarities, Strict Boolean Parsing & Missing Output Dir Guard
            cfg_str_dir = cfg_obj;
            cfg_str_dir.directions = {'higher', 'higher', 'higher', 'lower', 'lower'};
            cfg_str_dir.quiet = 'true';
            cfg_str_dir.save_reports = 'false';
            cfg_str_dir.output_dir = fullfile(tmpDir, 'str_dir_out');
            str_dir_json = fullfile(tmpDir, 'prep_str_dir.json');
            writelines(string(jsonencode(cfg_str_dir, 'PrettyPrint', true)), str_dir_json);
            [C_str_dir, ~, files_str_dir] = HERA.prepare_data(str_dir_json);
            testCase.verifyEqual(C_str_dir, C_csv, 'AbsTol', 1e-12, ...
                'JSON string polarities and string boolean flags must match numeric config exactly');
            testCase.verifyTrue(isfile(files_str_dir.data_file));
            testCase.verifyEmpty(files_str_dir.report_json, ...
                'save_reports = "false" must NOT evaluate true via MATLAB logical("false")');

            cfg_mem = struct('custom_data', {raw_mats}, 'metric_names', {m_names}, ...
                'dataset_names', {d_names}, 'directions', [1, 1, 1, -1, -1], 'quiet', true);
            bad_bool_cfg = cfg_mem;
            bad_bool_cfg.quiet = 'not_a_bool';
            testCase.verifyError(@() HERA.prepare_data(bad_bool_cfg), 'HERA:PrepareData:InvalidBooleanFlag');

            no_out_cfg = cfg_obj;
            no_out_cfg.output_dir = '';
            no_out_json = fullfile(tmpDir, 'prep_no_out.json');
            writelines(string(jsonencode(no_out_cfg, 'PrettyPrint', true)), no_out_json);
            testCase.verifyError(@() HERA.test.TestHelper.runQuietPreserveDiary( ...
                @() HERA.start_ranking('prepare', no_out_json, 'exitOnComplete', false)), ...
                'HERA:StartRanking:MissingOutputDir');

            %% 3. Static en.json Key Integrity Check (Skipped When isdeployed)
            % Compiled CTF archives do not expose plaintext .m files.
            if ~isdeployed
                hera_root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
                wizard_files = { ...
                    fullfile(hera_root, '+start', 'PrepareWizard.m'), ...
                    fullfile(hera_root, 'prepare_data.m'), ...
                    fullfile(hera_root, '+stats', 'aggregate_metrics.m')};
                for wf = 1:numel(wizard_files)
                    src = fileread(wizard_files{wf});
                    base_refs = regexp(src, 'lang(?:\.[A-Za-z0-9_]+)+', 'match');
                    prep_refs = strrep(regexp(src, 'lang_prep\.[A-Za-z0-9_]+', 'match'), ...
                        'lang_prep.', 'lang.prepare_data.');
                    refs = unique([base_refs, prep_refs]);
                    for r = 1:numel(refs)
                        parts = strsplit(refs{r}, '.');
                        cur = lang;
                        for p_idx = 2:numel(parts)
                            testCase.verifyTrue(isstruct(cur) && isfield(cur, parts{p_idx}), ...
                                sprintf('Missing en.json key "%s" referenced in %s', refs{r}, wizard_files{wf}));
                            cur = cur.(parts{p_idx});
                        end
                    end
                end
            end
        end

    end
end

function [inCsvDir, inXlsxDir, outCsvDir, outXlsxDir, subj_ids, d_names, m_names, raw_mats, cfg_obj] = build_prepare_io_fixture(tmpDir)
    % Builds deterministic 5-metric CSV/XLSX input fixtures and custom JSON prepare config.
    inCsvDir = fullfile(tmpDir, 'csv_in');
    inXlsxDir = fullfile(tmpDir, 'xlsx_in');
    outCsvDir = fullfile(tmpDir, 'csv_out');
    outXlsxDir = fullfile(tmpDir, 'xlsx_out');
    mkdir(inCsvDir);
    mkdir(inXlsxDir);

    rng(99);
    n = 15;
    subj_ids = string(arrayfun(@(k) sprintf('Subj_%02d', k), 1:n, 'UniformOutput', false)');
    d_names = {'Method_A', 'Method_B', 'Method_C'};
    m_names = {'Acc', 'F1', 'AUC', 'Latency', 'Memory'};
    raw_mats = cell(1, 5);
    for m = 1:5
        if m <= 3
            raw_mats{m} = randn(n, 3) * 0.4 + [2.0, 1.0, 0.0];
        else
            raw_mats{m} = randn(n, 3) * 0.4 + [1.0, 2.0, 3.0]; % Lower is better
        end
    end
    raw_mats{2}(3, 2) = NaN; % Inject 1 missing value to test NaN round-trip

    for m = 1:5
        T = [table(subj_ids, 'VariableNames', {'Patient_ID'}), array2table(raw_mats{m}, 'VariableNames', d_names)];
        writetable(T, fullfile(inCsvDir, [m_names{m}, '.csv']));
        writetable(T, fullfile(inXlsxDir, [m_names{m}, '.xlsx']));
    end

    cfg_obj = struct();
    cfg_obj.folderPath = inCsvDir;
    cfg_obj.fileType = '.csv';
    cfg_obj.metric_names = m_names;
    cfg_obj.directions = [1, 1, 1, -1, -1];
    cfg_obj.composite_name = 'Benchmark_Composite';
    cfg_obj.output_dir = outCsvDir;
    cfg_obj.nan_policy = 'strict';
    cfg_obj.collinearity_threshold = 0.90;
    cfg_obj.min_data_completeness = 0.75;
    cfg_obj.min_pairwise_subjects = 5;
    cfg_obj.constant_tol = 1e-10;
    cfg_obj.save_reports = true;
    cfg_obj.quiet = true;
end
