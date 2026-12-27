classdef DataPreparation
    % DATAPREPARATION - Unit tests for HERA.stats.aggregate_metrics, HERA.prepare_data, and prepare validators.
    %
    % Description:
    %   Verifies mathematical axioms, invariance guarantees, edge-case stability,
    %   JSON/threshold configurability, CSV/XLSX round-trips, and fail-fast guards
    %   for the weight-free multi-metric data preparation pipeline (Aggregate-then-Rank
    %   for Stage 1 'M1').
    %
    % Author: Lukas von Erdmannsdorff

    methods (Static)

        function test_aggregate_metrics_axioms(testCase)
            % Verifies all core mathematical axioms of HERA.stats.aggregate_metrics:
            %   1. Metric-order permutation invariance
            %   2. Candidate-column permutation invariance
            %   3. Subject-row permutation invariance
            %   4. Strictly monotone / scale & outlier invariance
            %   5. Polarity symmetry (Direction = -1 on X == Direction = +1 on -X)
            %   6. Soft-veto protection (balanced beats single-metric collapse despite higher AM)
            %   7. Exact 1.000x top-vs-bottom RelDiff symmetry for both N = 3 and N = 10
            %   8. Strict (exp(-0.5), exp(0.5)) bounds and log-space stability at large M = 25

            rng(42);
            n = 30;
            N = 4;
            M = 5;
            all_data = cell(1, M);
            for m = 1:M
                all_data{m} = randn(n, N) * (10^(m - 3)) + (m * 5) + [0.0, 0.8, 1.6, 2.4];
            end

            [C_ref, diag_ref] = HERA.stats.aggregate_metrics(all_data, 'Quiet', true);
            testCase.verifyEqual(size(C_ref), [n, N]);
            testCase.verifyTrue(all(C_ref(:) > exp(-0.5) & C_ref(:) < exp(0.5)), ...
                'Composite values must stay strictly inside (exp(-0.5), exp(0.5))');
            testCase.verifyEqual(diag_ref.num_metrics, M);

            % 1. Metric permutation invariance
            perm_m = [4, 1, 5, 2, 3];
            C_perm_m = HERA.stats.aggregate_metrics(all_data(perm_m), 'Quiet', true);
            testCase.verifyEqual(C_perm_m, C_ref, 'AbsTol', 1e-12, ...
                'Composite score must be strictly invariant to input metric ordering');

            % 2. Candidate column permutation invariance
            perm_c = [3, 1, 4, 2];
            data_perm_c = cellfun(@(A) A(:, perm_c), all_data, 'UniformOutput', false);
            C_perm_c = HERA.stats.aggregate_metrics(data_perm_c, 'Quiet', true);
            testCase.verifyEqual(C_perm_c, C_ref(:, perm_c), 'AbsTol', 1e-12, ...
                'Composite score must be strictly equivariant to candidate column permutation');

            % 3. Subject row permutation invariance
            perm_r = randperm(n);
            data_perm_r = cellfun(@(A) A(perm_r, :), all_data, 'UniformOutput', false);
            C_perm_r = HERA.stats.aggregate_metrics(data_perm_r, 'Quiet', true);
            testCase.verifyEqual(C_perm_r, C_ref(perm_r, :), 'AbsTol', 1e-12, ...
                'Composite score must be strictly equivariant to subject row permutation');

            % 4. Strictly monotone transformation & scale invariance (affine, asinh, exp on scaled)
            data_mono = { ...
                all_data{1} * 1e6 - 9e5, ...
                asinh(all_data{2} * 3.0), ...
                exp(all_data{3} / 100.0), ...
                (all_data{4} - min(all_data{4}, [], 'all') + 1).^3, ...
                all_data{5} * 1e-4 - 50.0};
            C_mono = HERA.stats.aggregate_metrics(data_mono, 'Quiet', true);
            testCase.verifyEqual(C_mono, C_ref, 'AbsTol', 1e-12, ...
                'Strictly increasing per-metric transformations must leave composite scores identical');

            % 5. Polarity symmetry (numeric and string tokens)
            data_inv = all_data;
            data_inv{2} = -all_data{2};
            data_inv{4} = -all_data{4};
            [C_pol_num, diag_pol] = HERA.stats.aggregate_metrics(data_inv, 'Direction', [1, -1, 1, -1, 1], 'Quiet', true);
            C_pol_str = HERA.stats.aggregate_metrics(data_inv, 'Direction', {'higher', 'lower', 'higher', 'lower', 'higher'}, 'Quiet', true);
            testCase.verifyEqual(C_pol_num, C_ref, 'AbsTol', 1e-12, ...
                'Direction = -1 on -X must exactly match Direction = +1 on X');
            testCase.verifyEqual(C_pol_str, C_ref, 'AbsTol', 1e-12, ...
                'String direction labels must match numeric polarity flags');
            testCase.verifyEqual(diag_pol.direction, [1, -1, 1, -1, 1]);

            % 6. Soft-veto axiom (N = 3, M = 4): Balanced candidate A outperforms single-metric collapse B
            %    even though B dominates 3 of 4 metrics with higher arithmetic mean percentile.
            rng(123);
            n_v = 50;
            X_v = cell(1, 4);
            for m = 1:3
                X_v{m} = [randn(n_v, 1) * 0.5 + 0.8, randn(n_v, 1) * 0.5 + 2.0, randn(n_v, 1) * 0.5 - 0.8];
            end
            X_v{4} = [randn(n_v, 1) * 0.5 + 0.8, randn(n_v, 1) * 0.5 - 2.5, randn(n_v, 1) * 0.5 - 0.2];
            C_veto = HERA.stats.aggregate_metrics(X_v, 'Quiet', true);
            means_veto = mean(C_veto, 1);
            testCase.verifyGreaterThan(means_veto(1), means_veto(2), ...
                'Soft-veto geometric aggregation must prefer balanced candidate A over single-metric-collapse candidate B');
            testCase.verifyGreaterThan(means_veto(2), means_veto(3), ...
                'Trade-off candidate B must still outrank uniformly weak candidate C');

            % 7. Exact top-vs-bottom RelDiff symmetry for both N = 3 and N = 10
            for N_sym = [3, 10]
                n_s = 60;
                base_col = linspace(0.01, 0.99, n_s)';
                mat_sym = zeros(n_s, N_sym);
                for c = 1:N_sym
                    mat_sym(:, c) = (N_sym - c) * 10 + base_col; % Strictly separated rank bands: col 1 highest, col N lowest
                end
                C_sym = HERA.stats.aggregate_metrics({mat_sym, mat_sym, mat_sym, mat_sym}, 'Quiet', true);
                rd_top = HERA.stats.relative_difference(C_sym(:, 1), C_sym(:, 2));
                rd_bot = HERA.stats.relative_difference(C_sym(:, N_sym - 1), C_sym(:, N_sym));
                testCase.verifyEqual(rd_bot / rd_top, 1.0, 'AbsTol', 1e-6, ...
                    sprintf('Top-vs-bottom RelDiff must be 1.000x symmetric at N = %d', N_sym));
            end

            % 8. Large-M log-space stability (M = 25 metrics -> no underflow, finite strictly bounded)
            rng(7);
            data_25 = arrayfun(@(~) randn(20, 3) + [0, 1, 2], 1:25, 'UniformOutput', false);
            C_25 = HERA.stats.aggregate_metrics(data_25, 'Quiet', true);
            testCase.verifyTrue(all(isfinite(C_25), 'all'));
            testCase.verifyTrue(all(C_25(:) > exp(-0.5) & C_25(:) < exp(0.5)));
        end

        function test_aggregate_metrics_edge_cases_and_guards(testCase)
            % Verifies edge-case stability (N=2, n=2, ties, constant metrics, NaN policies,
            % configurable thresholds, Spearman collinearity diagnostics, and fail-fast guards).

            % 1. Minimal dimensions (n = 2, N = 2, M = 2) and discrete ties (Likert data)
            m1_min = [1, 3; 2, 4];
            m2_min = [5, 5; 1, 9];
            [C_min, d_min] = HERA.stats.aggregate_metrics({m1_min, m2_min}, 'Quiet', true);
            testCase.verifyEqual(size(C_min), [2, 2]);
            testCase.verifyTrue(all(isfinite(C_min), 'all'));
            testCase.verifyEqual(d_min.min_pairwise_valid_count, 2);

            % 2. Constant / near-constant metric under customizable ConstantTol -> neutral u = 0.5
            n = 20;
            m_sig = repmat([10, 20, 30], n, 1) + linspace(0, 1, n)';
            m_const = 5.0 + 1e-14 * reshape(1:(n * 3), n, 3); % Within default 1e-12 tolerance
            [C_const, d_const] = HERA.stats.aggregate_metrics({m_sig, m_const}, ...
                'ConstantTol', 1e-12, 'MetricNames', ["Signal", "Flat"], 'Quiet', true);
            testCase.verifyEqual(d_const.constant_metrics, [false, true], ...
                'Near-constant metric within ConstantTol must be flagged constant');
            testCase.verifyTrue(all(isfinite(C_const), 'all'));
            % With strict ConstantTol = 0, tiny noise is treated as non-constant
            [~, d_strict_tol] = HERA.stats.aggregate_metrics({m_sig, m_const}, 'ConstantTol', 0, 'Quiet', true);
            testCase.verifyEqual(d_strict_tol.constant_metrics, [false, false]);

            % 3. Customizable CollinearityThreshold & Spearman correlation matrix
            rng(11);
            base_m = randn(40, 3) + [0, 2, 4];
            dup_m  = base_m + 0.05 * randn(40, 3); % rho ~ 0.99
            orth_m = randn(40, 3);
            [~, d_coll_hi] = HERA.stats.aggregate_metrics({base_m, dup_m, orth_m}, ...
                'CollinearityThreshold', 0.85, 'Quiet', true);
            testCase.verifyEqual(size(d_coll_hi.high_collinearity_pairs, 1), 1);
            testCase.verifyEqual(d_coll_hi.high_collinearity_pairs(1, 1:2), [1, 2]);
            testCase.verifyGreaterThan(d_coll_hi.high_collinearity_pairs(1, 3), 0.95);
            % Raising threshold to 1.0 suppresses the high-collinearity pair
            [~, d_coll_one] = HERA.stats.aggregate_metrics({base_m, dup_m, orth_m}, ...
                'CollinearityThreshold', 1.0, 'Quiet', true);
            testCase.verifyEmpty(d_coll_one.high_collinearity_pairs);

            % Verify non-quiet advisory warnings execute cleanly when Quiet = false
            warnState = warning('off', 'all');
            cleanWarn = onCleanup(@() warning(warnState));
            [~, ~] = HERA.stats.aggregate_metrics({m_sig, m_sig + 1e-6, m_const}, ...
                'CollinearityThreshold', 0.85, 'MinDataCompleteness', 0.95, 'Quiet', false);
            clear cleanWarn;

            % 4. NaNPolicy = 'strict' (common-complete support invariance!)
            a1 = reshape(1:30, 10, 3);
            a2 = reshape(31:60, 10, 3);
            a2(1, 1) = NaN; % Cell (1,1) drops under strict
            [C_s1, d_s1] = HERA.stats.aggregate_metrics({a1, a2}, 'NaNPolicy', 'strict', 'Quiet', true);
            a1_mod = a1;
            a1_mod(1, 1) = 999999; % Mutating dropped cell in Metric 1 must NOT shift ECDF of remaining cells!
            C_s2 = HERA.stats.aggregate_metrics({a1_mod, a2}, 'NaNPolicy', 'strict', 'Quiet', true);
            testCase.verifyTrue(isnan(C_s1(1, 1)));
            testCase.verifyEqual(C_s1, C_s2, 'AbsTol', 1e-12, ...
                'Strict NaNPolicy must rank all metrics on the exact same common-complete cell support');
            testCase.verifyEqual(d_s1.partial_cell_count, 0);

            % 5. NaNPolicy = 'omitnan' with customizable MinValidMetrics, MinDataCompleteness & MinPairwiseSubjects
            b1 = reshape(1:30, 10, 3);
            b2 = reshape(11:40, 10, 3);
            b3 = reshape(21:50, 10, 3);
            b2(1, 1) = NaN; % 2 of 3 valid -> kept with MinValidMetrics = 2, dropped with MinValidMetrics = 3
            b3(2, 1) = NaN;
            b2(2, 1) = NaN; % Only 1 of 3 valid -> dropped with MinValidMetrics = 2
            [C_om2, d_om2] = HERA.stats.aggregate_metrics({b1, b2, b3}, ...
                'NaNPolicy', 'omitnan', 'MinValidMetrics', 2, 'MinDataCompleteness', 0.95, ...
                'MinPairwiseSubjects', 10, 'Quiet', true);
            testCase.verifyFalse(isnan(C_om2(1, 1)), 'Cell with 2/3 valid metrics must be kept when MinValidMetrics = 2');
            testCase.verifyTrue(isnan(C_om2(2, 1)), 'Cell with 1/3 valid metrics must be NaN when MinValidMetrics = 2');
            testCase.verifyEqual(d_om2.partial_cell_count, 1);
            testCase.verifyTrue(d_om2.has_low_sample_pairs);
            testCase.verifyTrue(d_om2.has_low_completeness);

            % 6. Fail-fast guards
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min}), ...
                'HERA:Stats:AggregateMetrics:MinMetrics');
            m_inf = m1_min; m_inf(1, 1) = Inf;
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m_inf, m2_min}), ...
                'HERA:Stats:AggregateMetrics:InvalidData');
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min, randn(3, 2)}), ...
                'HERA:Stats:AggregateMetrics:InconsistentDimensions');
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min, m2_min}, 'Direction', [1, 0]), ...
                'HERA:Stats:AggregateMetrics:InvalidDirection');
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min, m2_min}, 'NaNPolicy', 'invalid'), ...
                'HERA:Stats:AggregateMetrics:InvalidNaNPolicy');
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min, m2_min}, 'CollinearityThreshold', 1.5), ...
                'HERA:Stats:AggregateMetrics:InvalidThreshold');
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min, m2_min}, 'MinDataCompleteness', -0.1), ...
                'HERA:Stats:AggregateMetrics:InvalidThreshold');
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min, m2_min}, 'MinPairwiseSubjects', 0), ...
                'HERA:Stats:AggregateMetrics:InvalidThreshold');
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min, m2_min}, 'ConstantTol', -1), ...
                'HERA:Stats:AggregateMetrics:InvalidThreshold');
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m1_min, m2_min}, 'MinValidMetrics', 3), ...
                'HERA:Stats:AggregateMetrics:InvalidMinValidMetrics');
            % Empty pair guard (col 1 all NaN -> 0 valid paired subjects)
            m_empty_col = m1_min; m_empty_col(:, 1) = NaN;
            testCase.verifyError(@() HERA.stats.aggregate_metrics({m_empty_col, m2_min}, 'Quiet', true), ...
                'HERA:Stats:AggregateMetrics:EmptyPair');
        end

        function test_prepare_data_files_json_and_validators(testCase, lang)
            % Verifies ConfigValidator prepare helpers, centralized defaults, CSV/XLSX round-trips
            % with custom JSON thresholds, report generation, HERA.load_data compatibility,
            % start_ranking('prepare', json) batch dispatch, and input error guards.

            import HERA.start.ConfigValidator
            import HERA.start.Utils

            % 1. Centralized defaults & fill_defaults sentinel preservation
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

            % 2. ConfigValidator prepare helpers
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

            % 3. File-mode CSV & XLSX round-trip with custom JSON thresholds + HERA.load_data verification
            tmpDir = tempname;
            mkdir(tmpDir);
            cleanTmp = onCleanup(@() rmdir(tmpDir, 's'));
            inCsvDir = fullfile(tmpDir, 'csv_in');
            inXlsxDir = fullfile(tmpDir, 'xlsx_in');
            outCsvDir = fullfile(tmpDir, 'csv_out');
            outXlsxDir = fullfile(tmpDir, 'xlsx_out');
            mkdir(inCsvDir); mkdir(inXlsxDir);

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

            % Wrapped JSON config with custom thresholds
            prep_json = fullfile(tmpDir, 'prepare_config.json');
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
            writelines(string(jsonencode(struct('prepareConfig', cfg_obj), 'PrettyPrint', true)), prep_json);

            [C_csv, diag_csv, files_csv] = HERA.prepare_data(prep_json);
            testCase.verifyEqual(size(C_csv), [n, 3]);
            testCase.verifyTrue(isnan(C_csv(3, 2)));
            testCase.verifyEqual(diag_csv.collinearity_threshold, 0.90);
            testCase.verifyEqual(diag_csv.min_data_completeness, 0.75);
            testCase.verifyEqual(diag_csv.min_pairwise_subjects, 5);
            testCase.verifyEqual(diag_csv.constant_tol, 1e-10);
            testCase.verifyTrue(isfile(files_csv.data_file));
            testCase.verifyTrue(isfile(files_csv.report_json));
            testCase.verifyTrue(isfile(files_csv.report_txt));

            % Verify exported CSV loads seamlessly via HERA.load_data for Stage 1 ('M1')
            load_in = struct('folderPath', outCsvDir, 'fileType', '.csv', ...
                'metric_names', {{'Benchmark_Composite'}}, 'ranking_mode', 'M1', ...
                'non_interactive', true, 'quiet_mode', true, 'min_data_completeness', 0.5);
            [is_ok, loaded_data, loaded_names, n_sub, n_ds] = HERA.test.TestHelper.runQuiet(@() HERA.load_data(load_in, lang));
            testCase.verifyTrue(is_ok, 'Exported composite CSV must load cleanly into HERA.load_data');
            testCase.verifyEqual(loaded_names, d_names);
            testCase.verifyEqual([n_sub, n_ds], [n, 3]);
            testCase.verifyEqual(loaded_data{1}, C_csv, 'AbsTol', 1e-10);

            % Verify XLSX round-trip matches CSV bit-for-bit
            cfg_xlsx = cfg_obj;
            cfg_xlsx.folderPath = inXlsxDir;
            cfg_xlsx.fileType = '.xlsx';
            cfg_xlsx.output_dir = outXlsxDir;
            [C_xlsx, ~, files_xlsx] = HERA.prepare_data(cfg_xlsx);
            testCase.verifyEqual(C_xlsx, C_csv, 'AbsTol', 1e-12);
            testCase.verifyTrue(endsWith(files_xlsx.data_file, '.xlsx'));

            % Verify In-Memory mode matches File mode
            cfg_mem = struct('custom_data', {raw_mats}, 'metric_names', {m_names}, ...
                'dataset_names', {d_names}, 'directions', [1, 1, 1, -1, -1], 'quiet', true);
            [C_mem, diag_mem, files_mem] = HERA.prepare_data(cfg_mem);
            testCase.verifyEqual(C_mem, C_csv, 'AbsTol', 1e-12);
            testCase.verifyEqual(diag_mem.source_mode, 'in_memory');
            testCase.verifyEmpty(files_mem.data_file);

            % Verify start_ranking('prepare', jsonPath, 'exitOnComplete', false) dispatch
            outBatchDir = fullfile(tmpDir, 'batch_out');
            cfg_batch = cfg_obj;
            cfg_batch.output_dir = outBatchDir;
            cfg_batch.quiet = false; % Also exercise verbose console reporting & collinearity TXT summary cleanly
            cfg_batch.collinearity_threshold = 0.50;
            prep_batch_json = fullfile(tmpDir, 'prepare_batch.json');
            writelines(string(jsonencode(cfg_batch, 'PrettyPrint', true)), prep_batch_json);
            warnState = warning('off', 'all');
            cleanWarn = onCleanup(@() warning(warnState));
            HERA.test.TestHelper.runQuiet(@() HERA.start_ranking('prepare', prep_batch_json, 'exitOnComplete', false));
            clear cleanWarn;
            testCase.verifyTrue(isfile(fullfile(outBatchDir, 'Benchmark_Composite.csv')));
            txt_report = fileread(fullfile(outBatchDir, 'Benchmark_Composite_preparation_report.txt'));
            testCase.verifyTrue(contains(txt_report, 'Collinearity Check: WARNING'), ...
                'TXT report must record collinearity warning when |rho| >= configured threshold');

            % 4. File-mode fail-fast guards (Subject-ID mismatch & missing file)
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

            % 5. Config-handoff edge cases: string polarity array from JSON, strict boolean parsing,
            %    batch missing output_dir guard, and static lang-key integrity on PrepareWizard.m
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

            bad_bool_cfg = cfg_mem;
            bad_bool_cfg.quiet = 'not_a_bool';
            testCase.verifyError(@() HERA.prepare_data(bad_bool_cfg), 'HERA:PrepareData:InvalidBooleanFlag');

            no_out_cfg = cfg_obj;
            no_out_cfg.output_dir = '';
            no_out_json = fullfile(tmpDir, 'prep_no_out.json');
            writelines(string(jsonencode(no_out_cfg, 'PrettyPrint', true)), no_out_json);
            testCase.verifyError(@() HERA.test.TestHelper.runQuiet( ...
                @() HERA.start_ranking('prepare', no_out_json, 'exitOnComplete', false)), ...
                'HERA:StartRanking:MissingOutputDir');

            % Verify every lang.* key referenced in PrepareWizard.m and prepare_data.m exists in en.json
            % (Skipped when isdeployed, since compiled CTF archives do not expose plaintext .m files.)
            if ~isdeployed
                hera_root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
                wizard_files = { ...
                    fullfile(hera_root, '+start', 'PrepareWizard.m'), ...
                    fullfile(hera_root, 'prepare_data.m'), ...
                    fullfile(hera_root, '+stats', 'aggregate_metrics.m')};
                for wf = 1:numel(wizard_files)
                    src = fileread(wizard_files{wf});
                    refs = unique(regexp(src, 'lang(?:\.[A-Za-z0-9_]+)+', 'match'));
                    prep_refs = unique(regexp(src, 'lang_prep\.[A-Za-z0-9_]+', 'match'));
                    for pr = 1:numel(prep_refs)
                        refs{end + 1} = strrep(prep_refs{pr}, 'lang_prep.', 'lang.prepare_data.'); %#ok<AGROW>
                    end
                    refs = unique(refs);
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

            clear cleanTmp;
        end

    end
end
