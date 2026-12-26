function [composite_matrix, diagnostics, output_files] = prepare_data(inputConfig)
% PREPARE_DATA - Standalone weight-free multi-metric data preparation tool for HERA Stage 1 ('M1').
%
% Syntax:
%   HERA.prepare_data()                                       1. Interactive CLI Wizard
%   [C, diag, files] = HERA.prepare_data('prepare_config.json') 2. JSON Batch Mode
%   [C, diag, files] = HERA.prepare_data(configStruct)          3. Programmatic File or In-Memory Mode
%
% Description:
%   Prepares an arbitrary number of paired benchmark metrics (M >= 2, including M > 3)
%   for single-stage HERA ranking ('M1') via a strictly weight-free, parameter-free
%   "Aggregate-then-Rank" transformation implemented in HERA.stats.aggregate_metrics:
%     1. Polarity alignment (+1 = higher is better, -1 = lower is better).
%     2. Global pooled ECDF mid-ranks per metric on (0, 1) (common complete support under 'strict').
%     3. Unweighted geometric mean in log-space (idempotent soft-veto protection).
%     4. Exponential ratio calibration C_ij = exp(g_ij - 0.5) in (0.6065, 1.6487)
%        ensuring exact top-vs-bottom RelDiff symmetry for N = 3 and N >= 5 alike.
%
%   All diagnostic thresholds (nan_policy, min_valid_metrics, collinearity_threshold,
%   min_data_completeness, min_pairwise_subjects, constant_tol) are sourced from
%   HERA.default().prepare and can be overridden via JSON, config struct, or Manual CLI.
%
% Workflow:
%   1. Resolve configuration source (interactive wizard, JSON file, or MATLAB struct) and merge defaults.
%   2. Load and validate M >= 2 paired metric inputs (In-Memory custom_data or CSV/XLSX files).
%   3. Delegate weight-free ECDF + geometric mean + exp(g - 0.5) aggregation to HERA.stats.aggregate_metrics.
%   4. Export HERA-compatible composite table (.csv/.xlsx) and diagnostic reports (.json & .txt).
%
% Inputs:
%   inputConfig - (Optional) Path to a .json configuration file (accepts top-level keys or
%                 wrapped under 'prepareConfig', 'prepare', or 'userInput'), or a MATLAB struct
%                 supporting either File Mode (folderPath, fileType, metric_names, output_dir)
%                 or In-Memory Mode (custom_data, optional metric_names/dataset_names/subject_ids/output_dir).
%                 Omit or pass empty to launch the interactive CLI wizard.
%
% Outputs:
%   composite_matrix - [n x N] double matrix ready for HERA Stage 1 ('M1').
%   diagnostics      - Struct with full statistical & data-quality diagnostics (Spearman matrix,
%                      collinearity pairs, constant metrics, completeness, thresholds used).
%   output_files     - Struct with paths to exported HERA-ready table and JSON/TXT reports
%                      (empty string fields if no output_dir was specified in In-Memory mode).
%
% Author: Lukas von Erdmannsdorff

    import HERA.start.ConfigValidator
    import HERA.start.Utils

    composite_matrix = [];
    diagnostics = struct();
    output_files = struct('output_dir', '', 'data_file', '', 'report_json', '', 'report_txt', '');

    lang = HERA.get_language();
    prep_defaults = HERA.default().prepare;

    %% 1. Resolve Configuration (Interactive vs. JSON File vs. Struct)
    loaded_config_path = '';
    if nargin == 0 || isempty(inputConfig)
        try
            [cfg, proceed] = HERA.start.PrepareWizard(prep_defaults, lang);
        catch ME
            if strcmp(ME.identifier, 'HERA:UserExit')
                fprintf('\n%s\n', ME.message);
                return;
            end
            rethrow(ME);
        end
        if ~proceed
            return;
        end
    elseif ischar(inputConfig) || (isstring(inputConfig) && isscalar(inputConfig))
        config_path = char(inputConfig);
        if ~exist(config_path, 'file')
            error('HERA:PrepareData:ConfigNotFound', lang.errors.config_file_not_found, config_path);
        end
        loaded_config_path = config_path;
        try
            raw_cfg = jsondecode(fileread(config_path));
        catch ME
            error('HERA:PrepareData:InvalidConfigFile', '%s (%s)', ...
                sprintf(lang.prepare_data.error_invalid_config_file, config_path), ME.message);
        end
        cfg = unwrap_prepare_struct(raw_cfg);
    elseif isstruct(inputConfig) && isscalar(inputConfig)
        cfg = unwrap_prepare_struct(inputConfig);
    else
        error('HERA:PrepareData:InvalidInput', ...
            'Input must be omitted (interactive), a JSON config file path, or a scalar configuration struct.');
    end

    % Preserve custom_data before recursive struct cleaning so cell-of-matrices stays intact.
    has_custom_data = isfield(cfg, 'custom_data') && ~isempty(cfg.custom_data);
    custom_data_raw = {};
    if has_custom_data
        custom_data_raw = cfg.custom_data;
        cfg = rmfield(cfg, 'custom_data');
    end

    % Merge with centralized Single Source of Truth defaults and sanitize types.
    cfg = Utils.fill_defaults(cfg, prep_defaults);
    cfg = Utils.clean_struct(cfg);
    quiet = parse_logical_flag(cfg.quiet, 'quiet');
    save_reports = parse_logical_flag(cfg.save_reports, 'save_reports');
    cfg.quiet = quiet;
    cfg.save_reports = save_reports;

    if ~isempty(loaded_config_path) && ~quiet
        fprintf([lang.prepare_data.loading_config '\n'], loaded_config_path);
    end

    % Validate composite_name early (prevents path traversal or empty stems).
    [name_ok, name_err, composite_name] = ConfigValidator.validate_composite_name( ...
        cfg.composite_name, prep_defaults.composite_name, lang);
    if ~name_ok
        error('HERA:PrepareData:InvalidCompositeName', '%s', name_err);
    end
    cfg.composite_name = composite_name;

    %% 2. Load Input Metrics (In-Memory Mode vs. File Mode)
    if has_custom_data
        source_mode = 'in_memory';
        all_data = custom_data_raw;
        if ~iscell(all_data) || numel(all_data) < 2
            error('HERA:PrepareData:MinMetrics', ...
                'custom_data must be a cell array containing at least 2 numeric matrices (M >= 2).');
        end
        num_metrics = numel(all_data);
        [num_subjects, num_datasets] = size(all_data{1});

        % Metric names
        if isempty(cfg.metric_names)
            metric_names = arrayfun(@(k) sprintf('Metric_%d', k), 1:num_metrics, 'UniformOutput', false);
        else
            metric_names = cellstr(string(cfg.metric_names(:)'));
            if numel(metric_names) ~= num_metrics
                error('HERA:PrepareData:MetricNamesMismatch', ...
                    'metric_names length (%d) must match custom_data length (%d).', numel(metric_names), num_metrics);
            end
        end

        % Dataset names
        if isfield(cfg, 'dataset_names') && ~isempty(cfg.dataset_names)
            dataset_names = cellstr(string(cfg.dataset_names(:)'));
            if numel(dataset_names) ~= num_datasets
                error('HERA:PrepareData:DatasetNamesMismatch', ...
                    'dataset_names length (%d) must match column count (%d).', numel(dataset_names), num_datasets);
            end
        else
            dataset_names = arrayfun(@(k) sprintf('D%d', k), 1:num_datasets, 'UniformOutput', false);
        end

        % Subject IDs & header name
        subject_col_name = 'Subject_ID';
        if isfield(cfg, 'subject_ids') && ~isempty(cfg.subject_ids)
            subject_ids = string(cfg.subject_ids(:));
            if numel(subject_ids) ~= num_subjects
                error('HERA:PrepareData:SubjectIDsMismatch', ...
                    'subject_ids length (%d) must match row count (%d).', numel(subject_ids), num_subjects);
            end
        else
            subject_ids = string(arrayfun(@(k) sprintf('S%d', k), 1:num_subjects, 'UniformOutput', false)');
        end
    else
        source_mode = 'file';
        if isempty(cfg.folderPath) || isempty(cfg.metric_names)
            error('HERA:PrepareData:IncompleteConfig', ...
                'File-based preparation requires non-empty "folderPath" and "metric_names" (at least 2 metrics).');
        end
        metric_names = cellstr(string(cfg.metric_names(:)'));
        if numel(metric_names) < 2
            error('HERA:PrepareData:MinMetrics', ...
                'Multi-metric data preparation requires at least 2 metrics in metric_names. Provided: %d.', numel(metric_names));
        end
        file_ext = char(cfg.fileType);
        if ~any(strcmpi(file_ext, {'.csv', '.xlsx'}))
            error('HERA:PrepareData:InvalidFileType', ...
                'Unsupported fileType "%s". Supported formats are ".csv" and ".xlsx".', file_ext);
        end

        [all_data, dataset_names, subject_ids, subject_col_name] = load_metric_files( ...
            char(cfg.folderPath), file_ext, metric_names, lang, quiet);
    end

    %% 3. Execute Weight-Free Ratio-Calibrated Multi-Metric Aggregation
    [composite_matrix, diagnostics] = HERA.stats.aggregate_metrics(all_data, ...
        'Direction', cfg.directions, ...
        'NaNPolicy', string(cfg.nan_policy), ...
        'MinValidMetrics', cfg.min_valid_metrics, ...
        'CollinearityThreshold', cfg.collinearity_threshold, ...
        'MinDataCompleteness', cfg.min_data_completeness, ...
        'MinPairwiseSubjects', cfg.min_pairwise_subjects, ...
        'ConstantTol', cfg.constant_tol, ...
        'MetricNames', string(metric_names), ...
        'Quiet', quiet);

    % Enrich diagnostics with provenance metadata
    diagnostics.composite_name = composite_name;
    diagnostics.dataset_names = dataset_names;
    diagnostics.subject_col_name = subject_col_name;
    diagnostics.source_mode = source_mode;
    diagnostics.timestamp = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
    diagnostics.methodological_note = [ ...
        'Compensatory-with-soft-veto, weight-free empirical quantile composite score ', ...
        '(conditional on the global sample ECDF across n*N observations per metric). ', ...
        'Feed the prepared composite file directly into HERA Stage 1 (ranking_mode = ''M1'').'];

    if ~quiet
        fprintf('\n%s\n', lang.prepare_data.method_summary);
        fprintf([lang.prepare_data.summary_complete '\n'], ...
            composite_name, diagnostics.num_subjects, diagnostics.num_datasets, diagnostics.num_metrics);
        fprintf([lang.prepare_data.summary_range '\n'], ...
            diagnostics.value_range(1), diagnostics.value_range(2), ...
            diagnostics.valid_cell_fraction * 100, ...
            diagnostics.min_pairwise_valid_count, diagnostics.num_subjects, ...
            diagnostics.min_pairwise_completeness * 100);
    end

    %% 4. Export HERA-Ready Composite Table & Diagnostic Reports (when output_dir is specified)
    out_dir = strtrim(char(cfg.output_dir));
    if ~isempty(out_dir)
        if ~exist(out_dir, 'dir')
            mkdir(out_dir);
        end

        % Resolve output table extension
        out_ext = strtrim(char(cfg.output_file_type));
        if isempty(out_ext)
            if strcmp(source_mode, 'file') && ~isempty(cfg.fileType)
                out_ext = char(cfg.fileType);
            else
                out_ext = '.csv';
            end
        end
        if ~any(strcmpi(out_ext, {'.csv', '.xlsx'}))
            error('HERA:PrepareData:InvalidOutputFileType', ...
                'Unsupported output_file_type "%s". Supported formats are ".csv" and ".xlsx".', out_ext);
        end

        % Assemble HERA-compatible table (Column 1 = Subject IDs, Columns 2..end = Candidates)
        id_table = table(subject_ids, 'VariableNames', {subject_col_name});
        val_table = array2table(composite_matrix, 'VariableNames', dataset_names);
        out_table = [id_table, val_table];

        data_file = fullfile(out_dir, [composite_name, lower(out_ext)]);
        writetable(out_table, data_file);

        output_files.output_dir = out_dir;
        output_files.data_file = data_file;

        if ~quiet
            fprintf([lang.prepare_data.saved_data '\n'], data_file);
        end

        if save_reports
            report_json = fullfile(out_dir, [composite_name, '_preparation_report.json']);
            report_txt  = fullfile(out_dir, [composite_name, '_preparation_report.txt']);

            report_payload = struct();
            report_payload.hera_version = HERA.get_version();
            report_payload.diagnostics = diagnostics;
            report_payload.config = sanitize_report_config(cfg, metric_names, out_ext);
            writelines(string(jsonencode(report_payload, 'PrettyPrint', true)), report_json);

            write_text_report(report_txt, diagnostics, data_file, lang);

            output_files.report_json = report_json;
            output_files.report_txt = report_txt;
            if ~quiet
                fprintf([lang.prepare_data.saved_report_json '\n'], report_json);
                fprintf([lang.prepare_data.saved_report_txt '\n'], report_txt);
            end
        end

        if ~quiet
            fprintf([lang.prepare_data.next_step_hint '\n'], data_file);
        end
    end
end

%% Local Helper: Strict Boolean Flag Parser (Guards Against MATLAB logical('false') == true)
function flag = parse_logical_flag(val, field_name)
% PARSE_LOGICAL_FLAG - Converts scalar logical, 0/1 numeric, or 'true'/'false' text safely.
    if islogical(val) && isscalar(val)
        flag = val;
        return;
    elseif isnumeric(val) && isscalar(val) && isfinite(val) && ismember(val, [0, 1])
        flag = (val ~= 0);
        return;
    elseif ischar(val) || (isstring(val) && isscalar(val))
        s = lower(strtrim(char(val)));
        if any(strcmp(s, {'true', '1', 'yes'}))
            flag = true;
            return;
        elseif any(strcmp(s, {'false', '0', 'no'}))
            flag = false;
            return;
        end
    end
    error('HERA:PrepareData:InvalidBooleanFlag', ...
        'Parameter "%s" must be a boolean scalar (true/false or 1/0).', field_name);
end

%% Local Helper: Unwrap Optional Top-Level JSON/Struct Containers
function cfg = unwrap_prepare_struct(raw_cfg)
% UNWRAP_PREPARE_STRUCT - Extracts preparation config from wrapped or flat JSON/struct payloads.
    if ~isstruct(raw_cfg) || ~isscalar(raw_cfg)
        error('HERA:PrepareData:InvalidConfig', 'Configuration payload must decode to a scalar JSON object / struct.');
    end
    if isfield(raw_cfg, 'prepareConfig') && isstruct(raw_cfg.prepareConfig)
        cfg = raw_cfg.prepareConfig;
    elseif isfield(raw_cfg, 'prepare') && isstruct(raw_cfg.prepare)
        cfg = raw_cfg.prepare;
    elseif isfield(raw_cfg, 'userInput') && isstruct(raw_cfg.userInput)
        cfg = raw_cfg.userInput;
    else
        cfg = raw_cfg;
    end
end

%% Local Helper: Load and Validate Metric Files (Exact Parity with HERA.load_data)
function [all_data, dataset_names, first_subject_ids, subject_col_name] = load_metric_files(folderPath, file_ext, metric_names, lang, quiet)
% LOAD_METRIC_FILES - Reads CSV/XLSX metric tables and enforces subject-ID & header alignment.
    num_metrics = numel(metric_names);
    all_data = cell(1, num_metrics);
    dataset_names = {};
    first_subject_ids = string.empty(0, 1);
    first_num_subjects = 0;
    subject_col_name = 'Subject_ID';

    for m = 1:num_metrics
        m_name = char(metric_names{m});
        filepath = fullfile(folderPath, [m_name, file_ext]);
        if ~exist(filepath, 'file')
            error('HERA:PrepareData:FileNotFound', 'Metric file not found: %s', filepath);
        end
        if ~quiet
            fprintf([' -> ' lang.prepare_data.reading_metric '\n'], m, num_metrics, filepath);
        end

        % Detect import options while preserving exact original candidate headers
        opts = detectImportOptions(filepath);
        opts.VariableNamingRule = 'preserve';
        T = readtable(filepath, opts);

        if width(T) < 3
            error('HERA:PrepareData:MinDatasets', lang.load_data.error_min_datasets, [m_name, file_ext]);
        end
        current_subject_ids = strtrim(string(T{:, 1}));
        current_dataset_names = T.Properties.VariableNames(2:end);
        current_col1_name = T.Properties.VariableNames{1};
        raw_data = T{:, 2:end};
        [current_num_subjects, ~] = size(raw_data);

        if current_num_subjects < 2
            error('HERA:PrepareData:MinSubjects', lang.load_data.error_min_subjects, [m_name, file_ext]);
        end

        % Parse mixed cell arrays (e.g., empty cells or 'NA'/'NaN' strings in Excel/CSV)
        if iscell(raw_data)
            metric_data = NaN(size(raw_data));
            for r_idx = 1:size(raw_data, 1)
                for c_idx = 1:size(raw_data, 2)
                    entry = raw_data{r_idx, c_idx};
                    if isempty(entry)
                        metric_data(r_idx, c_idx) = NaN;
                    elseif isnumeric(entry) && isscalar(entry)
                        metric_data(r_idx, c_idx) = double(entry);
                    elseif ischar(entry) || (isstring(entry) && isscalar(entry))
                        s_trim = strtrim(char(entry));
                        if isempty(s_trim) || strcmpi(s_trim, 'nan') || strcmpi(s_trim, 'na')
                            metric_data(r_idx, c_idx) = NaN;
                        else
                            num_v = str2double(s_trim);
                            if isnan(num_v)
                                error('HERA:PrepareData:NonNumeric', lang.load_data.error_non_numeric, [m_name, file_ext]);
                            end
                            metric_data(r_idx, c_idx) = num_v;
                        end
                    else
                        error('HERA:PrepareData:NonNumeric', lang.load_data.error_non_numeric, [m_name, file_ext]);
                    end
                end
            end
        else
            metric_data = double(raw_data);
        end

        if ~isnumeric(metric_data) || ~isreal(metric_data) || any(isinf(metric_data), 'all')
            error('HERA:PrepareData:NonNumeric', lang.load_data.error_non_numeric, [m_name, file_ext]);
        end

        % Reference file 1 defines canonical subject IDs, row order, and candidate headers;
        % every subsequent metric file must match them strictly to preserve subject pairing.
        if m == 1
            dataset_names = current_dataset_names;
            first_num_subjects = current_num_subjects;
            first_subject_ids = current_subject_ids;
            subject_col_name = current_col1_name;
        else
            if current_num_subjects ~= first_num_subjects
                error('HERA:PrepareData:InconsistentSubjects', lang.load_data.error_inconsistent_subjects, ...
                    [m_name, file_ext], current_num_subjects, first_num_subjects);
            end
            if ~isequaln(current_subject_ids, first_subject_ids)
                error('HERA:PrepareData:SubjectIDMismatch', lang.load_data.error_subject_id_mismatch, [m_name, file_ext]);
            end
            if ~isequal(current_dataset_names, dataset_names)
                error('HERA:PrepareData:InconsistentColumns', lang.load_data.error_inconsistent_columns, [m_name, file_ext]);
            end
        end

        all_data{m} = metric_data;
    end
end

%% Local Helper: Sanitize Config Payload for JSON Report
function out_cfg = sanitize_report_config(cfg, metric_names, out_ext)
% SANITIZE_REPORT_CONFIG - Builds a compact, reproducible config summary for JSON reporting.
    out_cfg = struct();
    out_cfg.metric_names = metric_names;
    out_cfg.composite_name = cfg.composite_name;
    out_cfg.output_file_type = lower(out_ext);
    out_cfg.nan_policy = cfg.nan_policy;
    out_cfg.min_valid_metrics = cfg.min_valid_metrics;
    out_cfg.collinearity_threshold = cfg.collinearity_threshold;
    out_cfg.min_data_completeness = cfg.min_data_completeness;
    out_cfg.min_pairwise_subjects = cfg.min_pairwise_subjects;
    out_cfg.constant_tol = cfg.constant_tol;
    out_cfg.directions = cfg.directions;
end

%% Local Helper: Write Human-Readable TXT Preparation Report
function write_text_report(report_path, diag, data_file, lang)
% WRITE_TEXT_REPORT - Writes a structured UTF-8 plain-text diagnostic summary of preparation.
    header_lines = [ ...
        "========================================================================";
        string(lang.prepare_data.header);
        "========================================================================";
        "Timestamp:       " + string(diag.timestamp);
        "HERA Version:    " + string(HERA.get_version());
        "Source Mode:     " + string(diag.source_mode);
        "Output Data:     " + string(data_file);
        "Method:          " + string(diag.method);
        "Formula:         " + string(diag.formula);
        "";
        string(sprintf('Dimensions:      %d subjects (n) x %d candidates (N) across %d metrics (M)', ...
            diag.num_subjects, diag.num_datasets, diag.num_metrics));
        string(sprintf('Value Range:     [%.6f, %.6f]  (theoretical bounds: [%.4f, %.4f])', ...
            diag.value_range(1), diag.value_range(2), exp(-0.5), exp(0.5)));
        string(sprintf('Valid Cells:     %.2f%%  (Partial cells under omitnan: %d)', ...
            diag.valid_cell_fraction * 100, diag.partial_cell_count));
        string(sprintf('Pairwise Valid:  min %d / %d subjects (%.2f%%)', ...
            diag.min_pairwise_valid_count, diag.num_subjects, diag.min_pairwise_completeness * 100));
        "";
        "Configured Thresholds:";
        string(sprintf('  - nan_policy:             %s (min_valid_metrics = %d)', diag.nan_policy, diag.min_valid_metrics));
        string(sprintf('  - collinearity_threshold: %.3f', diag.collinearity_threshold));
        string(sprintf('  - min_data_completeness:  %.3f', diag.min_data_completeness));
        string(sprintf('  - min_pairwise_subjects:  %d', diag.min_pairwise_subjects));
        string(sprintf('  - constant_tol:           %.2e', diag.constant_tol));
        "";
        "Input Metrics & Polarity:" ...
    ];

    metric_lines = strings(diag.num_metrics, 1);
    for m = 1:diag.num_metrics
        pol_str = 'higher (+1)';
        if diag.direction(m) < 0, pol_str = 'lower (-1, inverted)'; end
        const_tag = '';
        if diag.constant_metrics(m), const_tag = ' [CONSTANT -> neutral u = 0.5]'; end
        metric_lines(m) = string(sprintf('  [%d] %-24s | Polarity: %-20s | NaNs: %d%s', ...
            m, diag.metric_names{m}, pol_str, diag.per_metric_nan_counts(m), const_tag));
    end

    corr_lines = strings(diag.num_metrics + 2, 1);
    corr_lines(1) = "";
    corr_lines(2) = "Pairwise Spearman Rank Correlation Matrix (polarity-aligned):";
    for m = 1:diag.num_metrics
        row_vals = arrayfun(@(v) sprintf('%+7.3f', v), diag.spearman_corr(m, :), 'UniformOutput', false);
        corr_lines(m + 2) = string(sprintf('  %-20s : %s', diag.metric_names{m}, strjoin(row_vals, ' ')));
    end

    if isempty(diag.high_collinearity_pairs)
        coll_lines = [ ...
            "";
            string(sprintf('Collinearity Check: PASS (no metric pair has |rho| >= %.2f).', diag.collinearity_threshold)) ...
        ];
    else
        num_hc = size(diag.high_collinearity_pairs, 1);
        coll_lines = strings(num_hc + 2, 1);
        coll_lines(1) = "";
        coll_lines(2) = string(sprintf('Collinearity Check: WARNING (%d pair(s) with |rho| >= %.2f):', ...
            num_hc, diag.collinearity_threshold));
        for k = 1:num_hc
            m1 = diag.high_collinearity_pairs(k, 1);
            m2 = diag.high_collinearity_pairs(k, 2);
            coll_lines(k + 2) = string(sprintf('  - %s vs %s: rho = %+.3f', ...
                diag.metric_names{m1}, diag.metric_names{m2}, diag.high_collinearity_pairs(k, 3)));
        end
    end

    footer_lines = [ ...
        "";
        "Methodological Note:";
        "  " + string(diag.methodological_note) ...
    ];

    writelines([header_lines; metric_lines; corr_lines; coll_lines; footer_lines], report_path);
end
