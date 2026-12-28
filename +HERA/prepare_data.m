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
        cfg = unwrap_prepare_struct(raw_cfg, lang);
    elseif isstruct(inputConfig) && isscalar(inputConfig)
        cfg = unwrap_prepare_struct(inputConfig, lang);
    else
        error('HERA:PrepareData:InvalidInput', '%s', lang.prepare_data.err_invalid_input);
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
    quiet = Utils.parse_logical_flag(cfg.quiet, 'quiet', lang);
    save_reports = Utils.parse_logical_flag(cfg.save_reports, 'save_reports', lang);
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
    input_file_paths = {};
    if has_custom_data
        source_mode = 'in_memory';
        all_data = custom_data_raw;
        if ~iscell(all_data) || numel(all_data) < 2
            error('HERA:PrepareData:MinMetrics', '%s', lang.prepare_data.err_custom_data_min_metrics);
        end
        % Validate matrix shape/type before extracting row/column counts so 3D or invalid inputs fail clearly
        first_mat = all_data{1};
        if ~isnumeric(first_mat) || ~isreal(first_mat) || ~ismatrix(first_mat) || ...
                size(first_mat, 1) < 2 || size(first_mat, 2) < 2 || any(isinf(first_mat), 'all')
            error('HERA:Stats:AggregateMetrics:InvalidData', lang.prepare_data.err_invalid_metric_matrix, 1);
        end
        num_metrics = numel(all_data);
        [num_subjects, num_datasets] = size(first_mat);

        % Metric names
        if isempty(cfg.metric_names)
            metric_names = arrayfun(@(k) sprintf('Metric_%d', k), 1:num_metrics, 'UniformOutput', false);
        else
            metric_names = cellstr(string(cfg.metric_names(:)'));
            if numel(metric_names) ~= num_metrics
                error('HERA:PrepareData:MetricNamesMismatch', lang.prepare_data.err_metric_names_mismatch, ...
                    numel(metric_names), num_metrics);
            end
        end

        % Dataset names
        if isfield(cfg, 'dataset_names') && ~isempty(cfg.dataset_names)
            dataset_names = cellstr(string(cfg.dataset_names(:)'));
            if numel(dataset_names) ~= num_datasets
                error('HERA:PrepareData:DatasetNamesMismatch', lang.prepare_data.err_dataset_names_mismatch, ...
                    numel(dataset_names), num_datasets);
            end
        else
            dataset_names = arrayfun(@(k) sprintf('D%d', k), 1:num_datasets, 'UniformOutput', false);
        end

        % Subject IDs & header name
        subject_col_name = 'Subject_ID';
        if isfield(cfg, 'subject_ids') && ~isempty(cfg.subject_ids)
            subject_ids = string(cfg.subject_ids(:));
            if numel(subject_ids) ~= num_subjects
                error('HERA:PrepareData:SubjectIDsMismatch', lang.prepare_data.err_subject_ids_mismatch, ...
                    numel(subject_ids), num_subjects);
            end
        else
            subject_ids = string(arrayfun(@(k) sprintf('S%d', k), 1:num_subjects, 'UniformOutput', false)');
        end
    else
        source_mode = 'file';
        if isempty(cfg.folderPath) || isempty(cfg.metric_names)
            error('HERA:PrepareData:IncompleteConfig', '%s', lang.prepare_data.err_incomplete_file_config);
        end
        metric_names = cellstr(string(cfg.metric_names(:)'));
        if numel(metric_names) < 2
            error('HERA:PrepareData:MinMetrics', lang.prepare_data.err_min_metrics, numel(metric_names));
        end
        if numel(unique(metric_names)) ~= numel(metric_names)
            error('HERA:PrepareData:DuplicateMetricNames', '%s', lang.prepare_data.err_duplicate_metric_names);
        end
        file_ext = char(cfg.fileType);
        if ~any(strcmpi(file_ext, {'.csv', '.xlsx'}))
            error('HERA:PrepareData:InvalidFileType', lang.prepare_data.err_invalid_file_type, file_ext);
        end

        [all_data, dataset_names, subject_ids, subject_col_name, input_file_paths] = load_metric_files( ...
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
        'Quiet', quiet, ...
        'Lang', lang);

    % Enrich diagnostics with provenance metadata
    diagnostics.composite_name = composite_name;
    diagnostics.dataset_names = dataset_names;
    diagnostics.subject_col_name = subject_col_name;
    diagnostics.source_mode = source_mode;
    diagnostics.timestamp = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
    diagnostics.methodological_note = lang.prepare_data.methodological_note;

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
        % Guard against duplicate or reserved candidate headers before writing table
        if numel(unique(dataset_names)) ~= numel(dataset_names)
            error('HERA:PrepareData:DuplicateDatasetNames', '%s', lang.prepare_data.err_duplicate_dataset_names);
        end
        if any(strcmp(dataset_names, subject_col_name))
            error('HERA:PrepareData:ReservedDatasetName', lang.prepare_data.err_reserved_dataset_name, ...
                subject_col_name, subject_col_name);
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
            error('HERA:PrepareData:InvalidOutputFileType', lang.prepare_data.err_invalid_output_file_type, out_ext);
        end

        if ~exist(out_dir, 'dir')
            [mk_ok, mk_msg] = mkdir(out_dir);
            if ~mk_ok
                error('HERA:PrepareData:InvalidOutputPath', lang.prepare_data.err_invalid_output_path, out_dir, mk_msg);
            end
        end

        data_file = fullfile(out_dir, [composite_name, lower(out_ext)]);
        % Prevent silently overwriting any raw input metric file in file mode
        if ~isempty(input_file_paths)
            canon_out = canonical_path_key(data_file);
            for k = 1:numel(input_file_paths)
                if strcmp(canon_out, canonical_path_key(input_file_paths{k}))
                    error('HERA:PrepareData:OverwriteInputFile', lang.prepare_data.err_overwrite_input_file, data_file);
                end
            end
        end

        % Assemble HERA-compatible table (Column 1 = Subject IDs, Columns 2..end = Candidates)
        id_table = table(subject_ids, 'VariableNames', {subject_col_name});
        val_table = array2table(composite_matrix, 'VariableNames', dataset_names);
        out_table = [id_table, val_table];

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

%% Local Helper: Canonical Path Key for Overwrite Guard
function key = canonical_path_key(filepath)
% CANONICAL_PATH_KEY - Normalizes a file path for OS-aware equality comparison (JVM-free).
    [folder, name, ext] = fileparts(char(filepath));
    if isempty(folder)
        folder = pwd;
    else
        abs_info = dir(folder);
        if ~isempty(abs_info)
            folder = abs_info(1).folder;
        elseif ~startsWith(folder, {'/', '\'}) && isempty(regexp(folder, '^[A-Za-z]:', 'once'))
            folder = fullfile(pwd, folder);
        end
    end
    key = char(fullfile(folder, [name, ext]));
    if ispc || ismac
        key = lower(key);
    end
end

%% Local Helper: Unwrap Optional Top-Level JSON/Struct Containers
function cfg = unwrap_prepare_struct(raw_cfg, lang)
% UNWRAP_PREPARE_STRUCT - Extracts preparation config from wrapped or flat JSON/struct payloads.
    if ~isstruct(raw_cfg) || ~isscalar(raw_cfg)
        error('HERA:PrepareData:InvalidConfig', '%s', lang.prepare_data.err_invalid_config_payload);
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
function [all_data, dataset_names, first_subject_ids, subject_col_name, input_file_paths] = load_metric_files(folderPath, file_ext, metric_names, lang, quiet)
% LOAD_METRIC_FILES - Reads CSV/XLSX metric tables and enforces subject-ID & header alignment.
    num_metrics = numel(metric_names);
    all_data = cell(1, num_metrics);
    input_file_paths = cell(1, num_metrics);
    dataset_names = {};
    first_subject_ids = string.empty(0, 1);
    first_num_subjects = 0;
    subject_col_name = 'Subject_ID';

    for m = 1:num_metrics
        m_name = char(metric_names{m});
        filepath = fullfile(folderPath, [m_name, file_ext]);
        input_file_paths{m} = filepath;
        if ~exist(filepath, 'file')
            error('HERA:PrepareData:FileNotFound', lang.prepare_data.err_metric_file_not_found, filepath);
        end
        if ~quiet
            fprintf([' -> ' lang.prepare_data.reading_metric '\n'], m, num_metrics, filepath);
        end

        % Detect import options while preserving exact original candidate headers
        opts = detectImportOptions(filepath);
        opts.VariableNamingRule = 'preserve';
        % Preserve leading-zero Subject IDs as strings and fail fast on non-numeric tokens
        if isprop(opts, 'VariableTypes') && ~isempty(opts.VariableTypes)
            opts.VariableTypes{1} = 'string';
            if isprop(opts, 'ImportErrorRule')
                opts.ImportErrorRule = 'error';
            end
            num_types = {'double', 'single', 'int8', 'int16', 'int32', 'int64', 'uint8', 'uint16', 'uint32', 'uint64'};
            num_idx = find(ismember(opts.VariableTypes, num_types));
            num_idx = num_idx(num_idx >= 2);
            if ~isempty(num_idx)
                opts = setvaropts(opts, num_idx, 'TreatAsMissing', {'NA', 'na', 'N/A', 'n/a', 'NaN', 'nan', '#N/A'});
            end
        end
        try
            T = readtable(filepath, opts);
        catch ME
            if contains(ME.identifier, 'ImportErrorRuleError') || contains(ME.identifier, 'ErrorRuleError')
                error('HERA:PrepareData:NonNumeric', lang.load_data.error_non_numeric, [m_name, file_ext]);
            end
            rethrow(ME);
        end

        if width(T) < 3
            error('HERA:PrepareData:MinDatasets', lang.load_data.error_min_datasets, [m_name, file_ext]);
        end
        current_subject_ids = strtrim(string(T{:, 1}));
        current_dataset_names = T.Properties.VariableNames(2:end);
        current_col1_name = T.Properties.VariableNames{1};
        current_num_subjects = height(T);
        num_cols = width(T) - 1;

        if current_num_subjects < 2
            error('HERA:PrepareData:MinSubjects', lang.load_data.error_min_subjects, [m_name, file_ext]);
        end

        % Extract column-by-column to prevent MATLAB:table:ExtractDataCatError on mixed
        % numeric + cell/string tables and avoid silently turning text into NaN via double(string).
        metric_data = NaN(current_num_subjects, num_cols);
        for c_idx = 1:num_cols
            col_var = T{:, c_idx + 1};
            if isnumeric(col_var) && isreal(col_var) && ~islogical(col_var)
                col_dbl = double(col_var);
                if any(isinf(col_dbl))
                    error('HERA:PrepareData:NonNumeric', lang.load_data.error_non_numeric, [m_name, file_ext]);
                end
                metric_data(:, c_idx) = col_dbl;
            elseif iscell(col_var) || isstring(col_var)
                for r_idx = 1:current_num_subjects
                    if iscell(col_var)
                        entry = col_var{r_idx};
                    else
                        entry = col_var(r_idx);
                    end
                    if isempty(entry) || (isstring(entry) && ismissing(entry))
                        metric_data(r_idx, c_idx) = NaN;
                    elseif isnumeric(entry) && isscalar(entry) && ~islogical(entry) && isreal(entry) && ~isinf(entry)
                        metric_data(r_idx, c_idx) = double(entry);
                    elseif ischar(entry) || (isstring(entry) && isscalar(entry))
                        s_trim = strtrim(char(entry));
                        if isempty(s_trim) || any(strcmpi(s_trim, {'nan', 'na', 'n/a', '#n/a'}))
                            metric_data(r_idx, c_idx) = NaN;
                        else
                            num_v = str2double(s_trim);
                            if ~isfinite(num_v) || ~isreal(num_v)
                                error('HERA:PrepareData:NonNumeric', lang.load_data.error_non_numeric, [m_name, file_ext]);
                            end
                            metric_data(r_idx, c_idx) = num_v;
                        end
                    else
                        error('HERA:PrepareData:NonNumeric', lang.load_data.error_non_numeric, [m_name, file_ext]);
                    end
                end
            else
                error('HERA:PrepareData:NonNumeric', lang.load_data.error_non_numeric, [m_name, file_ext]);
            end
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
    lp = lang.prepare_data;
    header_lines = [ ...
        "========================================================================";
        string(lp.header);
        "========================================================================";
        string(lp.report_timestamp) + string(diag.timestamp);
        string(lp.report_version) + string(HERA.get_version());
        string(lp.report_source_mode) + string(diag.source_mode);
        string(lp.report_output_data) + string(data_file);
        string(lp.report_method) + string(diag.method);
        string(lp.report_formula) + string(diag.formula);
        "";
        string(sprintf(lp.report_dimensions, ...
            diag.num_subjects, diag.num_datasets, diag.num_metrics));
        string(sprintf(lp.report_value_range, ...
            diag.value_range(1), diag.value_range(2), exp(-0.5), exp(0.5)));
        string(sprintf(lp.report_valid_cells, ...
            diag.valid_cell_fraction * 100, diag.partial_cell_count));
        string(sprintf(lp.report_pairwise_valid, ...
            diag.min_pairwise_valid_count, diag.num_subjects, diag.min_pairwise_completeness * 100));
        "";
        string(lp.report_thresholds_header);
        string(sprintf(lp.report_thr_nan_policy, diag.nan_policy, diag.min_valid_metrics));
        string(sprintf(lp.report_thr_collinearity, diag.collinearity_threshold));
        string(sprintf(lp.report_thr_completeness, diag.min_data_completeness));
        string(sprintf(lp.report_thr_pairwise, diag.min_pairwise_subjects));
        string(sprintf(lp.report_thr_constant_tol, diag.constant_tol));
        "";
        string(lp.report_metrics_header) ...
    ];

    metric_lines = strings(diag.num_metrics, 1);
    for m = 1:diag.num_metrics
        pol_str = lp.report_polarity_higher;
        if diag.direction(m) < 0, pol_str = lp.report_polarity_lower; end
        status_tag = '';
        if isfield(diag, 'all_nan_metrics') && diag.all_nan_metrics(m)
            status_tag = lp.report_tag_all_nan;
        elseif diag.constant_metrics(m)
            status_tag = lp.report_tag_constant;
        end
        metric_lines(m) = string(sprintf(lp.report_metric_line, ...
            m, diag.metric_names{m}, pol_str, diag.per_metric_nan_counts(m), status_tag));
    end

    corr_lines = strings(diag.num_metrics + 2, 1);
    corr_lines(1) = "";
    corr_lines(2) = string(lp.report_spearman_header);
    for m = 1:diag.num_metrics
        row_vals = arrayfun(@(v) sprintf('%+7.3f', v), diag.spearman_corr(m, :), 'UniformOutput', false);
        corr_lines(m + 2) = string(sprintf('  %-20s : %s', diag.metric_names{m}, strjoin(row_vals, ' ')));
    end

    if isempty(diag.high_collinearity_pairs)
        coll_lines = [ ...
            "";
            string(sprintf(lp.report_collinearity_pass, diag.collinearity_threshold)) ...
        ];
    else
        num_hc = size(diag.high_collinearity_pairs, 1);
        coll_lines = strings(num_hc + 2, 1);
        coll_lines(1) = "";
        coll_lines(2) = string(sprintf(lp.report_collinearity_warn, ...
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
        string(lp.report_note_header);
        "  " + string(diag.methodological_note) ...
    ];

    writelines([header_lines; metric_lines; corr_lines; coll_lines; footer_lines], report_path);
end
