function [metric_data, dataset_names, subject_ids, subject_col_name] = read_metric_table(filepath, file_label, err_prefix, lang)
% READ_METRIC_TABLE - Reads and strictly validates a single CSV/XLSX metric table.
%
% Syntax:
%   [metric_data, dataset_names, subject_ids, subject_col_name] = ...
%       read_metric_table(filepath, file_label, err_prefix, lang)
%
% Description:
%   Shared Single Source of Truth for tabular metric ingestion used by both
%   HERA.load_data and HERA.prepare_data. Preserves exact original column headers
%   and leading-zero Subject IDs, rejects non-numeric/Inf/complex tokens cleanly,
%   and avoids MATLAB:table:ExtractDataCatError on mixed numeric + cell/string columns.
%
% Workflow:
%   1. Detect import options preserving headers, leading-zero IDs, and error rules.
%   2. Read table and validate minimum dataset/subject dimensions.
%   3. Extract and validate numeric columns cell-by-cell against non-numeric/Inf tokens.
%   4. Run final matrix-level real/finite-or-NaN safety verification.
%
% Inputs:
%   filepath   - (char) Full path to the CSV or XLSX metric file.
%   file_label - (char) Display filename used in localized error messages.
%   err_prefix - (char/string) Error identifier prefix (e.g., 'HERA:LoadData' or 'HERA:PrepareData').
%   lang       - (struct) Localized language pack containing load_data error strings.
%
% Outputs:
%   metric_data      - [n x N] double matrix of real finite or NaN values.
%   dataset_names    - {1 x N} cell array of candidate column headers.
%   subject_ids      - [n x 1] string vector of trimmed Subject IDs (column 1).
%   subject_col_name - (char) Original header name of column 1.
%
% Author: Lukas von Erdmannsdorff

    err_prefix = char(err_prefix);

    %% 1. Configure Import Options
    % Detect import options while preserving exact original candidate headers
    opts = detectImportOptions(filepath);
    opts.VariableNamingRule = 'preserve';

    % Preserve leading-zero Subject IDs as strings and fail fast on non-numeric tokens
    if isprop(opts, 'VariableTypes') && ~isempty(opts.VariableTypes)
        opts.VariableTypes{1} = 'string';
        if isprop(opts, 'ImportErrorRule')
            opts.ImportErrorRule = 'error';
        end
        num_types = {'double', 'single', 'int8', 'int16', 'int32', 'int64', ...
            'uint8', 'uint16', 'uint32', 'uint64'};
        num_idx = find(ismember(opts.VariableTypes, num_types));
        num_idx = num_idx(num_idx >= 2);
        if ~isempty(num_idx)
            opts = setvaropts(opts, num_idx, 'TreatAsMissing', ...
                {'NA', 'na', 'N/A', 'n/a', 'NaN', 'nan', '#N/A'});
        end
    end

    %% 2. Read Table and Validate Dimensions
    try
        T = readtable(filepath, opts);
    catch ME
        if contains(ME.identifier, 'ImportErrorRuleError') || contains(ME.identifier, 'ErrorRuleError')
            error([err_prefix ':NonNumeric'], lang.load_data.error_non_numeric, file_label);
        end
        rethrow(ME);
    end

    % Validate dimensions before extracting column 1 or entering column-by-column conversion
    if width(T) < 3
        error([err_prefix ':MinDatasets'], lang.load_data.error_min_datasets, file_label);
    end
    num_subjects = height(T);
    if num_subjects < 2
        error([err_prefix ':MinSubjects'], lang.load_data.error_min_subjects, file_label);
    end

    subject_ids = strtrim(string(T{:, 1}));
    dataset_names = T.Properties.VariableNames(2:end);
    subject_col_name = T.Properties.VariableNames{1};
    num_cols = width(T) - 1;

    %% 3. Extract Subject IDs and Validate Metric Columns
    % Extract column-by-column to prevent MATLAB:table:ExtractDataCatError on mixed
    % numeric + cell/string tables and avoid silently turning text into NaN via double(string).
    metric_data = NaN(num_subjects, num_cols);
    for c_idx = 1:num_cols
        col_var = T{:, c_idx + 1};
        if isnumeric(col_var) && isreal(col_var) && ~islogical(col_var)
            col_dbl = double(col_var);
            if any(isinf(col_dbl))
                error([err_prefix ':NonNumeric'], lang.load_data.error_non_numeric, file_label);
            end
            metric_data(:, c_idx) = col_dbl;
        elseif iscell(col_var) || isstring(col_var)
            for r_idx = 1:num_subjects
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
                            error([err_prefix ':NonNumeric'], lang.load_data.error_non_numeric, file_label);
                        end
                        metric_data(r_idx, c_idx) = num_v;
                    end
                else
                    error([err_prefix ':NonNumeric'], lang.load_data.error_non_numeric, file_label);
                end
            end
        else
            error([err_prefix ':NonNumeric'], lang.load_data.error_non_numeric, file_label);
        end
    end

    %% 4. Final Matrix Verification
    % Verify that the data matrix is numeric, real, and contains only finite or NaN values (no Inf)
    if ~isnumeric(metric_data) || ~isreal(metric_data) || any(isinf(metric_data), 'all')
        error([err_prefix ':NonNumeric'], lang.load_data.error_non_numeric, file_label);
    end
end
