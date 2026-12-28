function [is_valid, all_data, dataset_names, num_probanden, num_datasets, pair_idx_all] = load_data(userInput, lang)
% LOAD_DATA - Loads, validates, and checks the quality of the input data.
%
% Syntax:
%   [is_valid, all_data, dataset_names, num_probanden, num_datasets, pair_idx_all] = load_data(userInput, lang)
%
% Description:
%   This function handles the entire process of loading and validating the data.
%   It supports two modes of data ingestion:
%   1. Direct Injection: Using pre-loaded matrices provided in 'userInput.custom_data'.
%   2. File Loading: Reading CSV/Excel files from a specified folder if no custom data is present.
%
%   It checks for consistency (same number of subjects and columns across metrics) and missing values.
%   In case of issues, it interacts with the user (or proceeds automatically in non-interactive/in-memory mode).
%   Note on Metric Polarity: Higher values are assumed to indicate better performance; invert error/latency metrics prior to input.
%
% Workflow:
%   1. In-Memory Check: Checks if 'userInput.custom_data' is provided. If so, validates dimensions and 
%      consistency of the provided matrices directly, skipping file operations.
%   2. File Loading (Fallback): If no custom data is found, loops through each metric file specified 
%      in 'userInput', reads the data, and validates file consistency.
%   3. Validation (Missing Values): Checks every pairwise comparison (e.g., A vs B) for the number 
%      of valid (non-NaN) subject pairs. It warns the user interactively if pairs have low data coverage 
%      (based on 'min_data_completeness' in config) and aborts if any pair has zero valid subjects.
%
% Inputs:
%   userInput     - (struct) Contains settings (folderPath, fileType, metric_names) or direct data (custom_data).
%   lang          - (struct) The language pack containing all strings for displaying messages.
%   dataset_names - (cell, optional) Custom names for datasets when using custom_data.
%
% Outputs:
%   is_valid      - (boolean) A flag indicating whether the data is valid and the analysis should proceed.
%   all_data      - (cell) A cell array where each cell contains a data matrix for one metric.
%   dataset_names - (cell) A cell array of strings containing the names of the datasets.
%   num_probanden - (integer) The number of subjects (rows) found in the data.
%   num_datasets  - (integer) The number of datasets (columns) being compared.
%   pair_idx_all  - (matrix) An Nx2 matrix containing the indices for all pairwise comparisons.
%
% Author: Lukas von Erdmannsdorff

arguments
    userInput (1,1) struct
    lang (1,1) struct
end

    % Initialize return values for the error case
    is_valid = false;
    all_data = {};
    dataset_names = {};
    num_probanden = 0;
    num_datasets = 0;
    pair_idx_all = [];

    % Determine execution mode to suppress interactive console pauses in batch/developer runs
    is_in_memory = isfield(userInput, 'custom_data') && ~isempty(userInput.custom_data);
    quiet_mode = isfield(userInput, 'quiet_mode') && userInput.quiet_mode;
    is_batch_mode = isfield(userInput, 'non_interactive') && userInput.non_interactive;
    is_headless = batchStartupOptionUsed;
    is_diagnostic_batch = isfield(userInput, 'create_reports') && ~userInput.create_reports;
    use_pause = ~is_in_memory && ~quiet_mode && ~is_diagnostic_batch && ~is_batch_mode && ~is_headless;

    %% Check for In-Memory Data 
    % Allows calling the toolbox directly with matrices instead of files.
    if is_in_memory
        fprintf(['\n' lang.load_data.in_memory_detected '\n']);
        
        try
            all_data = userInput.custom_data;
            
            % Validate structure (must be non-empty cell array of real numeric 2D matrices without Inf, >= 2 rows and >= 2 columns)
            is_valid_cell = iscell(all_data) && ~isempty(all_data) && ...
                all(cellfun(@(m) isnumeric(m) && isreal(m) && ismatrix(m) && size(m, 1) >= 2 && size(m, 2) >= 2 && ~any(isinf(m), 'all'), all_data));
            if ~is_valid_cell
                error('HERA:LoadData:InvalidCustomData', '%s', lang.load_data.error_custom_data_format);
            end
            
            % Validate metric count matches config
            if numel(all_data) ~= numel(userInput.metric_names)
                error('HERA:LoadData:MetricMismatch', lang.load_data.error_metric_mismatch, ...
                      numel(all_data), numel(userInput.metric_names));
            end
            
            % Set Dimensions
            [num_probanden, num_datasets] = size(all_data{1});
            
            % Handle Dataset Names (Optional in struct, generate if missing)
            if isfield(userInput, 'dataset_names') && ~isempty(userInput.dataset_names)
                dataset_names = userInput.dataset_names;
                if numel(dataset_names) ~= num_datasets
                    error('HERA:LoadData:DatasetNamesLength', '%s', lang.load_data.error_dataset_names_length);
                end
            else
                % Generate generic names (D1, D2...)
                dataset_names = arrayfun(@(x) sprintf('D%d', x), 1:num_datasets, 'UniformOutput', false);
                fprintf([lang.load_data.note_generated_names '\n'], strjoin(dataset_names, ', '));
            end
            
            % Validate consistency across metrics (same dimensions)
            for m = 2:numel(all_data)
                [r, c] = size(all_data{m});
                if r ~= num_probanden || c ~= num_datasets
                    error('HERA:LoadData:InconsistentDimensions', lang.load_data.error_inconsistent_dimensions, ...
                          m, num_probanden, num_datasets);
                end
            end
            
            % Finalize Setup for In-Memory
            pair_idx_all = nchoosek(1:num_datasets, 2);
            % Note: is_valid is not set to true here yet, it will be set at the very end of the function
            
        catch ME
            fprintf(['\n' lang.load_data.error_processing_in_memory '\n'], ME.message);
            is_valid = false;
            return;
        end
        
    end
    
    %% Data loading and validation (File-based)
    % Only runs if 'all_data' is empty (i.e., no custom data was provided)
    if isempty(all_data)
        fprintf(['\n' lang.load_data.import_header '\n'], char(userInput.folderPath));
        file_extension = char(userInput.fileType);
        try
            % Initialize variables to store properties of the first loaded file for consistency checks
            first_dataset_names = {};
            first_num_probanden = 0;
            first_subject_ids = string.empty(0, 1);
            num_metric_files = numel(userInput.metric_names);
            loaded_data = cell(1, num_metric_files);
    
            % Loop through each specified metric file
            for i = 1:num_metric_files
                metric_name = char(userInput.metric_names{i});
                % Construct the full path to the current metric file
                filepath = fullfile(char(userInput.folderPath), [metric_name, file_extension]);
                fprintf([' -> ' lang.load_data.reading_metric '\n'], i, filepath);
                if use_pause, pause(0.5); end % Brief pause for better readability in interactive console
                
                % Automatically detect import options for robust file reading
                opts = detectImportOptions(filepath);
                % Ensure original column headers are preserved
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
                % Read the data from the file into a table
                try
                    T = readtable(filepath, opts);
                catch ME
                    if contains(ME.identifier, 'ImportErrorRuleError') || contains(ME.identifier, 'ErrorRuleError')
                        error('HERA:LoadData:NonNumeric', lang.load_data.error_non_numeric, [metric_name, file_extension]);
                    end
                    rethrow(ME);
                end
                
                % Extract subject IDs (column 1) and dataset names (column headers 2..end)
                current_subject_ids = strtrim(string(T{:, 1}));
                current_dataset_names = T.Properties.VariableNames(2:end);
                % Extract dimensions and validate table width before column-by-column extraction
                num_cols = width(T) - 1;
                current_num_probanden = height(T);
                if num_cols < 2
                    error('HERA:LoadData:MinDatasets', lang.load_data.error_min_datasets, [metric_name, file_extension]);
                end
                if current_num_probanden < 2
                    error('HERA:LoadData:MinSubjects', lang.load_data.error_min_subjects, [metric_name, file_extension]);
                end
                % Extract column-by-column to prevent MATLAB:table:ExtractDataCatError on mixed
                % numeric + cell/string tables and avoid silently turning text into NaN.
                metric_data = NaN(current_num_probanden, num_cols);
                for c_idx = 1:num_cols
                    col_var = T{:, c_idx + 1};
                    if isnumeric(col_var) && isreal(col_var) && ~islogical(col_var)
                        col_dbl = double(col_var);
                        if any(isinf(col_dbl))
                            error('HERA:LoadData:NonNumeric', lang.load_data.error_non_numeric, [metric_name, file_extension]);
                        end
                        metric_data(:, c_idx) = col_dbl;
                    elseif iscell(col_var) || isstring(col_var)
                        for r_idx = 1:current_num_probanden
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
                                        error('HERA:LoadData:NonNumeric', lang.load_data.error_non_numeric, [metric_name, file_extension]);
                                    end
                                    metric_data(r_idx, c_idx) = num_v;
                                end
                            else
                                error('HERA:LoadData:NonNumeric', lang.load_data.error_non_numeric, [metric_name, file_extension]);
                            end
                        end
                    else
                        error('HERA:LoadData:NonNumeric', lang.load_data.error_non_numeric, [metric_name, file_extension]);
                    end
                end
                
                % Verify that the data matrix is numeric, real, and contains only finite or NaN values (no Inf)
                is_all_numeric_or_nan = isnumeric(metric_data) && isreal(metric_data) && ~any(isinf(metric_data), 'all');
                if ~is_all_numeric_or_nan
                    % Throw an error if non-numeric or infinite data is found
                    error('HERA:LoadData:NonNumeric', lang.load_data.error_non_numeric, [metric_name, file_extension]);
                end
    
                % For the first file, store its properties as the reference standard
                if i == 1
                    first_dataset_names = current_dataset_names;
                    first_num_probanden = current_num_probanden;
                    first_subject_ids = current_subject_ids;
                    dataset_names = first_dataset_names;
                    num_probanden = first_num_probanden;
                else
                    % For all subsequent files, validate them against the first file
                    % Check if the number of subjects is consistent across all files
                    if current_num_probanden ~= first_num_probanden
                        error('HERA:LoadData:InconsistentSubjects', lang.load_data.error_inconsistent_subjects, ...
                              [metric_name, file_extension], current_num_probanden, first_num_probanden);
                    end
                    % Check if subject IDs (column 1) match in exact row order across metric files
                    if ~isequaln(current_subject_ids, first_subject_ids)
                        error('HERA:LoadData:SubjectIDMismatch', ...
                              lang.load_data.error_subject_id_mismatch, ...
                              [metric_name, file_extension]);
                    end
                    % Check if the dataset names (and their order) are identical across all files
                    if ~isequal(current_dataset_names, first_dataset_names)
                        error('HERA:LoadData:InconsistentColumns', lang.load_data.error_inconsistent_columns, [metric_name, file_extension]);
                    end
                end
                % Store the validated data matrix in preallocated cell array
                loaded_data{i} = metric_data;
            end
            all_data = loaded_data;
            % Get the number of datasets from the dimensions of the first loaded matrix
            [~, num_datasets] = size(all_data{1});
            
        catch ME
            % Catch any error that occurs during the loading process
            fprintf(['\n' lang.load_data.error_loading_failed '\n']);
            fprintf([lang.load_data.error_reason '\n'], ME.message);
            return; % Exit function on error; is_valid remains false
        end
        
        % Display a summary of the successfully loaded data
        fprintf(['\n' lang.load_data.load_success '\n']);
        fprintf('-------------------------------------------\n');
        fprintf([lang.load_data.summary_subjects '\n'], num_probanden);
        if use_pause, pause(0.5); end
        fprintf([lang.load_data.summary_datasets '\n'], num_datasets);
        if use_pause, pause(0.5); end
        fprintf(['\n' lang.load_data.summary_datasets_analyzed '\n']);
        for i = 1:numel(dataset_names), fprintf('  -> %s\n', dataset_names{i}); if use_pause, pause(0.5); end; end
        fprintf(['\n' lang.load_data.summary_primary_metrics '\n']);
        if isfield(userInput, 'ranking_mode') && strcmp(userInput.ranking_mode, 'M1_POOLED')
            fprintf('%s\n', strjoin(userInput.metric_names, ', '));
        else
            fprintf('%s\n', strjoin(userInput.metric_names, ' -> '));
        end
        if use_pause, pause(0.5); end
    end

    %% Validate data for missing values
    fprintf(['\n' lang.load_data.validation_header '\n']);
    fprintf([lang.load_data.checking_completeness '\n']);
    
    % Define threshold based on user config (removes Magic Number)
    % Default is 0.80 (80% valid pairs required) if not specified.
    if isfield(userInput, 'min_data_completeness')
        min_n_threshold = userInput.min_data_completeness;
    else
        min_n_threshold = 0.80; % Fallback for legacy configs or direct calls
    end
    
    % Generate all unique pairwise combinations of dataset indices
    pair_idx_all = nchoosek(1:num_datasets, 2);
    
    % Preallocate cell array to store warning messages for the final summary
    max_warnings = numel(userInput.metric_names) * size(pair_idx_all, 1);
    low_n_pairs_warnings = cell(1, max_warnings);
    warn_count = 0;
    % A flag to track if a critical warning (a pair with zero valid subjects) occurs
    has_critical_warning = false;
    
    % Iterate through each metric to check for missing values
    for m_idx = 1:numel(userInput.metric_names) 
        fprintf(['  ' lang.load_data.metric_label '\n'], userInput.metric_names{m_idx});
        if use_pause, pause(0.5); end
        data_metric = all_data{m_idx};
        
        % Iterate through each pair of datasets
        for p_idx = 1:size(pair_idx_all, 1)
            % Get the column indices for the current pair
            i = pair_idx_all(p_idx, 1);
            j = pair_idx_all(p_idx, 2);
            % Find rows where data is present for BOTH datasets in the pair (this is pairwise deletion)
            valid_rows = ~isnan(data_metric(:, i)) & ~isnan(data_metric(:, j));
            % Count the number of subjects with complete data for this specific pair
            effective_n = sum(valid_rows);
            
            % Critical check: if no subjects have valid data for this pair, the analysis is impossible
            if effective_n == 0
                has_critical_warning = true;
                % Generate and store a critical warning message
                warning_msg = sprintf([' -> ' lang.load_data.warning_critical], dataset_names{i}, dataset_names{j});
                fprintf('%s\n', warning_msg);
                warn_count = warn_count + 1;
                low_n_pairs_warnings{warn_count} = warning_msg;
            
            % Warning check: if the number of valid subjects is below the defined threshold
            elseif (effective_n / num_probanden) < min_n_threshold
                % Generate and store a low-N warning message
                warning_msg = sprintf([' -> ' lang.load_data.warning_low_n], ...
                    dataset_names{i}, dataset_names{j}, effective_n, num_probanden, (effective_n / num_probanden)*100, min_n_threshold * 100);
                fprintf('%s\n', warning_msg);
                warn_count = warn_count + 1;
                low_n_pairs_warnings{warn_count} = warning_msg;
            end
        end
    end
    low_n_pairs_warnings = low_n_pairs_warnings(1:warn_count);

    % If any warnings were generated, display a summary and prompt the user for action
    if ~isempty(low_n_pairs_warnings)
        fprintf(['\n' lang.load_data.summary_header '\n']);
        if use_pause, pause(0.5); end
        % Print each collected warning message
        for k = 1:numel(low_n_pairs_warnings)
            fprintf('%s\n', low_n_pairs_warnings{k}); 
            if use_pause, pause(0.5); end
        end
        
        % If a critical warning occurred, the analysis cannot continue. Abort the process.
        if has_critical_warning
            fprintf(['\n' lang.load_data.error_critical_warning '\n']);
            return; % Exit function on error; is_valid remains false
        end
        
        % Inform the user about the pairwise deletion approach and its implications
        fprintf(['\n' lang.load_data.note_pairwise_deletion '\n'])
        if use_pause, pause(0.5); end
        
        if is_in_memory || quiet_mode || is_batch_mode || is_headless
            % Automatically proceed in non-interactive / batch / developer mode after logging warnings
            fprintf([lang.load_data.analysis_continuing '\n']);
        else
            % Interactive confirmation using centralized UserInterface helper
            fprintf(['\n' lang.load_data.note_enter_key '\n']);
            prompt_base = regexprep(lang.load_data.prompt_continue, '\s*\(%s/%s\)\s*\[%s\]:\s*$', '');
            should_continue = HERA.start.UserInterface.get_yes_no_input(prompt_base, true, lang);
            
            if should_continue
                fprintf([lang.load_data.analysis_continuing '\n']);
            else
                fprintf([lang.load_data.analysis_aborted '\n']);
                return; % Exit function on abort; is_valid remains false
            end
        end
    end
    fprintf('-------------------------------------------\n');

    % If all checks are passed and the user agrees to continue, set the validity flag to true
    is_valid = true;
    fprintf([lang.load_data.validation_success '\n']);
end