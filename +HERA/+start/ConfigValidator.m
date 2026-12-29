classdef ConfigValidator
    % CONFIGVALIDATOR - Static class for validating user inputs in HERA.start_ranking.
    %
    % Description:
    %   This class serves as a centralized validation logic provider for the interactive configuration
    %   prompts in 'start_ranking.m'. It strictly separates the logic of verifying inputs from the
    %   user interface code.
    %
    %   Each method is designed to be static and stateless, taking a raw user input (string) and
    %   returning a standardized valid/invalid status, an error message (if applicable), and the
    %   processed value (converted to the correct data type).
    %
    % Syntax:
    %   [isValid, error_msg, value] = HERA.start.ConfigValidator.method_name(input, lang_struct, [options]);
    %
    % Outputs:
    %   isValid   - (logical) True if the input is valid, False otherwise.
    %   error_msg - (char)    A localized error message from the 'lang' structure if invalid.
    %   value     - (varies)  The processed and converted value (e.g., double, char, boolean) ready for use.
    %
    % Usage:
    %   This class is intended to be used within 'while true' loops in the main script:
    %
    %   while true
    %       user_input = input(prompt, 's');
    %       [isValid, error_msg, value] = HERA.start.ConfigValidator.validate_something(user_input, lang);
    %       if isValid
    %           config.value = value;
    %           break;
    %       else
    %           fprintf('%s\n', error_msg);
    %       end
    %   end
    %
    % Author: Lukas von Erdmannsdorff
    
    methods (Static)
        
        %% Main Menu / General Actions
        
        function [isValid, error_msg, value] = validate_main_action(user_input, lang)
            % validate_main_action - Validates the main menu choice (Standard, Manual, Load).
            %
            % Inputs:
            %   user_input - (char) User input string (s/m/l or similar).
            %   lang       - (struct) Language structure for error messages.
            
            isValid = false;
            error_msg = '';
            value = '';
            
            % Default behavior: Empty input defaults to 'Standard'
            clean_input = strtrim(char(user_input));
            if isempty(clean_input)
                value = lang.general.standard_char;
                isValid = true;
                return;
            end
            
            % Check against allowed characters (Standard, Manual, Load)
            if any(strcmpi(clean_input, {lang.general.standard_char, lang.general.manual_char, lang.general.load_char}))
                value = lower(clean_input);
                isValid = true;
            else
                % Construct error message for invalid selection
                error_msg = sprintf(lang.errors.invalid_input_sml, lang.general.standard_char, lang.general.manual_char, lang.general.load_char);
            end
        end

        function [isValid, error_msg, value] = validate_final_action(user_input, lang)
            % validate_final_action - Validates the final action choice (Start, New, Abort).
            
            isValid = false;
            error_msg = '';
            value = '';
            
            % Default behavior: Empty input defaults to 'Start'
            clean_input = strtrim(char(user_input));
            if isempty(clean_input)
                value = lang.general.start_char;
                isValid = true;
                return;
            end
            
            % Check against allowed characters (Start, New, Abort)
            if any(strcmpi(clean_input, {lang.general.start_char, lang.general.new_char, lang.general.abort_char}))
                value = lower(clean_input);
                isValid = true;
            else
                error_msg = lang.errors.invalid_input;
            end
        end

        function [isValid, error_msg, value] = validate_save_choice(user_input, lang)
            % validate_save_choice - Validates the Yes/No input for saving the configuration.
            
            isValid = false;
            error_msg = '';
            value = '';
            
            % Default behavior: Empty input defaults to 'No' (safety first)
            clean_input = strtrim(char(user_input));
            if isempty(clean_input)
                value = lang.general.no_char;
                isValid = true;
                return;
            end
            
            % Check against Yes/No characters
            if any(strcmpi(clean_input, {lang.general.yes_char, lang.general.no_char}))
                value = lower(clean_input);
                isValid = true;
            else
                error_msg = lang.errors.invalid_input;
            end
        end

        %% Generic Helpers (Numeric & Boolean)
        
        function [isValid, error_msg, value] = validate_yes_no(user_input, default_val, lang)
            % validate_yes_no - General validator for Yes/No questions.
            %
            % Returns:
            %   value - (logical) true for 'yes', false for 'no'.
            
            isValid = false;
            error_msg = '';
            value = default_val;
            
            % Use default if input is empty
            clean_input = strtrim(char(user_input));
            if isempty(clean_input)
                value = default_val;
                isValid = true;
                return;
            end
            
            % Check against valid characters
            if any(strcmpi(clean_input, {lang.general.yes_char, lang.general.no_char}))
                value = strcmpi(clean_input, lang.general.yes_char);
                isValid = true;
            else
                error_msg = sprintf(lang.errors.invalid_input_yn, lang.general.yes_char, lang.general.no_char);
            end
        end
        
        function [isValid, error_msg, value] = validate_numeric(user_input, default_val, is_integer, lang, min_val, max_val, min_open, max_open)
            % validate_numeric - check if input is a valid number (int or float) within optional bounds.
            %
            % Inputs:
            %   user_input  - (char) Raw string input.
            %   default_val - (double) Value to use if input is empty.
            %   is_integer  - (logical) If true, enforces integer constraint.
            %   lang        - (struct) Localized language pack.
            %   min_val     - (double, optional) Lower bound (default: 0).
            %   max_val     - (double, optional) Upper bound (default: Inf).
            %   min_open    - (logical, optional) Strict '>' lower bound when true (default: false).
            %   max_open    - (logical, optional) Strict '<' upper bound when true (default: false).
            
            if nargin < 5 || isempty(min_val), min_val = 0; end
            if nargin < 6 || isempty(max_val), max_val = Inf; end
            if nargin < 7 || isempty(min_open), min_open = false; end
            if nargin < 8 || isempty(max_open), max_open = false; end

            isValid = false;
            error_msg = '';
            value = default_val;
            
            % Use default
            clean_input = strtrim(char(user_input));
            if isempty(clean_input)
                value = default_val;
                isValid = true;
                return;
            end
            
            % Convert to number (require isreal to reject complex literals like '1+1i')
            val = str2double(clean_input);
            check_valid = isreal(val) && ~isnan(val) && isfinite(val) && isscalar(val);
            if check_valid
                if min_open
                    in_low = val > min_val;
                else
                    in_low = val >= min_val;
                end
                if max_open
                    in_high = val < max_val;
                else
                    in_high = val <= max_val;
                end
                if ~(in_low && in_high)
                    if nargin >= 5
                        lb = '['; if min_open, lb = '('; end
                        rb = ']'; if max_open, rb = ')'; end
                        range_str = sprintf('%s%g, %g%s', lb, min_val, max_val, rb);
                        error_msg = sprintf(lang.errors.numeric_out_of_range, range_str);
                        return;
                    end
                    check_valid = false;
                end
            end
            
            % Strict integer check if required
            if is_integer && check_valid
                check_valid = check_valid && (val == floor(val));
            end
            
            if check_valid
                value = val;
                isValid = true;
            else
                if is_integer
                    error_msg = lang.errors.positive_integer;
                else
                    error_msg = lang.errors.positive_number;
                end
            end
        end
        
        function [isValid, error_msg, value] = validate_worker_count(user_input, default_val, lang)
            % validate_worker_count - Validates parallel worker count or 'auto'.
            
            isValid = false;
            error_msg = '';
            value = default_val;
            
            clean_input = strtrim(char(user_input));
            if isempty(clean_input)
                value = default_val;
                isValid = true;
                return;
            end
            
            % Special case: 'auto'
            if strcmpi(clean_input, lang.general.auto)
                value = lang.general.auto;
                isValid = true;
                return;
            end
            
            % Otherwise, must be a real positive finite integer
            num_val = str2double(clean_input);
            if isreal(num_val) && ~isnan(num_val) && isfinite(num_val) && isscalar(num_val) && num_val > 0 && (num_val == floor(num_val))
                value = num_val;
                isValid = true;
            else
                error_msg = sprintf(lang.errors.integer_or_auto, lang.general.auto);
            end
        end
        
        %% Data & Folder Selection
        
        function [isValid, error_msg, value] = validate_file_type(user_input, lang)
            % validate_file_type - Validates user selection for .csv or .xlsx.
            
            isValid = false;
            error_msg = '';
            value = '';
            
            % Default to .csv
            clean_input = strtrim(char(user_input));
            if isempty(clean_input)
                value = '.csv';
                isValid = true;
                return;
            end
            
            if strcmpi(clean_input, lang.general.csv_char)
                value = '.csv';
                isValid = true;
            elseif strcmpi(clean_input, lang.general.excel_char)
                value = '.xlsx';
                isValid = true;
            else
                error_msg = sprintf(lang.errors.invalid_input_ce, lang.general.csv_char, lang.general.excel_char);
            end
        end
        
        function [isValid, error_msg, files] = validate_folder_content(folderPath, fileType, lang)
            % validate_folder_content - Checks if the selected folder contains valid files.
            %
            % Inputs:
            %   folderPath - (char) Path returned by uigetdir.
            %   fileType   - (char) Extension to look for (e.g., '.csv').
            
            isValid = false;
            error_msg = '';
            files = [];
            
            % Check if user cancelled the dialog (uigetdir returns 0)
            if isequal(folderPath, 0)
                error_msg = lang.errors.selection_cancelled;
                return;
            end
            
            % Check for files matching the mask (excluding Office lock files and macOS AppleDouble files)
            [~, files] = HERA.start.Utils.list_metric_files(folderPath, fileType);
            
            if ~isempty(files)
                isValid = true;
            else
                error_msg = sprintf(lang.errors.no_files_found, fileType);
            end
        end

        function [isValid, error_msg, value] = validate_metric_count(user_input, max_metrics, lang)
            % validate_metric_count - Validates the number of metrics (1 to max_metrics, max 3).
            
            isValid = false;
            error_msg = '';
            value = max_metrics;
            
            if isempty(user_input)
                value = max_metrics;
                isValid = true;
                return;
            end
            
            num_metrics = str2double(strtrim(char(user_input)));
            % Must be one of the allowed specific real integers
            if isreal(num_metrics) && ~isnan(num_metrics) && isscalar(num_metrics) && num_metrics >= 1 && num_metrics <= max_metrics && num_metrics <= 3 && (num_metrics == floor(num_metrics))
                value = num_metrics;
                isValid = true;
            else
                if max_metrics == 2
                    error_msg = lang.errors.invalid_metric_count_2;
                else
                    error_msg = lang.errors.invalid_metric_count_3;
                end
            end
        end
        
        function [isValid, error_msg, value] = validate_metric_order(user_input, num_metrics, max_index, lang)
            % validate_metric_order - Validates the hierarchical order input.
            %
            % Inputs:
            %   num_metrics - (int) how many metrics are being selected (target length).
            %   max_index   - (int) maximum available metric index (source size).
            
            isValid = false;
            error_msg = '';
            value = [];
            
            % Safe numeric vector parsing (avoids eval-based str2num)
            tokens = regexp(strtrim(char(user_input)), '[\s,;]+', 'split');
            tokens = tokens(~cellfun(@isempty, tokens));
            val = str2double(tokens);
            
            % Validation checklist:
            % 1. Not empty and all finite integers
            % 2. Correct number of elements
            % 3. No index out of bounds or less than 1
            % 4. No duplicates (all unique)
            if isempty(val) || ~isreal(val) || any(isnan(val)) || any(~isfinite(val)) || any(val ~= floor(val)) ...
                || numel(val) ~= num_metrics || max(val) > max_index ...
                || min(val) < 1 || numel(unique(val)) ~= num_metrics
                error_msg = sprintf(lang.errors.invalid_metric_order_dynamic, num_metrics);
            else
                value = val;
                isValid = true;
            end
        end
        
        function [isValid, error_msg, value] = validate_ranking_mode_2_metrics(user_input, lang)
            % validate_ranking_mode_2_metrics - Selects ranking logic for 2-metric case.
            
            isValid = false;
            error_msg = '';
            value = '';
            clean_input = strtrim(char(user_input));
            
            % Default option 1
            if isempty(clean_input)
                value = 'M1_M2';
                isValid = true;
                return;
            end
            
            if strcmp(clean_input, '1')
                value = 'M1_M2';
                isValid = true;
            elseif strcmp(clean_input, '2')
                value = 'M1_M3A';
                isValid = true;
            elseif strcmp(clean_input, '3')
                value = 'M1_M3B';
                isValid = true;
            elseif strcmp(clean_input, '4')
                value = 'M1_POOLED';
                isValid = true;
            else
                error_msg = lang.errors.invalid_metric_logic_2;
            end
        end

        function [isValid, error_msg, value] = validate_ranking_mode_3_metrics(user_input, lang)
            % validate_ranking_mode_3_metrics - Selects ranking logic for 3-metric case.
            
            isValid = false;
            error_msg = '';
            value = '';
            clean_input = strtrim(char(user_input));
            
            % Default option 1 (full compensatory hierarchy)
            if isempty(clean_input)
                value = 'M1_M2_M3';
                isValid = true;
                return;
            end
            
            if strcmp(clean_input, '1')
                value = 'M1_M2_M3';
                isValid = true;
            elseif strcmp(clean_input, '2')
                value = 'M1_M3B_M3B';
                isValid = true;
            elseif strcmp(clean_input, '3')
                value = 'M1_POOLED';
                isValid = true;
            else
                error_msg = lang.errors.invalid_metric_logic_3;
            end
        end
        
        %% Sensitivity & Statistics
        
        function [isValid, error_msg, value] = validate_permutation_choice(user_input, num_started_perms, lang)
            % validate_permutation_choice - Validates selection of alternative hierarchies.
            %
            % Inputs:
            %   user_input        - (char/string) Index list or 'all' (empty defaults to 'all').
            %   num_started_perms - (double) Number of selectable alternative permutations.
            %   lang              - (struct) Localized language pack.
            
            isValid = false;
            error_msg = '';
            value = [];
            
            % Default or 'all' selection
            clean_input = strtrim(char(user_input));
            if isempty(clean_input) || strcmpi(clean_input, lang.general.all)
                value = 'all'; 
                isValid = true;
                return;
            end
            
            % Safe numeric index parsing (avoids eval-based str2num)
            tokens = regexp(clean_input, '[\s,;]+', 'split');
            tokens = tokens(~cellfun(@isempty, tokens));
            selected_indices = str2double(tokens);
            
            % Check bounds, finiteness, real integer values, and uniqueness
            if ~isempty(selected_indices) && isreal(selected_indices) && all(isfinite(selected_indices)) && all(selected_indices == floor(selected_indices)) ...
                && all(selected_indices >= 1) && all(selected_indices <= num_started_perms) ...
                && numel(unique(selected_indices)) == numel(selected_indices)
                value = selected_indices;
                isValid = true;
            else
                error_msg = lang.errors.invalid_input;
            end
        end
        
        function [isValid, error_msg, value] = validate_bootstrap_method(user_input, lang, allow_fixed)
            % validate_bootstrap_method - Validates choice: manual, robust, simple, or (optionally) fixed.
            %
            % Inputs:
            %   user_input  - (char/string) Method selector character (empty defaults to robust).
            %   lang        - (struct) Localized language pack.
            %   allow_fixed - (logical, optional) Permits the fixed-threshold option when true (default: false).
            
            if nargin < 3 || isempty(allow_fixed)
                allow_fixed = false;
            end
            isValid = false;
            error_msg = '';
            value = '';
            
            clean_input = strtrim(char(user_input));
            if isempty(clean_input)
                value = lang.general.robust_char;
                isValid = true;
                return;
            end
            
            allowed_chars = {lang.general.manual_char, lang.general.robust_char, lang.general.simple_char};
            if allow_fixed
                allowed_chars{end+1} = lang.general.fixed_char;
            end
            if any(strcmpi(clean_input, allowed_chars))
                value = lower(clean_input);
                isValid = true;
            else
                error_msg = lang.errors.invalid_input;
            end
        end

        function [isValid, error_msg, value] = validate_optional_threshold(user_input, min_val, max_val, lang)
            % validate_optional_threshold - Validates an optional fixed threshold value (empty = NaN/dynamic).
            %
            % Inputs:
            %   user_input - (char/string) Raw user input (empty or 'auto' -> NaN dynamic).
            %   min_val    - (double) Inclusive lower bound (e.g., 0).
            %   max_val    - (double) Inclusive upper bound (e.g., 1 for Cliff's Delta, Inf for RelDiff).
            %   lang       - (struct) Language structure for localized error messages.
            
            isValid = false;
            error_msg = '';
            value = NaN;
            
            clean_str = strtrim(char(user_input));
            % Empty or 'auto' maps to NaN, the canonical dynamic-threshold sentinel consumed by resolve_fixed_thresholds.
            if isempty(clean_str) || strcmpi(clean_str, lang.general.auto)
                value = NaN;
                isValid = true;
                return;
            end
            
            num_val = str2double(clean_str);
            % Require isreal because str2double parses complex tokens like '0.5+1i' into numeric scalars.
            if ~isnan(num_val) && isfinite(num_val) && isscalar(num_val) && isreal(num_val) ...
                    && num_val >= min_val && num_val <= max_val
                value = num_val;
                isValid = true;
            else
                if isfinite(max_val)
                    error_msg = sprintf(lang.errors.invalid_optional_threshold_range, min_val, max_val);
                else
                    error_msg = sprintf(lang.errors.invalid_optional_threshold_nonneg, min_val);
                end
            end
        end
        
        function [isValid, error_msg, value] = validate_convergence_b_end(b_end, b_start, lang)
            % validate_convergence_b_end - Ensures B_end is strictly greater than B_start.
            %
            % Inputs:
            %   b_end   - (double) Candidate maximum bootstrap sample count.
            %   b_start - (double) Configured starting bootstrap sample count.
            %   lang    - (struct) Localized language pack.
            
            isValid = false;
            error_msg = '';
            value = b_end;
            
            if b_end > b_start
                isValid = true;
            else
                error_msg = sprintf([lang.errors.b_end_error], b_start);
            end
        end
        
        %% Graphics
        
        function [isValid, error_msg, value] = validate_theme_choice(user_input, lang)
            % validate_theme_choice - Validates Dark vs Light theme.
            
            isValid = false;
            error_msg = '';
            value = '';
            
            % Default to light
            if isempty(user_input)
                value = 'light';
                isValid = true;
                return;
            end
            
            clean_input = lower(strtrim(user_input));
            if any(strcmp(clean_input, {lang.general.dark_char, 'dark'}))
                value = 'dark';
                isValid = true;
            elseif any(strcmp(clean_input, {lang.general.light_char, 'light'}))
                value = 'light';
                isValid = true;
            elseif any(strcmp(clean_input, {lang.general.cb_light_char, 'colourblind light', 'colourblind_light'}))
                value = 'colourblind light';
                isValid = true;
            elseif any(strcmp(clean_input, {lang.general.cb_dark_char, 'colourblind dark', 'colourblind_dark'}))
                value = 'colourblind dark';
                isValid = true;
            else
                error_msg = sprintf(lang.errors.invalid_input_theme, lang.general.light_char, lang.general.dark_char, lang.general.cb_light_char, lang.general.cb_dark_char);
            end
        end

        %% Multi-Metric Data Preparation Validators

        function [isValid, error_msg, value] = validate_nan_policy(user_input, default_policy, lang)
            % validate_nan_policy - Validates NaN policy ('strict' or 'omitnan') for HERA.prepare_data.
            %
            % Inputs:
            %   user_input     - (char/string) Policy token ('strict'/'s' or 'omitnan'/'o'/'partial').
            %   default_policy - (char/string) Fallback policy returned when user_input is empty.
            %   lang           - (struct) Localized language pack.

            isValid = false;
            error_msg = '';
            value = '';

            clean_str = lower(strtrim(char(user_input)));
            if isempty(clean_str)
                value = lower(strtrim(char(default_policy)));
                isValid = true;
                return;
            end

            if any(strcmp(clean_str, {'strict', 's'}))
                value = 'strict';
                isValid = true;
            elseif any(strcmp(clean_str, {'omitnan', 'o', 'partial'}))
                value = 'omitnan';
                isValid = true;
            else
                error_msg = lang.prepare_data.error_invalid_nan_policy;
            end
        end

        function [isValid, error_msg, value] = validate_polarity(user_input, lang)
            % validate_polarity - Validates metric polarity (+1 = higher is better, -1 = lower is better).

            isValid = false;
            error_msg = '';
            value = 1;

            clean_str = lower(strtrim(char(user_input)));
            if isempty(clean_str) || any(strcmp(clean_str, {'h', 'higher', 'high', 'max', '+', '+1', '1', 'up'}))
                value = 1;
                isValid = true;
            elseif any(strcmp(clean_str, {'l', 'lower', 'low', 'min', '-', '-1', 'down', 'invert'}))
                value = -1;
                isValid = true;
            else
                error_msg = lang.prepare_data.error_invalid_polarity;
            end
        end

        function [isValid, error_msg, value] = validate_metric_selection_multi(user_input, max_idx, lang)
            % validate_metric_selection_multi - Validates selection of >= 2 unique metrics (or 'all').
            %
            % Inputs:
            %   user_input - (char/string) Delimited metric indices or 'all'.
            %   max_idx    - (double) Total number of available metrics (>= 2 required).
            %   lang       - (struct) Localized language pack.

            isValid = false;
            error_msg = '';
            value = [];

            clean_str = lower(strtrim(char(user_input)));
            % Multi-metric aggregation in HERA.prepare_data requires at least two distinct metrics.
            if isempty(clean_str) || strcmp(clean_str, lower(lang.general.all)) || strcmp(clean_str, 'all')
                if max_idx >= 2
                    value = 1:max_idx;
                    isValid = true;
                else
                    error_msg = sprintf(lang.prepare_data.error_invalid_metric_selection, max_idx);
                end
                return;
            end

            % Safe numeric vector parsing via regexp + str2double (avoids eval-based str2num).
            tokens = regexp(clean_str, '[\s,;]+', 'split');
            tokens = tokens(~cellfun(@isempty, tokens));
            indices = str2double(tokens);

            % Require >= 2 unique, finite, in-bounds integer indices.

            if numel(indices) >= 2 && isreal(indices) && all(isfinite(indices)) && all(indices == floor(indices)) ...
                    && all(indices >= 1) && all(indices <= max_idx) ...
                    && numel(unique(indices)) == numel(indices)
                value = indices;
                isValid = true;
            else
                error_msg = sprintf(lang.prepare_data.error_invalid_metric_selection, max_idx);
            end
        end

        function [isValid, error_msg, value] = validate_composite_name(user_input, default_name, lang)
            % validate_composite_name - Validates a safe output composite metric filename stem.
            %
            % Inputs:
            %   user_input   - (char/string) Desired output filename stem (empty uses default_name).
            %   default_name - (char/string) Default stem from HERA.default().prepare.
            %   lang         - (struct) Localized language pack.

            isValid = false;
            error_msg = '';
            value = '';

            clean_str = strtrim(char(user_input));
            if isempty(clean_str)
                clean_str = strtrim(char(default_name));
            end

            % Strip accidental trailing .csv or .xlsx extension so exports never create name.csv.csv
            clean_str = regexprep(clean_str, '\.(csv|xlsx)$', '', 'ignorecase');
            clean_str = strtrim(clean_str);

            % Reject Windows/POSIX reserved filename chars, ASCII control chars, hidden dotfiles,
            % and '..' segments to guarantee cross-platform filename safety and prevent path traversal.
            has_illegal_chars = ~isempty(regexp(clean_str, '[<>:"/\\|?*\x00-\x1f]', 'once'));
            if isempty(clean_str) || startsWith(clean_str, '.') || contains(clean_str, '..') || has_illegal_chars
                error_msg = lang.prepare_data.error_invalid_composite_name;
            else
                value = clean_str;
                isValid = true;
            end
        end

        function [isValid, error_msg, cfg] = validate_prepare_config(cfg, prep_defaults, lang)
            % validate_prepare_config - Validates fields of a loaded JSON preparation configuration.
            %
            % Syntax:
            %   [isValid, error_msg, cfg] = HERA.start.ConfigValidator.validate_prepare_config(cfg, prep_defaults, lang)
            %
            % Description:
            %   Stateless validator checking file format, NaN policy, diagnostic thresholds,
            %   composite filename stem, direction-vector length, and boolean flags for
            %   HERA.prepare_data JSON configurations.
            %
            % Inputs:
            %   cfg           - (struct) Loaded preparation configuration struct pre-populated
            %                   via HERA.start.Utils.fill_defaults.
            %   prep_defaults - (struct) Defaults from HERA.default().prepare.
            %   lang          - (struct) Localized string table loaded via HERA.get_language().
            %
            % Outputs:
            %   isValid       - (logical) True if all fields satisfy their contracts.
            %   error_msg     - (char) Localized validation error message when invalid.
            %   cfg           - (struct) Normalized configuration struct.

            import HERA.start.Utils
            isValid = false;
            error_msg = '';

            % 1. Validate folderPath/output_dir types (when supplied), metric_names, fileType, and output_file_type before char().
            if isfield(cfg, 'folderPath') && ~isempty(cfg.folderPath) && ...
                    ~(ischar(cfg.folderPath) || (isstring(cfg.folderPath) && isscalar(cfg.folderPath)))
                error_msg = lang.prepare_data.error_incomplete_config;
                return;
            end
            if isfield(cfg, 'output_dir') && ~isempty(cfg.output_dir) && ...
                    ~(ischar(cfg.output_dir) || (isstring(cfg.output_dir) && isscalar(cfg.output_dir)))
                error_msg = lang.prepare_data.error_incomplete_config;
                return;
            end
            if ischar(cfg.metric_names) || ~(iscell(cfg.metric_names) || isstring(cfg.metric_names))
                error_msg = sprintf(lang.prepare_data.err_min_metrics, 1);
                return;
            end
            if iscell(cfg.metric_names) && ~all(cellfun(@(c) ischar(c) || (isstring(c) && isscalar(c)), cfg.metric_names))
                error_msg = lang.prepare_data.error_incomplete_config;
                return;
            end
            mn_list = cellstr(string(cfg.metric_names(:)'));
            if numel(mn_list) < 2 || any(cellfun(@(s) isempty(strtrim(s)), mn_list))
                error_msg = sprintf(lang.prepare_data.err_min_metrics, numel(mn_list));
                return;
            end
            if numel(unique(mn_list)) ~= numel(mn_list)
                error_msg = lang.prepare_data.err_duplicate_metric_names;
                return;
            end
            cfg.metric_names = mn_list;

            if ~(ischar(cfg.fileType) || (isstring(cfg.fileType) && isscalar(cfg.fileType)))
                error_msg = sprintf(lang.prepare_data.err_invalid_file_type, lang.errors.non_string_token);
                return;
            end
            ft = char(cfg.fileType);
            if ~any(strcmpi(ft, {'.csv', '.xlsx'}))
                error_msg = sprintf(lang.prepare_data.err_invalid_file_type, ft);
                return;
            end
            cfg.fileType = lower(ft);

            if ~isempty(cfg.output_file_type)
                if ~(ischar(cfg.output_file_type) || (isstring(cfg.output_file_type) && isscalar(cfg.output_file_type)))
                    error_msg = sprintf(lang.prepare_data.err_invalid_output_file_type, lang.errors.non_string_token);
                    return;
                end
                oft = lower(strtrim(char(cfg.output_file_type)));
                if ~isempty(oft) && ~any(strcmp(oft, {'.csv', '.xlsx'}))
                    error_msg = sprintf(lang.prepare_data.err_invalid_output_file_type, oft);
                    return;
                end
                cfg.output_file_type = oft;
            end

            % 2. Validate NaN handling policy ('strict' or 'omitnan').
            if ~(ischar(cfg.nan_policy) || (isstring(cfg.nan_policy) && isscalar(cfg.nan_policy)))
                error_msg = lang.prepare_data.error_invalid_nan_policy;
                return;
            end
            [np_ok, np_err, np_val] = HERA.start.ConfigValidator.validate_nan_policy(cfg.nan_policy, prep_defaults.nan_policy, lang);
            if ~np_ok
                error_msg = np_err;
                return;
            end
            cfg.nan_policy = np_val;

            % 3. Validate diagnostic threshold domains:
            %    - collinearity_threshold in (0, 1]: Spearman |rho| bound (0 would flag every pair).
            %    - min_data_completeness in [0, 1]: valid paired fraction.
            %    - min_pairwise_subjects integer >= 1: minimum valid subjects per candidate pair.
            %    - constant_tol >= 0: spread guard (0 disables near-constant collapsing).
            %    safe_scalar_num prevents sprintf from interpreting char/vector values as ASCII codes.
            if ~isnumeric(cfg.collinearity_threshold) || ~isscalar(cfg.collinearity_threshold) || ...
                    ~isreal(cfg.collinearity_threshold) || ~isfinite(cfg.collinearity_threshold) || ...
                    cfg.collinearity_threshold <= 0 || cfg.collinearity_threshold > 1
                error_msg = sprintf(lang.prepare_data.err_collinearity_range, safe_scalar_num(cfg.collinearity_threshold));
                return;
            end
            if ~isnumeric(cfg.min_data_completeness) || ~isscalar(cfg.min_data_completeness) || ...
                    ~isreal(cfg.min_data_completeness) || ~isfinite(cfg.min_data_completeness) || ...
                    cfg.min_data_completeness < 0 || cfg.min_data_completeness > 1
                error_msg = sprintf(lang.prepare_data.err_completeness_range, safe_scalar_num(cfg.min_data_completeness));
                return;
            end
            if ~isnumeric(cfg.min_pairwise_subjects) || ~isscalar(cfg.min_pairwise_subjects) || ...
                    ~isreal(cfg.min_pairwise_subjects) || ~isfinite(cfg.min_pairwise_subjects) || ...
                    cfg.min_pairwise_subjects < 1 || cfg.min_pairwise_subjects ~= floor(cfg.min_pairwise_subjects)
                error_msg = sprintf(lang.prepare_data.err_pairwise_subjects_range, safe_scalar_num(cfg.min_pairwise_subjects));
                return;
            end
            if ~isnumeric(cfg.constant_tol) || ~isscalar(cfg.constant_tol) || ...
                    ~isreal(cfg.constant_tol) || ~isfinite(cfg.constant_tol) || cfg.constant_tol < 0
                error_msg = sprintf(lang.prepare_data.err_constant_tol_range, safe_scalar_num(cfg.constant_tol));
                return;
            end

            % 4. Validate composite filename stem.
            if ~(ischar(cfg.composite_name) || (isstring(cfg.composite_name) && isscalar(cfg.composite_name)))
                error_msg = lang.prepare_data.error_invalid_composite_name;
                return;
            end
            [cn_ok, cn_err, cn_val] = HERA.start.ConfigValidator.validate_composite_name(cfg.composite_name, prep_defaults.composite_name, lang);
            if ~cn_ok
                error_msg = cn_err;
                return;
            end
            cfg.composite_name = cn_val;

            % Empty directions is the sentinel for all +1 (higher-is-better); non-empty must match metric_names 1-to-1.
            if ~isempty(cfg.directions)
                if ischar(cfg.directions) || ~(isnumeric(cfg.directions) || iscell(cfg.directions) || isstring(cfg.directions))
                    error_msg = lang.prepare_data.error_invalid_polarity;
                    return;
                end
                if numel(cfg.directions) ~= numel(cfg.metric_names)
                    error_msg = sprintf(lang.prepare_data.err_direction_length, numel(cfg.directions), numel(cfg.metric_names));
                    return;
                end
                norm_dirs = zeros(1, numel(cfg.directions));
                for d_idx = 1:numel(cfg.directions)
                    if iscell(cfg.directions)
                        d_item = cfg.directions{d_idx};
                    else
                        d_item = cfg.directions(d_idx);
                    end
                    if isnumeric(d_item) && isscalar(d_item) && isreal(d_item) && ismember(double(d_item), [-1, 1])
                        norm_dirs(d_idx) = double(d_item);
                    elseif ischar(d_item) || (isstring(d_item) && isscalar(d_item))
                        if isempty(strtrim(char(d_item)))
                            error_msg = lang.prepare_data.error_invalid_polarity;
                            return;
                        end
                        [p_ok, p_err, p_val] = HERA.start.ConfigValidator.validate_polarity(d_item, lang);
                        if ~p_ok
                            error_msg = p_err;
                            return;
                        end
                        norm_dirs(d_idx) = p_val;
                    else
                        error_msg = lang.prepare_data.error_invalid_polarity;
                        return;
                    end
                end
                cfg.directions = norm_dirs;
            end

            % Validate optional min_valid_metrics integer bounds in [1, M].
            if ~isempty(cfg.min_valid_metrics)
                if ~isnumeric(cfg.min_valid_metrics) || ~isscalar(cfg.min_valid_metrics) || ...
                        ~isreal(cfg.min_valid_metrics) || ~isfinite(cfg.min_valid_metrics) || ...
                        cfg.min_valid_metrics ~= floor(cfg.min_valid_metrics) || ...
                        cfg.min_valid_metrics < 1 || cfg.min_valid_metrics > numel(cfg.metric_names)
                    error_msg = sprintf(lang.prepare_data.err_invalid_min_valid_metrics, numel(cfg.metric_names));
                    return;
                end
                cfg.min_valid_metrics = double(cfg.min_valid_metrics);
            end

            % 5. Strictly parse boolean flags (avoiding bare logical('false') == true) and translate
            %    thrown validation errors into this method's stateless [isValid, error_msg, cfg] contract.
            try
                cfg.save_reports = Utils.parse_logical_flag(cfg.save_reports, 'save_reports', lang);
                if isfield(cfg, 'quiet')
                    cfg.quiet = Utils.parse_logical_flag(cfg.quiet, 'quiet', lang);
                end
            catch ME
                error_msg = ME.message;
                return;
            end

            isValid = true;
        end
        
    end
end

function v = safe_scalar_num(x)
% SAFE_SCALAR_NUM - Returns real scalar double if valid, otherwise NaN (prevents sprintf char-code expansion).
%
% Inputs:
%   x - (any) Candidate threshold value to normalize for formatting.
%
% Outputs:
%   v - (double) Real scalar double value, or NaN if invalid/non-numeric.
    if isnumeric(x) && isscalar(x) && isreal(x)
        v = double(x);
    else
        v = NaN;
    end
end
