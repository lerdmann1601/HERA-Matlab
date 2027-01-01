classdef Utils
    % UTILS - Shared stateless utility functions for the +HERA package.
    %
    % Description:
    %   Centralizes configuration merging, recursive sanitization, deployment-aware
    %   language loading, heuristic field stripping, metric file listing, and
    %   preparation config unwrapping across start_ranking, prepare_data,
    %   setup_environment, and export_results.
    %
    %   These methods are stateless and support both standard MATLAB execution and
    %   deployed environments (MATLAB Compiler).
    %
    % Author: Lukas von Erdmannsdorff
    
    methods (Static)
        
        function loadedInput = fill_defaults(loadedInput, default)
            % fill_defaults - Recursively merges a loaded configuration with default settings.
            %
            % Description:
            %   This function ensures that a configuration structure (e.g., loaded from a JSON file)
            %   contains all necessary fields required by the HERA application. It takes a loaded
            %   structure and a default structure. Any fields present in 'default' but missing
            %   in 'loadedInput' are added. 
            %
            %   It handles nested structures recursively.
            %   It also intelligently handles empty fields: standard fields are filled with defaults
            %   if empty, but specific "dynamic" fields (like file paths) are left empty to allow
            %   re-prompting or error handling later.
            %
            % Syntax:
            %   loadedInput = HERA.start.Utils.fill_defaults(loadedInput, default);
            %
            % Inputs:
            %   loadedInput - (struct) The configuration structure loaded from a file (or part of it).
            %   default     - (struct) The reference structure containing default values.
            %
            % Outputs:
            %   loadedInput - (struct) The merged structure with defaults filled in.
            
            % Ensure loadedInput is a scalar struct even if the input was empty, non-struct, or an array.
            if ~isstruct(loadedInput) || ~isscalar(loadedInput), loadedInput = struct(); end 
            
            % Iterate through all fields in the default structure.
            fields = fieldnames(default); 
            for j = 1:length(fields)
                fieldName = fields{j};
                defaultVal = default.(fieldName);
                
                % Case 1: If a field is completely missing in the loaded config, add it from defaults.
                if ~isfield(loadedInput, fieldName)
                    loadedInput.(fieldName) = defaultVal;
                
                % Case 2: If a field is a struct in both, recurse to fill nested fields.
                elseif isstruct(loadedInput.(fieldName)) && isstruct(defaultVal)
                    loadedInput.(fieldName) = HERA.start.Utils.fill_defaults(loadedInput.(fieldName), defaultVal);
                
                % Case 3: If a field exists but is empty, we decide whether to fill it.
                elseif isempty(loadedInput.(fieldName))
                     % Define a list of "dynamic" / sentinel fields that should NOT be auto-filled if explicitly empty.
                     % Includes paths/selections, optional manual/fixed overrides, and Simple-mode sentinels.
                     %   - smoothing_window / convergence_streak_needed: [] encodes Simple (unsmoothed) mode.
                     %   - manual_B_* / fixed_* / min_valid_metrics / directions / output_file_type: [] means auto/inherit/+1.
                     %   - folderPath / output_dir / metric_names / fileType / ranking_mode / selected_permutations:
                     %     kept empty so incomplete configs trigger re-prompting or fail-fast validation.
                     is_dynamic_path = any(strcmpi(fieldName, {'output_dir', 'folderPath', 'metric_names', 'fileType', ...
                         'selected_permutations', 'ranking_mode', 'manual_B_thr', 'manual_B_ci', 'manual_B_rank', ...
                         'fixed_d_thresh', 'fixed_rel_thresh', 'smoothing_window', 'convergence_streak_needed', ...
                         'min_valid_metrics', 'directions', 'output_file_type'}));
                     
                     % Only fill with default if it is NOT a dynamic path field.
                     if ~is_dynamic_path
                        loadedInput.(fieldName) = defaultVal;
                     end
                end
            end
        end
        
        function lang = language_code(language_code)
            % language_code - Loads the JSON language file for user-facing strings.
            %
            % Description:
            %   Loads the specified language definition file (e.g., 'en.json') and returns
            %   it as a MATLAB structure. Supports standard MATLAB execution as well as
            %   deployed environments (CTF root and standalone application root).
            %
            % Syntax:
            %   lang = HERA.start.Utils.language_code('en');
            %
            % Inputs:
            %   language_code - (char) The language code to load (e.g., 'en').
            %
            % Outputs:
            %   lang - (struct) A structure containing all text strings.

            language_code = char(language_code);
            current_path = fileparts(mfilename('fullpath'));
            hera_path = fileparts(current_path);
            file_name = [language_code, '.json'];

            % Priority 1: Relative package path (MATLAB IDE, unit tests, and preserved runtime layout)
            possible_paths = {fullfile(hera_path, 'language')};

            % Priority 2+: Deployed runtime fallbacks:
            % - Python/Shared Runtime -> CTF root ('language' handles AdditionalFiles inclusion, '+HERA/language' mirrors source)
            % - Standalone EXE/APP -> Application root via mcr.runtime.getApplicationRoot()
            if isdeployed
                try
                    root = ctfroot();
                    possible_paths{end+1} = fullfile(root, 'language');
                    possible_paths{end+1} = fullfile(root, '+HERA', 'language');
                catch
                    % 'ctfroot' can fail in strict standalone runtimes; continue probing.
                end
                try
                    app_root = mcr.runtime.getApplicationRoot();
                    possible_paths{end+1} = fullfile(app_root, 'language');
                catch
                    % 'mcr.runtime' is unavailable outside standalone runtime contexts.
                end
            end

            file_path = '';
            for i = 1:numel(possible_paths)
                candidate = fullfile(possible_paths{i}, file_name);
                if isfile(candidate)
                    file_path = candidate;
                    break;
                end
            end

            if isempty(file_path)
                error('HERA:Language:FileNotFound', ...
                    'Language file for code "%s" could not be found. Searched: %s', ...
                    language_code, strjoin(possible_paths, ', '));
            end

            try
                json_text = fileread(file_path);
                lang = jsondecode(json_text);
            catch ME
                error('HERA:Language:ParseFailed', ...
                    'Failed to load or parse language file "%s": %s', file_path, ME.message);
            end
        end

        function sys = strip_system_heuristics(sys)
            % strip_system_heuristics - Removes machine-specific tuning heuristics from a system struct.
            %
            % Syntax:
            %   sys = HERA.start.Utils.strip_system_heuristics(sys)
            %
            % Description:
            %   Strips hardware/performance tuning fields before exporting configuration JSON
            %   or results metadata while preserving 'rng_chunk_size' for RNG reproducibility.
            %
            % Inputs:
            %   sys - (struct) The userInput.system or config.system structure.
            %
            % Outputs:
            %   sys - (struct) Cleaned structure without transient tuning fields.
            if ~isstruct(sys)
                return;
            end
            % Strip host-specific RAM/batching/parfor tuning heuristics so portable JSON configs stay clean;
            % rng_chunk_size is intentionally excluded because it governs chunked RNG substream reproducibility.
            heuristic_fields = {'target_memory', 'mem_per_gb_ram', 'min_target_memory', ...
                'min_batch_size', 'max_batch_size', 'respect_ram_over_min_batch', ...
                'jack_parfor_thr', 'jack_vec_limit', 'delta_mat_limit'};
            for i = 1:numel(heuristic_fields)
                hf = heuristic_fields{i};
                if isfield(sys, hf)
                    sys = rmfield(sys, hf);
                end
            end
        end

        function [metric_names, files] = list_metric_files(folderPath, fileType)
            % list_metric_files - Lists valid metric files in a folder excluding temp/hidden files.
            %
            % Syntax:
            %   [metric_names, files] = HERA.start.Utils.list_metric_files(folderPath, fileType)
            %
            % Description:
            %   Filters out directories, Excel lock files ('~$*'), and macOS AppleDouble
            %   files ('._*'), and strips the escaped file extension case-insensitively
            %   to derive metric names.
            %
            % Inputs:
            %   folderPath - (char/string) Folder containing metric files.
            %   fileType   - (char/string) Extension including dot (e.g., '.csv' or '.xlsx').
            %
            % Outputs:
            %   metric_names - {1 x K} cell array of file stems without extension.
            %   files        - Struct array of filtered dir() entries.
            ext_str = char(fileType);
            files = dir(fullfile(char(folderPath), ['*' ext_str]));
            if isempty(files)
                metric_names = {};
                return;
            end
            % Exclude Excel lock files ('~$*') and macOS AppleDouble sidecars ('._*') that match *.xlsx/*.csv.
            valid_mask = ~[files.isdir] & ~startsWith({files.name}, '~$') & ~startsWith({files.name}, '._');
            files = files(valid_mask);
            % Escape the literal leading dot in '.csv'/'.xlsx' so regexprep does not treat '.' as a wildcard.
            ext_pattern = [regexptranslate('escape', ext_str) '$'];
            metric_names = regexprep({files.name}, ext_pattern, '', 'ignorecase');
        end

        function cfg = unwrap_prepare_struct(raw_cfg, lang)
            % unwrap_prepare_struct - Extracts preparation config from wrapped or flat JSON/struct payloads.
            %
            % Syntax:
            %   cfg = HERA.start.Utils.unwrap_prepare_struct(raw_cfg, lang)
            %
            % Description:
            %   Accepts flat prepare_data structs as well as JSON payloads wrapped under
            %   'prepareConfig', 'prepare', or 'userInput', rejecting non-scalar or
            %   non-struct payloads fail-fast with HERA:PrepareData:InvalidConfig.
            %
            % Inputs:
            %   raw_cfg - Candidate JSON-decoded or programmatic configuration struct.
            %   lang    - (struct) Localized language pack containing prepare_data error strings.
            %
            % Outputs:
            %   cfg     - (struct) Unwrapped scalar preparation configuration struct.
            % Require scalar struct because jsondecode maps JSON object arrays to non-scalar struct arrays.
            if ~isstruct(raw_cfg) || ~isscalar(raw_cfg)
                error('HERA:PrepareData:InvalidConfig', '%s', lang.prepare_data.err_invalid_config_payload);
            end
            % Priority matches PrepareWizard exports ('prepareConfig'), default().prepare ('prepare'),
            % start_ranking exports ('userInput'), and flat programmatic structs.
            if isfield(raw_cfg, 'prepareConfig') && isstruct(raw_cfg.prepareConfig) && isscalar(raw_cfg.prepareConfig)
                cfg = raw_cfg.prepareConfig;
            elseif isfield(raw_cfg, 'prepare') && isstruct(raw_cfg.prepare) && isscalar(raw_cfg.prepare)
                cfg = raw_cfg.prepare;
            elseif isfield(raw_cfg, 'userInput') && isstruct(raw_cfg.userInput) && isscalar(raw_cfg.userInput)
                cfg = raw_cfg.userInput;
            else
                cfg = raw_cfg;
            end
        end

        function cfg = unwrap_multitask_struct(raw_cfg, lang)
            % unwrap_multitask_struct - Extracts multi-task config from wrapped or flat JSON/struct payloads.
            %
            % Syntax:
            %   cfg = HERA.start.Utils.unwrap_multitask_struct(raw_cfg, lang)
            %
            % Description:
            %   Accepts flat aggregate_tasks structs as well as JSON payloads wrapped under
            %   'multitaskConfig' or 'multitask', rejecting non-scalar or non-struct payloads
            %   fail-fast with HERA:MultiTask:InvalidConfig.
            %
            % Inputs:
            %   raw_cfg - Candidate JSON-decoded or programmatic configuration struct.
            %   lang    - (struct) Localized language pack containing multitask error strings.
            %
            % Outputs:
            %   cfg     - (struct) Unwrapped scalar multi-task configuration struct.
            if ~isstruct(raw_cfg) || ~isscalar(raw_cfg)
                error('HERA:MultiTask:InvalidConfig', '%s', lang.multitask.err_invalid_config_payload);
            end
            if isfield(raw_cfg, 'multitaskConfig')
                if ~isstruct(raw_cfg.multitaskConfig) || ~isscalar(raw_cfg.multitaskConfig)
                    error('HERA:MultiTask:InvalidConfig', '%s', lang.multitask.err_invalid_config_payload);
                end
                cfg = raw_cfg.multitaskConfig;
            elseif isfield(raw_cfg, 'multitask') && ~isfield(raw_cfg, 'tasks')
                if ~isstruct(raw_cfg.multitask) || ~isscalar(raw_cfg.multitask)
                    error('HERA:MultiTask:InvalidConfig', '%s', lang.multitask.err_invalid_config_payload);
                end
                cfg = raw_cfg.multitask;
            else
                cfg = raw_cfg;
            end
        end

        function s = clean_struct(s)
            % clean_struct - Recursively sanitizes struct fields to pure doubles.
            %
            % Description:
            %   Helper to recursively sanitize struct fields.
            %   Handles structs and cell arrays to ensure deep sanitization of the configuration.
            %   Crucially, it converts numeric-strings (e.g. "3") to real doubles, preventing
            %   type mismatch errors in parallel computing or logical comparisons.
            %
            % Syntax:
            %   cleaned = HERA.start.Utils.clean_struct(inputStruct);
            %
            % Inputs:
            %   s - (struct) The input structure to clean.
            %
            % Outputs:
            %   s - (struct) The sanitized structure.
            
            % Handle struct arrays safely when clean_struct is invoked directly or recursively on cell entries.
            if ~isstruct(s)
                return;
            end
            if ~isscalar(s)
                for idx = 1:numel(s)
                    s(idx) = HERA.start.Utils.clean_struct(s(idx));
                end
                return;
            end

            % Identifier, path, and label fields must never be coerced to numeric types
            % Otherwise numeric-looking labels (e.g., ID '001', composite_name '2026') lose leading zeros or break string comparisons.
            text_fields = {'folderPath', 'output_dir', 'fileType', 'language', ...
                           'plot_theme', 'ranking_mode', 'metric_names', ...
                           'available_metrics', 'dataset_names', 'subject_ids', 'timestamp', ...
                           'nan_policy', 'composite_name', 'output_file_type', 'name', 'Dist', ...
                           'mode', 'rank_source', 'missing_models', 'scheduling_mode', ...
                           'result_path', 'task_names', 'method_names', 'task_name'};

            fields = fieldnames(s);
            for i = 1:numel(fields)
                val = s.(fields{i});
                is_text_field = any(strcmp(fields{i}, text_fields));
              
                if isstruct(val)
                    % Recursively clean struct content (handle struct arrays correctly)
                    for j = 1:numel(val)
                        val(j) = HERA.start.Utils.clean_struct(val(j));
                    end
                    s.(fields{i}) = val;
                    
                elseif iscell(val)
                    % Recursively clean cell array content
                    for k = 1:numel(val)
                        c_val = val{k};
                        if isstruct(c_val)
                            val{k} = HERA.start.Utils.clean_struct(c_val);
                        elseif isnumeric(c_val)
                            val{k} = double(c_val);
                        elseif (isstring(c_val) || ischar(c_val)) && ~is_text_field
                             % Convert numeric strings (e.g. "3") to doubles
                             % Require ~isinf and isreal because str2double('inf') -> Inf and str2double('i'/'j') -> 0+1i.
                             num_val = str2double(c_val);
                             if all(~isnan(num_val), 'all') && all(~isinf(num_val), 'all') && all(isreal(num_val), 'all')
                                 val{k} = num_val;
                             end
                        end
                    end
                    s.(fields{i}) = val;
                    
                elseif isnumeric(val)
                    s.(fields{i}) = double(val);
                
                elseif (isstring(val) || ischar(val)) && ~is_text_field
                     % Convert numeric strings (e.g. "3") to doubles
                     % Require ~isinf and isreal because str2double('inf') -> Inf and str2double('i'/'j') -> 0+1i.
                     num_val = str2double(val);
                     if all(~isnan(num_val), 'all') && all(~isinf(num_val), 'all') && all(isreal(num_val), 'all')
                         s.(fields{i}) = num_val;
                     end
                end
            end
        end

        function flag = parse_logical_flag(val, field_name, lang, err_id)
            % parse_logical_flag - Strictly parses boolean configuration values without MATLAB logical(str) pitfalls.
            %
            % Syntax:
            %   flag = HERA.start.Utils.parse_logical_flag(val, field_name, lang)
            %   flag = HERA.start.Utils.parse_logical_flag(val, field_name, lang, err_id)
            %
            % Description:
            %   Safely converts logical scalars, finite 0/1 numeric scalars, or recognized
            %   text tokens ('true'/'1'/'yes' vs. 'false'/'0'/'no') into a scalar logical.
            %   Prevents MATLAB's bare logical('false') == [1 1 1 1 1] bug on JSON or CLI inputs.
            %
            % Inputs:
            %   val        - Candidate boolean value (logical, numeric, char, or string scalar).
            %   field_name - (char/string) Parameter name used in localized error messages.
            %   lang       - (struct) Localized language pack containing prepare_data.err_invalid_boolean_flag.
            %   err_id     - (char/string, optional) Error identifier (default: 'HERA:PrepareData:InvalidBooleanFlag').
            %
            % Outputs:
            %   flag       - (logical) Scalar true or false.
            if nargin < 4 || isempty(err_id)
                err_id = 'HERA:PrepareData:InvalidBooleanFlag';
            end
            if islogical(val) && isscalar(val)
                flag = val;
                return;
            elseif isnumeric(val) && isscalar(val) && isreal(val) && isfinite(val) && ismember(val, [0, 1])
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
            error(char(err_id), lang.prepare_data.err_invalid_boolean_flag, field_name);
        end

        function [use_robust, smooth_win, streak_req] = resolve_robust_convergence(stage_cfg)
            % resolve_robust_convergence - Resolves whether Robust Convergence mode is active and its integer parameters.
            %
            % Syntax:
            %   [use_robust, smooth_win, streak_req] = HERA.start.Utils.resolve_robust_convergence(stage_cfg)
            %
            % Description:
            %   Single Source of Truth matching HERA.stats.check_convergence: Robust Mode
            %   requires both smoothing_window and convergence_streak_needed to be finite real
            %   positive scalars (> 0), rounded to effective integer bounds >= 1. Non-positive,
            %   empty, or non-finite values fall back cleanly to Simple Mode so plotting,
            %   summary logging, and convergence checks never diverge or crash movmean.
            %
            % Inputs:
            %   stage_cfg - (struct) Stage bootstrap configuration (bootstrap_thresholds/ci/ranks).
            %
            % Outputs:
            %   use_robust - (logical) True when Robust Convergence smoothing is active.
            %   smooth_win - (double) Effective integer trailing window (>= 1), or NaN in Simple Mode.
            %   streak_req - (double) Effective integer consecutive-step streak (>= 1), or NaN in Simple Mode.
            use_robust = false;
            smooth_win = NaN;
            streak_req = NaN;
            if ~isstruct(stage_cfg) || ~isscalar(stage_cfg)
                return;
            end
            has_sw = isfield(stage_cfg, 'smoothing_window') && ~isempty(stage_cfg.smoothing_window) && ...
                isnumeric(stage_cfg.smoothing_window) && isscalar(stage_cfg.smoothing_window) && ...
                isreal(stage_cfg.smoothing_window) && isfinite(stage_cfg.smoothing_window) && ...
                stage_cfg.smoothing_window > 0;
            has_st = isfield(stage_cfg, 'convergence_streak_needed') && ~isempty(stage_cfg.convergence_streak_needed) && ...
                isnumeric(stage_cfg.convergence_streak_needed) && isscalar(stage_cfg.convergence_streak_needed) && ...
                isreal(stage_cfg.convergence_streak_needed) && isfinite(stage_cfg.convergence_streak_needed) && ...
                stage_cfg.convergence_streak_needed > 0;
            if has_sw && has_st
                use_robust = true;
                % Mirror check_convergence rounding so movmean window lengths and %d logs stay exact integers.
                smooth_win = max(1, round(double(stage_cfg.smoothing_window)));
                streak_req = max(1, round(double(stage_cfg.convergence_streak_needed)));
            end
        end
        
    end
end
