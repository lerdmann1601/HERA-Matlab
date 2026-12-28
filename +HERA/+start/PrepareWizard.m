function [prepConfig, proceed] = PrepareWizard(prep_defaults, lang)
% PREPAREWIZARD - Interactive CLI configuration wizard for HERA.prepare_data.
%
% Syntax:
%   [prepConfig, proceed] = HERA.start.PrepareWizard(prep_defaults, lang)
%
% Description:
%   Guides the user interactively through multi-metric data preparation
%   (Aggregate-then-Rank for HERA Stage 1 'M1') using the same Standard [s] /
%   Manual [m] / Load Config [l] paradigm as HERA.start_ranking.
%   All configurable thresholds are sourced from HERA.default().prepare and can
%   be customized in Manual mode or loaded from a reusable JSON config file.
%
% Workflow:
%   1. Display centralized default thresholds and select Standard [s], Manual [m], or Load [l].
%   2. In Manual mode, prompt for all customizable diagnostic thresholds and output options.
%   3. Select input folder, file format, >= 2 metrics, per-metric polarities, composite name, and output dir.
%   4. Optionally export a reusable prepare_config.json, display summary, and confirm execution.
%
% Inputs:
%   prep_defaults - (struct) Default preparation settings from HERA.default().prepare.
%   lang          - (struct) Localized string table loaded via HERA.get_language().
%
% Outputs:
%   prepConfig    - (struct) Completed preparation configuration ready for HERA.prepare_data.
%   proceed       - (logical) True if user confirmed execution, false if cancelled/aborted.
%
% Author: Lukas von Erdmannsdorff

    import HERA.start.ConfigValidator
    import HERA.start.UserInterface
    import HERA.start.Utils

    proceed = false;

    while true
        clc;
        fprintf('========================================================================\n');
        fprintf('%s\n', lang.prepare_data.header);
        fprintf('========================================================================\n');
        fprintf('%s\n', lang.prepare_data.method_summary);
        fprintf([lang.start_ranking.version_info '\n\n'], HERA.get_version());

        % Display standard defaults sourced from HERA.default().prepare
        fprintf('%s\n', lang.prepare_data.default_intro);
        fprintf([' - ' lang.prepare_data.default_nan_policy '\n'], prep_defaults.nan_policy);
        fprintf([' - ' lang.prepare_data.default_collinearity '\n'], prep_defaults.collinearity_threshold);
        fprintf([' - ' lang.prepare_data.default_completeness '\n'], ...
            prep_defaults.min_data_completeness * 100, prep_defaults.min_pairwise_subjects);
        fprintf([' - ' lang.prepare_data.default_constant_tol '\n'], prep_defaults.constant_tol);
        rep_str = lang.prepare_data.disabled;
        if prep_defaults.save_reports, rep_str = lang.prepare_data.enabled; end
        fprintf([' - ' lang.prepare_data.default_reports '\n'], rep_str);

        % Select mode: Standard / Manual / Load Config
        configLoaded = false;
        prepConfig = prep_defaults;
        while true
            fprintf('\n%s\n', lang.start_ranking.prompt_hint);
            main_prompt_str = sprintf(lang.start_ranking.main_prompt_formatted, ...
                lang.start_ranking.main_prompt, ...
                lang.start_ranking.action_standard, ...
                lang.start_ranking.action_manual, ...
                lang.start_ranking.action_load, ...
                lang.general.standard_char);
            user_input = input(main_prompt_str, 's');
            UserInterface.check_exit_command(user_input, lang);
            [isValid, error_msg, main_choice] = ConfigValidator.validate_main_action(user_input, lang);
            if ~isValid
                fprintf('%s\n', error_msg);
                continue;
            end

            switch lower(main_choice)
                case lang.general.standard_char
                    break;

                case lang.general.manual_char
                    fprintf('\n--- %s ---\n', lang.prepare_data.manual_header);
                    % 1. NaN policy
                    while true
                        np_prompt = sprintf(lang.prepare_data.prompt_nan_policy, prep_defaults.nan_policy);
                        raw_np = input(np_prompt, 's');
                        UserInterface.check_exit_command(raw_np, lang);
                        [ok, msg, val] = ConfigValidator.validate_nan_policy(raw_np, prep_defaults.nan_policy, lang);
                        if ok, prepConfig.nan_policy = val; break; else, fprintf('%s\n', msg); end
                    end
                    % 2. Optional MinValidMetrics if 'omitnan' (re-validated against M after metric selection)
                    if strcmp(prepConfig.nan_policy, 'omitnan')
                        prepConfig.min_valid_metrics = prompt_min_valid_metrics(Inf, lang);
                    else
                        prepConfig.min_valid_metrics = [];
                    end
                    % 3. Spearman collinearity warning threshold (0 < thr <= 1)
                    while true
                        val = UserInterface.get_numeric_input(lang.prepare_data.prompt_collinearity_thr, ...
                            prep_defaults.collinearity_threshold, false, lang);
                        if isfinite(val) && val > 0 && val <= 1
                            prepConfig.collinearity_threshold = val;
                            break;
                        end
                        fprintf('%s\n', lang.errors.invalid_input);
                    end
                    % 4. Minimum pairwise completeness warning threshold [0, 1]
                    while true
                        val = UserInterface.get_numeric_input(lang.prepare_data.prompt_min_completeness, ...
                            prep_defaults.min_data_completeness, false, lang);
                        if isfinite(val) && val >= 0 && val <= 1
                            prepConfig.min_data_completeness = val;
                            break;
                        end
                        fprintf('%s\n', lang.errors.invalid_input);
                    end
                    % 5. Minimum valid paired subjects warning threshold (>= 1)
                    while true
                        val = UserInterface.get_numeric_input(lang.prepare_data.prompt_min_pairwise, ...
                            prep_defaults.min_pairwise_subjects, true, lang);
                        if isfinite(val) && val >= 1
                            prepConfig.min_pairwise_subjects = val;
                            break;
                        end
                        fprintf('%s\n', lang.errors.invalid_input);
                    end
                    % 6. Constant-metric tolerance (>= 0)
                    while true
                        val = UserInterface.get_numeric_input(lang.prepare_data.prompt_constant_tol, ...
                            prep_defaults.constant_tol, false, lang);
                        if isfinite(val) && val >= 0
                            prepConfig.constant_tol = val;
                            break;
                        end
                        fprintf('%s\n', lang.errors.invalid_input);
                    end
                    % 7. Output file format (optional override)
                    while true
                        raw_ft = strtrim(input(lang.prepare_data.prompt_output_filetype, 's'));
                        UserInterface.check_exit_command(raw_ft, lang);
                        if isempty(raw_ft)
                            prepConfig.output_file_type = '';
                            break;
                        elseif any(strcmpi(raw_ft, {'.csv', 'csv'}))
                            prepConfig.output_file_type = '.csv';
                            break;
                        elseif any(strcmpi(raw_ft, {'.xlsx', 'xlsx'}))
                            prepConfig.output_file_type = '.xlsx';
                            break;
                        else
                            fprintf('%s\n', lang.errors.invalid_input);
                        end
                    end
                    % 8. Save reports
                    prepConfig.save_reports = UserInterface.get_yes_no_input( ...
                        lang.prepare_data.prompt_save_reports, prep_defaults.save_reports, lang);
                    break;

                case lang.general.load_char
                    [file, path] = uigetfile('*.json', lang.prepare_data.prompt_load_config_title);
                    if ischar(file)
                        try
                            full_cfg_path = fullfile(path, file);
                            fprintf(['\n' lang.prompts.loading_config '\n'], full_cfg_path);
                            json_text = fileread(full_cfg_path);
                            raw_cfg = jsondecode(json_text);
                            if isfield(raw_cfg, 'prepareConfig') && isstruct(raw_cfg.prepareConfig)
                                loaded = raw_cfg.prepareConfig;
                            elseif isfield(raw_cfg, 'prepare') && isstruct(raw_cfg.prepare)
                                loaded = raw_cfg.prepare;
                            elseif isfield(raw_cfg, 'userInput') && isstruct(raw_cfg.userInput)
                                loaded = raw_cfg.userInput;
                            else
                                loaded = raw_cfg;
                            end
                            candidate_cfg = Utils.fill_defaults(loaded, prep_defaults);
                            candidate_cfg = Utils.clean_struct(candidate_cfg);

                            % Verify required file-mode fields are complete before skipping interactive selection
                            if isempty(candidate_cfg.folderPath) || isempty(candidate_cfg.metric_names) || ...
                                    numel(candidate_cfg.metric_names) < 2 || isempty(candidate_cfg.output_dir)
                                fprintf('%s\n', lang.prepare_data.error_incomplete_config);
                                continue;
                            end
                            % Validate loaded thresholds, formats, boolean flags, and directions fail-fast
                            [cfg_ok, cfg_err, candidate_cfg] = validate_loaded_prepare_config(candidate_cfg, prep_defaults, lang);
                            if ~cfg_ok
                                fprintf([lang.prepare_data.err_invalid_loaded_config '\n'], cfg_err);
                                continue;
                            end
                            prepConfig = candidate_cfg;
                            configLoaded = true;
                            fprintf('%s\n', lang.prompts.load_success);
                            break;
                        catch ME
                            fprintf([lang.errors.load_error '\n'], ME.message);
                        end
                    else
                        fprintf('%s\n', lang.errors.selection_cancelled);
                    end
            end
        end

        % Data & Polarity selection if not loaded from file
        if ~configLoaded
            fprintf('\n%s\n', lang.prompts.select_data);
            % File type (uses the exact same [c]/[e] format as DataSelection & ConfigValidator.validate_file_type)
            while true
                prompt_ft = sprintf(lang.prompts.file_type_formatted, ...
                    lang.prompts.file_type, lang.general.csv_char, lang.general.excel_char, ...
                    lang.general.csv_char, lang.general.excel_char, lang.general.csv_char);
                raw_ft = input(prompt_ft, 's');
                UserInterface.check_exit_command(raw_ft, lang);
                [ok, msg, val] = ConfigValidator.validate_file_type(raw_ft, lang);
                if ok, prepConfig.fileType = val; break; else, fprintf('%s\n', msg); end
            end

            % Folder selection with >= 2 metric files (via uigetdir, matching DataSelection.m)
            while true
                folder_prompt = sprintf(lang.prompts.select_folder, prepConfig.fileType);
                folderPath = uigetdir(pwd, folder_prompt);
                if isequal(folderPath, 0)
                    fprintf('%s\n', lang.errors.selection_cancelled);
                    return;
                end
                files = dir(fullfile(folderPath, ['*', prepConfig.fileType]));
                if ~isempty(files)
                    keep = ~startsWith({files.name}, {'~$', '._'});
                    files = files(keep);
                end
                ext_pat = [regexptranslate('escape', prepConfig.fileType) '$'];
                available_metrics = cellfun(@(c) regexprep(c, ext_pat, '', 'ignorecase'), {files.name}, 'UniformOutput', false);
                if numel(available_metrics) >= 2
                    prepConfig.folderPath = folderPath;
                    break;
                end
                fprintf([lang.prepare_data.error_min_files '\n'], prepConfig.fileType);
            end

            % Display available metrics & select >= 2
            fprintf('\n%s\n', lang.prompts.found_metrics);
            for idx = 1:numel(available_metrics)
                fprintf('  [%d] %s\n', idx, available_metrics{idx});
            end
            while true
                raw_sel = input(lang.prepare_data.prompt_select_metrics, 's');
                UserInterface.check_exit_command(raw_sel, lang);
                [ok, msg, sel_idx] = ConfigValidator.validate_metric_selection_multi(raw_sel, numel(available_metrics), lang);
                if ok
                    prepConfig.metric_names = available_metrics(sel_idx);
                    break;
                else
                    fprintf('%s\n', msg);
                end
            end

            % Guard manual min_valid_metrics against actual selected metric count M
            num_m = numel(prepConfig.metric_names);
            if strcmp(prepConfig.nan_policy, 'omitnan') && ~isempty(prepConfig.min_valid_metrics) ...
                    && prepConfig.min_valid_metrics > num_m
                fprintf([lang.prepare_data.warn_min_valid_exceeds_m '\n'], ...
                    prepConfig.min_valid_metrics, num_m, num_m);
                prepConfig.min_valid_metrics = prompt_min_valid_metrics(num_m, lang);
            end

            % Per-metric polarity confirmation (higher vs lower is better)
            directions = ones(1, num_m);
            for m = 1:num_m
                while true
                    pol_prompt = sprintf(lang.prepare_data.prompt_polarity, prepConfig.metric_names{m});
                    raw_pol = input(pol_prompt, 's');
                    UserInterface.check_exit_command(raw_pol, lang);
                    [ok, msg, pol_val] = ConfigValidator.validate_polarity(raw_pol, lang);
                    if ok, directions(m) = pol_val; break; else, fprintf('%s\n', msg); end
                end
            end
            prepConfig.directions = directions;

            % Composite metric name
            while true
                name_prompt = sprintf(lang.prepare_data.prompt_composite_name, prep_defaults.composite_name);
                raw_name = input(name_prompt, 's');
                UserInterface.check_exit_command(raw_name, lang);
                [ok, msg, cname] = ConfigValidator.validate_composite_name(raw_name, prep_defaults.composite_name, lang);
                if ok, prepConfig.composite_name = cname; break; else, fprintf('%s\n', msg); end
            end

            % Output folder with write-permission verification (matching Statistics.m)
            fprintf('%s\n', lang.prompts.select_output_folder);
            while true
                output_dir = uigetdir(pwd, lang.prompts.output_folder_title);
                if isequal(output_dir, 0)
                    fprintf('%s\n', lang.errors.selection_cancelled);
                    return;
                end
                test_filename = fullfile(output_dir, 'permission_test.tmp');
                try
                    fid = fopen(test_filename, 'w');
                    if fid == -1
                        error('HERA:PrepareWizard:NoWritePermission', '%s', lang.errors.no_write_permission);
                    end
                    fclose(fid);
                    delete(test_filename);
                    fprintf([lang.prompts.output_folder_success '\n'], output_dir);
                    prepConfig.output_dir = output_dir;
                    break;
                catch
                    fprintf(['\n' lang.errors.write_permission_denied '\n'], output_dir);
                end
            end

            % Optional save preparation config as JSON
            save_cfg = UserInterface.get_yes_no_input(lang.prepare_data.prompt_save_config, false, lang);
            if save_cfg
                [file, path] = uiputfile('prepare_config.json', lang.prepare_data.prompt_save_config_title);
                if ischar(file)
                    try
                        payload = struct('prepareConfig', prepConfig);
                        json_text = jsonencode(payload, 'PrettyPrint', true);
                        writelines(string(json_text), fullfile(path, file));
                        fprintf([lang.prompts.save_success '\n'], fullfile(path, file));
                    catch ME
                        fprintf([lang.errors.save_error '\n'], ME.message);
                    end
                else
                    fprintf('%s\n', lang.prompts.save_cancelled);
                end
            end
        end

        % Display configuration summary (handles numeric, string, and JSON cell directions cleanly)
        fprintf('\n--- %s ---\n', lang.prepare_data.summary_header);
        fprintf([lang.prepare_data.summary_input_folder '\n'], char(prepConfig.folderPath), char(prepConfig.fileType));
        fprintf([lang.prepare_data.summary_selected_metrics '\n'], numel(prepConfig.metric_names), strjoin(cellstr(string(prepConfig.metric_names(:)')), ', '));
        if ~isempty(prepConfig.directions)
            dir_labels = format_polarity_list(prepConfig.directions, lang);
            fprintf([lang.prepare_data.summary_polarities '\n'], strjoin(dir_labels, ', '));
        end
        fprintf([lang.prepare_data.summary_composite_name '\n'], char(prepConfig.composite_name));
        out_fmt_str = char(prepConfig.output_file_type);
        if isempty(out_fmt_str), out_fmt_str = sprintf(lang.prepare_data.summary_output_format_inherit, char(prepConfig.fileType)); end
        fprintf([lang.prepare_data.summary_output_format '\n'], out_fmt_str);
        fprintf([lang.prepare_data.summary_output_folder '\n'], char(prepConfig.output_dir));
        if strcmp(prepConfig.nan_policy, 'omitnan')
            if isempty(prepConfig.min_valid_metrics)
                mvm_str = lang.general.auto;
            else
                mvm_str = sprintf('%d', prepConfig.min_valid_metrics);
            end
            fprintf([lang.prepare_data.summary_nan_policy_omit '\n'], char(prepConfig.nan_policy), mvm_str);
        else
            fprintf([lang.prepare_data.summary_nan_policy '\n'], char(prepConfig.nan_policy));
        end
        fprintf([lang.prepare_data.summary_collinearity '\n'], prepConfig.collinearity_threshold);
        fprintf([lang.prepare_data.summary_completeness '\n'], prepConfig.min_data_completeness * 100, prepConfig.min_pairwise_subjects);
        fprintf([lang.prepare_data.summary_constant_tol '\n'], prepConfig.constant_tol);
        rep_sum_str = lang.prepare_data.disabled;
        if Utils.parse_logical_flag(prepConfig.save_reports, 'save_reports', lang)
            rep_sum_str = lang.prepare_data.enabled;
        end
        fprintf([lang.prepare_data.summary_reports '\n'], rep_sum_str);

        % Final action: Start / New / Abort
        start_text = sprintf('[%s]%s', lang.general.start_char, lang.prompts.action_start(2:end));
        new_text   = sprintf('[%s]%s', lang.general.new_char,   lang.prompts.action_new(2:end));
        abort_text = sprintf('[%s]%s', lang.general.abort_char, lang.prompts.action_abort(2:end));
        while true
            final_prompt = sprintf('\n%s: %s, %s, %s [%s]: ', ...
                lang.prompts.final_action, start_text, new_text, abort_text, lang.general.start_char);
            raw_act = input(final_prompt, 's');
            UserInterface.check_exit_command(raw_act, lang);
            [ok, msg, act] = ConfigValidator.validate_final_action(raw_act, lang);
            if ok, break; else, fprintf('%s\n', msg); end
        end

        switch lower(act)
            case lang.general.start_char
                proceed = true;
                return;
            case lang.general.new_char
                fprintf('%s\n', lang.prompts.restarting_config);
            case lang.general.abort_char
                fprintf('%s\n', lang.prepare_data.aborted);
                proceed = false;
                return;
        end
    end
end

function val = prompt_min_valid_metrics(max_m, lang)
% PROMPT_MIN_VALID_METRICS - Prompts for an optional integer min_valid_metrics in [1, max_m] (empty = auto).
    while true
        raw_mvm = strtrim(input(lang.prepare_data.prompt_min_valid_metrics, 's'));
        HERA.start.UserInterface.check_exit_command(raw_mvm, lang);
        if isempty(raw_mvm)
            val = [];
            return;
        end
        num_mvm = str2double(raw_mvm);
        if isfinite(num_mvm) && num_mvm >= 1 && num_mvm == floor(num_mvm) && num_mvm <= max_m
            val = num_mvm;
            return;
        end
        fprintf('%s\n', lang.errors.invalid_input);
    end
end

function [ok, err_msg, cfg] = validate_loaded_prepare_config(cfg, prep_defaults, lang)
% VALIDATE_LOADED_PREPARE_CONFIG - Validates fields of a loaded JSON preparation configuration.
    import HERA.start.ConfigValidator
    import HERA.start.Utils
    ok = false;
    err_msg = '';

    ft = char(cfg.fileType);
    if ~any(strcmpi(ft, {'.csv', '.xlsx'}))
        err_msg = sprintf(lang.prepare_data.err_invalid_file_type, ft);
        return;
    end
    cfg.fileType = lower(ft);

    [np_ok, np_err, np_val] = ConfigValidator.validate_nan_policy(cfg.nan_policy, prep_defaults.nan_policy, lang);
    if ~np_ok
        err_msg = np_err;
        return;
    end
    cfg.nan_policy = np_val;

    if ~isnumeric(cfg.collinearity_threshold) || ~isscalar(cfg.collinearity_threshold) || ...
            ~isfinite(cfg.collinearity_threshold) || cfg.collinearity_threshold <= 0 || cfg.collinearity_threshold > 1
        err_msg = sprintf(lang.prepare_data.err_collinearity_range, double(cfg.collinearity_threshold));
        return;
    end
    if ~isnumeric(cfg.min_data_completeness) || ~isscalar(cfg.min_data_completeness) || ...
            ~isfinite(cfg.min_data_completeness) || cfg.min_data_completeness < 0 || cfg.min_data_completeness > 1
        err_msg = sprintf(lang.prepare_data.err_completeness_range, double(cfg.min_data_completeness));
        return;
    end
    if ~isnumeric(cfg.min_pairwise_subjects) || ~isscalar(cfg.min_pairwise_subjects) || ...
            ~isfinite(cfg.min_pairwise_subjects) || cfg.min_pairwise_subjects < 1 || ...
            cfg.min_pairwise_subjects ~= floor(cfg.min_pairwise_subjects)
        err_msg = sprintf(lang.prepare_data.err_pairwise_subjects_range, double(cfg.min_pairwise_subjects));
        return;
    end
    if ~isnumeric(cfg.constant_tol) || ~isscalar(cfg.constant_tol) || ...
            ~isfinite(cfg.constant_tol) || cfg.constant_tol < 0
        err_msg = sprintf(lang.prepare_data.err_constant_tol_range, double(cfg.constant_tol));
        return;
    end

    [cn_ok, cn_err, cn_val] = ConfigValidator.validate_composite_name(cfg.composite_name, prep_defaults.composite_name, lang);
    if ~cn_ok
        err_msg = cn_err;
        return;
    end
    cfg.composite_name = cn_val;

    if ~isempty(cfg.directions) && numel(cfg.directions) ~= numel(cfg.metric_names)
        err_msg = sprintf(lang.prepare_data.err_direction_length, numel(cfg.directions), numel(cfg.metric_names));
        return;
    end

    try
        cfg.save_reports = Utils.parse_logical_flag(cfg.save_reports, 'save_reports', lang);
    catch ME
        err_msg = ME.message;
        return;
    end

    ok = true;
end

function labels = format_polarity_list(raw_dirs, lang)
% FORMAT_POLARITY_LIST - Formats numeric, string, or JSON cell polarity arrays cleanly for display.
    n_d = numel(raw_dirs);
    labels = cell(1, n_d);
    for k = 1:n_d
        if iscell(raw_dirs)
            item = raw_dirs{k};
        else
            item = raw_dirs(k);
        end
        labels{k} = tern_polarity(item, lang);
    end
end

function lbl = tern_polarity(d, lang)
% TERN_POLARITY - Formats a polarity indicator (+1/-1 or string token) using ConfigValidator.validate_polarity.
    if isnumeric(d) && isscalar(d)
        if d < 0
            lbl = 'lower(-1)';
        else
            lbl = 'higher(+1)';
        end
        return;
    end
    [ok, ~, pol_val] = HERA.start.ConfigValidator.validate_polarity(d, lang);
    if ok && pol_val < 0
        lbl = 'lower(-1)';
    else
        lbl = 'higher(+1)';
    end
end
