function [mtConfig, proceed] = MultiTaskWizard(mt_defaults, lang)
% MULTITASKWIZARD - Interactive CLI configuration wizard for HERA.aggregate_tasks.
%
% Syntax:
%   [mtConfig, proceed] = HERA.start.MultiTaskWizard(mt_defaults, lang)
%
% Description:
%   Guides the user interactively through weight-free multi-task aggregation
%   (HERA.aggregate_tasks, fixed_tasks scope) using the Standard [s] / Manual [m] /
%   Load Config [l] paradigm shared with HERA.start_ranking and HERA.start.PrepareWizard.
%   Supports both Zero-Recompute (aggregating existing Ranking_* / data_*.json outputs)
%   and End-to-End (running Layer-1 HERA tasks from metric folders) workflows.
%
% Workflow:
%   1. Display centralized defaults from HERA.default().multitask and choose Standard/Manual/Load.
%   2. In Manual mode, prompt for all customizable Layer-2 and Layer-1 task_defaults parameters.
%   3. Select workflow (Zero-Recompute vs. End-to-End), configure T >= 2 tasks, and choose output_dir.
%   4. Optionally save a reusable multitask_config.json, display summary, and confirm execution.
%
% Inputs:
%   mt_defaults - (struct) Default multi-task settings from HERA.default().multitask.
%   lang        - (struct) Localized string table loaded via HERA.get_language().
%
% Outputs:
%   mtConfig    - (struct) Completed configuration struct ready for HERA.aggregate_tasks.
%   proceed     - (logical) True if user confirmed execution, false if cancelled/aborted.
%
% Author: Lukas von Erdmannsdorff

    import HERA.start.ConfigValidator
    import HERA.start.UserInterface
    import HERA.start.Utils

    lm = lang.multitask;
    proceed = false;

    while true
        %% 1. Display Defaults & Select Mode (Standard / Manual / Load)
        clc;
        fprintf('========================================================================\n');
        fprintf('%s\n', lm.header);
        fprintf('========================================================================\n');
        fprintf('%s\n', lm.wizard_subtitle);
        fprintf([lang.start_ranking.version_info '\n\n'], HERA.get_version());

        fprintf('%s\n', lm.default_intro);
        fprintf([' - ' lm.default_mode '\n'], mt_defaults.mode);
        fprintf([' - ' lm.default_rank_source '\n'], mt_defaults.rank_source);
        fprintf([' - ' lm.default_b_agg '\n'], mt_defaults.B_agg);
        fprintf([' - ' lm.default_ci_level '\n'], mt_defaults.ci_level * 100);
        fprintf([' - ' lm.default_missing_models '\n'], mt_defaults.missing_models);
        fprintf([' - ' lm.default_collapse_drop '\n'], mt_defaults.collapse_rank_drop);
        fprintf([' - ' lm.default_low_res_thr '\n'], mt_defaults.low_resolution_threshold * 100);
        fprintf([' - ' lm.default_scheduling '\n'], mt_defaults.scheduling_mode, char(string(mt_defaults.num_workers)));
        rep_str = lm.disabled;
        if mt_defaults.create_reports, rep_str = lm.enabled; end
        fprintf([' - ' lm.default_reports '\n'], rep_str, mt_defaults.plot_theme);
        fprintf([' - ' lm.default_task_b '\n'], ...
            mt_defaults.task_defaults.manual_B_thr, ...
            mt_defaults.task_defaults.manual_B_ci, ...
            mt_defaults.task_defaults.manual_B_rank);

        configLoaded = false;
        mtConfig = mt_defaults;
        workflow_label = lm.workflow_zero_recompute;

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
                    %% 2. Manual Parameter Configuration
                    fprintf('\n--- %s ---\n', lm.manual_header);
                    mtConfig.mode = prompt_validated(sprintf(lm.prompt_mode, mt_defaults.mode), ...
                        @(s) ConfigValidator.validate_multitask_mode(s, mt_defaults.mode, lang), lang);
                    mtConfig.rank_source = prompt_validated(sprintf(lm.prompt_rank_source, mt_defaults.rank_source), ...
                        @(s) ConfigValidator.validate_rank_source(s, mt_defaults.rank_source, lang), lang);
                    mtConfig.B_agg = UserInterface.get_numeric_input(lm.prompt_b_agg, ...
                        mt_defaults.B_agg, true, lang, 100, Inf, false, false);
                    mtConfig.ci_level = UserInterface.get_numeric_input(lm.prompt_ci_level, ...
                        mt_defaults.ci_level, false, lang, 0, 1, true, true);
                    mtConfig.missing_models = prompt_validated(sprintf(lm.prompt_missing_models, mt_defaults.missing_models), ...
                        @(s) ConfigValidator.validate_missing_models(s, mt_defaults.missing_models, lang), lang);
                    mtConfig.collapse_rank_drop = UserInterface.get_numeric_input(lm.prompt_collapse_drop, ...
                        mt_defaults.collapse_rank_drop, true, lang, 1, Inf, false, false);
                    mtConfig.low_resolution_threshold = UserInterface.get_numeric_input(lm.prompt_low_res_thr, ...
                        mt_defaults.low_resolution_threshold, false, lang, 0, 1, false, false);
                    mtConfig.min_task_B_warning = UserInterface.get_numeric_input(lm.prompt_min_task_b, ...
                        mt_defaults.min_task_B_warning, true, lang, 1, Inf, false, false);
                    mtConfig.large_T_notice_threshold = UserInterface.get_numeric_input(lm.prompt_large_t_thr, ...
                        mt_defaults.large_T_notice_threshold, true, lang, 2, Inf, false, false);
                    mtConfig.reproducible = UserInterface.get_yes_no_input(lm.prompt_reproducible, ...
                        mt_defaults.reproducible, lang);
                    if mtConfig.reproducible
                        mtConfig.seed = UserInterface.get_numeric_input(lm.prompt_seed, ...
                            mt_defaults.seed, true, lang, 0, 2^32 - 1, false, false);
                    end
                    mtConfig.num_workers = UserInterface.get_worker_input(lm.prompt_workers, ...
                        mt_defaults.num_workers, lang);
                    mtConfig.scheduling_mode = prompt_validated(sprintf(lm.prompt_scheduling, mt_defaults.scheduling_mode), ...
                        @(s) ConfigValidator.validate_scheduling_mode(s, mt_defaults.scheduling_mode, lang), lang);
                    mtConfig.create_reports = UserInterface.get_yes_no_input(lm.prompt_create_reports, ...
                        mt_defaults.create_reports, lang);
                    if mtConfig.create_reports
                        mtConfig.plot_theme = prompt_validated(lm.prompt_theme, ...
                            @(s) ConfigValidator.validate_theme_choice(s, lang), lang);
                    end
                    mtConfig.task_defaults.manual_B_thr = UserInterface.get_numeric_input(lm.prompt_task_b_thr, ...
                        mt_defaults.task_defaults.manual_B_thr, true, lang, 1, Inf, false, false);
                    mtConfig.task_defaults.manual_B_ci = UserInterface.get_numeric_input(lm.prompt_task_b_ci, ...
                        mt_defaults.task_defaults.manual_B_ci, true, lang, 1, Inf, false, false);
                    mtConfig.task_defaults.manual_B_rank = UserInterface.get_numeric_input(lm.prompt_task_b_rank, ...
                        mt_defaults.task_defaults.manual_B_rank, true, lang, 1, Inf, false, false);
                    mtConfig.task_defaults.create_reports = UserInterface.get_yes_no_input(lm.prompt_task_reports, ...
                        mt_defaults.task_defaults.create_reports, lang);
                    mtConfig.task_defaults.create_csvs = UserInterface.get_yes_no_input(lm.prompt_task_csvs, ...
                        mt_defaults.task_defaults.create_csvs, lang);
                    mtConfig.task_defaults.quiet_mode = UserInterface.get_yes_no_input(lm.prompt_task_quiet, ...
                        mt_defaults.task_defaults.quiet_mode, lang);
                    break;

                case lang.general.load_char
                    [file, path] = uigetfile('*.json', lm.prompt_load_config_title);
                    if ischar(file)
                        try
                            full_cfg_path = fullfile(path, file);
                            fprintf(['\n' lang.prompts.loading_config '\n'], full_cfg_path);
                            raw_cfg = jsondecode(fileread(full_cfg_path));
                            loaded = Utils.unwrap_multitask_struct(raw_cfg, lang);
                            if ~isfield(loaded, 'tasks') || numel(loaded.tasks) < 2
                                fprintf('%s\n', lm.err_incomplete_config);
                                continue;
                            end
                            raw_tasks_loaded = loaded.tasks;
                            loaded_no_t = rmfield(loaded, 'tasks');
                            cand_cfg = Utils.fill_defaults(loaded_no_t, mt_defaults);
                            cand_cfg = Utils.clean_struct(cand_cfg);
                            [ok_c, err_c, cand_cfg] = ConfigValidator.validate_multitask_config(cand_cfg, mt_defaults, lang);
                            if ~ok_c
                                fprintf([lm.err_invalid_loaded_config '\n'], err_c);
                                continue;
                            end
                            cand_cfg.tasks = raw_tasks_loaded;
                            if isempty(cand_cfg.output_dir)
                                % Ensure loaded JSON configs without explicit output_dir display the true target folder.
                                cand_cfg.output_dir = pwd;
                            end
                            mtConfig = cand_cfg;
                            configLoaded = true;
                            workflow_label = detect_workflow_label(raw_tasks_loaded, lm);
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

        %% 3. Interactive Task & Output Selection (if not loaded from file)
        if ~configLoaded
            % Select Zero-Recompute [1] vs End-to-End [2].
            while true
                raw_wf = strtrim(input(['\n' lm.prompt_workflow_type], 's'));
                UserInterface.check_exit_command(raw_wf, lang);
                if isempty(raw_wf) || strcmp(raw_wf, '1')
                    wf_choice = 'zero';
                    workflow_label = lm.workflow_zero_recompute;
                    break;
                elseif strcmp(raw_wf, '2')
                    wf_choice = 'e2e';
                    workflow_label = lm.workflow_end_to_end;
                    break;
                else
                    fprintf('%s\n', lang.errors.invalid_input);
                end
            end

            num_tasks = UserInterface.get_numeric_input(lm.prompt_num_tasks, 2, true, lang, 2, Inf, false, false);
            tasks_cell = cell(1, num_tasks);

            for t = 1:num_tasks
                fprintf([lm.prompt_task_header '\n'], t, num_tasks);
                raw_tname = strtrim(input(sprintf(lm.prompt_task_name, t, t), 's'));
                UserInterface.check_exit_command(raw_tname, lang);
                if isempty(raw_tname)
                    t_name = sprintf('Task_%d', t);
                else
                    t_name = raw_tname;
                end

                if strcmp(wf_choice, 'zero')
                    res_dir = uigetdir(pwd, sprintf(lm.prompt_select_result_folder, t, t_name));
                    if isequal(res_dir, 0)
                        fprintf('%s\n', lang.errors.selection_cancelled);
                        return;
                    end
                    tasks_cell{t} = struct('name', t_name, 'result_path', res_dir);
                else
                    tk = prompt_layer1_task(t_name, lang);
                    if isempty(tk)
                        return;
                    end
                    tasks_cell{t} = tk;
                end
            end
            mtConfig.tasks = tasks_cell;

            output_dir = UserInterface.select_writable_output_folder(lang);
            if isempty(output_dir)
                return;
            end
            mtConfig.output_dir = output_dir;

            if UserInterface.get_yes_no_input(lm.prompt_save_config, false, lang)
                [file, path] = uiputfile('multitask_config.json', lm.prompt_save_config_title);
                if ischar(file)
                    try
                        payload = struct('multitaskConfig', mtConfig);
                        writelines(string(jsonencode(payload, 'PrettyPrint', true)), fullfile(path, file));
                        fprintf([lang.prompts.save_success '\n'], fullfile(path, file));
                    catch ME
                        fprintf([lang.errors.save_error '\n'], ME.message);
                    end
                else
                    fprintf('%s\n', lang.prompts.save_cancelled);
                end
            end
        end

        %% 4. Display Summary & Confirm Execution
        t_names_preview = extract_preview_task_names(mtConfig.tasks);
        fprintf('\n--- %s ---\n', lm.wiz_sum_header);
        fprintf([lm.wiz_sum_workflow '\n'], workflow_label);
        fprintf([lm.wiz_sum_tasks '\n'], numel(t_names_preview), strjoin(t_names_preview, ', '));
        fprintf([lm.wiz_sum_mode '\n'], char(mtConfig.mode));
        fprintf([lm.wiz_sum_rank_source '\n'], char(mtConfig.rank_source));
        fprintf([lm.wiz_sum_b_agg '\n'], mtConfig.B_agg, mtConfig.ci_level * 100);
        fprintf([lm.wiz_sum_missing '\n'], char(mtConfig.missing_models));
        fprintf([lm.wiz_sum_collapse '\n'], mtConfig.collapse_rank_drop, mtConfig.low_resolution_threshold * 100);
        fprintf([lm.wiz_sum_sched '\n'], char(mtConfig.scheduling_mode), char(string(mtConfig.num_workers)));
        rep_s = lm.disabled;
        if mtConfig.create_reports, rep_s = lm.enabled; end
        fprintf([lm.wiz_sum_reports '\n'], rep_s, char(mtConfig.plot_theme));
        fprintf([lm.wiz_sum_output '\n'], char(mtConfig.output_dir));

        act = UserInterface.prompt_final_action(lang);
        switch lower(act)
            case lang.general.start_char
                proceed = true;
                return;
            case lang.general.new_char
                fprintf('%s\n', lang.prompts.restarting_config);
            case lang.general.abort_char
                fprintf('%s\n', lm.aborted);
                proceed = false;
                return;
        end
    end
end

function val = prompt_validated(prompt_str, validator_fn, lang)
% PROMPT_VALIDATED - Loops on terminal input until validator_fn returns a valid normalized value.
%
% Inputs:
%   prompt_str   - (char) Localized terminal prompt shown to the user.
%   validator_fn - (function_handle) Stateless validator returning [ok, err_msg, normalized_val].
%   lang         - (struct) Localized language pack used for exit-command handling.
%
% Outputs:
%   val          - Normalized value returned by validator_fn once input passes validation.
    while true
        raw = input(prompt_str, 's');
        HERA.start.UserInterface.check_exit_command(raw, lang);
        [ok, msg, val] = validator_fn(raw);
        if ok
            return;
        end
        fprintf('%s\n', msg);
    end
end

function tk = prompt_layer1_task(task_name, lang)
% PROMPT_LAYER1_TASK - Interactively configures folder, fileType, metrics (1-3), and ranking_mode for one task.
%
% Inputs:
%   task_name - (char) User-specified display name for this Layer-1 task.
%   lang      - (struct) Localized language pack.
%
% Outputs:
%   tk        - (struct or []) Layer-1 task config struct, or [] if the user cancelled folder selection.
    import HERA.start.ConfigValidator
    import HERA.start.UserInterface
    import HERA.start.Utils

    tk = [];
    prompt_ft = sprintf(lang.prompts.file_type_formatted, ...
        lang.prompts.file_type, lang.general.csv_char, lang.general.excel_char, ...
        lang.general.csv_char, lang.general.excel_char, lang.general.csv_char);
    fileType = prompt_validated(prompt_ft, @(s) ConfigValidator.validate_file_type(s, lang), lang);

    while true
        folderPath = uigetdir(pwd, sprintf(lang.prompts.select_folder, fileType));
        if isequal(folderPath, 0)
            fprintf('%s\n', lang.errors.selection_cancelled);
            return;
        end
        avail = Utils.list_metric_files(folderPath, fileType);
        if ~isempty(avail)
            break;
        end
        fprintf([lang.errors.no_files_found '\n'], fileType);
    end

    fprintf('%s\n', lang.prompts.found_metrics);
    for idx = 1:numel(avail)
        fprintf('  [%d] %s\n', idx, avail{idx});
    end

    max_m = min(3, numel(avail));
    if max_m == 1
        num_m = 1;
        sel_idx = 1;
    else
        if max_m == 2
            p_cnt = sprintf('%s [2]: ', lang.start_ranking.num_metrics_prompt_2);
        else
            p_cnt = sprintf('%s [3]: ', lang.start_ranking.num_metrics_prompt_3);
        end
        num_m = prompt_validated(p_cnt, @(s) ConfigValidator.validate_metric_count(s, max_m, lang), lang);
        ex_key = sprintf('metric_order_example_%d', num_m);
        p_ord = sprintf(lang.prompts.metric_order_dynamic, num_m, lang.prompts.(ex_key));
        sel_idx = prompt_validated(p_ord, @(s) ConfigValidator.validate_metric_order(s, num_m, numel(avail), lang), lang);
    end

    if num_m == 1
        r_mode = 'M1';
    elseif num_m == 2
        fprintf('%s\n  %s\n  %s\n  %s\n  %s\n', lang.start_ranking.metric_logic_2, ...
            lang.start_ranking.metric_logic_2_opt1, lang.start_ranking.metric_logic_2_opt2, ...
            lang.start_ranking.metric_logic_2_opt3, lang.start_ranking.metric_logic_2_opt4);
        r_mode = prompt_validated(sprintf('%s [1]: ', lang.start_ranking.metric_logic_2_prompt), ...
            @(s) ConfigValidator.validate_ranking_mode_2_metrics(s, lang), lang);
    else
        fprintf('%s\n  %s\n  %s\n  %s\n', lang.start_ranking.metric_logic_3, ...
            lang.start_ranking.metric_logic_3_opt1, lang.start_ranking.metric_logic_3_opt2, ...
            lang.start_ranking.metric_logic_3_opt3);
        r_mode = prompt_validated(sprintf('%s [1]: ', lang.start_ranking.metric_logic_3_prompt), ...
            @(s) ConfigValidator.validate_ranking_mode_3_metrics(s, lang), lang);
    end

    tk = struct( ...
        'name', task_name, ...
        'folderPath', folderPath, ...
        'fileType', fileType, ...
        'metric_names', {avail(sel_idx)}, ...
        'ranking_mode', r_mode);
end

function lbl = detect_workflow_label(raw_tasks, lm)
% DETECT_WORKFLOW_LABEL - Identifies whether loaded JSON tasks represent End-to-End or Zero-Recompute mode.
%
% Inputs:
%   raw_tasks - Cell array or struct array of task entries from a loaded JSON file.
%   lm        - (struct) Localized lang.multitask sub-struct.
%
% Outputs:
%   lbl       - (char) Localized workflow label for the wizard summary banner.
    if iscell(raw_tasks)
        first_t = raw_tasks{1};
    else
        first_t = raw_tasks(1);
    end
    if isstruct(first_t) && (isfield(first_t, 'folderPath') || isfield(first_t, 'custom_data'))
        lbl = lm.workflow_end_to_end;
    else
        lbl = lm.workflow_zero_recompute;
    end
end

function names = extract_preview_task_names(raw_tasks)
% EXTRACT_PREVIEW_TASK_NAMES - Extracts sanitized display names for the wizard confirmation summary.
%
% Inputs:
%   raw_tasks - Cell array or struct array of configured tasks.
%
% Outputs:
%   names     - {1 x T} cell array of sanitized unique display names.
    T = numel(raw_tasks);
    raw = cell(1, T);
    for t = 1:T
        if iscell(raw_tasks)
            tk = raw_tasks{t};
        else
            tk = raw_tasks(t);
        end
        if isstruct(tk) && isfield(tk, 'name') && ~isempty(tk.name)
            raw{t} = tk.name;
        else
            raw{t} = sprintf('Task_%d', t);
        end
    end
    [names, ~] = HERA.start.ConfigValidator.sanitize_task_names(raw);
end
