function [results, output_files] = aggregate_tasks(inputConfig)
% AGGREGATE_TASKS - Weight-free multi-task ranking aggregation workflow (End-to-End & Zero-Recompute).
%
% Syntax:
%   HERA.aggregate_tasks()                                      1. Interactive CLI Wizard
%   [results, files] = HERA.aggregate_tasks('config.json')      2. JSON Batch Mode
%   [results, files] = HERA.aggregate_tasks(configStruct)       3. Programmatic / In-Memory Mode
%
% Description:
%   Top-level controller for HERA's decoupled, weight-free multi-task aggregation layer
%   under the conditional 'fixed_tasks' inference scope (evaluating overall ranking stability
%   across T >= 2 independent benchmark tasks against within-task subject sampling variance).
%
%   Supports three input modes:
%     1. End-to-End (Layer 1 + Layer 2): Each task specifies raw data ('folderPath'/'fileType'
%        or 'custom_data') and 'metric_names'. Runs per-task HERA.run_ranking into isolated
%        Tasks/<Safe_Task_ID>/Ranking_<ts>/ subfolders via hybrid Cluster/Workstation scheduling
%        (Strategy A parfeval + LPT vs. Strategy B serial with pool) and feeds results to Layer 2.
%     2. Zero-Recompute (Layer 2 on disk outputs): Each task specifies a 'result_path' pointing
%        to an existing HERA Ranking_* folder or Output/data_*.json file.
%     3. In-Memory (Layer 2 on direct structs): Each task is an in-memory HERA.run_ranking
%        struct or custom rank/bootstrap struct (optional output_dir; leave empty to skip disk I/O).
%
%   Methodological Guarantees:
%     - Preserves HERA's single-task ranking logic unmodified; achieves noise immunity via
%       symmetric weak-order mid-ranks (HERA.stats.compute_weak_rank) with automatic legacy
%       'raw' fallback.
%     - Computes both weight-free rules in parallel ('additive' Mid-Rank Borda & 'soft_veto'
%       geometric utility) with Collapse_Flag alerts, 10,000-draw chunked recombination
%       bootstrap, Mid-p BC Score-CIs, empirical Rank-CIs, Piepho (2004) CLD groups,
%       leave-one-task-out (LOO) Kendall's tau_b leverage, and conjunctive HERA win-resolution
%       rates (rho_t^win).
%
% Workflow:
%   1. Resolve input source (wizard, JSON file, or struct), merge defaults, and validate config.
%   2. Classify tasks (End-to-End vs. Zero-Recompute vs. In-Memory) and initialize MultiTask_<ts>/.
%   3. Execute Layer 1 with isolated per-task logs (if End-to-End) or load Layer-2 task inputs.
%   4. Run HERA.stats.aggregate_tasks pure mathematical kernel.
%   5. Export CSVs, JSON archive, reproducible config, console summary, 4 PNG plots & 4-page PDF
%      (logging any Layer-1 or Layer-2 error into MultiTask_<ts>.txt before RAII diary cleanup).
%
% Inputs:
%   inputConfig - (Optional) Path to a .json configuration file (flat or wrapped under
%                 'multitaskConfig' or 'multitask'), or a scalar configuration struct
%                 containing .tasks (>= 2 task entries) and optional overrides from
%                 HERA.default().multitask. Omit or pass empty to launch MultiTaskWizard.
%
% Outputs:
%   results      - (struct) Full multi-task aggregation results (summary, tasks, dominance_matrix,
%                  rank_distribution, boot_scores, boot_ranks, meta).
%   output_files - (struct) Paths to all exported files (CSVs, JSON, PNGs, PDF, log).
%
% Author: Lukas von Erdmannsdorff

    import HERA.start.ConfigValidator
    import HERA.start.Utils

    results = struct();
    output_files = struct( ...
        'output_dir', '', 'summary_csv', '', 'tasks_csv', '', 'dominance_csv', '', ...
        'data_json', '', 'config_json', '', 'summary_png', '', 'summary_top_png', '', ...
        'profile_png', '', 'diagnostics_png', '', 'dominance_png', '', 'report_pdf', '', 'log_file', '');

    t_total = tic;
    lang = HERA.get_language();
    lm = lang.multitask;
    mt_defaults = HERA.default().multitask;

    %% 1. Resolve Configuration Source (Interactive vs. JSON File vs. Struct)
    loaded_config_path = '';
    if nargin == 0 || isempty(inputConfig)
        try
            [cfg, proceed] = HERA.start.MultiTaskWizard(mt_defaults, lang);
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
        cfg_path = strtrim(char(inputConfig));
        if ~exist(cfg_path, 'file')
            error('HERA:MultiTask:ConfigNotFound', lang.errors.config_file_not_found, cfg_path);
        end
        loaded_config_path = cfg_path;
        try
            raw_cfg = jsondecode(fileread(cfg_path));
        catch ME
            error('HERA:MultiTask:InvalidConfigFile', '%s (%s)', ...
                sprintf(lm.err_invalid_config_file, cfg_path), ME.message);
        end
        cfg = Utils.unwrap_multitask_struct(raw_cfg, lang);
    elseif isstruct(inputConfig) && isscalar(inputConfig)
        cfg = Utils.unwrap_multitask_struct(inputConfig, lang);
    else
        error('HERA:MultiTask:InvalidInput', '%s', lm.err_invalid_input);
    end

    % Preserve raw tasks container before recursive fill_defaults / clean_struct.
    if ~isfield(cfg, 'tasks') || isempty(cfg.tasks)
        error('HERA:MultiTask:InsufficientTasks', lm.err_insufficient_tasks, 0);
    end
    raw_tasks = cfg.tasks;
    cfg = rmfield(cfg, 'tasks');

    cfg = Utils.fill_defaults(cfg, mt_defaults);
    cfg = Utils.clean_struct(cfg);
    [ok_cfg, err_cfg, cfg] = ConfigValidator.validate_multitask_config(cfg, mt_defaults, lang);
    if ~ok_cfg
        error('HERA:MultiTask:InvalidConfig', '%s', err_cfg);
    end

    % Normalize tasks container to {1 x T} cell array.
    if iscell(raw_tasks)
        tasks_cell = reshape(raw_tasks, 1, []);
    elseif isstruct(raw_tasks)
        tasks_cell = arrayfun(@(x) x, reshape(raw_tasks, 1, []), 'UniformOutput', false);
    elseif isstring(raw_tasks)
        tasks_cell = arrayfun(@(x) char(x), reshape(raw_tasks, 1, []), 'UniformOutput', false);
    else
        error('HERA:MultiTask:InvalidInput', '%s', lm.err_invalid_input);
    end

    T = numel(tasks_cell);
    if T < 2
        error('HERA:MultiTask:InsufficientTasks', lm.err_insufficient_tasks, T);
    end

    %% 2. Classify Workflow (End-to-End vs. Zero-Recompute vs. In-Memory) & Setup Output Folder
    [workflow, raw_task_names] = classify_tasks(tasks_cell, lm);
    [display_names, safe_ids] = ConfigValidator.sanitize_task_names(raw_task_names);

    % Re-attach tasks to cfg for reproducible multitask_configuration.json export.
    cfg.tasks = tasks_cell;

    % Determine output directory policy (empty -> pwd for End-to-End or JSON batch; optional in-memory).
    base_out_dir = cfg.output_dir;
    if isempty(base_out_dir) && (strcmp(workflow, 'end_to_end') || ~isempty(loaded_config_path))
        base_out_dir = pwd;
    end

    existing_figs = findall(groot, 'Type', 'figure');
    orig_stream = RandStream.getGlobalStream();
    orig_diary_state = get(0, 'Diary');
    orig_diary_file = get(0, 'DiaryFile');
    cleanup_guard = onCleanup(@() cleanup_multitask_resources(orig_diary_state, orig_diary_file, orig_stream, existing_figs));

    out_paths = struct('output_dir', '', 'csv_dir', '', 'graphics_dir', '', ...
        'tasks_dir', '', 'log_file', '', 'timestamp', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')));

    if ~isempty(base_out_dir)
        [out_dir, ts_str] = create_unique_multitask_dir(base_out_dir, lm);
        csv_dir = fullfile(out_dir, 'Output');
        [ok_c, msg_c] = mkdir(csv_dir);
        if ~ok_c
            error('HERA:MultiTask:InvalidOutputPath', lm.err_invalid_output_path, csv_dir, msg_c);
        end
        if cfg.create_reports
            graphics_dir = fullfile(out_dir, 'Graphics');
            [ok_g, msg_g] = mkdir(graphics_dir);
            if ~ok_g
                error('HERA:MultiTask:InvalidOutputPath', lm.err_invalid_output_path, graphics_dir, msg_g);
            end
        else
            graphics_dir = '';
        end
        if strcmp(workflow, 'end_to_end')
            tasks_dir = fullfile(out_dir, 'Tasks');
            [ok_t, msg_t] = mkdir(tasks_dir);
            if ~ok_t
                error('HERA:MultiTask:InvalidOutputPath', lm.err_invalid_output_path, tasks_dir, msg_t);
            end
        else
            tasks_dir = '';
        end

        log_file = fullfile(out_dir, ['MultiTask_', ts_str, '.txt']);
        diary(log_file);

        out_paths.output_dir = out_dir;
        out_paths.csv_dir = csv_dir;
        out_paths.graphics_dir = graphics_dir;
        out_paths.tasks_dir = tasks_dir;
        out_paths.log_file = log_file;
        out_paths.timestamp = ts_str;
    end

    quiet = cfg.quiet_mode;
    if ~quiet
        fprintf('========================================================================\n');
        fprintf('%s\n', lm.header);
        fprintf('========================================================================\n');
        fprintf([lang.start_ranking.version_info '\n'], HERA.get_version());
        if ~isempty(loaded_config_path)
            fprintf([lm.loading_config '\n'], loaded_config_path);
        end
        if strcmp(workflow, 'end_to_end')
            fprintf('%s\n', lm.mode_end_to_end);
        elseif strcmp(workflow, 'zero_recompute')
            fprintf('%s\n', lm.mode_zero_recompute);
        else
            fprintf('%s\n', lm.mode_in_memory);
        end
    end

    try
        %% 3. Layer 1 Execution or Layer 2 Input Loading
        layer1_run_info = [];
        if strcmp(workflow, 'end_to_end')
            [task_structs, layer1_run_info] = HERA.run.run_multitask_tasks( ...
                tasks_cell, safe_ids, display_names, cfg, out_paths.tasks_dir, out_paths.log_file, lang);
        else
            [task_structs, ~] = HERA.run.load_multitask_inputs(tasks_cell, lang, quiet);
        end

        %% 4. Layer 2 Pure Mathematical Aggregation Kernel
        results = HERA.stats.aggregate_tasks(task_structs, ...
            'Mode', string(cfg.mode), ...
            'RankSource', string(cfg.rank_source), ...
            'B_agg', cfg.B_agg, ...
            'CILevel', cfg.ci_level, ...
            'MissingModels', string(cfg.missing_models), ...
            'CollapseRankDrop', cfg.collapse_rank_drop, ...
            'LowResolutionThreshold', cfg.low_resolution_threshold, ...
            'MinTaskBWarning', cfg.min_task_B_warning, ...
            'LargeTNoticeThreshold', cfg.large_T_notice_threshold, ...
            'Reproducible', cfg.reproducible, ...
            'Seed', cfg.seed, ...
            'RngChunkSize', cfg.rng_chunk_size, ...
            'Quiet', quiet, ...
            'Lang', lang);

        results.meta.version = HERA.get_version();
        results.meta.timestamp = out_paths.timestamp;
        results.meta.workflow = workflow;
        if ~isempty(out_paths.output_dir)
            results.meta.output_dir = out_paths.output_dir;
        end
        if ~isempty(layer1_run_info)
            results.meta.layer1 = layer1_run_info;
        end

        %% 5. Exports (CSVs, JSON, Config, Console) & Visual Reports (4 PNGs + 4-Page Vector PDF)
        output_files = HERA.run.export_multitask(results, cfg, out_paths, lang);

        if cfg.create_reports && ~isempty(out_paths.output_dir)
            styles = HERA.design(cfg.plot_theme, results.meta.n_models, false);
            ts_str = out_paths.timestamp;

            [h_sum, sum_paths] = HERA.plot.multitask_summary( ...
                results, styles, lang, out_paths.graphics_dir, out_paths.output_dir, ts_str);
            [h_prof, prof_png] = HERA.plot.multitask_profile( ...
                results, styles, lang, out_paths.graphics_dir, ts_str);
            [h_diag, diag_png] = HERA.plot.multitask_diagnostics( ...
                results, styles, lang, out_paths.graphics_dir, ts_str);
            [h_dom, dom_png] = HERA.plot.multitask_dominance( ...
                results, styles, lang, out_paths.graphics_dir, ts_str);

            output_files.summary_png = sum_paths.graphics_png;
            output_files.summary_top_png = sum_paths.top_png;
            output_files.profile_png = prof_png;
            output_files.diagnostics_png = diag_png;
            output_files.dominance_png = dom_png;

            if ~quiet
                fprintf([lm.export_plot_saved '\n'], sum_paths.graphics_png);
                fprintf([lm.export_plot_saved '\n'], prof_png);
                fprintf([lm.export_plot_saved '\n'], diag_png);
                fprintf([lm.export_plot_saved '\n'], dom_png);
            end

            % Compile 4-page vector PDF report: Summary -> Task Profile -> Dominance Matrix -> Task Diagnostics.
            [~, pdf_stem, pdf_ext] = fileparts(lm.files.report_pdf);
            pdf_path = fullfile(out_paths.output_dir, [pdf_stem, '_', ts_str, pdf_ext]);
            if isfile(pdf_path)
                delete(pdf_path);
            end
            report_figs = [h_sum, h_prof, h_dom, h_diag];
            report_figs = report_figs(isgraphics(report_figs));
            for f_idx = 1:numel(report_figs)
                exportgraphics(report_figs(f_idx), pdf_path, 'ContentType', 'vector', ...
                    'Append', f_idx > 1, 'BackgroundColor', styles.colors.background, 'Padding', 30);
            end
            output_files.report_pdf = pdf_path;
            if ~quiet
                fprintf([lm.export_pdf_saved '\n'], pdf_path);
            end

            close(report_figs);
        end

        %% 6. Finalize Timing & Cleanup
        elapsed_sec = toc(t_total);
        if ~quiet
            if ~isempty(out_paths.output_dir)
                fprintf(['\n' lm.finished '\n'], out_paths.output_dir);
            end
            fprintf([lm.total_execution_time '\n'], floor(elapsed_sec / 60), rem(elapsed_sec, 60));
        end
    catch ME
        if ~isempty(out_paths.log_file)
            % Ensure outer MultiTask diary is active so full error details flush before cleanup_guard closes diary.
            if ~strcmpi(get(0, 'Diary'), 'on') || ~strcmp(get(0, 'DiaryFile'), out_paths.log_file)
                try
                    diary(out_paths.log_file);
                catch
                end
            end
            if ~isempty(ME.identifier)
                fprintf(['\n[%s] ' lm.error '\n'], ME.identifier, ME.message);
            else
                fprintf(['\n' lm.error '\n'], ME.message);
            end
            for c_idx = 1:numel(ME.cause)
                if ~isempty(ME.cause{c_idx}.identifier)
                    fprintf('  [%s] %s\n', ME.cause{c_idx}.identifier, ME.cause{c_idx}.message);
                end
            end
            fprintf('%s\n', getReport(ME, 'extended', 'hyperlinks', 'off'));
        end
        rethrow(ME);
    end
    clear cleanup_guard;
end

%% Local Helper: Classify Input Workflow
function [workflow, raw_names] = classify_tasks(tasks_cell, lm)
% CLASSIFY_TASKS - Classifies tasks into 'end_to_end', 'zero_recompute', or 'in_memory' fail-fast.
%
% Description:
%   Inspects every entry in tasks_cell to enforce homogeneous Layer-1 vs. Layer-2 routing:
%   Layer-1 tasks (folderPath/custom_data) cannot be mixed with Layer-2 precomputed results
%   (result_path or rank structs), whereas disk result_path entries and in-memory rank structs
%   can be combined seamlessly under 'zero_recompute' via HERA.run.load_multitask_inputs.
%
% Inputs:
%   tasks_cell - {1 x T} cell array of task structs or result path strings.
%   lm         - (struct) Localized lang.multitask sub-struct.
%
% Outputs:
%   workflow   - (char) One of 'end_to_end', 'zero_recompute', or 'in_memory'.
%   raw_names  - {1 x T} cell array of candidate display names prior to sanitization.
    T = numel(tasks_cell);
    is_layer1 = false(1, T);
    is_disk_l2 = false(1, T);
    is_mem_l2 = false(1, T);
    raw_names = cell(1, T);

    for t = 1:T
        tk = tasks_cell{t};
        if ischar(tk) || (isstring(tk) && isscalar(tk))
            is_disk_l2(t) = true;
            raw_names{t} = '';
        elseif isstruct(tk) && isscalar(tk)
            if isfield(tk, 'name') && ~isempty(tk.name)
                raw_names{t} = tk.name;
            elseif isfield(tk, 'task_name') && ~isempty(tk.task_name)
                raw_names{t} = tk.task_name;
            else
                raw_names{t} = sprintf('Task_%d', t);
            end

            has_l1 = (isfield(tk, 'folderPath') && ~isempty(tk.folderPath)) || ...
                     (isfield(tk, 'custom_data') && ~isempty(tk.custom_data));
            has_rp = isfield(tk, 'result_path') && ~isempty(tk.result_path);
            has_ranks = (isfield(tk, 'final_rank') && ~isempty(tk.final_rank)) || ...
                        (isfield(tk, 'weak_rank') && ~isempty(tk.weak_rank));

            if has_l1 && (has_rp || has_ranks)
                error('HERA:MultiTask:MixedTaskSources', lm.err_mixed_task_sources, t);
            elseif has_l1
                is_layer1(t) = true;
            elseif has_rp
                is_disk_l2(t) = true;
            elseif has_ranks
                is_mem_l2(t) = true;
            else
                error('HERA:MultiTask:InvalidTaskEntry', lm.err_invalid_task_entry, t);
            end
        else
            error('HERA:MultiTask:InvalidTaskEntry', lm.err_invalid_task_entry, t);
        end
    end

    if any(is_layer1) && any(is_disk_l2 | is_mem_l2)
        first_other = find(~is_layer1, 1, 'first');
        error('HERA:MultiTask:MixedTaskSources', lm.err_mixed_task_sources, first_other);
    end

    if all(is_layer1)
        workflow = 'end_to_end';
    elseif any(is_disk_l2)
        workflow = 'zero_recompute';
    else
        workflow = 'in_memory';
    end
end

%% Local Helper: Collision-Safe MultiTask_<Timestamp> Directory Creation
function [out_dir, ts_str] = create_unique_multitask_dir(base_dir, lm)
% CREATE_UNIQUE_MULTITASK_DIR - Atomically creates a unique MultiTask_<Timestamp> output folder.
%
% Description:
%   Uses mkdir's atomic directory-exists status (empty msg_id == newly created) to append
%   numeric suffixes (_1, _2, ...) without TOCTOU races when concurrent runs share base_dir.
%
% Inputs:
%   base_dir - (char) Parent output directory path.
%   lm       - (struct) Localized lang.multitask sub-struct.
%
% Outputs:
%   out_dir  - (char) Full path of the newly created MultiTask_<ts> directory.
%   ts_str   - (char) Timestamp string (with optional _k suffix) used across filenames.
    base_ts = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
    counter = 0;
    while true
        if counter == 0
            ts_str = base_ts;
        else
            ts_str = sprintf('%s_%d', base_ts, counter);
        end
        out_dir = fullfile(base_dir, ['MultiTask_', ts_str]);
        [status, msg, msg_id] = mkdir(out_dir);
        if status == 0
            error('HERA:MultiTask:InvalidOutputPath', lm.err_invalid_output_path, out_dir, msg);
        end
        if status == 1 && isempty(msg_id)
            return;
        end
        counter = counter + 1;
    end
end

%% Local Helper: RAII Cleanup for Diary, Global RNG & Off-Screen Figures
function cleanup_multitask_resources(orig_diary_state, orig_diary_file, orig_stream, existing_figs)
% CLEANUP_MULTITASK_RESOURCES - Restores caller diary state, global RandStream, and closes leaked off-screen figures.
%
% Inputs:
%   orig_diary_state - (char) Caller's prior get(0, 'Diary') value ('on' or 'off').
%   orig_diary_file  - (char) Caller's prior get(0, 'DiaryFile') path.
%   orig_stream      - (RandStream) Caller's prior global RNG stream handle.
%   existing_figs    - (gobjects) Pre-existing figure handles that must never be closed.
%
% Outputs:
%   None (invoked automatically via RAII onCleanup).
    diary('off');
    if strcmpi(orig_diary_state, 'on') && ~isempty(orig_diary_file)
        try
            diary(orig_diary_file);
        catch
        end
    end
    if ~isempty(orig_stream)
        try
            RandStream.setGlobalStream(orig_stream);
        catch
        end
    end
    try
        cur_figs = findall(groot, 'Type', 'figure');
        new_figs = setdiff(cur_figs, existing_figs);
        for k = 1:numel(new_figs)
            f = new_figs(k);
            if isgraphics(f) && strcmpi(get(f, 'Visible'), 'off')
                close(f);
            end
        end
    catch
    end
end
