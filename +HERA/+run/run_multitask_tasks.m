function [task_results, run_info] = run_multitask_tasks(tasks_cell, safe_ids, display_names, cfg, tasks_root_dir, multitask_log_path, lang)
% RUN_MULTITASK_TASKS - Executes Layer-1 per-task HERA rankings with hybrid Cluster/Workstation scheduling.
%
% Syntax:
%   [task_results, run_info] = HERA.run.run_multitask_tasks(tasks_cell, safe_ids, display_names, cfg, tasks_root_dir, multitask_log_path, lang)
%
% Description:
%   Runs T >= 2 independent single-task HERA analyses (Layer 1) into isolated subfolders
%   (<tasks_root_dir>/<safe_id>/Ranking_<ts>/) while guaranteeing 100% bit-identity across
%   all scheduling strategies (Strategy A == Strategy B == Serial) via deterministic per-task
%   seeding: seed_t = mod(base_seed + (t - 1) * task_seed_stride, 2^32).
%
%   Each task executes inside an isolated capture wrapper (evalc with non-throwing error
%   handoff) so verbose per-task ranking transcripts and warnings never pollute the outer
%   MultiTask_<ts>.txt log or Python SDK stdout streams, while every task's full log (and
%   any error report, including pre-folder setup failures) is persisted directly inside
%   <tasks_root_dir>/<safe_id>/.
%
%   Hybrid Scheduling Strategies (controlled by cfg.scheduling_mode):
%     - Strategy A ('parallel_tasks', coarse-grained): For many tasks (T > W/2 and T >= 4
%       and RAM fits), dispatches tasks onto workers via parfeval + fetchNext with Longest-
%       Processing-Time (LPT) ordering, sliding window (max_in_flight = W), DRAS RAM budget
%       partitioning (floor(M_total / min(T, W))), and RAII future cancellation on error.
%     - Strategy B ('parallel_within_task', fine-grained): For few tasks (T <= W/2 or T < 4,
%       tight RAM, or per-task reports with T <= W), runs tasks serially on the client so each
%       task saturates all W pool workers internally, protected by RAII diary suspend/restore.
%     - Serial ('serial' or W == 1): Runs tasks serially with num_workers = 1 without touching
%       any existing parallel pool.
%
%   HPC & Cluster Safety:
%     - Active parallel pools (e.g., pre-started Slurm/LSF pools) are preserved unchanged
%       under num_workers = 'auto'.
%     - Automatic local pool startup respects SLURM_CPUS_PER_TASK / PBS_NP / NSLOTS.
%
% Workflow:
%   1. Assemble per-task userInput structs, isolated folders, deterministic seeds, and LPT costs.
%   2. Resolve parallel pool, effective worker count W, DRAS RAM slice, and Strategy A/B/Serial.
%   3. Execute all T tasks under the selected strategy with isolated per-task log persistence,
%      RAII cleanup, and compact IPC payloads.
%
% Inputs:
%   tasks_cell         - {1 x T} cell array of raw Layer-1 task configuration structs.
%   safe_ids           - {1 x T} filesystem-safe unique folder identifiers per task.
%   display_names      - {1 x T} unique human-readable display names per task.
%   cfg                - (struct) Validated multi-task configuration struct.
%   tasks_root_dir     - (char) Root folder for per-task subfolders (<output_dir>/Tasks).
%   multitask_log_path - (char) Path to the outer MultiTask_<ts>.txt diary log (or '' if inactive).
%   lang               - (struct) Localized language pack.
%
% Outputs:
%   task_results - {1 x T} cell array of compact Layer-2-ready task structs.
%   run_info     - (struct) Execution metadata (strategy_used, num_workers, task_seeds, task_dirs,
%                  task_log_files, durations).
%
% Author: Lukas von Erdmannsdorff

    arguments
        tasks_cell (1,:) cell
        safe_ids (1,:) cell
        display_names (1,:) cell
        cfg (1,1) struct
        tasks_root_dir (1,:) char
        multitask_log_path (1,:) char
        lang (1,1) struct
    end

    lm = lang.multitask;
    T = numel(tasks_cell);
    quiet = cfg.quiet_mode;

    if ~exist(tasks_root_dir, 'dir')
        [mk_ok, mk_msg] = mkdir(tasks_root_dir);
        if ~mk_ok
            error('HERA:MultiTask:InvalidOutputPath', lm.err_invalid_output_path, tasks_root_dir, mk_msg);
        end
    end

    %% 1. Assemble Per-Task userInput Structs, Deterministic Seeds & Cost Estimates
    task_uis = cell(1, T);
    task_seeds = zeros(1, T);
    task_dirs = cell(1, T);
    cost_est = zeros(1, T);
    est_task_mb = zeros(1, T);
    any_task_reports = false;
    meta_only_fields = {'name', 'task_name', 'safe_id', 'result_path'};

    for t = 1:T
        raw_tk = tasks_cell{t};
        task_out_dir = fullfile(tasks_root_dir, safe_ids{t});
        if ~exist(task_out_dir, 'dir')
            [mk_ok, mk_msg] = mkdir(task_out_dir);
            if ~mk_ok
                error('HERA:MultiTask:InvalidOutputPath', lm.err_invalid_output_path, task_out_dir, mk_msg);
            end
        end
        task_dirs{t} = task_out_dir;

        % Start from centralized task_defaults, then apply per-task overrides cleanly.
        ui = cfg.task_defaults;
        ui.plot_theme = cfg.plot_theme;
        ui.ci_level = cfg.ci_level;

        fnames = fieldnames(raw_tk);
        for k = 1:numel(fnames)
            fn = fnames{k};
            if any(strcmp(fn, meta_only_fields))
                continue;
            end
            ui.(fn) = raw_tk.(fn);
        end

        % Enforce non-interactive batch safety, isolated output path, and deterministic seeding.
        ui.output_dir = task_out_dir;
        ui.non_interactive = true;
        ui.check_updates = false;
        if cfg.reproducible
            ui.reproducible = true;
            % Canonical index t guarantees Strategy A (LPT order) == Strategy B == Serial bit-identity.
            task_seeds(t) = mod(cfg.seed + (t - 1) * cfg.task_seed_stride, 4294967296);
            ui.seed = task_seeds(t);
        else
            ui.reproducible = false;
            task_seeds(t) = NaN;
        end

        % Normalize boolean flags on per-task overrides before inspecting create_reports.
        if isfield(ui, 'create_reports') && ~isempty(ui.create_reports)
            ui.create_reports = HERA.start.Utils.parse_logical_flag(ui.create_reports, 'create_reports', lang, 'HERA:MultiTask:InvalidConfig');
            if ui.create_reports
                any_task_reports = true;
            end
        end

        [cost_est(t), est_task_mb(t)] = estimate_task_cost_and_ram(ui);
        task_uis{t} = ui;
    end

    %% 2. Resolve Parallel Pool, DRAS RAM Budget & Hybrid Strategy (A / B / Serial)
    sched_req = cfg.scheduling_mode;
    [M_total, ~, ~] = HERA.run.get_target_memory();
    min_mem_floor = HERA.default().system.min_target_memory;

    currentPool = [];
    W = 1;
    if ~strcmp(sched_req, 'serial')
        [currentPool, W] = resolve_multitask_pool(cfg.num_workers, quiet, lang);
    end

    W_active = min(T, W);
    ram_per_worker_mb = max(min_mem_floor, floor(M_total / max(1, W_active)));
    ram_fits = all(est_task_mb <= ram_per_worker_mb * 2.0) && (M_total >= min_mem_floor * 2 || W <= 1);

    if strcmp(sched_req, 'serial') || W <= 1 || isempty(currentPool)
        strategy = 'serial';
    elseif strcmp(sched_req, 'parallel_tasks')
        strategy = 'parallel_tasks';
    elseif strcmp(sched_req, 'parallel_within_task')
        strategy = 'parallel_within_task';
    else
        % Auto hybrid heuristic: coarse-grained Strategy A when tasks saturate > half the pool
        % with T >= 4, RAM fits per worker, and per-task figure export won't bottleneck workers.
        if (T > W / 2) && (T >= 4) && ram_fits && ~(any_task_reports && T <= W)
            strategy = 'parallel_tasks';
        else
            strategy = 'parallel_within_task';
        end
    end

    %% 3. Execute Layer-1 Tasks Under Selected Strategy
    task_results = cell(1, T);
    task_durations = zeros(1, T);
    task_log_files = repmat({''}, 1, T);

    if strcmp(strategy, 'parallel_tasks')
        if ~quiet
            fprintf([lm.scheduler_strategy_a '\n'], T, W, ram_per_worker_mb);
        end

        % Longest Processing Time (LPT) first minimizes tail latency across heterogeneous tasks.
        [~, lpt_order] = sort(cost_est, 'descend');
        W_slots = min(T, W);
        future_slots = cell(1, W_slots);
        slot_active = false(1, W_slots);
        slot_task_idx = zeros(1, W_slots);
        clean_futures = onCleanup(@() cancel_active_futures(future_slots, slot_active));

        % Prepare worker-safe configs (1 worker per task + partitioned DRAS RAM budget).
        for t = 1:T
            task_uis{t}.num_workers = 1;
            if ~isfield(task_uis{t}, 'system') || ~isstruct(task_uis{t}.system)
                task_uis{t}.system = struct();
            end
            task_uis{t}.system.target_memory = ram_per_worker_mb;
        end

        % Fill initial sliding window of at most W concurrent futures.
        next_pos = 1;
        for s_idx = 1:W_slots
            t_idx = lpt_order(next_pos);
            next_pos = next_pos + 1;
            if ~quiet
                fprintf([' -> ' lm.task_running '\n'], t_idx, T, display_names{t_idx}, task_seeds(t_idx));
            end
            future_slots{s_idx} = parfeval(currentPool, @run_single_layer1_task, 4, ...
                t_idx, display_names{t_idx}, task_uis{t_idx});
            slot_active(s_idx) = true;
            slot_task_idx(s_idx) = t_idx;
        end

        completed = 0;
        while completed < T
            act_slots = find(slot_active);
            act_futs = [future_slots{act_slots}];
            try
                [done_rel, done_t, done_compact, done_sec, done_log_path] = fetchNext(act_futs);
            catch ME
                % Identify the exact failing task from the future array, ensure a per-task error
                % log exists (fallback if worker crashed before flushing), and preserve root cause.
                failed_name = 'Task';
                failed_msg = ME.message;
                orig_err = ME;
                failed_log_path = '';
                for fk = 1:numel(act_futs)
                    if ~isempty(act_futs(fk).Error)
                        orig_err = act_futs(fk).Error;
                        failed_msg = orig_err.message;
                        t_fail = slot_task_idx(act_slots(fk));
                        if t_fail >= 1 && t_fail <= T
                            failed_name = display_names{t_fail};
                            failed_log_path = ensure_task_error_log(task_dirs{t_fail}, act_futs(fk).Diary, orig_err);
                        end
                        break;
                    end
                end
                if ~isempty(failed_log_path) && (~quiet || ~isempty(multitask_log_path))
                    fprintf(['   ' lm.task_error_log '\n'], failed_log_path);
                end
                me_fail = MException('HERA:MultiTask:TaskFailed', lm.err_task_failed, failed_name, failed_msg);
                me_fail = addCause(me_fail, orig_err);
                throw(me_fail);
            end

            slot_k = act_slots(done_rel);
            task_results{done_t} = done_compact;
            task_durations(done_t) = done_sec;
            task_log_files{done_t} = done_log_path;
            completed = completed + 1;

            if ~quiet
                fprintf([' <- ' lm.task_finished '\n'], done_t, T, display_names{done_t}, ...
                    done_sec, numel(done_compact.method_names), done_compact.n_subjects, size(done_compact.final_bootstrap_ranks, 2));
            end

            if next_pos <= T
                t_next = lpt_order(next_pos);
                next_pos = next_pos + 1;
                if ~quiet
                    fprintf([' -> ' lm.task_running '\n'], t_next, T, display_names{t_next}, task_seeds(t_next));
                end
                future_slots{slot_k} = parfeval(currentPool, @run_single_layer1_task, 4, ...
                    t_next, display_names{t_next}, task_uis{t_next});
                slot_active(slot_k) = true;
                slot_task_idx(slot_k) = t_next;
            else
                slot_active(slot_k) = false;
                slot_task_idx(slot_k) = 0;
                future_slots{slot_k} = [];
            end
        end
        clear clean_futures;
    else
        % Strategy B ('parallel_within_task') or 'serial':
        % Execute tasks sequentially on the client with RAII diary suspension and isolated evalc
        % capture so HERA.run_ranking transcripts never leak into MultiTask_<ts>.txt or Python
        % stdout streams, while each task's full log (and any error) persists in Tasks/<safe_id>/.
        if ~quiet
            if strcmp(strategy, 'serial')
                fprintf([lm.scheduler_serial '\n'], T);
            else
                fprintf([lm.scheduler_strategy_b '\n'], W);
            end
        end

        for t = 1:T
            ui_t = task_uis{t};
            if strcmp(strategy, 'serial')
                ui_t.num_workers = 1;
            else
                ui_t.num_workers = W;
            end

            if ~quiet
                fprintf([' -> ' lm.task_running '\n'], t, T, display_names{t}, task_seeds(t));
            end

            was_diary_on = strcmpi(get(0, 'Diary'), 'on');
            if was_diary_on
                diary('off');
            end
            diary_guard = onCleanup(@() restore_multitask_diary(was_diary_on, multitask_log_path));

            t_start = tic;
            [full_res, task_log_path, task_err] = run_layer1_task_isolated(ui_t, task_dirs{t});
            done_sec = toc(t_start);
            clear diary_guard;

            task_log_files{t} = task_log_path;
            if ~isempty(task_err)
                if ~isempty(task_log_path) && (~quiet || ~isempty(multitask_log_path))
                    fprintf(['   ' lm.task_error_log '\n'], task_log_path);
                end
                me_fail = MException('HERA:MultiTask:TaskFailed', lm.err_task_failed, display_names{t}, task_err.message);
                me_fail = addCause(me_fail, task_err);
                throw(me_fail);
            end

            task_results{t} = pack_compact_task_result(full_res, display_names{t});
            task_durations(t) = done_sec;
            clear full_res;

            if ~quiet
                fprintf([' <- ' lm.task_finished '\n'], t, T, display_names{t}, ...
                    done_sec, numel(task_results{t}.method_names), task_results{t}.n_subjects, size(task_results{t}.final_bootstrap_ranks, 2));
            end
        end
    end

    run_info = struct( ...
        'strategy_used', strategy, ...
        'num_workers', W, ...
        'ram_total_mb', M_total, ...
        'ram_per_worker_mb', ram_per_worker_mb, ...
        'task_seeds', task_seeds, ...
        'task_dirs', {task_dirs}, ...
        'task_log_files', {task_log_files}, ...
        'task_durations_sec', task_durations);
end

%% Local Helper: Worker Entry Point (Strategy A)
function [t_idx, compact_res, elapsed_sec, task_log_path] = run_single_layer1_task(t_idx, task_name, task_ui)
% RUN_SINGLE_LAYER1_TASK - Executes one isolated HERA.run_ranking call on a worker and returns a lean Layer-2 payload.
%
% Inputs:
%   t_idx       - (double) Canonical 1-based task index used to place results back in order.
%   task_name   - (char) Sanitized display name assigned to the compact Layer-2 struct.
%   task_ui     - (struct) Worker-safe single-task userInput (num_workers = 1, partitioned RAM).
%
% Outputs:
%   t_idx         - (double) Echoed task index for out-of-order fetchNext reassembly.
%   compact_res   - (struct) Lean Layer-2 task struct (omitting heavy BCa/CI/power matrices).
%   elapsed_sec   - (double) Wall-clock execution time for this task in seconds.
%   task_log_path - (char) Full path to the persisted per-task .txt log file.
    t0 = tic;
    [full_res, task_log_path, task_err] = run_layer1_task_isolated(task_ui, task_ui.output_dir);
    elapsed_sec = toc(t0);
    if ~isempty(task_err)
        rethrow(task_err);
    end
    compact_res = pack_compact_task_result(full_res, task_name);
end

%% Local Helpers: Isolated Task Execution & Per-Task Log Persistence
function [full_res, task_log_path, task_err] = run_layer1_task_isolated(task_ui, task_out_dir)
% RUN_LAYER1_TASK_ISOLATED - Runs HERA.run_ranking with isolated output and persists its log into task_out_dir.
%
% Description:
%   Executes HERA.run_ranking inside evalc via a non-throwing wrapper so per-task console output
%   and warnings never leak into MultiTask_<ts>.txt or Python SDK stdout streams, and partial
%   logs remain intact on error. Persists the captured log (plus full error report on failure)
%   into Tasks/<safe_id>/Ranking_<ts>/Ranking_<ts>.txt or a fallback error log in task_out_dir.
%
% Inputs:
%   task_ui      - (struct) Prepared Layer-1 userInput struct.
%   task_out_dir - (char) Task output root (<output_dir>/Tasks/<safe_id>).
%
% Outputs:
%   full_res      - (struct or []) Full HERA.run_ranking result struct, or [] on failure.
%   task_log_path - (char) Full path to the persisted task .txt log file (or '' if unavailable).
%   task_err      - (MException or []) Caught task exception, or [] on success.
    pre_dirs = list_ranking_dirs(task_out_dir);
    [task_log, full_res, task_err] = capture_task_evalc(@() run_ranking_safe(task_ui));
    task_log_path = persist_task_log(task_out_dir, pre_dirs, full_res, task_log, task_err);
end

function [captured, out1, out2] = capture_task_evalc(fn)
% CAPTURE_TASK_EVALC - Captures console output and two return values from a zero-argument callable.
%
% Inputs:
%   fn       - (function_handle) Zero-argument callable returning two values.
%
% Outputs:
%   captured - (char) Captured console output and warnings emitted by fn.
%   out1     - First return value from fn.
%   out2     - Second return value from fn.
    assert(isa(fn, 'function_handle'));
    [captured, out1, out2] = evalc('fn();');
end

function [full_res, task_err] = run_ranking_safe(ui)
% RUN_RANKING_SAFE - Invokes HERA.run_ranking while returning any exception instead of throwing.
%
% Description:
%   Returning MException cleanly allows the enclosing evalc call to preserve all console output
%   and warnings emitted prior to the failure.
%
% Inputs:
%   ui       - (struct) Single-task userInput configuration struct.
%
% Outputs:
%   full_res - (struct or []) Returned HERA.run_ranking struct, or [] on error.
%   task_err - (MException or []) Caught exception, or [] on success.
    full_res = [];
    task_err = [];
    try
        full_res = HERA.run_ranking(ui);
    catch ME
        task_err = ME;
    end
end

function dir_names = list_ranking_dirs(task_out_dir)
% LIST_RANKING_DIRS - Lists existing Ranking_* subdirectory names inside task_out_dir.
%
% Inputs:
%   task_out_dir - (char) Task output root directory.
%
% Outputs:
%   dir_names    - {1 x K} cellstr of Ranking_* directory names.
    dir_names = {};
    if ~isfolder(task_out_dir)
        return;
    end
    entries = dir(fullfile(task_out_dir, 'Ranking_*'));
    entries = entries([entries.isdir]);
    if ~isempty(entries)
        dir_names = {entries.name};
    end
end

function log_path = persist_task_log(task_out_dir, pre_dirs, full_res, task_log, task_err)
% PERSIST_TASK_LOG - Writes captured task output (and any error report) into the task output folder.
%
% Description:
%   Resolves the target log path in deterministic priority order:
%     1. <task_out_dir>/<full_res.meta.timestamp>/<full_res.meta.timestamp>.txt (normal completion).
%     2. Newest <task_out_dir>/Ranking_*/Ranking_*.txt created during this run (post-setup error).
%     3. <task_out_dir>/Ranking_Error_<ts>.txt (pre-folder config/validation failure).
%   Preserves any pre-populated non-empty diary content while guaranteeing non-empty UTF-8 logs
%   under evalc, parfeval workers, and MATLAB Compiler SDK for Python (matlab_pysdk).
%
% Inputs:
%   task_out_dir - (char) Task output root (<output_dir>/Tasks/<safe_id>).
%   pre_dirs     - {1 x K} Ranking_* folder names present prior to execution.
%   full_res     - (struct or []) HERA.run_ranking output struct, or [] on error.
%   task_log     - (char) Captured stdout/warning transcript from evalc.
%   task_err     - (MException or []) Caught task exception, or [] on success.
%
% Outputs:
%   log_path     - (char) Full path to the persisted .txt log file (or '' if unavailable).
    log_path = '';
    if isstruct(full_res) && isfield(full_res, 'meta') && isstruct(full_res.meta) && ...
            isfield(full_res.meta, 'timestamp') && ~isempty(full_res.meta.timestamp)
        run_name = char(string(full_res.meta.timestamp));
        cand_dir = fullfile(task_out_dir, run_name);
        if isfolder(cand_dir)
            log_path = fullfile(cand_dir, [run_name, '.txt']);
        end
    end

    if isempty(log_path) && isfolder(task_out_dir)
        cur_dirs = list_ranking_dirs(task_out_dir);
        new_dirs = setdiff(cur_dirs, pre_dirs);
        if isempty(new_dirs)
            new_dirs = cur_dirs;
        end
        if ~isempty(new_dirs)
            [~, ord] = sort(string(new_dirs), 'descend');
            newest_name = new_dirs{ord(1)};
            log_path = fullfile(task_out_dir, newest_name, [newest_name, '.txt']);
        end
    end

    if isempty(log_path) && ~isempty(task_err) && isfolder(task_out_dir)
        ts_err = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
        log_path = fullfile(task_out_dir, ['Ranking_Error_', ts_err, '.txt']);
    end

    if isempty(log_path)
        return;
    end

    err_report = '';
    if ~isempty(task_err)
        % Avoid duplicating the full error report if run_ranking's own catch already printed it.
        already_logged = ~isempty(task_log) && ~isempty(task_err.identifier) && ...
            contains(task_log, ['[', task_err.identifier, ']']);
        if ~already_logged
            if ~isempty(task_err.identifier)
                err_report = sprintf('[%s] %s\n%s', task_err.identifier, task_err.message, ...
                    getReport(task_err, 'extended', 'hyperlinks', 'off'));
            else
                err_report = getReport(task_err, 'extended', 'hyperlinks', 'off');
            end
        end
    end

    norm_log = strrep(char(task_log), sprintf('\r\n'), newline);
    norm_err = strrep(char(err_report), sprintf('\r\n'), newline);

    existing_bytes = 0;
    if isfile(log_path)
        info = dir(log_path);
        if ~isempty(info)
            existing_bytes = info(1).bytes;
        end
    end

    if existing_bytes == 0
        text_out = norm_log;
        if ~isempty(norm_err)
            if ~isempty(text_out) && ~endsWith(text_out, newline)
                text_out = [text_out, newline];
            end
            text_out = [text_out, norm_err, newline];
        end
        write_utf8_text(log_path, text_out, 'w');
    elseif ~isempty(norm_err)
        write_utf8_text(log_path, [newline, norm_err, newline], 'a');
    end
end

function log_path = ensure_task_error_log(task_out_dir, worker_diary, orig_err)
% ENSURE_TASK_ERROR_LOG - Resolves an existing non-empty task log or writes a Strategy-A crash fallback.
%
% Inputs:
%   task_out_dir - (char) Task output root (<output_dir>/Tasks/<safe_id>).
%   worker_diary - (char) Captured FevalFuture.Diary from the failed worker.
%   orig_err     - (MException) Worker exception from FevalFuture.Error.
%
% Outputs:
%   log_path     - (char) Path to the persisted task error log (or '' if unavailable).
    log_path = '';
    if ~isfolder(task_out_dir)
        return;
    end
    r_dirs = list_ranking_dirs(task_out_dir);
    if ~isempty(r_dirs)
        [~, ord] = sort(string(r_dirs), 'descend');
        cand = fullfile(task_out_dir, r_dirs{ord(1)}, [r_dirs{ord(1)}, '.txt']);
        if isfile(cand)
            info = dir(cand);
            if ~isempty(info) && info(1).bytes > 0
                log_path = cand;
                return;
            end
        end
    end
    err_files = dir(fullfile(task_out_dir, 'Ranking_Error_*.txt'));
    err_files = err_files(~[err_files.isdir]);
    if ~isempty(err_files)
        [~, ord] = sort(string({err_files.name}), 'descend');
        cand = fullfile(err_files(ord(1)).folder, err_files(ord(1)).name);
        if err_files(ord(1)).bytes > 0
            log_path = cand;
            return;
        end
    end
    log_path = persist_task_log(task_out_dir, {}, [], char(worker_diary), orig_err);
end

function write_utf8_text(filepath, text_str, mode)
% WRITE_UTF8_TEXT - Writes or appends UTF-8 text to filepath with RAII file handle cleanup.
%
% Inputs:
%   filepath - (char) Destination file path.
%   text_str - (char) Text payload to persist.
%   mode     - (char) File open mode ('w' or 'a').
    try
        fid = fopen(filepath, mode, 'n', 'UTF-8');
        if fid ~= -1
            clean_fid = onCleanup(@() fclose(fid));
            fprintf(fid, '%s', text_str);
            clear clean_fid;
        end
    catch
    end
end

%% Local Helper: Pack Lean Layer-2 Struct from HERA.run_ranking Output
function tk = pack_compact_task_result(full_res, task_name)
% PACK_COMPACT_TASK_RESULT - Extracts only the fields needed by Layer-2 aggregation to minimize RAM/IPC.
%
% Description:
%   Drops large per-task intermediate fields (BCa CIs, raw effect-size arrays, power matrices)
%   before returning across worker IPC boundaries or holding all T tasks in client RAM.
%
% Inputs:
%   full_res  - (struct) Full output struct returned by HERA.run_ranking.
%   task_name - (char) Sanitized task display label.
%
% Outputs:
%   tk        - (struct) Standardized Layer-2 task struct ready for HERA.stats.aggregate_tasks.
    tk = struct();
    tk.name = task_name;
    tk.method_names = full_res.dataset_names;
    tk.final_rank = full_res.final_rank;
    tk.final_bootstrap_ranks = full_res.final_bootstrap_ranks;
    if isfield(full_res, 'weak_rank')
        tk.weak_rank = full_res.weak_rank;
    else
        tk.weak_rank = [];
    end
    if isfield(full_res, 'final_bootstrap_weak_ranks')
        tk.final_bootstrap_weak_ranks = full_res.final_bootstrap_weak_ranks;
    else
        tk.final_bootstrap_weak_ranks = [];
    end
    if isfield(full_res, 'all_sig_matrices')
        tk.all_sig_matrices = full_res.all_sig_matrices;
    else
        tk.all_sig_matrices = {};
    end
    if isfield(full_res, 'config') && isfield(full_res.config, 'ranking_mode')
        tk.ranking_mode = full_res.config.ranking_mode;
    else
        tk.ranking_mode = 'unknown';
    end
    if isfield(full_res, 'meta') && isfield(full_res.meta, 'n_subjects')
        tk.n_subjects = full_res.meta.n_subjects;
    else
        tk.n_subjects = NaN;
    end
end

%% Local Helper: Pool Resolution (Cluster-Preserving + HPC-CPU-Aware)
function [currentPool, W] = resolve_multitask_pool(raw_workers, quiet, lang)
% RESOLVE_MULTITASK_POOL - Resolves or starts a parallel pool while preserving cluster pools and HPC limits.
%
% Description:
%   Implements HPC-safe pool resolution:
%     1. Under 'auto', any pre-existing parallel pool (e.g., Slurm/LSF cluster pool) is preserved
%        unchanged without restarting.
%     2. Under explicit numeric num_workers, if an active pool already has >= requested workers,
%        it is preserved and logically capped to raw_workers (never tearing down a cluster pool).
%     3. When starting a new local pool, 'auto' respects SLURM_CPUS_PER_TASK / PBS_NP / NSLOTS,
%        and explicit counts exceeding parcluster('local').NumWorkers emit a localized warning.
%
% Inputs:
%   raw_workers - ('auto' or positive integer) Requested worker count from cfg.num_workers.
%   quiet       - (logical) Suppresses informational console messages when true.
%   lang        - (struct) Localized language pack.
%
% Outputs:
%   currentPool - (parallel.Pool or []) Active parallel pool handle, or [] for serial execution.
%   W           - (double) Effective worker concurrency available to the hybrid scheduler.
    lm = lang.multitask;
    is_auto = (ischar(raw_workers) && strcmpi(strtrim(raw_workers), 'auto')) || ...
              (isstring(raw_workers) && isscalar(raw_workers) && strcmpi(strtrim(raw_workers), "auto"));

    currentPool = gcp('nocreate');
    if ~isempty(currentPool) && is_auto
        if ~quiet
            fprintf([lm.scheduler_pool_preserve '\n'], currentPool.NumWorkers);
        end
        W = currentPool.NumWorkers;
        sync_hera_path_on_pool(currentPool);
        return;
    end

    if ~isempty(currentPool) && ~is_auto
        req_w = double(raw_workers);
        if req_w <= 1
            % Serial execution requested: keep any pre-existing pool untouched and run with W = 1.
            currentPool = [];
            W = 1;
            return;
        elseif req_w <= currentPool.NumWorkers
            % Preserve an existing larger pool (especially on HPC clusters) and cap logical concurrency.
            W = req_w;
            sync_hera_path_on_pool(currentPool);
            return;
        end
    end

    max_local = max(1, parcluster('local').NumWorkers);
    if is_auto
        [hpc_cpus, hpc_var] = detect_hpc_cpus_with_name();
        if isfinite(hpc_cpus) && hpc_cpus >= 1
            target_w = min(max_local, hpc_cpus);
            if ~quiet
                fprintf([lm.scheduler_hpc_cap '\n'], hpc_var, hpc_cpus, target_w);
            end
        else
            target_w = max_local;
        end
    else
        req_w = double(raw_workers);
        if req_w > max_local
            if ~quiet
                warning('HERA:Setup:WorkersClamped', lang.warnings.workers_clamped, ...
                    req_w, max_local, max_local);
            end
            target_w = max_local;
        else
            target_w = req_w;
        end
    end

    if target_w <= 1
        currentPool = [];
        W = 1;
        return;
    end

    if ~isempty(currentPool) && currentPool.NumWorkers ~= target_w
        delete(currentPool);
        currentPool = [];
    end
    if isempty(currentPool)
        currentPool = parpool(target_w, 'SpmdEnabled', false);
    end
    W = currentPool.NumWorkers;
    sync_hera_path_on_pool(currentPool);
end

function sync_hera_path_on_pool(pool)
% SYNC_HERA_PATH_ON_POOL - Registers the +HERA package parent directory on all pool workers when not deployed.
%
% Inputs:
%   pool - (parallel.Pool) Active parallel pool handle.
%
% Outputs:
%   None (no-op in compiled/deployed MATLAB Runtime builds).
    if isdeployed || isempty(pool)
        return;
    end
    try
        [fn_path, ~, ~] = fileparts(mfilename('fullpath'));
        pkg_parent = fileparts(fileparts(fn_path));
        addpath(pkg_parent);
        f_sync = parfevalOnAll(pool, @addpath, 0, pkg_parent);
        wait(f_sync);
    catch
    end
end

function [hpc_cpus, env_name] = detect_hpc_cpus_with_name()
% DETECT_HPC_CPUS_WITH_NAME - Reads HPC batch-scheduler CPU allocations if present in the environment.
%
% Outputs:
%   hpc_cpus - (double) Positive integer CPU limit from SLURM_CPUS_PER_TASK, PBS_NP, or NSLOTS, or NaN.
%   env_name - (char) Name of the matched environment variable, or '' if unset.
    hpc_cpus = NaN;
    env_name = '';
    vars = {'SLURM_CPUS_PER_TASK', 'PBS_NP', 'NSLOTS'};
    for k = 1:numel(vars)
        raw = strtrim(getenv(vars{k}));
        if ~isempty(raw)
            v = str2double(raw);
            if isreal(v) && isfinite(v) && v >= 1 && v == floor(v)
                hpc_cpus = double(v);
                env_name = vars{k};
                return;
            end
        end
    end
end

%% Local Helper: LPT Cost & Peak RAM Estimator
function [cost_val, est_mb] = estimate_task_cost_and_ram(ui)
% ESTIMATE_TASK_COST_AND_RAM - Estimates computational weight w_t and peak worker RAM (MB) for LPT scheduling.
%
% Description:
%   Inspects custom_data dimensions directly or performs a lightweight header/byte-size probe
%   on the first metric CSV/XLSX file (without loading full tables into RAM) to compute
%   w_t ~= n_t * N_t^2 * M_t * (B_thr + B_ci + B_rank) and an upper-bound RAM estimate for DRAS.
%
% Inputs:
%   ui       - (struct) Assembled Layer-1 userInput struct for one task.
%
% Outputs:
%   cost_val - (double) Relative computational cost weight used for descending LPT sorting.
%   est_mb   - (double) Estimated peak worker memory footprint in MB (floored at 16 MB).
    n_t = 30;
    N_t = 5;
    M_t = 1;
    if isfield(ui, 'metric_names') && ~isempty(ui.metric_names)
        M_t = max(1, numel(ui.metric_names));
    end

    if isfield(ui, 'custom_data') && iscell(ui.custom_data) && ~isempty(ui.custom_data) && isnumeric(ui.custom_data{1})
        [n_t, N_t] = size(ui.custom_data{1});
        M_t = numel(ui.custom_data);
    elseif isfield(ui, 'folderPath') && isfield(ui, 'fileType') && isfield(ui, 'metric_names') && ~isempty(ui.metric_names)
        % Lightweight header/file-size probe for file-based tasks without reading full tables into memory.
        try
            m1_name = char(string(ui.metric_names{1}));
            fp = fullfile(char(ui.folderPath), [m1_name, char(ui.fileType)]);
            if isfile(fp)
                info = dir(fp);
                if strcmpi(char(ui.fileType), '.csv')
                    fid = fopen(fp, 'r');
                    if fid ~= -1
                        clean_fid = onCleanup(@() fclose(fid));
                        hdr = fgetl(fid);
                        clear clean_fid;
                        if ischar(hdr) && ~isempty(hdr)
                            N_t = max(2, numel(strsplit(hdr, {',' , ';', '\t'})) - 1);
                            n_t = max(10, round(info.bytes / max(1, strlength(hdr))));
                        end
                    end
                else
                    n_t = max(20, round(info.bytes / 128));
                end
            end
        catch
        end
    end

    b_thr = 2000;
    if isfield(ui, 'manual_B_thr') && isnumeric(ui.manual_B_thr) && isscalar(ui.manual_B_thr) && isfinite(ui.manual_B_thr)
        b_thr = double(ui.manual_B_thr);
    end
    b_ci = 2000;
    if isfield(ui, 'manual_B_ci') && isnumeric(ui.manual_B_ci) && isscalar(ui.manual_B_ci) && isfinite(ui.manual_B_ci)
        b_ci = double(ui.manual_B_ci);
    end
    b_rank = 1000;
    if isfield(ui, 'manual_B_rank') && isnumeric(ui.manual_B_rank) && isscalar(ui.manual_B_rank) && isfinite(ui.manual_B_rank)
        b_rank = double(ui.manual_B_rank);
    end

    cost_val = double(n_t) * double(N_t)^2 * double(M_t) * (b_thr + b_ci + b_rank);
    n_pairs = max(1, N_t * (N_t - 1) / 2);
    peak_bytes = (n_t * N_t * M_t * 8) + (n_pairs * max(b_ci, b_rank) * 8) + (n_t * max(b_ci, b_rank) * 4);
    est_mb = max(16, ceil(peak_bytes / 1024^2));
end

%% Local Helper: RAII Cleanup Guards
function cancel_active_futures(future_slots, slot_active)
% CANCEL_ACTIVE_FUTURES - Cancels all in-flight parfeval futures cleanly on abort or worker error.
%
% Inputs:
%   future_slots - {1 x W_slots} cell array of FevalFuture handles.
%   slot_active  - [1 x W_slots] logical mask indicating currently running slots.
%
% Outputs:
%   None (invoked automatically via RAII onCleanup).
    for k = 1:numel(future_slots)
        if slot_active(k) && ~isempty(future_slots{k})
            try
                cancel(future_slots{k});
            catch
            end
        end
    end
end

function restore_multitask_diary(was_diary_on, log_path)
% RESTORE_MULTITASK_DIARY - Re-attaches the outer MultiTask diary after a Strategy B/Serial run_ranking call.
%
% Inputs:
%   was_diary_on - (logical) True if the outer diary was active prior to HERA.run_ranking.
%   log_path     - (char) Full path to MultiTask_<ts>.txt.
%
% Outputs:
%   None (invoked automatically via RAII onCleanup).
    if was_diary_on && ~isempty(log_path)
        try
            diary(log_path);
        catch
        end
    end
end
