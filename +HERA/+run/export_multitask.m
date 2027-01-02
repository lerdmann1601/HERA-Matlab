function output_files = export_multitask(results, cfg, out_paths, lang)
% EXPORT_MULTITASK - Exports multi-task CSV tables, machine-readable JSON, config, and console summary.
%
% Syntax:
%   output_files = HERA.run.export_multitask(results, cfg, out_paths, lang)
%
% Description:
%   Persists all Layer-2 tabular and structured artifacts for HERA.aggregate_tasks and prints
%   a concise, localized console summary (unless cfg.quiet_mode == true):
%     1. Output/multitask_summary_<ts>.csv   (18 columns, sorted Rank 1..N, RFC-4180 escaped)
%     2. Output/multitask_tasks_<ts>.csv     (13 per-task diagnostic columns)
%     3. Output/multitask_dominance_<ts>.csv (N x N pairwise dominance matrix in Rank 1..N order)
%     4. Output/multitask_data_<ts>.json     (complete machine-readable archive with compact rank_distribution)
%     5. multitask_configuration.json        (reproducible configuration with heuristics/raw data stripped)
%
% Workflow:
%   1. Print formatted console summary (ranking table, collapse alerts, task diagnostics, notices).
%   2. If out_paths.output_dir is non-empty, write all 3 RFC-4180-escaped CSVs, JSON archive, and config JSON.
%
% Inputs:
%   results   - (struct) Aggregation results returned by HERA.stats.aggregate_tasks.
%   cfg       - (struct) Validated multi-task configuration struct.
%   out_paths - (struct) Output directory metadata (.output_dir, .csv_dir, .timestamp).
%   lang      - (struct) Localized language pack.
%
% Outputs:
%   output_files - (struct) Paths to exported CSV, JSON, and configuration files ('' if in-memory only).
%
% Author: Lukas von Erdmannsdorff

    arguments
        results (1,1) struct
        cfg (1,1) struct
        out_paths (1,1) struct
        lang (1,1) struct
    end

    lm = lang.multitask;
    quiet = isfield(cfg, 'quiet_mode') && logical(cfg.quiet_mode);

    output_files = struct( ...
        'output_dir', '', ...
        'summary_csv', '', ...
        'tasks_csv', '', ...
        'dominance_csv', '', ...
        'data_json', '', ...
        'config_json', '', ...
        'summary_png', '', ...
        'summary_top_png', '', ...
        'profile_png', '', ...
        'diagnostics_png', '', ...
        'dominance_png', '', ...
        'report_pdf', '', ...
        'log_file', '');

    if isfield(out_paths, 'log_file') && ~isempty(out_paths.log_file)
        output_files.log_file = char(out_paths.log_file);
    end

    %% 1. Formatted Console Summary
    if ~quiet
        print_console_summary(results, lang);
    end

    %% 2. File Exports (CSV, JSON, Configuration)
    if ~isfield(out_paths, 'output_dir') || isempty(out_paths.output_dir)
        return;
    end

    out_dir = char(out_paths.output_dir);
    csv_dir = char(out_paths.csv_dir);
    ts = char(out_paths.timestamp);
    output_files.output_dir = out_dir;

    if ~exist(csv_dir, 'dir')
        mkdir(csv_dir);
    end

    % 2a. multitask_summary_<ts>.csv
    [~, sum_stem, sum_ext] = fileparts(lm.files.summary_csv);
    summary_csv = fullfile(csv_dir, [sum_stem, '_', ts, sum_ext]);
    write_summary_csv(summary_csv, results.summary);
    output_files.summary_csv = summary_csv;
    if ~quiet
        fprintf([lm.export_csv_saved '\n'], summary_csv);
    end

    % 2b. multitask_tasks_<ts>.csv
    [~, tsk_stem, tsk_ext] = fileparts(lm.files.tasks_csv);
    tasks_csv = fullfile(csv_dir, [tsk_stem, '_', ts, tsk_ext]);
    write_tasks_csv(tasks_csv, results.tasks);
    output_files.tasks_csv = tasks_csv;
    if ~quiet
        fprintf([lm.export_csv_saved '\n'], tasks_csv);
    end

    % 2c. multitask_dominance_<ts>.csv (ordered Rank 1 .. Rank N)
    [~, dom_stem, dom_ext] = fileparts(lm.files.dominance_csv);
    dom_csv = fullfile(csv_dir, [dom_stem, '_', ts, dom_ext]);
    write_dominance_csv(dom_csv, results.dominance_matrix, results.method_names, results.final_order);
    output_files.dominance_csv = dom_csv;
    if ~quiet
        fprintf([lm.export_csv_saved '\n'], dom_csv);
    end

    % 2d. multitask_configuration.json (reproducible, stripped of raw matrices & host heuristics)
    clean_cfg = sanitize_export_config(cfg);
    config_json = fullfile(out_dir, lm.files.config_json);
    try
        cfg_payload = struct('multitaskConfig', clean_cfg);
        writelines(string(jsonencode(cfg_payload, 'PrettyPrint', true)), config_json);
        output_files.config_json = config_json;
        if ~quiet
            fprintf([lm.export_config_saved '\n'], config_json);
        end
    catch ME
        fprintf([lang.errors.file_save_error '\n'], ME.message);
    end

    % 2e. multitask_data_<ts>.json (complete machine-readable archive without raw [N x B_agg] bloat)
    [~, dat_stem, dat_ext] = fileparts(lm.files.data_json);
    data_json = fullfile(csv_dir, [dat_stem, '_', ts, dat_ext]);
    try
        json_payload = struct();
        json_payload.method_names = results.method_names;
        json_payload.task_names = results.task_names;
        json_payload.config = clean_cfg;

        meta_out = results.meta;
        meta_out.version = HERA.get_version();
        meta_out.timestamp = ts;
        json_payload.meta = meta_out;

        json_payload.summary = results.summary;
        json_payload.tasks = results.tasks;
        json_payload.dominance_matrix = results.dominance_matrix;
        json_payload.rank_distribution = results.rank_distribution;
        json_payload.task_ranks = results.task_ranks;
        json_payload.task_scores = results.task_scores;

        writelines(string(jsonencode(json_payload, 'PrettyPrint', true)), data_json);
        output_files.data_json = data_json;
        if ~quiet
            fprintf([lm.export_json_saved '\n'], data_json);
        end
    catch ME
        fprintf([lang.errors.json_save_error_details '\n'], ME.message);
    end
end

%% Local Helper: Console Summary Printer
function print_console_summary(results, lang)
% PRINT_CONSOLE_SUMMARY - Prints the localized ranking table, collapse alerts, and task diagnostics.
%
% Inputs:
%   results - (struct) Aggregation results returned by HERA.stats.aggregate_tasks.
%   lang    - (struct) Localized language pack.
%
% Outputs:
%   None (prints directly to stdout / active diary).
    lm = lang.multitask;
    meta = results.meta;
    s_rows = results.summary;
    t_rows = results.tasks;
    N = numel(s_rows);
    T = numel(t_rows);
    is_additive = strcmp(meta.mode, 'additive');

    if is_additive
        p_lbl = lm.mode_label_additive;
        sh_lbl = lm.mode_label_soft_veto;
    else
        p_lbl = lm.mode_label_soft_veto;
        sh_lbl = lm.mode_label_additive;
    end

    fprintf('\n%s\n', lm.summary_header);
    fprintf([lm.summary_scope_line '\n'], lm.scope_fixed_tasks);
    fprintf([lm.summary_mode_line '\n'], p_lbl, sh_lbl, meta.B_agg, meta.ci_level * 100);
    fprintf([lm.summary_rank_source_line '\n'], meta.rank_source_used, T, N);
    fprintf([lm.summary_loo_stability '\n\n'], meta.loo_stability_pct, T);

    fprintf('  %-5s %-5s %-22s %8s  %-17s  %-11s  %-6s  %-9s  %-6s  %s\n', ...
        lm.plot_summary_col_rank, lm.plot_summary_col_cld, lm.plot_summary_col_model, ...
        lm.summary_col_score, sprintf(lm.summary_col_bc_ci, meta.ci_level * 100), ...
        lm.summary_col_rank_ci, lm.summary_col_worst, lm.summary_col_loo_rng, ...
        lm.summary_col_shadow, lm.summary_col_flag);
    fprintf('  %s\n', repmat('-', 1, 108));
    for i = 1:N
        r = s_rows(i);
        flag_str = '';
        if r.Collapse_Flag
            flag_str = lm.summary_tag_collapse;
        end
        % Display explicit +/- signs for additive scores in [-1, +1] and unsigned format for soft_veto in [1/N, 1].
        if is_additive
            ci_str = sprintf('[%+7.4f, %+7.4f]', r.Score_CI_Lower, r.Score_CI_Upper);
        else
            ci_str = sprintf('[%7.4f, %7.4f]', r.Score_CI_Lower, r.Score_CI_Upper);
        end
        fprintf('  %-5g %-5s %-22s %8.4f  %-18s  [%4.1f,%4.1f]  %-6g  [%3g..%-3g]  %-6g  %s\n', ...
            r.Rank, r.CLD_Group, truncate_label(r.Model, 22), r.Score, ...
            ci_str, r.Rank_CI_Lower, r.Rank_CI_Upper, ...
            r.Worst_Task_Rank, r.LOO_Rank_Min, r.LOO_Rank_Max, r.Shadow_Mode_Rank, flag_str);
    end

    % Highlight collapse alerts with explicit Top-3 callout.
    collapsed_idx = find([s_rows.Collapse_Flag]);
    if ~isempty(collapsed_idx)
        fprintf(['\n' lm.summary_collapse_header '\n'], meta.collapse_rank_drop);
        for k = 1:numel(collapsed_idx)
            r = s_rows(collapsed_idx(k));
            if is_additive
                r_add = r.Rank;
                r_sv = r.Shadow_Mode_Rank;
            else
                r_sv = r.Rank;
                r_add = r.Shadow_Mode_Rank;
            end
            if r_add <= 3 || r_sv <= 3
                fprintf([lm.summary_collapse_top3 '\n'], r.Model, r_add, r_sv, r.Rank_Shift_Shadow, r.Worst_Task_Name, r.Worst_Task_Rank);
            else
                fprintf([lm.summary_collapse_other '\n'], r.Model, r_add, r_sv, r.Rank_Shift_Shadow, r.Worst_Task_Name, r.Worst_Task_Rank);
            end
        end
    end

    % Per-task diagnostics table.
    fprintf(['\n' lm.summary_tasks_header '\n']);
    fprintf('  %-4s %-24s %6s  %-10s  %6s  %9s  %-14s  %8s\n', ...
        '#', lm.summary_tasks_col_task, 'n', lm.summary_tasks_col_mode, 'B_rank', ...
        lm.summary_tasks_col_res, lm.summary_tasks_col_src, lm.summary_tasks_col_lev);
    fprintf('  %s\n', repmat('-', 1, 92));
    for t = 1:T
        tr = t_rows(t);
        if isnan(tr.N_Subjects)
            n_str = lm.summary_na;
        else
            n_str = sprintf('%d', tr.N_Subjects);
        end
        lr_mark = '';
        if tr.Low_Resolution_Flag
            lr_mark = '*';
        end
        fprintf('  %-4d %-24s %6s  %-10s  %6d  %8.1f%s  %-14s  %8.3f\n', ...
            tr.Task_Index, truncate_label(tr.Task_Name, 24), n_str, truncate_label(tr.Ranking_Mode, 10), ...
            tr.B_Rank, tr.Resolution_Rate * 100, lr_mark, tr.Resolution_Source, tr.LOO_Leverage);
    end

    if ~isempty(meta.warnings)
        fprintf(['\n' lm.summary_warnings_header '\n']);
        for k = 1:numel(meta.warnings)
            fprintf('  - %s\n', meta.warnings{k});
        end
    end
end

%% Local Helper: RFC-4180 CSV Writers
function write_summary_csv(filepath, summary_rows)
% WRITE_SUMMARY_CSV - Writes the 18-column multitask_summary CSV with strict RFC-4180 escaping.
%
% Inputs:
%   filepath     - (char) Destination CSV file path.
%   summary_rows - [N x 1] rank-sorted summary struct array from results.summary.
%
% Outputs:
%   None (writes UTF-8 CSV file to disk).
    headers = { ...
        'Rank', 'CLD_Group', 'Model', 'Score', 'Score_CI_Lower', 'Score_CI_Upper', 'Score_BC_z0', ...
        'Rank_CI_Lower', 'Rank_CI_Upper', 'Worst_Task_Rank', 'Worst_Task_Name', ...
        'LOO_Rank_Min', 'LOO_Rank_Max', 'Mean_Dominance', ...
        'Shadow_Mode_Score', 'Shadow_Mode_Rank', 'Rank_Shift_Shadow', 'Collapse_Flag'};
    N = numel(summary_rows);
    lines = strings(N + 1, 1);
    lines(1) = string(strjoin(headers, ','));
    for i = 1:N
        r = summary_rows(i);
        cols = { ...
            format_num(r.Rank, '%.6g'), ...
            csv_escape(r.CLD_Group), ...
            csv_escape(r.Model), ...
            format_num(r.Score, '%.6f'), ...
            format_num(r.Score_CI_Lower, '%.6f'), ...
            format_num(r.Score_CI_Upper, '%.6f'), ...
            format_num(r.Score_BC_z0, '%.6f'), ...
            format_num(r.Rank_CI_Lower, '%.6g'), ...
            format_num(r.Rank_CI_Upper, '%.6g'), ...
            format_num(r.Worst_Task_Rank, '%.6g'), ...
            csv_escape(r.Worst_Task_Name), ...
            format_num(r.LOO_Rank_Min, '%.6g'), ...
            format_num(r.LOO_Rank_Max, '%.6g'), ...
            format_num(r.Mean_Dominance, '%.6f'), ...
            format_num(r.Shadow_Mode_Score, '%.6f'), ...
            format_num(r.Shadow_Mode_Rank, '%.6g'), ...
            format_num(r.Rank_Shift_Shadow, '%.6g'), ...
            bool_str(r.Collapse_Flag)};
        lines(i + 1) = string(strjoin(cols, ','));
    end
    writelines(lines, filepath);
end

function write_tasks_csv(filepath, task_rows)
% WRITE_TASKS_CSV - Writes the 13-column multitask_tasks CSV with strict RFC-4180 escaping.
%
% Inputs:
%   filepath  - (char) Destination CSV file path.
%   task_rows - [T x 1] per-task diagnostic struct array from results.tasks.
%
% Outputs:
%   None (writes UTF-8 CSV file to disk).
    headers = { ...
        'Task_Index', 'Task_Name', 'N_Subjects', 'N_Models_Original', 'Ranking_Mode', ...
        'Rank_Source_Used', 'B_Rank', 'Resolution_Rate', 'Resolution_Source', ...
        'Low_Resolution_Flag', 'LOO_Kendall_Tau_b', 'LOO_Leverage', 'Low_B_Warning_Flag'};
    T = numel(task_rows);
    lines = strings(T + 1, 1);
    lines(1) = string(strjoin(headers, ','));
    for t = 1:T
        tr = task_rows(t);
        cols = { ...
            sprintf('%d', tr.Task_Index), ...
            csv_escape(tr.Task_Name), ...
            format_num(tr.N_Subjects, '%.0f'), ...
            sprintf('%d', tr.N_Models_Original), ...
            csv_escape(tr.Ranking_Mode), ...
            csv_escape(tr.Rank_Source_Used), ...
            sprintf('%d', tr.B_Rank), ...
            format_num(tr.Resolution_Rate, '%.6f'), ...
            csv_escape(tr.Resolution_Source), ...
            bool_str(tr.Low_Resolution_Flag), ...
            format_num(tr.LOO_Kendall_Tau_b, '%.6f'), ...
            format_num(tr.LOO_Leverage, '%.6f'), ...
            bool_str(tr.Low_B_Warning_Flag)};
        lines(t + 1) = string(strjoin(cols, ','));
    end
    writelines(lines, filepath);
end

function write_dominance_csv(filepath, P_agg, method_names, final_order)
% WRITE_DOMINANCE_CSV - Writes the rank-ordered N x N pairwise dominance matrix CSV.
%
% Inputs:
%   filepath     - (char) Destination CSV file path.
%   P_agg        - [N x N] pairwise bootstrap dominance matrix (NaN diagonal).
%   method_names - {1 x N} aligned model labels.
%   final_order  - [1 x N] model indices sorted from Rank 1 to Rank N.
%
% Outputs:
%   None (writes UTF-8 CSV file to disk).
    N = numel(final_order);
    ord_names = method_names(final_order);
    P_ord = P_agg(final_order, final_order);

    lines = strings(N + 1, 1);
    hdr_cols = cell(1, N + 1);
    hdr_cols{1} = 'Model';
    for j = 1:N
        hdr_cols{j + 1} = csv_escape(ord_names{j});
    end
    lines(1) = string(strjoin(hdr_cols, ','));

    row_cols = cell(1, N + 1);
    for i = 1:N
        row_cols{1} = csv_escape(ord_names{i});
        for j = 1:N
            row_cols{j + 1} = format_num(P_ord(i, j), '%.6f');
        end
        lines(i + 1) = string(strjoin(row_cols, ','));
    end
    writelines(lines, filepath);
end

function out = csv_escape(raw_str)
% CSV_ESCAPE - Applies RFC-4180 quoting whenever a cell contains commas, quotes, or line breaks.
%
% Inputs:
%   raw_str - (char/string) Raw cell string value.
%
% Outputs:
%   out     - (char) RFC-4180 escaped CSV field.
    s = char(string(raw_str));
    if contains(s, {',', '"', newline, sprintf('\r')})
        out = ['"', strrep(s, '"', '""'), '"'];
    else
        out = s;
    end
end

function s = format_num(val, fmt)
% FORMAT_NUM - Formats finite doubles with fmt and non-finite values cleanly as 'NaN'.
%
% Inputs:
%   val - (numeric) Candidate scalar value to format.
%   fmt - (char) sprintf format specification (e.g., '%.6f' or '%.6g').
%
% Outputs:
%   s   - (char) Formatted numeric string or 'NaN'.
    if ~isnumeric(val) || ~isscalar(val) || ~isfinite(val)
        s = 'NaN';
    else
        s = sprintf(fmt, double(val));
    end
end

function s = bool_str(flag)
% BOOL_STR - Formats a logical scalar as lowercase 'true' or 'false'.
%
% Inputs:
%   flag - (logical/numeric) Boolean indicator value.
%
% Outputs:
%   s    - (char) 'true' or 'false'.
    if logical(flag)
        s = 'true';
    else
        s = 'false';
    end
end

function lbl = truncate_label(raw, max_len)
% TRUNCATE_LABEL - Truncates long display labels with '..' for aligned console tables.
%
% Inputs:
%   raw     - (char/string) Input label text.
%   max_len - (double) Maximum visible character width (>= 3).
%
% Outputs:
%   lbl     - (char) Label truncated to at most max_len characters.
    s = char(string(raw));
    if strlength(s) > max_len
        lbl = [s(1:(max_len - 2)), '..'];
    else
        lbl = s;
    end
end

function clean_cfg = sanitize_export_config(cfg)
% SANITIZE_EXPORT_CONFIG - Removes raw in-memory matrices and host heuristics prior to JSON serialization.
%
% Inputs:
%   cfg       - (struct) Validated multi-task configuration struct.
%
% Outputs:
%   clean_cfg - (struct) Portable, lightweight configuration struct safe for JSON export.
    clean_cfg = cfg;
    if isfield(clean_cfg, 'system') && isstruct(clean_cfg.system)
        clean_cfg.system = HERA.start.Utils.strip_system_heuristics(clean_cfg.system);
    end
    if isfield(clean_cfg, 'tasks')
        raw_t = clean_cfg.tasks;
        if iscell(raw_t)
            for k = 1:numel(raw_t)
                if isstruct(raw_t{k})
                    raw_t{k} = strip_task_heavy_fields(raw_t{k});
                end
            end
            clean_cfg.tasks = raw_t;
        elseif isstruct(raw_t)
            stripped = cell(1, numel(raw_t));
            for k = 1:numel(raw_t)
                stripped{k} = strip_task_heavy_fields(raw_t(k));
            end
            clean_cfg.tasks = stripped;
        end
    end
end

function tk = strip_task_heavy_fields(tk)
% STRIP_TASK_HEAVY_FIELDS - Strips large raw data/bootstrap arrays from task configs before JSON export.
%
% Inputs:
%   tk - (struct) Single task configuration struct.
%
% Outputs:
%   tk - (struct) Task struct without raw numeric/bootstrap matrices.
    heavy = {'custom_data', 'final_bootstrap_ranks', 'final_bootstrap_weak_ranks', 'all_sig_matrices'};
    for k = 1:numel(heavy)
        if isfield(tk, heavy{k})
            tk = rmfield(tk, heavy{k});
        end
    end
end
