function [task_structs, loader_info] = load_multitask_inputs(raw_tasks, lang, quiet)
% LOAD_MULTITASK_INPUTS - Zero-Recompute importer and normalizer for HERA multi-task aggregation.
%
% Syntax:
%   [task_structs, loader_info] = HERA.run.load_multitask_inputs(raw_tasks, lang, quiet)
%
% Description:
%   Loads and normalizes T >= 2 precomputed HERA task outputs into standardized structs
%   consumed by HERA.stats.aggregate_tasks. Supports three input forms interchangeably:
%     1. Path to a HERA Ranking_* folder (auto-discovers Output/data_*.json) or direct
%        data_*.json file (passed as a string/char entry or struct.result_path).
%     2. In-memory structs returned by HERA.run_ranking (containing dataset_names,
%        final_rank, weak_rank, final_bootstrap_ranks, final_bootstrap_weak_ranks,
%        all_sig_matrices, config, meta).
%     3. Minimal custom rank structs (method_names/dataset_names, final_rank/weak_rank,
%        final_bootstrap_ranks/final_bootstrap_weak_ranks).
%
%   Handles all MATLAB jsondecode shape edge cases consistently:
%     - dataset_names decoded as [N x 1] cellstr -> normalized to {1 x N}.
%     - B_t = 1 bootstrap vector decoded as [N x 1] -> verified as [N x 1].
%     - all_sig_matrices decoded as 2D [N x N] (M = 1), 3D [M x N x N] (M >= 1 from
%       jsondecode), or {1 x M} cell array -> normalized to canonical {1 x M} logical cells.
%     - Legacy data_*.json lacking weak_rank/final_bootstrap_weak_ranks -> marked cleanly
%       for consistent 'raw' fallback in HERA.stats.aggregate_tasks.
%
% Workflow:
%   1. Normalize input container to {1 x T} cell array and sanitize task display names.
%   2. Resolve disk paths (Ranking_* folders or data_*.json) or in-memory structs per task.
%   3. Normalize decoded JSON shapes (method_names, ranks, bootstrap matrices, all_sig_matrices).
%
% Inputs:
%   raw_tasks - {1 x T} cell array, [1 x T] struct array, or [1 x T] string array of paths.
%   lang      - (struct) Localized language pack.
%   quiet     - (logical, optional) Suppresses per-task load logs when true (default: false).
%
% Outputs:
%   task_structs - {1 x T} cell array of normalized task structs for HERA.stats.aggregate_tasks.
%   loader_info  - (struct) Summary metadata (source_paths, legacy_raw_tasks, num_loaded).
%
% Author: Lukas von Erdmannsdorff

    arguments
        raw_tasks
        lang (1,1) struct
        quiet (1,1) logical = false
    end

    lm = lang.multitask;

    %% 1. Normalize Input Container to {1 x T} Cell Array
    if iscell(raw_tasks)
        entries = reshape(raw_tasks, 1, []);
    elseif isstruct(raw_tasks)
        entries = arrayfun(@(x) x, reshape(raw_tasks, 1, []), 'UniformOutput', false);
    elseif isstring(raw_tasks)
        entries = arrayfun(@(x) char(x), reshape(raw_tasks, 1, []), 'UniformOutput', false);
    else
        error('HERA:MultiTask:InvalidInput', '%s', lm.err_invalid_input);
    end

    T = numel(entries);
    if T < 2
        error('HERA:MultiTask:InsufficientTasks', lm.err_insufficient_tasks, T);
    end

    % First pass: extract candidate raw names so ConfigValidator.sanitize_task_names deduplicates them cleanly.
    raw_names = cell(1, T);
    for t = 1:T
        e = entries{t};
        if ischar(e) || (isstring(e) && isscalar(e))
            raw_names{t} = infer_name_from_path(char(e), t);
        elseif isstruct(e) && isscalar(e)
            if isfield(e, 'name') && ~isempty(e.name)
                raw_names{t} = e.name;
            elseif isfield(e, 'task_name') && ~isempty(e.task_name)
                raw_names{t} = e.task_name;
            elseif isfield(e, 'result_path') && ~isempty(e.result_path) && ...
                    (ischar(e.result_path) || (isstring(e.result_path) && isscalar(e.result_path)))
                raw_names{t} = infer_name_from_path(char(e.result_path), t);
            else
                raw_names{t} = sprintf('Task_%d', t);
            end
        else
            error('HERA:MultiTask:InvalidTaskEntry', lm.err_invalid_task_entry, t);
        end
    end
    [display_names, ~] = HERA.start.ConfigValidator.sanitize_task_names(raw_names);

    %% 2. Load & Normalize Every Task Entry
    task_structs = cell(1, T);
    source_paths = repmat({''}, 1, T);
    legacy_raw_mask = false(1, T);

    for t = 1:T
        e = entries{t};
        t_name = display_names{t};

        if ischar(e) || (isstring(e) && isscalar(e))
            json_path = resolve_data_json_path(char(e), t_name, lm);
            source_paths{t} = json_path;
            tk = load_from_data_json(json_path, t_name, lm);
        elseif isstruct(e) && isscalar(e)
            if isfield(e, 'result_path') && ~isempty(e.result_path)
                if ~(ischar(e.result_path) || (isstring(e.result_path) && isscalar(e.result_path)))
                    error('HERA:MultiTask:InvalidTaskEntry', lm.err_invalid_task_entry, t);
                end
                json_path = resolve_data_json_path(char(e.result_path), t_name, lm);
                source_paths{t} = json_path;
                tk = load_from_data_json(json_path, t_name, lm);
            else
                tk = normalize_in_memory_task(e, t_name, t, lm);
            end
        else
            error('HERA:MultiTask:InvalidTaskEntry', lm.err_invalid_task_entry, t);
        end

        has_weak = ~isempty(tk.weak_rank) && ~isempty(tk.final_bootstrap_weak_ranks);
        legacy_raw_mask(t) = ~has_weak;
        task_structs{t} = tk;

        if ~quiet
            B_disp = 0;
            if has_weak
                B_disp = size(tk.final_bootstrap_weak_ranks, 2);
                fprintf([' -> ' lm.task_loaded '\n'], t, T, t_name, numel(tk.method_names), ...
                    tk.n_subjects, tk.ranking_mode, 'weak', B_disp);
            else
                if ~isempty(tk.final_bootstrap_ranks)
                    B_disp = size(tk.final_bootstrap_ranks, 2);
                end
                fprintf([' -> ' lm.task_loaded_fallback_raw '\n'], t, T, t_name, B_disp);
            end
        end
    end

    loader_info = struct( ...
        'num_loaded', T, ...
        'source_paths', {source_paths}, ...
        'legacy_raw_tasks', {display_names(legacy_raw_mask)});
end

%% Local Helper: Resolve Ranking_* Folder or data_*.json File
function json_path = resolve_data_json_path(raw_path, task_name, lm)
% RESOLVE_DATA_JSON_PATH - Resolves a data_*.json file from a direct path, Ranking_* folder, or task folder.
%
% Description:
%   Searches in deterministic priority order:
%     1. Direct file path (when raw_path points directly to data_*.json).
%     2. <raw_path>/Output/data_*.json (standard HERA Ranking_<ts> layout).
%     3. <raw_path>/data_*.json (when user points directly to Output/).
%     4. Latest <raw_path>/Ranking_*/Output/data_*.json (when user points to Tasks/<id>/).
%
% Inputs:
%   raw_path  - (char) File or directory path provided by the caller.
%   task_name - (char) Sanitized task display name used in localized error messages.
%   lm        - (struct) Localized lang.multitask sub-struct.
%
% Outputs:
%   json_path - (char) Verified path to the resolved data_*.json archive.
    rp = strtrim(raw_path);
    if isempty(rp) || (~isfile(rp) && ~isfolder(rp))
        error('HERA:MultiTask:ResultPathNotFound', lm.err_result_path_not_found, task_name, rp);
    end

    if isfile(rp)
        json_path = rp;
        return;
    end

    % Priority 1: <rp>/Output/data_*.json (standard HERA Ranking_<ts> layout)
    candidates = find_json_candidates(fullfile(rp, 'Output'));
    % Priority 2: <rp>/data_*.json (user pointed directly to Output/)
    if isempty(candidates)
        candidates = find_json_candidates(rp);
    end
    % Priority 3: <rp>/Ranking_*/Output/data_*.json (user pointed to parent folder such as Tasks/<id>/)
    if isempty(candidates)
        r_dirs = dir(fullfile(rp, 'Ranking_*'));
        r_dirs = r_dirs([r_dirs.isdir]);
        if ~isempty(r_dirs)
            [~, ord] = sort(string({r_dirs.name}), 'descend');
            for k = 1:numel(ord)
                candidates = find_json_candidates(fullfile(rp, r_dirs(ord(k)).name, 'Output'));
                if ~isempty(candidates)
                    break;
                end
            end
        end
    end

    if isempty(candidates)
        error('HERA:MultiTask:DataJsonNotFound', lm.err_data_json_not_found, task_name, rp);
    end
    json_path = candidates{1};
end

function paths = find_json_candidates(folder_path)
% FIND_JSON_CANDIDATES - Returns matching data_*.json paths sorted newest-first by filename.
%
% Inputs:
%   folder_path - (char) Directory to inspect for HERA data_*.json exports.
%
% Outputs:
%   paths       - {1 x K} cell array of full file paths (excluding macOS '._*' sidecars).
    paths = {};
    if ~isfolder(folder_path)
        return;
    end
    files = dir(fullfile(folder_path, 'data_*.json'));
    files = files(~[files.isdir] & ~startsWith({files.name}, '._'));
    if isempty(files)
        return;
    end
    [~, ord] = sort(string({files.name}), 'descend');
    files = files(ord);
    paths = cell(1, numel(files));
    for k = 1:numel(files)
        paths{k} = fullfile(files(k).folder, files(k).name);
    end
end

%% Local Helper: Decode & Normalize HERA data_*.json
function tk = load_from_data_json(json_path, task_name, lm)
% LOAD_FROM_DATA_JSON - Parses HERA data_*.json and normalizes jsondecode array/cell shapes.
%
% Inputs:
%   json_path - (char) Path to the HERA Output/data_*.json archive.
%   task_name - (char) Sanitized task display label.
%   lm        - (struct) Localized lang.multitask sub-struct.
%
% Outputs:
%   tk        - (struct) Normalized task struct consumable by HERA.stats.aggregate_tasks.
    try
        decoded = jsondecode(fileread(json_path));
    catch ME
        error('HERA:MultiTask:InvalidDataJson', lm.err_invalid_data_json, task_name, json_path, ME.message);
    end

    if ~isstruct(decoded) || ~isscalar(decoded)
        error('HERA:MultiTask:InvalidDataJson', lm.err_invalid_data_json, task_name, json_path, 'Root JSON is not an object.');
    end

    % Support both HERA data_*.json schema (dataset_names + results.*) and flat custom JSON objects.
    if isfield(decoded, 'dataset_names') && ~isempty(decoded.dataset_names)
        raw_names = decoded.dataset_names;
    elseif isfield(decoded, 'method_names') && ~isempty(decoded.method_names)
        raw_names = decoded.method_names;
    else
        error('HERA:MultiTask:InvalidDataJson', lm.err_invalid_data_json, task_name, json_path, 'Missing dataset_names.');
    end
    method_names = normalize_name_cell(raw_names);
    N = numel(method_names);

    if isfield(decoded, 'results') && isstruct(decoded.results) && isscalar(decoded.results)
        res_node = decoded.results;
    else
        res_node = decoded;
    end

    tk = struct();
    tk.name = task_name;
    tk.method_names = method_names;

    tk.final_rank = extract_rank_col(res_node, 'final_rank');
    tk.final_bootstrap_ranks = extract_boot_matrix(res_node, 'final_bootstrap_ranks', N);
    tk.weak_rank = extract_rank_col(res_node, 'weak_rank');
    tk.final_bootstrap_weak_ranks = extract_boot_matrix(res_node, 'final_bootstrap_weak_ranks', N);

    % Normalize all_sig_matrices from stats_calcs.all_sig_matrices (or root) accounting for jsondecode [M x N x N].
    raw_sig = [];
    if isfield(decoded, 'stats_calcs') && isstruct(decoded.stats_calcs) && isscalar(decoded.stats_calcs) && ...
            isfield(decoded.stats_calcs, 'all_sig_matrices')
        raw_sig = decoded.stats_calcs.all_sig_matrices;
    elseif isfield(decoded, 'all_sig_matrices')
        raw_sig = decoded.all_sig_matrices;
    end
    tk.all_sig_matrices = normalize_json_sig_matrices(raw_sig, N);

    tk.ranking_mode = 'unknown';
    if isfield(decoded, 'config') && isstruct(decoded.config) && isscalar(decoded.config) && ...
            isfield(decoded.config, 'ranking_mode') && ~isempty(decoded.config.ranking_mode)
        tk.ranking_mode = char(strtrim(string(decoded.config.ranking_mode)));
    elseif isfield(decoded, 'ranking_mode') && ~isempty(decoded.ranking_mode)
        tk.ranking_mode = char(strtrim(string(decoded.ranking_mode)));
    end

    tk.n_subjects = NaN;
    if isfield(decoded, 'meta') && isstruct(decoded.meta) && isscalar(decoded.meta) && ...
            isfield(decoded.meta, 'n_subjects') && isnumeric(decoded.meta.n_subjects) && ...
            isscalar(decoded.meta.n_subjects) && isreal(decoded.meta.n_subjects) && isfinite(decoded.meta.n_subjects)
        tk.n_subjects = double(decoded.meta.n_subjects);
    elseif isfield(decoded, 'n_subjects') && isnumeric(decoded.n_subjects) && ...
            isscalar(decoded.n_subjects) && isreal(decoded.n_subjects) && isfinite(decoded.n_subjects)
        tk.n_subjects = double(decoded.n_subjects);
    end
end

%% Local Helper: Normalize In-Memory Result Struct
function tk = normalize_in_memory_task(src, task_name, task_idx, lm)
% NORMALIZE_IN_MEMORY_TASK - Standardizes an in-memory HERA.run_ranking or custom rank struct.
%
% Inputs:
%   src       - (struct) Scalar in-memory task struct supplied by caller.
%   task_name - (char) Sanitized task display label.
%   task_idx  - (double) 1-based task index for localized error diagnostics.
%   lm        - (struct) Localized lang.multitask sub-struct.
%
% Outputs:
%   tk        - (struct) Normalized task struct consumable by HERA.stats.aggregate_tasks.
    has_raw = isfield(src, 'final_rank') && isfield(src, 'final_bootstrap_ranks');
    has_weak = isfield(src, 'weak_rank') && isfield(src, 'final_bootstrap_weak_ranks');
    if ~has_raw && ~has_weak
        error('HERA:MultiTask:InvalidTaskEntry', lm.err_invalid_task_entry, task_idx);
    end

    if isfield(src, 'method_names') && ~isempty(src.method_names)
        method_names = normalize_name_cell(src.method_names);
    elseif isfield(src, 'dataset_names') && ~isempty(src.dataset_names)
        method_names = normalize_name_cell(src.dataset_names);
    else
        error('HERA:MultiTask:InvalidTaskEntry', lm.err_invalid_task_entry, task_idx);
    end
    N = numel(method_names);

    tk = struct();
    tk.name = task_name;
    tk.method_names = method_names;
    tk.final_rank = extract_rank_col(src, 'final_rank');
    tk.final_bootstrap_ranks = extract_boot_matrix(src, 'final_bootstrap_ranks', N);
    tk.weak_rank = extract_rank_col(src, 'weak_rank');
    tk.final_bootstrap_weak_ranks = extract_boot_matrix(src, 'final_bootstrap_weak_ranks', N);

    if isfield(src, 'all_sig_matrices') && ~isempty(src.all_sig_matrices)
        tk.all_sig_matrices = normalize_in_memory_sig_matrices(src.all_sig_matrices, N);
    else
        tk.all_sig_matrices = {};
    end

    tk.ranking_mode = 'unknown';
    if isfield(src, 'ranking_mode') && ~isempty(src.ranking_mode)
        tk.ranking_mode = char(strtrim(string(src.ranking_mode)));
    elseif isfield(src, 'config') && isstruct(src.config) && isscalar(src.config) && ...
            isfield(src.config, 'ranking_mode') && ~isempty(src.config.ranking_mode)
        tk.ranking_mode = char(strtrim(string(src.config.ranking_mode)));
    end

    tk.n_subjects = NaN;
    if isfield(src, 'n_subjects') && isnumeric(src.n_subjects) && isscalar(src.n_subjects) && ...
            isreal(src.n_subjects) && isfinite(src.n_subjects)
        tk.n_subjects = double(src.n_subjects);
    elseif isfield(src, 'meta') && isstruct(src.meta) && isscalar(src.meta) && ...
            isfield(src.meta, 'n_subjects') && isnumeric(src.meta.n_subjects) && ...
            isscalar(src.meta.n_subjects) && isreal(src.meta.n_subjects) && isfinite(src.meta.n_subjects)
        tk.n_subjects = double(src.meta.n_subjects);
    end
end

%% Local Normalization Helpers
function names = normalize_name_cell(raw)
% NORMALIZE_NAME_CELL - Converts cellstr/string arrays to a {1 x N} row cellstr (rejects bare char).
%
% Inputs:
%   raw   - Candidate model-name list (cellstr or string array).
%
% Outputs:
%   names - {1 x N} trimmed row cellstr, or {} if raw is invalid/non-text.
    if ischar(raw) || ~(iscell(raw) || isstring(raw))
        names = {};
        return;
    end
    if iscell(raw) && ~all(cellfun(@(c) ischar(c) || (isstring(c) && isscalar(c)), raw))
        names = {};
        return;
    end
    names = cellstr(strtrim(string(raw(:)')));
end

function col = extract_rank_col(s, field_name)
% EXTRACT_RANK_COL - Extracts an optional rank vector as a column double array (or [] if absent/empty).
%
% Inputs:
%   s          - (struct) Source decoded JSON or in-memory struct.
%   field_name - (char) Field name ('final_rank' or 'weak_rank').
%
% Outputs:
%   col        - [N x 1] double vector, [], or raw invalid value forwarded for kernel fail-fast erroring.
    col = [];
    if isfield(s, field_name) && ~isempty(s.(field_name))
        val = s.(field_name);
        if isnumeric(val) && isvector(val)
            col = reshape(double(val), [], 1);
        else
            % Preserve malformed value so downstream kernel emits HERA:MultiTask:InvalidRanks.
            col = val;
        end
    end
end

function mat = extract_boot_matrix(s, field_name, N)
% EXTRACT_BOOT_MATRIX - Extracts an optional bootstrap rank matrix, normalizing 1D B_t=1 vectors to [N x 1].
%
% Inputs:
%   s          - (struct) Source decoded JSON or in-memory struct.
%   field_name - (char) Field name ('final_bootstrap_ranks' or 'final_bootstrap_weak_ranks').
%   N          - (double) Expected model count (rows).
%
% Outputs:
%   mat        - [N x B_t] double matrix, [], or raw invalid value forwarded for kernel fail-fast erroring.
    mat = [];
    if isfield(s, field_name) && ~isempty(s.(field_name))
        val = s.(field_name);
        if isnumeric(val) && ismatrix(val)
            val = double(val);
            % jsondecode maps a [N x 1] (B_t == 1) array to a 1D vector; keep [N x 1] explicitly.
            if isvector(val) && numel(val) == N
                mat = reshape(val, N, 1);
            else
                mat = val;
            end
        else
            mat = val;
        end
    end
end

function sig_cells = normalize_json_sig_matrices(raw_sig, N)
% NORMALIZE_JSON_SIG_MATRICES - Converts jsondecode all_sig_matrices ([N x N] or [M x N x N] or cell) to {1 x M} logical cells.
%
% Inputs:
%   raw_sig   - Decoded JSON stats_calcs.all_sig_matrices payload.
%   N         - (double) Model count matching each [N x N] win matrix.
%
% Outputs:
%   sig_cells - {1 x M} cell array of [N x N] logical matrices, or {} if absent/malformed.
    sig_cells = {};
    if isempty(raw_sig)
        return;
    end
    if iscell(raw_sig)
        flat = reshape(raw_sig, 1, []);
        M = numel(flat);
        out = cell(1, M);
        for m = 1:M
            Wm = flat{m};
            if ~(islogical(Wm) || (isnumeric(Wm) && isreal(Wm))) || ~ismatrix(Wm) || ~isequal(size(Wm), [N, N])
                return;
            end
            out{m} = logical(Wm);
        end
        sig_cells = out;
    elseif islogical(raw_sig) || (isnumeric(raw_sig) && isreal(raw_sig))
        sz = size(raw_sig);
        if ismatrix(raw_sig) && isequal(sz, [N, N])
            sig_cells = {logical(raw_sig)};
        elseif ndims(raw_sig) == 3 && sz(2) == N && sz(3) == N && sz(1) >= 1
            % jsondecode always places the outer JSON metric-list dimension at dim 1 ([M x N x N]),
            % even when M == N (e.g., M = 3, N = 3 -> [3 x 3 x 3]).
            M = sz(1);
            out = cell(1, M);
            for m = 1:M
                out{m} = logical(reshape(raw_sig(m, :, :), N, N));
            end
            sig_cells = out;
        end
    end
end

function sig_cells = normalize_in_memory_sig_matrices(raw_sig, N)
% NORMALIZE_IN_MEMORY_SIG_MATRICES - Normalizes in-memory all_sig_matrices ({1 x M}, [N x N], or [N x N x M]).
%
% Inputs:
%   raw_sig   - In-memory cell array, 2D matrix, or MATLAB [N x N x M] 3D stack.
%   N         - (double) Model count matching each [N x N] win matrix.
%
% Outputs:
%   sig_cells - {1 x M} cell array of [N x N] logical matrices, or {} if malformed.
    sig_cells = {};
    if iscell(raw_sig)
        flat = reshape(raw_sig, 1, []);
        M = numel(flat);
        out = cell(1, M);
        for m = 1:M
            Wm = flat{m};
            if ~(islogical(Wm) || (isnumeric(Wm) && isreal(Wm))) || ~ismatrix(Wm) || ~isequal(size(Wm), [N, N])
                return;
            end
            out{m} = logical(Wm);
        end
        sig_cells = out;
    elseif islogical(raw_sig) || (isnumeric(raw_sig) && isreal(raw_sig))
        sz = size(raw_sig);
        if ismatrix(raw_sig) && isequal(sz, [N, N])
            sig_cells = {logical(raw_sig)};
        elseif ndims(raw_sig) == 3 && sz(1) == N && sz(2) == N && sz(3) >= 1
            M = sz(3);
            out = cell(1, M);
            for m = 1:M
                out{m} = logical(raw_sig(:, :, m));
            end
            sig_cells = out;
        end
    end
end

function name = infer_name_from_path(raw_path, t_idx)
% INFER_NAME_FROM_PATH - Derives a readable default task label from a Ranking_* or data_*.json path.
%
% Description:
%   Climbs past standard HERA Output/ and Ranking_<ts>/ directory layers so paths like
%   .../Tasks/Organ_Liver/Ranking_20261230_120000/Output/data_*.json infer 'Organ_Liver'.
%
% Inputs:
%   raw_path - (char) File or directory path passed for this task.
%   t_idx    - (double) 1-based task index used as 'Task_<t_idx>' fallback.
%
% Outputs:
%   name     - (char) Candidate task label prior to ConfigValidator.sanitize_task_names.
    rp = regexprep(strtrim(raw_path), '[/\\]+$', '');
    [parent_dir, leaf, ext] = fileparts(rp);
    if strcmpi(ext, '.json')
        [grand_dir, parent_leaf] = fileparts(parent_dir);
        if strcmpi(parent_leaf, 'Output')
            [gg_dir, run_leaf] = fileparts(grand_dir);
            if startsWith(run_leaf, 'Ranking_', 'IgnoreCase', true)
                [~, task_leaf] = fileparts(gg_dir);
                if ~isempty(task_leaf)
                    name = task_leaf;
                    return;
                end
            end
            if ~isempty(run_leaf)
                name = run_leaf;
                return;
            end
        elseif ~isempty(parent_leaf)
            name = parent_leaf;
            return;
        end
    elseif startsWith(leaf, 'Ranking_', 'IgnoreCase', true)
        [~, parent_leaf] = fileparts(parent_dir);
        if ~isempty(parent_leaf)
            name = parent_leaf;
            return;
        end
    elseif ~isempty(leaf)
        name = leaf;
        return;
    end
    name = sprintf('Task_%d', t_idx);
end
