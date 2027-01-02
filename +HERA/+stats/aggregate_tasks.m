function results = aggregate_tasks(task_inputs, options)
% AGGREGATE_TASKS - Weight-free, noise-immune multi-task ranking aggregation kernel.
%
% Syntax:
%   results = HERA.stats.aggregate_tasks(task_inputs)
%   results = HERA.stats.aggregate_tasks(task_inputs, Name=Value)
%
% Description:
%   Pure, filesystem-free statistical kernel aggregating T >= 2 independent HERA
%   benchmark tasks under the conditional 'fixed_tasks' inference scope (evaluating
%   aggregate ranking stability over the fixed set of tasks against within-task
%   subject sampling variance).
%
%   Mathematical Pipeline (strictly weight-free):
%     1. Model Alignment & Re-Ranking: Aligns candidates by trimmed method_names
%        across all T tasks ('strict' fails fast on any missing (Task, Model) pair;
%        'common_subset' intersects models, re-ranks both point and bootstrap ranks
%        onto [1, N] via tiedrank, slices HERA win matrices, and emits an IIA notice).
%     2. Rank Source Resolution: Uses symmetric weak-order mid-ranks ('weak_rank' &
%        'final_bootstrap_weak_ranks') by default for exact noise immunity (zero-win
%        tasks yield s_it = 0 and never trigger false soft-veto collapse), falling
%        back consistently to 'raw' across all tasks when legacy inputs lack weak ranks.
%     3. Dual Weight-Free Aggregation (both modes always computed in parallel):
%        - 'additive' (default): Mid-Rank Borda score
%            s_{i,t} = (N + 1 - 2*r_{i,t}) / (N - 1) in [-1, +1],  S_i^add = mean_t(s_{i,t}).
%        - 'soft_veto': Log-space geometric utility protecting against single-task collapse
%            u_{i,t} = (N + 1 - r_{i,t}) / N in [1/N, 1],  S_i^sv = exp(mean_t(log(u_{i,t}))).
%        - Collapse Flag: Collapse_Flag_i = (rank_sv(i) - rank_add(i) >= collapse_rank_drop).
%     4. Stratified Recombination Bootstrap (B_agg draws, chunked 'mlfg6331_64' RNG):
%        Independently resamples k_{t,b} ~ Uniform{1..B_t} per task in canonical task
%        order for hardware-independent, task- and column-order-invariant results.
%        Computes 95% Mid-p Bias-Corrected (BC) Score-CIs (with symmetric two-tail
%        percentile fallback and conservative floor/ceil bounds), empirical Rank-CIs,
%        pairwise dominance matrix P_agg(i > j), and Piepho (2004) CLD groups.
%     5. Deterministic Tie-Breaking (12-decimal rounding guard):
%        Point estimate: Score -> Worst-Task Rank -> Mean Dominance -> Mid-Rank.
%        Bootstrap & LOO replicates: Score -> Worst-Task Rank -> Mid-Rank.
%     6. Sensitivity & Task Resolution Diagnostics:
%        Leave-one-task-out (LOO) Jackknife with NaN-safe, tie-corrected Kendall's
%        tau_b leverage and global LOO stability (%), plus conjunctive HERA win-
%        resolution rate rho_t^win from all_sig_matrices (with transparent fallbacks).
%
% Workflow:
%   1. Resolve centralized defaults (HERA.default().multitask) and validate options.
%   2. Align models across tasks, resolve rank_source, validate ranks, and re-rank if needed.
%   3. Compute per-task HERA win-resolution rate rho_t^win and low-B / low-resolution flags.
%   4. Compute normalized scores, point estimates (additive & soft_veto), and worst-task stats.
%   5. Execute chunked recombination bootstrap for BC Score-CIs, Rank-CIs, P_agg, and CLD.
%   6. Compute deterministic point rankings (primary & shadow) and Collapse_Flag.
%   7. Run LOO-Jackknife task-leverage analysis and assemble structured outputs.
%
% Inputs:
%   task_inputs - {1 x T} cell array or [1 x T] struct array (T >= 2). Each task struct
%                 contains method_names (or dataset_names), final_rank/weak_rank,
%                 final_bootstrap_ranks/final_bootstrap_weak_ranks, and optional name,
%                 all_sig_matrices, ranking_mode, n_subjects.
%
% Name-Value Options (defaults sourced from HERA.default().multitask):
%   Mode                   - 'additive' (default) or 'soft_veto'.
%   RankSource             - 'auto' (default), 'weak', or 'raw'.
%   B_agg                  - Recombination bootstrap draws >= 100 (default: 10000).
%   CILevel                - Confidence level in (0, 1) (default: 0.95).
%   MissingModels          - 'strict' (default) or 'common_subset'.
%   CollapseRankDrop       - Min rank drop (rank_sv - rank_add) for Collapse_Flag (default: 2).
%   LowResolutionThreshold - Threshold for rho_t^win in [0, 1] (default: 0.15).
%   MinTaskBWarning        - Threshold for low B_t warning (default: 500).
%   LargeTNoticeThreshold  - Threshold for fixed_tasks large-T scope notice (default: 20).
%   Reproducible           - Logical flag for deterministic seeding (default: true).
%   Seed                   - Base RNG seed in [0, 2^32 - 1] (default: 123).
%   RngChunkSize           - Fixed logical RNG chunk size >= 1 (default: 500).
%   Quiet                  - Logical flag suppressing console warnings (default: false).
%   Lang                   - Optional pre-loaded language pack struct.
%
% Outputs:
%   results - (struct) Complete multi-task aggregation results including summary, tasks,
%             dominance_matrix, rank_distribution, boot_scores, boot_ranks, and meta.
%
% Author: Lukas von Erdmannsdorff

    arguments
        task_inputs
        options.Mode (1,1) string = ""
        options.RankSource (1,1) string = ""
        options.B_agg (1,1) double = NaN
        options.CILevel (1,1) double = NaN
        options.MissingModels (1,1) string = ""
        options.CollapseRankDrop (1,1) double = NaN
        options.LowResolutionThreshold (1,1) double = NaN
        options.MinTaskBWarning (1,1) double = NaN
        options.LargeTNoticeThreshold (1,1) double = NaN
        options.Reproducible = []
        options.Seed (1,1) double = NaN
        options.RngChunkSize (1,1) double = NaN
        options.Quiet (1,1) logical = false
        options.Lang (1,1) struct = struct()
    end

    %% 1. Resolve Centralized Defaults & Validate Options
    mt_defaults = HERA.default().multitask;
    if isfield(options.Lang, 'multitask')
        lang = options.Lang;
    else
        lang = HERA.get_language();
    end
    lm = lang.multitask;

    if options.Mode == ""
        mode_str = mt_defaults.mode;
    else
        [ok_m, err_m, mode_str] = HERA.start.ConfigValidator.validate_multitask_mode(options.Mode, mt_defaults.mode, lang);
        if ~ok_m
            error('HERA:MultiTask:InvalidMode', '%s', err_m);
        end
    end

    if options.RankSource == ""
        rank_source_req = mt_defaults.rank_source;
    else
        [ok_rs, err_rs, rank_source_req] = HERA.start.ConfigValidator.validate_rank_source(options.RankSource, mt_defaults.rank_source, lang);
        if ~ok_rs
            error('HERA:MultiTask:InvalidRankSource', '%s', err_rs);
        end
    end

    if options.MissingModels == ""
        missing_policy = mt_defaults.missing_models;
    else
        [ok_mm, err_mm, missing_policy] = HERA.start.ConfigValidator.validate_missing_models(options.MissingModels, mt_defaults.missing_models, lang);
        if ~ok_mm
            error('HERA:MultiTask:InvalidMissingModels', '%s', err_mm);
        end
    end

    B_agg = resolve_int_option(options.B_agg, mt_defaults.B_agg, 100, Inf, 'HERA:MultiTask:InvalidBAgg', lm.err_invalid_b_agg);
    collapse_drop = resolve_int_option(options.CollapseRankDrop, mt_defaults.collapse_rank_drop, 1, Inf, 'HERA:MultiTask:InvalidCollapseDrop', lm.err_invalid_collapse_drop);
    min_task_B_warn = resolve_int_option(options.MinTaskBWarning, mt_defaults.min_task_B_warning, 1, Inf, 'HERA:MultiTask:InvalidMinTaskB', lm.err_invalid_min_task_b);
    large_T_thr = resolve_int_option(options.LargeTNoticeThreshold, mt_defaults.large_T_notice_threshold, 2, Inf, 'HERA:MultiTask:InvalidLargeT', lm.err_invalid_large_t_thr);
    seed_val = resolve_int_option(options.Seed, mt_defaults.seed, 0, 2^32 - 1, 'HERA:MultiTask:InvalidSeed', lm.err_invalid_seed);
    rng_chunk_size = resolve_int_option(options.RngChunkSize, mt_defaults.rng_chunk_size, 1, Inf, 'HERA:MultiTask:InvalidRngChunk', lm.err_invalid_rng_chunk);

    if isnan(options.CILevel)
        ci_level = mt_defaults.ci_level;
    else
        ci_level = options.CILevel;
    end
    if ~isreal(ci_level) || ~isfinite(ci_level) || ci_level <= 0 || ci_level >= 1
        error('HERA:MultiTask:InvalidCILevel', '%s', lm.err_invalid_ci_level);
    end

    if isnan(options.LowResolutionThreshold)
        low_res_thr = mt_defaults.low_resolution_threshold;
    else
        low_res_thr = options.LowResolutionThreshold;
    end
    if ~isreal(low_res_thr) || ~isfinite(low_res_thr) || low_res_thr < 0 || low_res_thr > 1
        error('HERA:MultiTask:InvalidLowResThreshold', '%s', lm.err_invalid_low_res_thr);
    end

    if isempty(options.Reproducible)
        reproducible = mt_defaults.reproducible;
    else
        reproducible = HERA.start.Utils.parse_logical_flag(options.Reproducible, 'Reproducible', lang, 'HERA:MultiTask:InvalidConfig');
    end
    quiet = options.Quiet;

    % Normalize task_inputs into a {1 x T} cell array of scalar structs.
    if iscell(task_inputs)
        tasks_cell = reshape(task_inputs, 1, []);
    elseif isstruct(task_inputs)
        tasks_cell = arrayfun(@(x) x, reshape(task_inputs, 1, []), 'UniformOutput', false);
    else
        error('HERA:MultiTask:InvalidInput', '%s', lm.err_invalid_input);
    end

    T = numel(tasks_cell);
    if T < 2
        error('HERA:MultiTask:InsufficientTasks', lm.err_insufficient_tasks, T);
    end

    % Extract raw task names and sanitize into collision-free display labels.
    raw_task_names = cell(1, T);
    for t = 1:T
        tk = tasks_cell{t};
        if ~isstruct(tk) || ~isscalar(tk)
            error('HERA:MultiTask:InvalidTaskEntry', lm.err_invalid_task_entry, t);
        end
        if isfield(tk, 'name') && ~isempty(tk.name)
            raw_task_names{t} = tk.name;
        elseif isfield(tk, 'task_name') && ~isempty(tk.task_name)
            raw_task_names{t} = tk.task_name;
        else
            raw_task_names{t} = sprintf('Task_%d', t);
        end
    end
    [task_names, ~] = HERA.start.ConfigValidator.sanitize_task_names(raw_task_names);

    % Canonical task order sorted by unique task_names guarantees exact bit-identity
    % for both floating-point summations and chunked RNG draws under task permutations.
    [~, canon_task_order] = sort(task_names);

    warnings_buf = cell(1, 2 * T + 8);
    warn_cnt = 0;

    %% 2. Model Name Validation, Alignment & Rank Source Resolution
    per_task_names = cell(1, T);
    n_models_orig = zeros(1, T);
    n_subjects_vec = NaN(1, T);
    ranking_modes = repmat({'unknown'}, 1, T);
    has_weak_task = false(1, T);

    for t = 1:T
        tk = tasks_cell{t};
        % Accept method_names or HERA.run_ranking's dataset_names.
        if isfield(tk, 'method_names') && ~isempty(tk.method_names)
            raw_m = tk.method_names;
        elseif isfield(tk, 'dataset_names') && ~isempty(tk.dataset_names)
            raw_m = tk.dataset_names;
        else
            error('HERA:MultiTask:DuplicateMethodNames', lm.err_duplicate_method_names, task_names{t});
        end

        if ischar(raw_m) || ~(iscell(raw_m) || isstring(raw_m))
            error('HERA:MultiTask:DuplicateMethodNames', lm.err_duplicate_method_names, task_names{t});
        end
        if iscell(raw_m) && ~all(cellfun(@(c) ischar(c) || (isstring(c) && isscalar(c)), raw_m))
            error('HERA:MultiTask:DuplicateMethodNames', lm.err_duplicate_method_names, task_names{t});
        end
        m_str = strtrim(string(raw_m(:)'));
        if any(strlength(m_str) == 0) || numel(unique(m_str)) ~= numel(m_str)
            error('HERA:MultiTask:DuplicateMethodNames', lm.err_duplicate_method_names, task_names{t});
        end
        if numel(m_str) < 2
            error('HERA:MultiTask:InsufficientModels', lm.err_insufficient_models, numel(m_str));
        end
        per_task_names{t} = cellstr(m_str);
        n_models_orig(t) = numel(m_str);

        % Optional task metadata
        if isfield(tk, 'n_subjects') && isnumeric(tk.n_subjects) && isscalar(tk.n_subjects) && isreal(tk.n_subjects) && isfinite(tk.n_subjects)
            n_subjects_vec(t) = double(tk.n_subjects);
        elseif isfield(tk, 'meta') && isstruct(tk.meta) && isfield(tk.meta, 'n_subjects') && isnumeric(tk.meta.n_subjects) && isscalar(tk.meta.n_subjects)
            n_subjects_vec(t) = double(tk.meta.n_subjects);
        end
        if isfield(tk, 'ranking_mode') && (ischar(tk.ranking_mode) || (isstring(tk.ranking_mode) && isscalar(tk.ranking_mode))) && strlength(strtrim(string(tk.ranking_mode))) > 0
            ranking_modes{t} = char(strtrim(string(tk.ranking_mode)));
        elseif isfield(tk, 'config') && isstruct(tk.config) && isfield(tk.config, 'ranking_mode') && ~isempty(tk.config.ranking_mode)
            ranking_modes{t} = char(strtrim(string(tk.config.ranking_mode)));
        end

        has_weak_task(t) = isfield(tk, 'weak_rank') && ~isempty(tk.weak_rank) && ...
            isfield(tk, 'final_bootstrap_weak_ranks') && ~isempty(tk.final_bootstrap_weak_ranks);
    end

    % Compute union (sorted for deterministic strict diagnostics) and intersection (preserving Task 1 order).
    union_names = per_task_names{1};
    common_names = per_task_names{1};
    for t = 2:T
        union_names = union(union_names, per_task_names{t}, 'stable');
        common_names = intersect(common_names, per_task_names{t}, 'stable');
    end

    missing_models_info = struct( ...
        'policy', missing_policy, ...
        'n_union', numel(union_names), ...
        'n_common', numel(common_names), ...
        'dropped_models', {cell(1, 0)}, ...
        'was_subsetted', false);

    if strcmp(missing_policy, 'strict')
        if numel(common_names) ~= numel(union_names)
            sorted_union = sort(union_names);
            max_miss = T * numel(sorted_union);
            miss_pairs = cell(1, max_miss);
            mp_cnt = 0;
            for t = 1:T
                miss_t = setdiff(sorted_union, per_task_names{t}, 'stable');
                for k = 1:numel(miss_t)
                    mp_cnt = mp_cnt + 1;
                    miss_pairs{mp_cnt} = sprintf('(%s: %s)', task_names{t}, miss_t{k});
                end
            end
            error('HERA:MultiTask:MissingModels', lm.err_missing_models_strict, strjoin(miss_pairs(1:mp_cnt), ', '));
        end
        active_names = common_names;
    else
        if numel(common_names) < 2
            error('HERA:MultiTask:InsufficientModels', lm.err_insufficient_common_models, T, numel(common_names));
        end
        active_names = common_names;
        dropped = setdiff(union_names, common_names, 'stable');
        if ~isempty(dropped)
            missing_models_info.dropped_models = sort(dropped);
            missing_models_info.was_subsetted = true;
            msg_iia = sprintf(lm.warn_common_subset_iia, numel(union_names), numel(common_names), numel(dropped), numel(common_names));
            warn_cnt = warn_cnt + 1;
            warnings_buf{warn_cnt} = msg_iia;
            if ~quiet
                warning('HERA:MultiTask:CommonSubsetIIA', '%s', msg_iia);
            end
        end
    end

    N = numel(active_names);
    % Canonical model index order sorted alphabetically by method name guarantees exact
    % bit-identity for floating-point sums and exact-tie display order under column permutations.
    [~, canon_model_order] = sort(active_names);
    canon_model_rank = zeros(N, 1);
    canon_model_rank(canon_model_order) = 1:N;

    % Resolve rank_source consistently across all T tasks (never mix weak and raw across tasks).
    if strcmp(rank_source_req, 'weak')
        missing_weak_idx = find(~has_weak_task, 1, 'first');
        if ~isempty(missing_weak_idx)
            error('HERA:MultiTask:WeakRankUnavailable', lm.err_weak_rank_unavailable, task_names{missing_weak_idx});
        end
        rank_source_used = 'weak';
    elseif strcmp(rank_source_req, 'raw')
        rank_source_used = 'raw';
    else
        if all(has_weak_task)
            rank_source_used = 'weak';
        else
            rank_source_used = 'raw';
            first_legacy = find(~has_weak_task, 1, 'first');
            msg_leg = sprintf(lm.warn_legacy_raw_fallback, task_names{first_legacy});
            warn_cnt = warn_cnt + 1;
            warnings_buf{warn_cnt} = msg_leg;
            if ~quiet
                warning('HERA:MultiTask:LegacyRawFallback', '%s', msg_leg);
            end
        end
    end

    % Validate & align per-task ranks, bootstrap matrices, and HERA win matrices.
    R_point = zeros(N, T);
    B_ranks = cell(1, T);
    B_t_vec = zeros(1, T);
    rho_t = zeros(1, T);
    resolution_source = cell(1, T);
    n_pairs = N * (N - 1) / 2;
    alpha_level = 1 - ci_level;
    sig_thr = 1 - alpha_level / 2;
    eps_tol = 1e-12;

    for t = 1:T
        tk = tasks_cell{t};
        N_orig = n_models_orig(t);

        if strcmp(rank_source_used, 'weak')
            r_raw = tk.weak_rank;
            B_raw = tk.final_bootstrap_weak_ranks;
        else
            if ~isfield(tk, 'final_rank') || isempty(tk.final_rank)
                error('HERA:MultiTask:InvalidRanks', lm.err_invalid_ranks, task_names{t}, N_orig);
            end
            if ~isfield(tk, 'final_bootstrap_ranks') || isempty(tk.final_bootstrap_ranks)
                error('HERA:MultiTask:InvalidBootRanks', lm.err_invalid_boot_ranks, task_names{t}, N_orig, N_orig);
            end
            r_raw = tk.final_rank;
            B_raw = tk.final_bootstrap_ranks;
        end

        % Validate point ranks: real, finite, vector of length N_orig in [1, N_orig].
        if ~isnumeric(r_raw) || ~isreal(r_raw) || ~isvector(r_raw) || numel(r_raw) ~= N_orig || ...
                any(~isfinite(r_raw)) || any(double(r_raw) < 1 - eps_tol) || any(double(r_raw) > N_orig + eps_tol)
            error('HERA:MultiTask:InvalidRanks', lm.err_invalid_ranks, task_names{t}, N_orig);
        end
        r_orig = reshape(double(r_raw), N_orig, 1);

        % Validate bootstrap rank matrix: real, finite 2D [N_orig x B_t] with B_t >= 1 in [1, N_orig].
        if ~isnumeric(B_raw) || ~isreal(B_raw) || ~ismatrix(B_raw) || size(B_raw, 1) ~= N_orig || size(B_raw, 2) < 1 || ...
                any(~isfinite(B_raw), 'all') || any(double(B_raw) < 1 - eps_tol, 'all') || any(double(B_raw) > N_orig + eps_tol, 'all')
            error('HERA:MultiTask:InvalidBootRanks', lm.err_invalid_boot_ranks, task_names{t}, N_orig, N_orig);
        end
        B_orig = double(B_raw);
        B_t_vec(t) = size(B_orig, 2);

        % Align columns to active_names and re-rank strictly on [1, N] when subsetted.
        [~, col_idx] = ismember(active_names, per_task_names{t});
        r_sub = r_orig(col_idx);
        B_sub = B_orig(col_idx, :);
        if N < N_orig
            r_sub = tiedrank(r_sub);
            B_sub = tiedrank(B_sub); % Operates column-wise across all B_t bootstrap draws
        end
        R_point(:, t) = r_sub;
        B_ranks{t} = B_sub;

        %% 3. Per-Task HERA Win-Resolution Rate rho_t^win
        has_sig = isfield(tk, 'all_sig_matrices') && ~isempty(tk.all_sig_matrices);
        sig_list = {};
        if has_sig
            sig_list = normalize_sig_matrices_local(tk.all_sig_matrices, N_orig);
            has_sig = ~isempty(sig_list);
        end

        if has_sig
            any_win = false(N, N);
            for m = 1:numel(sig_list)
                Wm_sub = sig_list{m}(col_idx, col_idx);
                any_win = any_win | Wm_sub | Wm_sub';
            end
            any_win(1:(N + 1):end) = false;
            rho_t(t) = nnz(triu(any_win, 1)) / n_pairs;
            resolution_source{t} = 'hera_wins';
        else
            % Transparent fallback for external minimal structs lacking all_sig_matrices.
            r_rounded = round(r_sub, 12);
            if numel(unique(r_rounded)) < N
                diff_r = abs(r_rounded - r_rounded') > 0;
                rho_t(t) = nnz(triu(diff_r, 1)) / n_pairs;
                resolution_source{t} = 'weak_ranks';
            else
                % Strict 1..N ranks without win matrices: fraction of pairs resolved by
                % within-task bootstrap dominance >= 1 - alpha/2 or <= alpha/2.
                n_res_boot = 0;
                Bt_cur = B_t_vec(t);
                for ii = 1:(N - 1)
                    for jj = (ii + 1):N
                        diff_ij = B_sub(jj, :) - B_sub(ii, :); % Lower rank is better -> ii beats jj when r_jj > r_ii
                        p_ij = (sum(diff_ij > eps_tol) + 0.5 * sum(abs(diff_ij) <= eps_tol)) / Bt_cur;
                        if p_ij >= (sig_thr - eps_tol) || p_ij <= (alpha_level / 2 + eps_tol)
                            n_res_boot = n_res_boot + 1;
                        end
                    end
                end
                rho_t(t) = n_res_boot / n_pairs;
                resolution_source{t} = 'boot_dominance';
            end
            msg_ns = sprintf(lm.warn_missing_sig_matrices, task_names{t}, resolution_source{t});
            warn_cnt = warn_cnt + 1;
            warnings_buf{warn_cnt} = msg_ns;
        end
    end

    low_res_flag = (rho_t < low_res_thr);
    low_b_flag = (B_t_vec < min_task_B_warn);

    % Emit methodological advisories (large T, low resolution, low B_t).
    if T >= large_T_thr
        msg_lt = sprintf(lm.warn_large_t_scope, T, large_T_thr);
        warn_cnt = warn_cnt + 1;
        warnings_buf{warn_cnt} = msg_lt;
        if ~quiet
            warning('HERA:MultiTask:LargeTScope', '%s', msg_lt);
        end
    end
    if any(low_res_flag)
        msg_lr = sprintf(lm.warn_low_resolution, low_res_thr, strjoin(task_names(low_res_flag), ', '));
        warn_cnt = warn_cnt + 1;
        warnings_buf{warn_cnt} = msg_lr;
        if ~quiet
            warning('HERA:MultiTask:LowResolutionTask', '%s', msg_lr);
        end
    end
    if any(low_b_flag)
        msg_lb = sprintf(lm.warn_low_task_b, min_task_B_warn, min_task_B_warn, strjoin(task_names(low_b_flag), ', '));
        warn_cnt = warn_cnt + 1;
        warnings_buf{warn_cnt} = msg_lb;
        if ~quiet
            warning('HERA:MultiTask:LowBootstrapCount', '%s', msg_lb);
        end
    end

    %% 4. Task Normalization & Dual Point Estimates (Additive & Soft-Veto)
    S_task = (N + 1 - 2 * R_point) / (N - 1);
    S_task = max(-1.0, min(1.0, S_task));

    U_task = (N + 1 - R_point) / N;
    U_task = max(1 / N, min(1.0, U_task));
    log_U_task = log(U_task);

    % Accumulate in canonical sorted task order for exact task-permutation bit-identity.
    score_add = max(-1.0, min(1.0, mean(S_task(:, canon_task_order), 2)));
    score_sv  = max(1 / N, min(1.0, exp(mean(log_U_task(:, canon_task_order), 2))));

    worst_task_rank = max(R_point, [], 2);
    worst_task_mask = abs(R_point - worst_task_rank) <= eps_tol;
    worst_task_name = cell(N, 1);
    for i = 1:N
        % List worst-task name(s) in canonical sorted task order for permutation invariance.
        w_flags = worst_task_mask(i, canon_task_order);
        worst_task_name{i} = strjoin(task_names(canon_task_order(w_flags)), ', ');
    end

    %% 5. Stratified Recombination Bootstrap (Chunked mlfg6331_64 RNG)
    s_boot = cell(1, T);
    log_u_boot = cell(1, T);
    for t = 1:T
        sb = (N + 1 - 2 * B_ranks{t}) / (N - 1);
        s_boot{t} = max(-1.0, min(1.0, sb));
        ub = max(1 / N, min(1.0, (N + 1 - B_ranks{t}) / N));
        log_u_boot{t} = log(ub);
    end

    if reproducible
        s_rng = RandStream('mlfg6331_64', 'Seed', seed_val);
    else
        s_rng = RandStream('mlfg6331_64', 'Seed', 'shuffle');
    end

    is_additive = strcmp(mode_str, 'additive');
    if is_additive
        shadow_mode = 'soft_veto';
        primary_scores = score_add;
        shadow_scores = score_sv;
        lo_bound = -1.0;
        hi_bound = 1.0;
    else
        shadow_mode = 'additive';
        primary_scores = score_sv;
        shadow_scores = score_add;
        lo_bound = 1 / N;
        hi_bound = 1.0;
    end

    boot_scores_add = zeros(N, B_agg);
    boot_scores_sv = zeros(N, B_agg);
    boot_ranks_primary = zeros(N, B_agg);
    dom_wins_sum = zeros(N, N);
    num_chunks = ceil(B_agg / rng_chunk_size);

    for c = 1:num_chunks
        c_start = (c - 1) * rng_chunk_size + 1;
        c_end = min(c * rng_chunk_size, B_agg);
        C = c_end - c_start + 1;

        s_rng.Substream = c;
        sum_s = zeros(N, C);
        sum_log_u = zeros(N, C);
        worst_r = zeros(N, C);

        % Draw task bootstrap indices in canonical sorted task order so task permutations
        % reproduce the exact same chunked draws bit-for-bit.
        for u = 1:T
            t = canon_task_order(u);
            idx_t = randi(s_rng, B_t_vec(t), [1, C], 'int32');
            sum_s = sum_s + s_boot{t}(:, idx_t);
            sum_log_u = sum_log_u + log_u_boot{t}(:, idx_t);
            worst_r = max(worst_r, B_ranks{t}(:, idx_t));
        end

        chunk_add = max(-1.0, min(1.0, sum_s / T));
        chunk_sv  = max(1 / N, min(1.0, exp(sum_log_u / T)));
        boot_scores_add(:, c_start:c_end) = chunk_add;
        boot_scores_sv(:, c_start:c_end) = chunk_sv;

        if is_additive
            chunk_primary = chunk_add;
        else
            chunk_primary = chunk_sv;
        end

        % Bootstrap replicate ranking: Score -> Worst-Task Rank -> Mid-Rank.
        boot_ranks_primary(:, c_start:c_end) = rank_matrix_with_tiebreak(chunk_primary, worst_r);

        % Pairwise dominance matrix accumulation (3D broadcast for small/medium N, O(N) loop for large N).
        if N * N * C <= 5e7
            diff_3d = reshape(chunk_primary, N, 1, C) - reshape(chunk_primary, 1, N, C);
            dom_wins_sum = dom_wins_sum + sum(diff_3d > eps_tol, 3) + 0.5 * sum(abs(diff_3d) <= eps_tol, 3);
        else
            for i = 1:N
                diff_i = chunk_primary(i, :) - chunk_primary;
                dom_wins_sum(i, :) = dom_wins_sum(i, :) + ...
                    (sum(diff_i > eps_tol, 2) + 0.5 * sum(abs(diff_i) <= eps_tol, 2))';
            end
        end
    end

    if is_additive
        boot_scores_primary = boot_scores_add;
        boot_scores_shadow = boot_scores_sv;
    else
        boot_scores_primary = boot_scores_sv;
        boot_scores_shadow = boot_scores_add;
    end

    P_agg = dom_wins_sum / B_agg;
    P_agg(1:(N + 1):end) = NaN;
    % Sum over canonical sorted model order for column-permutation bit-identity.
    mean_dominance = sum(P_agg(:, canon_model_order), 2, 'omitnan') / (N - 1);

    % Mid-p BC Score-CIs and empirical Percentile Rank-CIs.
    z_lo = norminv(alpha_level / 2);
    z_hi = norminv(1 - alpha_level / 2);
    score_ci_lower = zeros(N, 1);
    score_ci_upper = zeros(N, 1);
    score_bc_z0 = zeros(N, 1);
    for i = 1:N
        [score_ci_lower(i), score_ci_upper(i), score_bc_z0(i)] = compute_bc_ci( ...
            boot_scores_primary(i, :), primary_scores(i), alpha_level, z_lo, z_hi, lo_bound, hi_bound);
    end

    rank_ci = quantile(boot_ranks_primary, [alpha_level / 2, 1 - alpha_level / 2], 2);
    rank_ci_lower = rank_ci(:, 1);
    rank_ci_upper = rank_ci(:, 2);

    % Compact [N x N] rank frequency distribution (distributes fractional mid-ranks cleanly).
    rank_distribution = compute_rank_distribution(boot_ranks_primary, N);

    %% 6. Deterministic Point Rankings (Primary & Shadow), CLD & Collapse Flag
    final_rank = rank_with_tiebreak(primary_scores, worst_task_rank, mean_dominance);

    % Compute shadow-mode mean dominance on demand only if a tie remains after (Score, Worst-Task Rank),
    % guaranteeing 100% symmetry between primary and shadow mode rankings.
    shadow_mean_dom = compute_mean_dominance_if_tied(shadow_scores, worst_task_rank, boot_scores_shadow, canon_model_order, eps_tol);
    shadow_rank = rank_with_tiebreak(shadow_scores, worst_task_rank, shadow_mean_dom);

    if is_additive
        rank_add = final_rank;
        rank_sv = shadow_rank;
    else
        rank_sv = final_rank;
        rank_add = shadow_rank;
    end
    rank_shift_shadow = rank_sv - rank_add;
    collapse_flag = (rank_shift_shadow >= collapse_drop - eps_tol);

    if any(collapse_flag)
        msg_col = sprintf(lm.warn_collapse_detected, sum(collapse_flag), collapse_drop, strjoin(active_names(collapse_flag), ', '));
        warn_cnt = warn_cnt + 1;
        warnings_buf{warn_cnt} = msg_col;
        if ~quiet
            warning('HERA:MultiTask:CollapseDetected', '%s', msg_col);
        end
    end

    % Display order Rank 1 .. Rank N (exact rank ties ordered by canonical model name for invariance).
    [~, final_order] = sortrows([round(final_rank, 12), canon_model_rank], [1, 2]);
    final_order = reshape(final_order, 1, N);

    % Piepho (2004) Insert-and-Absorb Compact Letter Display on full N x N dominance matrix.
    cld_groups = compute_cld_groups(final_order, P_agg, sig_thr, eps_tol);

    %% 7. Leave-One-Task-Out (LOO) Jackknife & Output Assembly
    loo_ranks = zeros(N, T);
    loo_tau_b = zeros(1, T);
    loo_leverage = zeros(1, T);
    for t = 1:T
        rem_order = canon_task_order(canon_task_order ~= t);
        if is_additive
            s_loo = max(-1.0, min(1.0, mean(S_task(:, rem_order), 2)));
        else
            s_loo = max(1 / N, min(1.0, exp(mean(log_U_task(:, rem_order), 2))));
        end
        w_loo = max(R_point(:, rem_order), [], 2);
        r_loo = rank_with_tiebreak(s_loo, w_loo);
        loo_ranks(:, t) = r_loo;
        tau_t = kendall_tau_b(final_rank, r_loo);
        loo_tau_b(t) = tau_t;
        loo_leverage(t) = max(0.0, min(1.0, (1.0 - tau_t) / 2.0));
    end

    loo_rank_min = min(loo_ranks, [], 2);
    loo_rank_max = max(loo_ranks, [], 2);
    loo_stability_pct = mean((loo_tau_b(canon_task_order) + 1.0) / 2.0) * 100.0;

    % Build rank-sorted summary struct array (18 canonical CSV/JSON fields).
    summary_rows = repmat(struct( ...
        'Rank', 0, 'CLD_Group', '', 'Model', '', ...
        'Score', 0, 'Score_CI_Lower', 0, 'Score_CI_Upper', 0, 'Score_BC_z0', 0, ...
        'Rank_CI_Lower', 0, 'Rank_CI_Upper', 0, ...
        'Worst_Task_Rank', 0, 'Worst_Task_Name', '', ...
        'LOO_Rank_Min', 0, 'LOO_Rank_Max', 0, ...
        'Mean_Dominance', 0, ...
        'Shadow_Mode_Score', 0, 'Shadow_Mode_Rank', 0, ...
        'Rank_Shift_Shadow', 0, 'Collapse_Flag', false), N, 1);

    for pos = 1:N
        idx = final_order(pos);
        summary_rows(pos).Rank = final_rank(idx);
        summary_rows(pos).CLD_Group = cld_groups{idx};
        summary_rows(pos).Model = active_names{idx};
        summary_rows(pos).Score = primary_scores(idx);
        summary_rows(pos).Score_CI_Lower = score_ci_lower(idx);
        summary_rows(pos).Score_CI_Upper = score_ci_upper(idx);
        summary_rows(pos).Score_BC_z0 = score_bc_z0(idx);
        summary_rows(pos).Rank_CI_Lower = rank_ci_lower(idx);
        summary_rows(pos).Rank_CI_Upper = rank_ci_upper(idx);
        summary_rows(pos).Worst_Task_Rank = worst_task_rank(idx);
        summary_rows(pos).Worst_Task_Name = worst_task_name{idx};
        summary_rows(pos).LOO_Rank_Min = loo_rank_min(idx);
        summary_rows(pos).LOO_Rank_Max = loo_rank_max(idx);
        summary_rows(pos).Mean_Dominance = mean_dominance(idx);
        summary_rows(pos).Shadow_Mode_Score = shadow_scores(idx);
        summary_rows(pos).Shadow_Mode_Rank = shadow_rank(idx);
        summary_rows(pos).Rank_Shift_Shadow = rank_shift_shadow(idx);
        summary_rows(pos).Collapse_Flag = collapse_flag(idx);
    end

    % Build per-task diagnostics struct array (13 canonical CSV/JSON fields).
    task_rows = repmat(struct( ...
        'Task_Index', 0, 'Task_Name', '', 'N_Subjects', NaN, ...
        'N_Models_Original', 0, 'Ranking_Mode', '', 'Rank_Source_Used', '', ...
        'B_Rank', 0, 'Resolution_Rate', 0, 'Resolution_Source', '', ...
        'Low_Resolution_Flag', false, 'LOO_Kendall_Tau_b', 0, ...
        'LOO_Leverage', 0, 'Low_B_Warning_Flag', false), T, 1);

    for t = 1:T
        task_rows(t).Task_Index = t;
        task_rows(t).Task_Name = task_names{t};
        task_rows(t).N_Subjects = n_subjects_vec(t);
        task_rows(t).N_Models_Original = n_models_orig(t);
        task_rows(t).Ranking_Mode = ranking_modes{t};
        task_rows(t).Rank_Source_Used = rank_source_used;
        task_rows(t).B_Rank = B_t_vec(t);
        task_rows(t).Resolution_Rate = rho_t(t);
        task_rows(t).Resolution_Source = resolution_source{t};
        task_rows(t).Low_Resolution_Flag = low_res_flag(t);
        task_rows(t).LOO_Kendall_Tau_b = loo_tau_b(t);
        task_rows(t).LOO_Leverage = loo_leverage(t);
        task_rows(t).Low_B_Warning_Flag = low_b_flag(t);
    end

    % Pack full return struct.
    results = struct();
    results.method_names = active_names;
    results.task_names = task_names;
    results.final_rank = final_rank;
    results.final_order = final_order;
    results.scores = primary_scores;
    results.score_ci_lower = score_ci_lower;
    results.score_ci_upper = score_ci_upper;
    results.score_bc_z0 = score_bc_z0;
    results.rank_ci_lower = rank_ci_lower;
    results.rank_ci_upper = rank_ci_upper;
    results.cld_groups = cld_groups;
    results.worst_task_rank = worst_task_rank;
    results.worst_task_name = worst_task_name;
    results.worst_task_mask = worst_task_mask;
    results.loo_rank_min = loo_rank_min;
    results.loo_rank_max = loo_rank_max;
    results.loo_ranks = loo_ranks;
    results.mean_dominance = mean_dominance;
    results.shadow_mode = shadow_mode;
    results.shadow_scores = shadow_scores;
    results.shadow_rank = shadow_rank;
    results.score_add = score_add;
    results.score_sv = score_sv;
    results.rank_add = rank_add;
    results.rank_sv = rank_sv;
    results.rank_shift_shadow = rank_shift_shadow;
    results.collapse_flag = collapse_flag;
    results.dominance_matrix = P_agg;
    results.rank_distribution = rank_distribution;
    results.task_ranks = R_point;
    results.task_scores = S_task;
    results.boot_scores = boot_scores_primary;
    results.boot_ranks = boot_ranks_primary;
    results.summary = summary_rows;
    results.tasks = task_rows;

    results.meta = struct( ...
        'n_models', N, ...
        'n_tasks', T, ...
        'scope', 'fixed_tasks', ...
        'mode', mode_str, ...
        'shadow_mode', shadow_mode, ...
        'rank_source_requested', rank_source_req, ...
        'rank_source_used', rank_source_used, ...
        'B_agg', B_agg, ...
        'ci_level', ci_level, ...
        'cld_threshold', sig_thr, ...
        'collapse_rank_drop', collapse_drop, ...
        'low_resolution_threshold', low_res_thr, ...
        'min_task_B_warning', min_task_B_warn, ...
        'large_T_notice_threshold', large_T_thr, ...
        'reproducible', reproducible, ...
        'seed', seed_val, ...
        'rng_chunk_size', rng_chunk_size, ...
        'missing_models_info', missing_models_info, ...
        'loo_stability_pct', loo_stability_pct, ...
        'warnings', {warnings_buf(1:warn_cnt)});
end

%% Local Helper: Option Validation
function val = resolve_int_option(raw_val, default_val, min_v, max_v, err_id, err_msg)
% RESOLVE_INT_OPTION - Resolves an optional integer scalar Name-Value option with domain bounds.
%
% Inputs:
%   raw_val     - (double) Caller-supplied option value (NaN indicates omitted -> use default).
%   default_val - (double) Fallback value sourced from HERA.default().multitask.
%   min_v       - (double) Inclusive lower integer bound.
%   max_v       - (double) Inclusive upper integer bound (may be Inf).
%   err_id      - (char) Error identifier thrown on domain violation.
%   err_msg     - (char) Localized error message string.
%
% Outputs:
%   val         - (double) Validated finite integer scalar within [min_v, max_v].
    if isnan(raw_val)
        val = default_val;
    else
        val = raw_val;
    end
    if ~isreal(val) || ~isfinite(val) || val ~= floor(val) || val < min_v || val > max_v
        error(err_id, '%s', err_msg);
    end
    val = double(val);
end

%% Local Helper: Normalize all_sig_matrices Shapes (M = 1, 2, 3)
function sig_list = normalize_sig_matrices_local(raw_sig, N_orig)
% NORMALIZE_SIG_MATRICES_LOCAL - Normalizes 2D, 3D, or cell all_sig_matrices to {1 x M} logical cells.
%
% Description:
%   Accepts standard {1 x M} cell arrays of [N_orig x N_orig] win matrices, single 2D
%   matrices (M = 1), MATLAB-convention [N_orig x N_orig x M] 3D stacks, and jsondecode
%   [M x N_orig x N_orig] 3D stacks. When M == N_orig (ambiguous [N x N x N] cube),
%   checks zero-diagonal win-matrix validity along dim 3 vs. dim 1 to disambiguate
%   in-memory stacks from raw jsondecode arrays.
%
% Inputs:
%   raw_sig - Cell array, 2D logical/numeric matrix, or 3D logical/numeric array.
%   N_orig  - (double) Original model count for this task before any subsetting.
%
% Outputs:
%   sig_list - {1 x M} cell array of [N_orig x N_orig] logical matrices, or {} if malformed.
    sig_list = {};
    if iscell(raw_sig)
        cand = reshape(raw_sig, 1, []);
        M = numel(cand);
        out = cell(1, M);
        for m = 1:M
            Wm = cand{m};
            if ~(islogical(Wm) || (isnumeric(Wm) && isreal(Wm))) || ~ismatrix(Wm) || ~isequal(size(Wm), [N_orig, N_orig])
                return;
            end
            out{m} = logical(Wm);
        end
        sig_list = out;
    elseif islogical(raw_sig) || (isnumeric(raw_sig) && isreal(raw_sig))
        sz = size(raw_sig);
        if ismatrix(raw_sig) && isequal(sz, [N_orig, N_orig])
            sig_list = {logical(raw_sig)};
        elseif ndims(raw_sig) == 3
            raw_log = logical(raw_sig);
            can_dim3 = (sz(1) == N_orig && sz(2) == N_orig && sz(3) >= 1);
            can_dim1 = (sz(2) == N_orig && sz(3) == N_orig && sz(1) >= 1);
            if can_dim3 && can_dim1
                % Ambiguous [N x N x N] cube (M == N): valid win matrices always have zero diagonals.
                % If dim-3 slices contain non-zero diagonals while dim-1 slices have zero diagonals,
                % the payload originated from jsondecode ([M x N x N]).
                d3_diag_zero = true;
                d1_diag_zero = true;
                for m = 1:N_orig
                    if any(diag(raw_log(:, :, m)))
                        d3_diag_zero = false;
                    end
                    if any(diag(reshape(raw_log(m, :, :), N_orig, N_orig)))
                        d1_diag_zero = false;
                    end
                end
                use_dim1 = (~d3_diag_zero && d1_diag_zero);
            else
                use_dim1 = (~can_dim3 && can_dim1);
            end

            if use_dim1
                M = sz(1);
                out = cell(1, M);
                for m = 1:M
                    out{m} = reshape(raw_log(m, :, :), N_orig, N_orig);
                end
                sig_list = out;
            elseif can_dim3
                M = sz(3);
                out = cell(1, M);
                for m = 1:M
                    out{m} = raw_log(:, :, m);
                end
                sig_list = out;
            end
        end
    end
end

%% Local Helper: Deterministic Tie-Breaking Cascade (Point / LOO)
function ranks = rank_with_tiebreak(scores, worst_rank, mean_dom)
% RANK_WITH_TIEBREAK - Computes deterministic mid-ranks with 12-decimal rounding guard.
%
% Inputs:
%   scores     - [N x 1] aggregate score vector (higher is better).
%   worst_rank - [N x 1] worst single-task rank per model (lower is better).
%   mean_dom   - [N x 1] (optional) mean pairwise bootstrap dominance (higher is better).
%
% Outputs:
%   ranks      - [N x 1] deterministic mid-ranks on [1, N] with exact sum N*(N+1)/2.
    N = numel(scores);
    s_key = -round(scores(:), 12);
    w_key = round(worst_rank(:), 12);
    if nargin >= 3 && ~isempty(mean_dom)
        p_key = -round(mean_dom(:), 12);
        K = [s_key, w_key, p_key];
        sort_cols = [1, 2, 3];
    else
        K = [s_key, w_key];
        sort_cols = [1, 2];
    end

    [K_sorted, idx] = sortrows(K, sort_cols);
    is_new = [true; any(diff(K_sorted, 1, 1) ~= 0, 2)];
    starts = find(is_new);
    ends = [starts(2:end) - 1; N];
    r_sorted = zeros(N, 1);
    for g = 1:numel(starts)
        r_sorted(starts(g):ends(g)) = 0.5 * (starts(g) + ends(g));
    end
    ranks = zeros(N, 1);
    ranks(idx) = r_sorted;
end

%% Local Helper: Vectorized Bootstrap Matrix Tie-Break Ranking
function R_mat = rank_matrix_with_tiebreak(S_mat, W_mat)
% RANK_MATRIX_WITH_TIEBREAK - Computes bootstrap replicate ranks (Score -> Worst-Task Rank -> Mid-Rank).
%
% Inputs:
%   S_mat - [N x C] bootstrap aggregate scores (higher is better).
%   W_mat - [N x C] bootstrap worst-task ranks (lower is better).
%
% Outputs:
%   R_mat - [N x C] replicate mid-ranks on [1, N].
    [N, C] = size(S_mat);
    S_neg = -round(S_mat, 12);
    W_rnd = round(W_mat, 12);

    [S_sorted, ord_mat] = sort(S_neg, 1);
    has_tie = any(diff(S_sorted, 1, 1) == 0, 1);

    R_mat = zeros(N, C);
    rank_seq = (1:N)';

    % Fast path for columns without score ties: strict ranks directly from sort indices.
    no_tie_cols = find(~has_tie);
    for idx_c = 1:numel(no_tie_cols)
        b = no_tie_cols(idx_c);
        R_mat(ord_mat(:, b), b) = rank_seq;
    end

    % Exact 2-key tie-break (Score -> Worst-Task Rank -> Mid-Rank) for columns with score ties.
    tie_cols = find(has_tie);
    for idx_c = 1:numel(tie_cols)
        b = tie_cols(idx_c);
        [K_sorted, idx] = sortrows([S_neg(:, b), W_rnd(:, b)], [1, 2]);
        is_new = [true; any(diff(K_sorted, 1, 1) ~= 0, 2)];
        starts = find(is_new);
        ends = [starts(2:end) - 1; N];
        r_sorted = zeros(N, 1);
        for g = 1:numel(starts)
            r_sorted(starts(g):ends(g)) = 0.5 * (starts(g) + ends(g));
        end
        R_mat(idx, b) = r_sorted;
    end
end

%% Local Helper: On-Demand Shadow Mean Dominance for Tied Candidates
function mean_dom = compute_mean_dominance_if_tied(scores, worst_rank, boot_scores, canon_model_order, eps_tol)
% COMPUTE_MEAN_DOMINANCE_IF_TIED - Computes mean pairwise dominance only when (Score, Worst-Task) ties remain.
%
% Description:
%   Avoids building a full O(N^2 * B_agg) shadow dominance matrix when Stage 1 (Score + Worst-Task)
%   already produces unique ranks, while ensuring 100% tie-break symmetry between primary and shadow
%   modes whenever a genuine point tie exists.
%
% Inputs:
%   scores            - [N x 1] shadow-mode aggregate scores (higher is better).
%   worst_rank        - [N x 1] worst single-task rank per model (lower is better).
%   boot_scores       - [N x B_agg] shadow-mode bootstrap score replicates.
%   canon_model_order - [1 x N] alphabetical model index order for bit-identical row sums.
%   eps_tol           - (double) Floating-point equality tolerance (1e-12).
%
% Outputs:
%   mean_dom          - [N x 1] mean pairwise dominance vector, or [] if no ties exist.
    N = numel(scores);
    K = [-round(scores(:), 12), round(worst_rank(:), 12)];
    [~, ~, gid] = unique(K, 'rows');
    if numel(unique(gid)) == N
        mean_dom = [];
        return;
    end
    B = size(boot_scores, 2);
    mean_dom = zeros(N, 1);
    for i = 1:N
        diff_i = boot_scores(i, :) - boot_scores;
        p_row = (sum(diff_i > eps_tol, 2) + 0.5 * sum(abs(diff_i) <= eps_tol, 2)) / B;
        p_row(i) = NaN;
        mean_dom(i) = sum(p_row(canon_model_order), 'omitnan') / (N - 1);
    end
end

%% Local Helper: Mid-p Bias-Corrected (BC) Confidence Interval
function [ci_lo, ci_hi, z0] = compute_bc_ci(boot_vals, theta_hat, alpha_level, z_lo, z_hi, lo_bound, hi_bound)
% COMPUTE_BC_CI - Computes Mid-p BC CI with symmetric percentile fallback and domain clamping.
%
% Inputs:
%   boot_vals          - [1 x B] bootstrap score replicates.
%   theta_hat          - (double) Observed aggregate point score.
%   alpha_level        - (double) Two-sided tail probability (1 - ci_level).
%   z_lo, z_hi         - (double) Standard normal lower/upper quantiles.
%   lo_bound, hi_bound - (double) Valid score domain bounds ([-1, 1] or [1/N, 1]).
%
% Outputs:
%   ci_lo, ci_hi - (double) Lower and upper BC confidence bounds clamped to [lo_bound, hi_bound].
%   z0           - (double) Mid-p bias-correction factor (0 on degenerate/fallback cases).
    B = numel(boot_vals);
    eps_tol = 1e-12;
    spread_tol = 1e-12 * max(1.0, abs(theta_hat));

    if (max(boot_vals) - min(boot_vals)) <= spread_tol
        z0 = 0.0;
        med_val = min(hi_bound, max(lo_bound, median(boot_vals)));
        ci_lo = med_val;
        ci_hi = med_val;
        return;
    end

    % Mid-p proportion ensures symmetric discrete bootstrap distributions yield exact z0 = 0.
    p0 = (sum(boot_vals < (theta_hat - eps_tol)) + 0.5 * sum(abs(boot_vals - theta_hat) <= eps_tol)) / B;
    if p0 <= 0 || p0 >= 1
        z0 = 0.0;
        a1 = alpha_level / 2;
        a2 = 1 - alpha_level / 2;
    else
        z0 = norminv(p0);
        if ~isfinite(z0)
            z0 = 0.0;
            a1 = alpha_level / 2;
            a2 = 1 - alpha_level / 2;
        else
            a1 = normcdf(2 * z0 + z_lo);
            a2 = normcdf(2 * z0 + z_hi);
            if ~isfinite(a1) || ~isfinite(a2) || a1 > a2
                a1 = alpha_level / 2;
                a2 = 1 - alpha_level / 2;
            end
        end
    end

    sorted_boots = sort(boot_vals);
    % Conservative floor/ceil indexing mirrors HERA.calculate_bca_ci.
    idx_lo = min(B, max(1, floor(B * a1)));
    idx_hi = min(B, max(1, ceil(B * a2)));
    ci_lo = min(hi_bound, max(lo_bound, sorted_boots(idx_lo)));
    ci_hi = min(hi_bound, max(lo_bound, sorted_boots(idx_hi)));
end

%% Local Helper: Compact [N x N] Rank Distribution Matrix
function dist_mat = compute_rank_distribution(boot_ranks, N)
% COMPUTE_RANK_DISTRIBUTION - Converts [N x B] (possibly fractional mid-rank) draws to [N x N] relative frequencies.
%
% Description:
%   Linearly splits fractional mid-ranks (e.g., 2.5 -> 0.5 at rank 2 and 0.5 at rank 3)
%   across adjacent integer rank columns so every row preserves exact unit probability mass
%   (sum == 1.0) while keeping exported JSON archives compact ([N x N] instead of [N x B_agg]).
%
% Inputs:
%   boot_ranks - [N x B] matrix of bootstrap aggregate ranks in [1, N].
%   N          - (double) Number of models.
%
% Outputs:
%   dist_mat   - [N x N] matrix where dist_mat(i, r) is model i's relative frequency at rank r.
    B = size(boot_ranks, 2);
    dist_mat = zeros(N, N);
    for i = 1:N
        r_vec = min(N, max(1, boot_ranks(i, :)));
        lo = floor(r_vec);
        hi = ceil(r_vec);
        frac = r_vec - lo;
        counts_lo = accumarray(lo(:), 1 - frac(:), [N, 1]);
        counts_hi = accumarray(hi(:), frac(:), [N, 1]);
        dist_mat(i, :) = (counts_lo + counts_hi)' / B;
    end
end

%% Local Helper: Piepho (2004) Insert-and-Absorb Compact Letter Display
function cld_groups = compute_cld_groups(rank_order, P_agg, sig_thr, eps_tol)
% COMPUTE_CLD_GROUPS - Generates exact Piepho (2004) CLD letter groups from full N x N P_agg.
%
% Inputs:
%   rank_order - [1 x N] model indices ordered from Rank 1 to Rank N.
%   P_agg      - [N x N] pairwise bootstrap dominance matrix.
%   sig_thr    - (double) Two-sided dominance significance threshold (1 - alpha/2).
%   eps_tol    - (double) Floating-point tolerance (1e-12).
%
% Outputs:
%   cld_groups - {N x 1} cellstr of CLD letter labels in original model index order.
    N = numel(rank_order);
    P_ord = P_agg(rank_order, rank_order);
    D = (P_ord >= (sig_thr - eps_tol)) | (P_ord <= (1 - sig_thr + eps_tol));
    D(1:(N + 1):end) = false;
    D = D | D';

    % Initialize single group containing all N ranked models.
    groups = true(N, 1);

    for i = 1:(N - 1)
        for j = (i + 1):N
            if ~D(i, j)
                continue;
            end
            conflict = groups(i, :) & groups(j, :);
            if ~any(conflict)
                continue;
            end
            keep_cols = groups(:, ~conflict);
            split_src = groups(:, conflict);
            c_no_j = split_src;
            c_no_j(j, :) = false;
            c_no_i = split_src;
            c_no_i(i, :) = false;
            groups = absorb_redundant_groups([keep_cols, c_no_j, c_no_i]);
        end
    end

    % Order surviving cliques monotonically by [first_member, last_member] so letters read 'a', 'ab', 'b', ...
    num_g = size(groups, 2);
    sort_keys = zeros(num_g, 2);
    for g = 1:num_g
        members = find(groups(:, g));
        sort_keys(g, :) = [members(1), members(end)];
    end
    [~, g_order] = sortrows(sort_keys, [1, 2]);
    groups = groups(:, g_order);

    % Convert group columns to bijective base-26 letter labels ('a'..'z', 'aa'..'az', ...).
    letters = cell(1, num_g);
    for g = 1:num_g
        letters{g} = index_to_cld_letter(g);
    end

    cld_groups = cell(N, 1);
    for pos = 1:N
        cld_groups{rank_order(pos)} = strjoin(letters(groups(pos, :)), '');
    end
end

function G_clean = absorb_redundant_groups(G)
% ABSORB_REDUNDANT_GROUPS - Removes duplicate and strict-subset columns from a logical clique matrix.
%
% Description:
%   Implements the Absorb phase of Piepho (2004): a candidate clique column a is removed
%   whenever another surviving clique b contains every member of a (strict superset, or
%   identical column with smaller index to break exact duplicates deterministically).
%
% Inputs:
%   G       - [N x K] logical clique membership matrix.
%
% Outputs:
%   G_clean - [N x K_clean] maximal non-redundant clique membership matrix.
    num_g = size(G, 2);
    if num_g <= 1
        G_clean = G;
        return;
    end
    G_num = double(G);
    overlap = G_num' * G_num;
    col_sizes = sum(G_num, 1);
    keep = true(1, num_g);
    for a = 1:num_g
        if ~keep(a), continue; end
        % Column a is absorbed if some surviving column b contains all members of a.
        for b = 1:num_g
            if a == b || ~keep(b), continue; end
            if overlap(a, b) == col_sizes(a)
                if col_sizes(b) > col_sizes(a) || b < a
                    keep(a) = false;
                    break;
                end
            end
        end
    end
    G_clean = G(:, keep);
end

function lbl = index_to_cld_letter(idx)
% INDEX_TO_CLD_LETTER - Maps positive integer index to bijective base-26 CLD letter label.
%
% Inputs:
%   idx - (double) Positive integer group index (1 -> 'a', 26 -> 'z', 27 -> 'aa', ...).
%
% Outputs:
%   lbl - (char) Lowercase alphabetic CLD group label.
    chars = zeros(1, 8);
    k = 0;
    n = idx;
    while n > 0
        rem_val = mod(n - 1, 26);
        k = k + 1;
        chars(k) = double('a') + rem_val;
        n = floor((n - 1) / 26);
    end
    lbl = char(chars(k:-1:1));
end

%% Local Helper: NaN-Safe, Tie-Corrected Kendall's tau_b
function tau = kendall_tau_b(x, y)
% KENDALL_TAU_B - Tie-corrected Kendall's tau_b with constant-vector guards (never returns NaN).
%
% Inputs:
%   x, y - [N x 1] rank vectors (N >= 2).
%
% Outputs:
%   tau  - (double) Kendall's tau_b in [-1, 1]; 1 for identical/both-constant vectors,
%          0 when exactly one vector is constant.
    x = round(x(:), 12);
    y = round(y(:), 12);
    n = numel(x);

    if isequal(x, y)
        tau = 1.0;
        return;
    end

    mask = triu(true(n), 1);
    dx = x - x';
    dy = y - y';
    dx_p = dx(mask);
    dy_p = dy(mask);

    n0 = numel(dx_p);
    n1 = sum(dx_p == 0);
    n2 = sum(dy_p == 0);

    if n1 == n0 && n2 == n0
        tau = 1.0;
        return;
    end
    denom = sqrt((n0 - n1) * (n0 - n2));
    if denom == 0
        tau = 0.0;
        return;
    end

    prod_sgn = sign(dx_p) .* sign(dy_p);
    c_cnt = sum(prod_sgn > 0);
    d_cnt = sum(prod_sgn < 0);
    tau = max(-1.0, min(1.0, (c_cnt - d_cnt) / denom));
end
