function weak_rank = compute_weak_rank(final_order, all_sig_matrices, ranking_mode, lang)
% COMPUTE_WEAK_RANK - Computes symmetric weak-order mid-ranks from HERA win matrices.
%
% Syntax:
%   weak_rank = HERA.stats.compute_weak_rank(final_order, all_sig_matrices, ranking_mode)
%   weak_rank = HERA.stats.compute_weak_rank(final_order, all_sig_matrices, ranking_mode, lang)
%
% Description:
%   Converts a HERA ranking outcome (final_order + conjunctive HERA win matrices
%   all_sig_matrices + ranking_mode) into symmetric weak-order mid-ranks on [1, N]
%   without altering HERA.calculate_ranking. Models that have zero statistically
%   separated HERA wins receive exact tied mid-ranks, ensuring noise immunity
%   (all-neutral tasks map to (N + 1) / 2 and never trigger false-positive
%   soft-veto penalties during multi-task aggregation).
%
%   Mode-specific separation rules (evaluated strictly along final_order, which
%   already reflects all Stage 1 -> Stage 2 -> Stage 3 overrides and swaps):
%     - 'M1':        tiedrank(-metric1_wins) directly on Stage-1 win counts
%                    (exact symmetry under Condorcet cycles).
%     - 'M1_POOLED': tiedrank(-pooled_net_scores) where pooled_net_scores =
%                    sum_m (wins_m - losses_m) across all active metrics.
%     - Multi-stage ('M1_M2', 'M1_M3A', 'M1_M3B', 'M1_M2_M3', 'M1_M3B_M3B'):
%                    For ordered pairs (u, v) with u ranked ahead of v in final_order
%                    (p < q), u is separated above v iff at least one active stage
%                    provides directional HERA-win evidence supporting u > v under
%                    that mode's exact neutrality, Stage-2 cycle-rollback, and
%                    Stage-3 Condorcet-cycle suppression rules:
%                      * M1_M2:      (wins1(u) > wins1(v)) | (~m2_rollback & W2(u,v))
%                      * M1_M3A/3B:  (wins1(u) > wins1(v)) | acyclic(neutral_m1 & W2)(u,v)
%                      * M1_M2_M3:   (wins1(u) > wins1(v)) | (~m2_rollback & W2(u,v))
%                                    | acyclic(neutral_m2 & W3)(u,v)
%                      * M1_M3B_M3B: (wins1(u) > wins1(v)) | acyclic(neutral_m1 & W2)(u,v)
%                                    | acyclic(neutral_m1 & neutral_m2 & W3)(u,v)
%                    Stage 3B adjacent swaps strictly decrease inversions and therefore
%                    never enter an infinite loop, yet an active neutrality subgraph may
%                    still contain a Condorcet cycle; acyclic(...) strips only edges lying
%                    inside directed cycles (R & R') while preserving all acyclic wins.
%                    Along final_order, computes the exact average of top-down and
%                    bottom-up greedy neutral-block mid-ranks, guaranteeing exact
%                    mirror invariance, column-order invariance, rank sum N*(N+1)/2,
%                    and monotonicity along final_order.
%
% Workflow:
%   1. Validate inputs (permutation final_order, square win matrices, ranking_mode).
%   2. Compute weak-order mid-ranks using the exact rule for ranking_mode.
%
% Inputs:
%   final_order      - [1 x N] or [N x 1] permutation of 1..N (Rank 1 to Rank N).
%   all_sig_matrices - {1 x M} cell array of [N x N] logical (or 0/1) HERA win matrices.
%   ranking_mode     - (char/string) One of 'M1', 'M1_M2', 'M1_M3A', 'M1_M3B',
%                      'M1_M2_M3', 'M1_M3B_M3B', or 'M1_POOLED'.
%   lang             - (struct, optional) Localized language pack (defaults to HERA.get_language()).
%
% Outputs:
%   weak_rank        - [N x 1] double vector of weak-order mid-ranks in [1, N]
%                      with exact sum N * (N + 1) / 2.
%
% Author: Lukas von Erdmannsdorff

    arguments
        final_order
        all_sig_matrices (1,:) cell
        ranking_mode
        lang = []
    end

    %% 1. Input Validation
    if isempty(lang) || ~isstruct(lang)
        lang = HERA.get_language();
    end

    if ~isnumeric(final_order) || ~isreal(final_order) || ~isvector(final_order) || isempty(final_order)
        error('HERA:Stats:ComputeWeakRank:InvalidOrder', '%s', lang.multitask.err_invalid_weak_rank_input);
    end
    ord = reshape(double(final_order), 1, []);
    N = numel(ord);
    if any(~isfinite(ord)) || any(ord ~= floor(ord)) || ~isequal(sort(ord), 1:N)
        error('HERA:Stats:ComputeWeakRank:InvalidOrder', '%s', lang.multitask.err_invalid_weak_rank_input);
    end

    if isempty(all_sig_matrices)
        error('HERA:Stats:ComputeWeakRank:InvalidMatrices', '%s', lang.multitask.err_invalid_weak_rank_input);
    end
    num_metrics = numel(all_sig_matrices);
    for m = 1:num_metrics
        Wm = all_sig_matrices{m};
        if ~(islogical(Wm) || (isnumeric(Wm) && isreal(Wm) && all(isfinite(Wm), 'all'))) || ...
                ~ismatrix(Wm) || ~isequal(size(Wm), [N, N])
            error('HERA:Stats:ComputeWeakRank:InvalidMatrices', '%s', lang.multitask.err_invalid_weak_rank_input);
        end
    end

    valid_modes = {'M1', 'M1_M2', 'M1_M3A', 'M1_M3B', 'M1_M2_M3', 'M1_M3B_M3B', 'M1_POOLED'};
    if ~(ischar(ranking_mode) || (isstring(ranking_mode) && isscalar(ranking_mode))) || ...
            ~any(strcmp(char(ranking_mode), valid_modes))
        error('HERA:Stats:ComputeWeakRank:InvalidMode', lang.errors.invalid_ranking_mode, strjoin(valid_modes, ', '));
    end
    mode_str = char(ranking_mode);

    % Enforce exact metric-count compatibility matching HERA.calculate_ranking
    % (M1_M2_M3 intentionally remains permissive for 1-3 metrics so shared configs work seamlessly).
    if any(strcmp(mode_str, {'M1_M2', 'M1_M3A', 'M1_M3B'})) && num_metrics ~= 2
        error('HERA:Stats:ComputeWeakRank:InvalidMatrices', lang.errors.invalid_ranking_mode_metric_count, mode_str, 2, num_metrics);
    elseif strcmp(mode_str, 'M1_M3B_M3B') && num_metrics ~= 3
        error('HERA:Stats:ComputeWeakRank:InvalidMatrices', lang.errors.invalid_ranking_mode_metric_count, mode_str, 3, num_metrics);
    elseif strcmp(mode_str, 'M1_POOLED') && num_metrics < 2
        error('HERA:Stats:ComputeWeakRank:InvalidMatrices', lang.errors.invalid_ranking_mode_min_metrics, mode_str, 2, num_metrics);
    end

    if N == 1
        weak_rank = 1;
        return;
    end

    %% 2. Mode-Specific Weak-Order Mid-Rank Computation
    % Clear diagonal defensively so self-comparisons can never inflate win/loss counts.
    if strcmp(mode_str, 'M1') || (strcmp(mode_str, 'M1_M2_M3') && num_metrics == 1)
        W1 = logical(all_sig_matrices{1});
        W1(1:(N + 1):end) = false;
        % Negate win counts so tiedrank assigns Rank 1 to the highest win count;
        % Condorcet cycles with equal win counts automatically share exact mid-ranks.
        metric1_wins = sum(W1, 2);
        weak_rank = tiedrank(-metric1_wins);
        return;
    end

    if strcmp(mode_str, 'M1_POOLED')
        % Accumulate equal-weight Copeland net-win score (wins - losses) across all metrics.
        pooled_net = zeros(N, 1);
        for m = 1:num_metrics
            Wm = logical(all_sig_matrices{m});
            Wm(1:(N + 1):end) = false;
            pooled_net = pooled_net + sum(Wm, 2) - sum(Wm, 1)';
        end
        weak_rank = tiedrank(-pooled_net);
        return;
    end

    % Multi-stage modes ('M1_M2', 'M1_M3A', 'M1_M3B', 'M1_M2_M3' with >=2 metrics, 'M1_M3B_M3B'):
    % Reorder conjunctive HERA win matrices along final_order (Rank 1 .. Rank N).
    % For p < q (u = ord(p) ranked ahead of v = ord(q)), sep_ord(p, q) is true iff at least
    % one active stage provides directional HERA-win evidence supporting u > v under that
    % mode's exact neutrality and Stage-2 cycle-rollback rules.
    W1_ord = logical(all_sig_matrices{1}(ord, ord));
    W1_ord(1:(N + 1):end) = false;
    m1_wins_ord = sum(W1_ord, 2);
    sep_ord = (m1_wins_ord > m1_wins_ord');

    W2_ord = logical(all_sig_matrices{2}(ord, ord));
    W2_ord(1:(N + 1):end) = false;
    neutral_m1_ord = ~(W1_ord | W1_ord');

    switch mode_str
        case 'M1_M2'
            % Stage 2 global M2 swaps: any backward W2 edge in tril(W2_ord, -1) is an exact
            % IFF indicator that Stage 2 rolled back to Stage 1 due to an M2 cycle.
            if ~any(tril(W2_ord, -1), 'all')
                sep_ord = sep_ord | W2_ord;
            end
        case {'M1_M3A', 'M1_M3B'}
            % Stage 3A/3B: M2 refines strictly under M1 neutrality; strip any directed
            % Condorcet cycle inside the active neutrality subgraph while preserving acyclic wins.
            sep_ord = sep_ord | strip_cycle_edges(neutral_m1_ord & W2_ord);
        case 'M1_M2_M3'
            % Stage 2 global M2 swaps (unless rolled back due to an M2 cycle; Stage 3A/3B
            % adjacent swaps occur only on M2-neutral pairs, preserving tril(W2_ord, -1)).
            if ~any(tril(W2_ord, -1), 'all')
                sep_ord = sep_ord | W2_ord;
            end
            % Stage 3A/3B (when 3 metrics are present): M3 acts under M2 neutrality
            % (3B's neutral_m1 & neutral_m2 is a strict subset of neutral_m2).
            if num_metrics >= 3
                W3_ord = logical(all_sig_matrices{3}(ord, ord));
                W3_ord(1:(N + 1):end) = false;
                neutral_m2_ord = ~(W2_ord | W2_ord');
                sep_ord = sep_ord | strip_cycle_edges(neutral_m2_ord & W3_ord);
            end
        case 'M1_M3B_M3B'
            % Strict lexicographic hierarchy: M2 acts under M1 neutrality, M3 under M1 & M2 neutrality.
            W3_ord = logical(all_sig_matrices{3}(ord, ord));
            W3_ord(1:(N + 1):end) = false;
            neutral_m2_ord = ~(W2_ord | W2_ord');
            sep_ord = sep_ord ...
                | strip_cycle_edges(neutral_m1_ord & W2_ord) ...
                | strip_cycle_edges(neutral_m1_ord & neutral_m2_ord & W3_ord);
    end
    sep_ord(1:(N + 1):end) = false;

    % Top-down greedy neutral-block partition along final_order (reads strict upper triangle p < q):
    % Extend the current block as long as the incoming candidate has zero separation
    % edges to all existing block members; close and assign exact block mid-rank on conflict.
    td_ord = zeros(1, N);
    b_start = 1;
    for pos = 2:N
        if any(sep_ord(b_start:(pos - 1), pos))
            td_ord(b_start:(pos - 1)) = 0.5 * (b_start + pos - 1);
            b_start = pos;
        end
    end
    td_ord(b_start:N) = 0.5 * (b_start + N);

    % Bottom-up greedy neutral-block partition along reverse(final_order):
    % Averaging top-down and bottom-up mid-ranks removes scan-direction bias on
    % non-transitive neutral semiorders while preserving mirror invariance, monotonicity,
    % and exact rank sum N*(N+1)/2.
    bu_ord = zeros(1, N);
    b_end = N;
    for pos = (N - 1):-1:1
        if any(sep_ord(pos, (pos + 1):b_end))
            bu_ord((pos + 1):b_end) = 0.5 * ((pos + 1) + b_end);
            b_end = pos;
        end
    end
    bu_ord(1:b_end) = 0.5 * (1 + b_end);

    % Map rank-ordered weak mid-ranks back to original dataset index positions.
    weak_ord = 0.5 * (td_ord + bu_ord);
    weak_rank = zeros(N, 1);
    weak_rank(ord) = weak_ord;
end

function G_acyc = strip_cycle_edges(G_ord)
% STRIP_CYCLE_EDGES - Removes edges belonging to directed Condorcet cycles while keeping acyclic wins.
%
% Description:
%   A directed graph ordered along final_order with no strict lower-triangle edges
%   (tril(G_ord, -1) all false) is already a DAG, enabling an O(N^2) fast path.
%   When backward edges exist (e.g., an intransitive Stage-3 Condorcet cycle or a
%   blocked non-adjacent win), Floyd-Warshall reachability R identifies strongly
%   connected pairs (R & R') and strips only cycle-internal edges, preserving exact
%   mirror invariance and all acyclic separation edges.
%
% Inputs:
%   G_ord  - [N x N] logical directed active-win matrix ordered along final_order.
%
% Outputs:
%   G_acyc - [N x N] logical directed matrix with all directed cycle edges removed.
    G_acyc = G_ord;
    if ~any(tril(G_ord, -1), 'all')
        return;
    end
    n_nodes = size(G_ord, 1);
    R = G_ord;
    for k = 1:n_nodes
        R = R | (R(:, k) & R(k, :));
    end
    G_acyc = G_ord & ~(R & R');
end
