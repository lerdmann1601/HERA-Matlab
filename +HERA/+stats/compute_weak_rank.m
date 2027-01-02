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
%   Mode-specific separation rules:
%     - 'M1':        tiedrank(-metric1_wins) directly on Stage-1 win counts
%                    (exact symmetry under Condorcet cycles).
%     - 'M1_POOLED': tiedrank(-pooled_net_scores) where pooled_net_scores =
%                    sum_m (wins_m - losses_m) across all active metrics.
%     - Multi-stage ('M1_M2', 'M1_M3A', 'M1_M3B', 'M1_M2_M3', 'M1_M3B_M3B'):
%                    Pair (u, v) is separated iff metric1_wins(u) ~= metric1_wins(v)
%                    or any metric m >= 2 has a HERA win between u and v.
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
        if ~(islogical(Wm) || (isnumeric(Wm) && isreal(Wm))) || ~ismatrix(Wm) || ~isequal(size(Wm), [N, N])
            error('HERA:Stats:ComputeWeakRank:InvalidMatrices', '%s', lang.multitask.err_invalid_weak_rank_input);
        end
    end

    valid_modes = {'M1', 'M1_M2', 'M1_M3A', 'M1_M3B', 'M1_M2_M3', 'M1_M3B_M3B', 'M1_POOLED'};
    if ~(ischar(ranking_mode) || (isstring(ranking_mode) && isscalar(ranking_mode))) || ...
            ~any(strcmp(char(ranking_mode), valid_modes))
        error('HERA:Stats:ComputeWeakRank:InvalidMode', lang.errors.invalid_ranking_mode, strjoin(valid_modes, ', '));
    end
    mode_str = char(ranking_mode);

    if N == 1
        weak_rank = 1;
        return;
    end

    %% 2. Mode-Specific Weak-Order Mid-Rank Computation
    % Clear diagonal defensively so self-comparisons can never inflate win/loss counts.
    if strcmp(mode_str, 'M1')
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

    % Multi-stage modes ('M1_M2', 'M1_M3A', 'M1_M3B', 'M1_M2_M3', 'M1_M3B_M3B'):
    % Pair (u, v) is separated iff Stage-1 win counts differ or any secondary/tertiary
    % metric establishes a conjunctive HERA win between u and v in either direction.
    W1 = logical(all_sig_matrices{1});
    W1(1:(N + 1):end) = false;
    m1_wins = sum(W1, 2);
    separated = (m1_wins ~= m1_wins');
    for m = 2:num_metrics
        Wm = logical(all_sig_matrices{m});
        separated = separated | Wm | Wm';
    end
    separated(1:(N + 1):end) = false;

    % Reorder symmetric separation matrix along final_order (Rank 1 .. Rank N).
    sep_ord = separated(ord, ord);

    % Top-down greedy neutral-block partition along final_order:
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
