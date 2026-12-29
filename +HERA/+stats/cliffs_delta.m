function d = cliffs_delta(x, y, mat_limit)
% CLIFFS_DELTA - Calculates Cliff's Delta effect size using hybrid efficient logic.
%
% Syntax:
%   d = HERA.stats.cliffs_delta(x, y, [mat_limit])
%
% Description:
%   Computes the non-parametric effect size Cliff's Delta.
%   It measures the degree of overlap ("stochastic dominance") between two distributions.
%
%   Features:
%   - Supports Vectorized Matrix Inputs (N x B).
%   - Assumes clean data (NaN handling via pairwise exclusion is caller's responsibility).
%
%   Note on Independence:
%   Standard Cliff's Delta assumes independent samples. In HERA, data is typically
%   paired (same subjects). We use this standard formulation intentionally as a
%   conservative estimate of dominance to assess practical relevance.
%   Statistical significance for the paired structure is separately handled
%   by the Wilcoxon signed-rank test.
%
%   Implementation Note:
%   This is a hybrid implementation that automatically selects the fastest method.
%   Empirical benchmarks (M1 MBP, Dec 2025) determined N*M ~ 30,000 as the crossover point:
%   1. For small samples (N*M < mat_limit): Uses vectorized matrix comparison (O(N^2)).
%      This is faster for small N due to BLAS optimization and lower overhead.
%   2. For large samples: Uses efficient rank-based logic (O(N log N)).
%      This avoids the quadratic complexity scaling of the matrix comparison,
%      which becomes a bottleneck at large N*M.
%
%   Both methods compute (GT - LT) / N. The rank method uses (2*U - N) / N
%   which is mathematically equivalent and numerically stable.
%
% Workflow:
%   1. Normalize 1D row inputs and detect scalar vs vectorized [n x B] matrix mode.
%   2. Select Method A (O(nx*ny) comparison matrix) vs Method B (O(N log N) mid-ranks) via mat_limit.
%   3. Compute and return scalar or [1 x B] Cliff's Delta in [-1, 1] (NaN if empty).
%
% Inputs:
%   x           - Column vector or matrix of the first sample.
%   y           - Column vector or matrix of the second sample.
%   mat_limit   - (Optional) Threshold for N*M product to switch algorithms. 
%                 Pass [] to use internal default (30000).
%
% Outputs:
%   d           - Scalar value of Cliff's Delta (-1 to +1).
%                 In vectorized [n x B] mode returns [1 x B] row vector; returns NaN / NaN(1, B) if empty.
%
% Author: Lukas von Erdmannsdorff

    % Check for Matrix (Vectorized) Mode
    
    % Force column vectors if input is a simple row vector, unless paired against a matching [n x B] batch matrix
    % (prevents a [1 x n] sample from triggering IS_VECTORIZED while preserving [1 x B] vs [n x B] batches).
    if isrow(x) && isvector(x) && ~(size(y, 1) > 1 && size(y, 2) == size(x, 2)), x = x(:); end
    if isrow(y) && isvector(y) && ~(size(x, 1) > 1 && size(x, 2) == size(y, 2)), y = y(:); end

    % If both inputs are matrices with same number of columns > 1, treat as B independent pairs
    [rx, cx] = size(x);
    [ry, cy] = size(y);
    
    IS_VECTORIZED = (cx > 1) || (cy > 1);
    
    if ~IS_VECTORIZED
        %% STANDARD MODE (Vectors)
        x = x(:);
        y = y(:);
        nx = numel(x);
        ny = numel(y);
        
        if nx == 0 || ny == 0
            d = NaN;
            return;
        end
        B = 1;
    else
        %% VECTORIZED MODE (Matrices)
        % Expecting x and y to support column-wise operations
        % Case 1: x is Nx1, y is NxB (One sample vs Many) -> Expand x
        % Case 2: x is NxB, y is NxB (Many pairwise) -> Column-by-Column
        
        if cx == 1 && cy > 1
            x = repmat(x, 1, cy);
            cx = cy;
        elseif cy == 1 && cx > 1
            y = repmat(y, 1, cx);
            cy = cx;
        end
        
        if cx ~= cy
            lang = HERA.get_language();
            error('HERA:Stats:DimensionMismatch', '%s', lang.errors.stats_dim_mismatch);
        end
        
        nx = rx; % Rows in x
        ny = ry; % Rows in y
        B = cx;  % Number of batches/bootstraps
        
        if nx == 0 || ny == 0
            d = NaN(1, B);
            return;
        end
    end
    
    % Heuristic threshold for switching algorithms.
    % Empirical testing shows crossover point around N*M = 30,000.
    % Beyond this point, rank-based logic is generally faster.
    if nargin < 3 || isempty(mat_limit)
        mat_limit = 30000;
    end
    IS_SMALL_SAMPLE = (nx * ny) < mat_limit;
    
    if IS_SMALL_SAMPLE
        %% Method A: Matrix Comparison (O(N*M))
        % efficient for small sample sizes due to low overhead.
        
        if ~IS_VECTORIZED
            % Standard Vector inputs
            % x (col) > y' (row) creates an (nx x ny) logical matrix
            gt = sum(x > y', 'all'); % Number of cases where x_i > y_j
            lt = sum(x < y', 'all'); % Number of cases where x_i < y_j
            
            d = (gt - lt) / (nx * ny);
        else
            % Vectorized Matrix inputs (Column-wise)
            % Assumes data is clean (NaN handling is caller's responsibility).
            % Use 3D expansion: 
            % X: nx x 1 x B
            % Y: 1 x ny x B
            
            X_3D = reshape(x, nx, 1, B);
            Y_3D = reshape(y, 1, ny, B);
            
            % Comparisons (nx x ny x B)
            gt_3D = X_3D > Y_3D;
            lt_3D = X_3D < Y_3D;
            
            % Sum over pages (dim 1 and 2)
            gt = reshape(sum(sum(gt_3D, 1), 2), 1, B);
            lt = reshape(sum(sum(lt_3D, 1), 2), 1, B);
            
            d = (gt - lt) / (nx * ny);
        end
        
    else
        %% Method B: Efficient Rank-Based Calculation (O(N log N))
        % efficient for large sample sizes.
        
        if IS_VECTORIZED
            % Fallback for vectorized large samples (rare in this context):
            % 'unique' and 'accumarray' are hard to vectorize across columns without a loop.
            d = zeros(1, B);
            for b = 1:B
                d(b) = cliffs_delta_rank_1d(x(:, b), y(:, b), nx, ny);
            end
            return;
        end

        d = cliffs_delta_rank_1d(x, y, nx, ny);
    end
end

function d = cliffs_delta_rank_1d(x, y, nx, ny)
% CLIFFS_DELTA_RANK_1D - Computes Cliff's Delta for a single pair using O(N log N) mid-ranks.
%
% Inputs:
%   x, y   - Column vectors of clean paired/unpaired observations.
%   nx, ny - (double) Element counts of x and y.
%
% Outputs:
%   d      - (double) Scalar Cliff's Delta in [-1, 1].
    all_data = [x; y];

    % 1. Find unique values and their indices
    % Uses unique + accumarray instead of tiedrank for lower hot-loop overhead and zero toolbox dependency.
    [~, ~, idx_map] = unique(all_data);

    % 2. Count frequency of each value
    counts = accumarray(idx_map, 1);

    % 3. Compute ranks (Mid-Ranks for ties)
    % Mean of consecutive integer ranks [c - k + 1, c] for tie group size k equals c - (k - 1)/2.
    cum_counts = cumsum(counts);
    avg_ranks_unique = cum_counts - (counts - 1) / 2;

    % 4. Map ranks back to original data
    ranks = avg_ranks_unique(idx_map);

    % 5. U-Statistic calculation: U = R_x - n_x*(n_x + 1)/2
    U = sum(ranks(1:nx)) - (nx * (nx + 1) / 2);

    % 6. (2*U - N) / N is algebraically equivalent to (GT - LT) / N
    % Proof: U = GT + 0.5*Ties and nx*ny = GT + LT + Ties, hence 2*U - nx*ny = GT - LT.
    N_prod = nx * ny;
    d = (2 * U - N_prod) / N_prod;
end