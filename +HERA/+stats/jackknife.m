function [vals, a] = jackknife(x, y, metric_type, vec_limit, delta_mat_limit)
% JACKKNIFE - Calculates Jackknife statistics for Cliff's Delta or Relative Difference.
%
% Syntax:
%   [vals, a] = HERA.stats.jackknife(x, y, metric_type, [vec_limit], [delta_mat_limit])
%
% Description:
%   Computes the Jackknife (leave-one-out) statistics for a given metric.
%   It iteratively removes one subject (pair) and calculates the effect size
%   on the remaining N-1 subjects.
%
%   Additionally, it calculates the acceleration factor (a) for BCa confidence
%   intervals, utilizing the 3rd moment of the jackknife distribution.
%
%   This function removes rows with missing data (NaNs) via pairwise exclusion up front
%   before generating leave-one-out subsamples. It is optimized for performance by avoiding
%   redundant memory allocations where possible.
%
%   Implementation Note:
%   This is a hybrid implementation that automatically selects the fastest method.
%   Empirical benchmarks (M1 MBP, Dec 2025) determined N ~ 150 as the crossover point:
%   1. For standard samples (2 < N <= vec_limit): Uses vectorized matrix indexing.
%      This is significantly faster for small N due to vectorized BLAS operations.
%   2. For large samples (N > vec_limit) or N == 2: Uses the loop-based approach.
%      This avoids the O(N^3) memory/compute scaling of the matrix expansion,
%      which becomes a severe bottleneck at large N.
%
%   Both methods produce bit-identical results.
%
% Workflow:
%   1. Validate input lengths, apply pairwise NaN exclusion, and resolve metric type.
%   2. Compute leave-one-out replicates via loop (N > vec_limit or N == 2) or vectorized indexing.
%   3. Optionally compute BCa acceleration factor 'a' from the 3rd central moment (with zero-variance guard).
%
% Inputs:
%   x           - Column vector of the first sample.
%   y           - Column vector of the second sample.
%   metric_type - String/Char 'delta' for Cliff's Delta, 'rel' for Rel. Diff.
%                 Or boolean true for Delta, false for Rel Diff (internal optimization).
%   vec_limit   - (Optional) Threshold for N to switch algorithms. 
%                 Pass [] to use internal default (150).
%   delta_mat_limit - (Optional) Crossover threshold forwarded to HERA.stats.cliffs_delta.
%
% Outputs:
%   vals - Column vector of Jackknife statistics (length depends on valid input pairs).
%   a    - Acceleration factor (scalar) for BCa calculation.
%
% Author: Lukas von Erdmannsdorff

    % Input validation
    x = x(:); 
    y = y(:);
    if numel(y) ~= numel(x)
        lang = HERA.get_language();
        error('HERA:Stats:LengthMismatch', '%s', lang.errors.stats_length_mismatch);
    end
    
    % Apply pairwise exclusion once up front so NaN rows never inject
    % full-sample copies into the leave-one-out replicates (biasing mean_jack and a).
    valid_mask = ~isnan(x) & ~isnan(y);
    x = x(valid_mask);
    y = y(valid_mask);
    N = numel(x);
    
    % Determine metric type safely (validate even for degenerate small N)
    if (ischar(metric_type) || (isstring(metric_type) && isscalar(metric_type)))
        if strcmpi(metric_type, 'delta')
            is_delta = true;
        elseif strcmpi(metric_type, 'rel')
            is_delta = false;
        else
            lang = HERA.get_language();
            error('HERA:Stats:UnknownMetricType', '%s', lang.errors.stats_unknown_metric_type);
        end
    elseif islogical(metric_type) && isscalar(metric_type)
        is_delta = metric_type;
    elseif isnumeric(metric_type) && isscalar(metric_type) && isreal(metric_type) && isfinite(metric_type)
        is_delta = (metric_type ~= 0);
    else
        lang = HERA.get_language();
        error('HERA:Stats:UnknownMetricType', '%s', lang.errors.stats_unknown_metric_type);
    end
    
    % Safety fallback when fewer than 2 valid pairs remain (no non-empty leave-one-out sets)
    if N < 2
        vals = 0;
        if nargout > 1
            a = 0;
        end
        return;
    end
    
    vals = zeros(N, 1);
    
    % --- Hybrid Algorithm Selection ---
    if nargin < 4 || isempty(vec_limit)
        vec_limit = 150;
    end
    if nargin < 5 || isempty(delta_mat_limit)
        delta_mat_limit = [];
    end
    MAX_VECTORIZED_SAMPLE_SIZE = vec_limit;
    
    if N > MAX_VECTORIZED_SAMPLE_SIZE || N <= 2
        %% Method A: Original Loop-Based Approach (O(N^2) - O(N^3))
        % Preferred for:
        % 1. Large samples (N > 150): Avoids O(N^3) memory allocation of matrix method.
        % 2. Edge case N == 2: Prevents (1 x 2) row-vector collapse in vectorized effect-size calls.
        
        for n = 1:N
            % Leave-one-out indexing
            % We create a logical mask to exclude the n-th element
            idx = true(N, 1); 
            idx(n) = false;
            
            jx_valid = x(idx); 
            jy_valid = y(idx);
            
            if is_delta
                vals(n) = HERA.stats.cliffs_delta(jx_valid, jy_valid, delta_mat_limit);
            else
                vals(n) = HERA.stats.relative_difference(jx_valid, jy_valid);
            end
        end
        
    else
        %% Method B: Vectorized Matrix Approach (2 < N <= vec_limit, NaNs already removed)
        % Efficient for N <= 150.
        % Strategy:
        % 1. Create an index matrix where each column represents a leave-one-out sample.
        % 2. Use matrix indexing to extract all jackknife samples simultaneously.
        % 3. Call the effect size function once with matrix inputs.
        
        % Build leave-one-out index matrix: (N-1) x N
        % Masking the diagonal of the replicated [N x N] grid drops element j from column j in
        % MATLAB column-major order, yielding N contiguous (N-1)-row LOO columns in one pass.
        all_indices = repmat((1:N)', 1, N);
        diag_mask = ~eye(N, 'logical');
        loo_indices = reshape(all_indices(diag_mask), N-1, N);
        
        % Generate all leave-one-out samples: (N-1) x N matrices
        x_loo = x(loo_indices);
        y_loo = y(loo_indices);
        
        % Call effect size function with matrix inputs (vectorized mode)
        % The function handles N x B matrices and returns 1 x N output.
        if is_delta
            vals = HERA.stats.cliffs_delta(x_loo, y_loo, delta_mat_limit);
        else
            vals = HERA.stats.relative_difference(x_loo, y_loo);
        end
        
        % Ensure column vector output (functions return row for matrix input)
        vals = vals(:);
    end
    
    % Post-processing: remove NaNs from the result to return a clean vector of statistics
    % This is standard for BCa acceleration calculation (a) where we need the moments of valid stats.
    vals = vals(~isnan(vals));
    
    if isempty(vals)
        vals = 0; % Safety fallback to avoid empty returns causing issues in mean/sum
    end

    % --- Optional: Calculate BCa Acceleration Factor (a) ---
    if nargout > 1
        % For fewer than 3 replicates (e.g., N <= 2), the 3rd central moment is identically 0;
        % returning 0 explicitly prevents IEEE-754 rounding noise from yielding spurious non-zero 'a'.
        if numel(vals) < 3
            a = 0;
        else
            mean_jack = mean(vals);
            % Efron (1987) sign convention: mean_jack - vals (reversing the subtraction flips the sign of 'a').
            diffs = mean_jack - vals;
            sum_sq = sum(diffs.^2);
            % Scale-relative zero-variance guard avoids 1-ULP catastrophic cancellation
            % on constant-ratio datasets where all leave-one-out statistics are mathematically equal.
            var_tol = (1e-12 * max(1, abs(mean_jack)))^2 * numel(vals);
            
            if sum_sq <= var_tol
                a = 0;
            else
                a_num = sum(diffs.^3);
                a_den = 6 * (sum_sq^(3/2));
                a = a_num / a_den;
                if ~isfinite(a)
                    % Degrade safely to a bias-corrected-only (BC) interval on overflow rather than NaN CIs.
                    a = 0;
                end
            end
        end
    end
end
