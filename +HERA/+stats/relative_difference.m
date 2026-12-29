function rel_diff = relative_difference(x, y)
% RELATIVE_DIFFERENCE - Calculates the relative difference between independent means.
%
% Syntax:
%   rel_diff = HERA.stats.relative_difference(x, y)
%
% Description:
%   Computes the relative difference between the means of two samples.
%   Assumes clean data (NaN handling via pairwise exclusion is caller's responsibility).
%
%   Formula: val = abs(mx - my) / abs(mean([mx, my]))
%
%   Note on Scale:
%   Relative mean difference is defined for ratio-scale (non-negative) metrics.
%   For signed or zero-centered interval-scale data where mean(x) + mean(y) == 0
%   (within tolerance 1e-12), the function safely returns 0 to prevent division-by-zero
%   blow-up. Shift signed interval metrics to a positive baseline if relative scale
%   magnitudes are desired.
%
% Workflow:
%   1. Return NaN immediately for empty inputs and convert 1D row vectors to columns.
%   2. Compute column-wise means (supporting both vector and [n x B] vectorized matrix mode).
%   3. Apply zero-denominator tolerance guards and restore NaN entries before dividing.
%
% Inputs:
%   x - Column vector of the first sample.
%   y - Column vector of the second sample.
%       (Also supports [n x B] matrices for column-wise vectorized batch computation.)
%
% Outputs:
%   rel_diff - Scalar relative difference value.
%              (Returns [1 x B] row vector in vectorized [n x B] matrix mode; NaN if empty.)
%
% Author: Lukas von Erdmannsdorff

    % Force column vectors if input is a simple row vector, unless paired against a matching [n x B] batch matrix.
    % mean(x, 1) reduces along dim 1; leaving a [1 x n] row untransposed would yield n separate means.
    if isrow(x) && isvector(x) && ~(size(y, 1) > 1 && size(y, 2) == size(x, 2)), x = x(:); end
    if isrow(y) && isvector(y) && ~(size(x, 1) > 1 && size(x, 2) == size(y, 2)), y = y(:); end

    cx = size(x, 2);
    cy = size(y, 2);

    % Guard against empty inputs (consistent with cliffs_delta returning NaN / NaN(1, B))
    if isempty(x) || isempty(y)
        max_c = max(cx, cy);
        if max_c > 1
            rel_diff = NaN(1, max_c);
        else
            rel_diff = NaN;
        end
        return;
    end

    % Calculate means (assumes data is clean, NaN handling is caller's responsibility)
    mx = mean(x, 1);
    my = mean(y, 1);

    % Support 1-vs-B / B-vs-1 broadcasting and reject incompatible column counts (matching cliffs_delta)
    if cx == 1 && cy > 1
        mx = repmat(mx, 1, cy);
    elseif cy == 1 && cx > 1
        my = repmat(my, 1, cx);
    elseif cx ~= cy
        lang = HERA.get_language();
        error('HERA:Stats:DimensionMismatch', '%s', lang.errors.stats_dim_mismatch);
    end
    
    % Check for zero-sum (within floating-point tolerance for z-transformed / zero-centered data)
    % to avoid division by zero or near-zero noise inflation.
    zero_tol = 1e-12;
    sum_means = mx + my;
    
    % Initialize result
    rel_diff = zeros(size(sum_means));
    % Restore NaNs explicitly (including +Inf + -Inf = NaN) because abs(NaN) > zero_tol is false.
    rel_diff(isnan(mx) | isnan(my) | isnan(sum_means)) = NaN;
    
    % Mask for valid (non-zero) denominators
    valid_mask = abs(sum_means) > zero_tol;
    
    if any(valid_mask)
         % Calculate relative difference for valid columns.
         % Formula: |mean(x) - mean(y)| / |mean(mean(x) + mean(y))|
         % (Exact denominator computed below: |(mean(x) + mean(y)) / 2|.)
         mean_pair = abs((mx(valid_mask) + my(valid_mask)) / 2); 
         diff_val = abs(mx(valid_mask) - my(valid_mask));
         
         % Safety check: Ensure non-zero denominator beyond floating-point noise floor.
         % Re-checks the halved denominator mean_pair (effectively |mx + my| > 2*zero_tol) to prevent blow-up.
         safe_mask = mean_pair > zero_tol;
         
         % Map back to original indices
         valid_indices = find(valid_mask);
         final_indices = valid_indices(safe_mask);
         
         rel_diff(final_indices) = diff_val(safe_mask) ./ mean_pair(safe_mask);
    end
end
