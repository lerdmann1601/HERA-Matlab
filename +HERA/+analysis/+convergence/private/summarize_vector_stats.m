function stats = summarize_vector_stats(vals)
% SUMMARIZE_VECTOR_STATS - Computes median, IQR, quartiles, 95% empirical CI, min, and max (NaN-safe).
%
% Syntax:
%   stats = summarize_vector_stats(vals)
%
% Description:
%   Drops NaN observations before computing descriptive statistics and empirical
%   2.5th/97.5th percentile bounds via prctile. Returns all-NaN fields when no
%   non-NaN values remain.
%
% Inputs:
%   vals - Numeric vector or array of observations (NaNs excluded).
%
% Outputs:
%   stats - (struct) Fields: median, iqr, q1, q3, ci_lower, ci_upper, min, max.
%
% Author: Lukas von Erdmannsdorff

    vals = vals(~isnan(vals));
    stats = struct( ...
        'median', NaN, ...
        'iqr', NaN, ...
        'q1', NaN, ...
        'q3', NaN, ...
        'ci_lower', NaN, ...
        'ci_upper', NaN, ...
        'min', NaN, ...
        'max', NaN);

    if ~isempty(vals)
        stats.median = median(vals);
        stats.iqr = iqr(vals);
        stats.min = min(vals);
        stats.max = max(vals);
        stats.q1 = prctile(vals, 25);
        stats.q3 = prctile(vals, 75);
        stats.ci_lower = prctile(vals, 2.5);
        stats.ci_upper = prctile(vals, 97.5);
    end
end
