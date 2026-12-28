function stats = summarize_vector_stats(vals)
% SUMMARIZE_VECTOR_STATS - Computes median, IQR, quartiles, 95% empirical CI, min, and max (NaN-safe).
%
% Syntax:
%   stats = summarize_vector_stats(vals)
%
% Author: Lukas von Erdmannsdorff

    vals = vals(~isnan(vals));
    stats = struct( ...
        'median', NaN, ...
        'iqr', iqr(vals), ...
        'q1', NaN, ...
        'q3', NaN, ...
        'ci_lower', NaN, ...
        'ci_upper', NaN, ...
        'min', NaN, ...
        'max', NaN);

    if ~isempty(vals)
        stats.median = median(vals);
        stats.min = min(vals);
        stats.max = max(vals);
        stats.q1 = prctile(vals, 25);
        stats.q3 = prctile(vals, 75);
        stats.ci_lower = prctile(vals, 2.5);
        stats.ci_upper = prctile(vals, 97.5);
    end
end
