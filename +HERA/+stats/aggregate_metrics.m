function [composite_matrix, diagnostics] = aggregate_metrics(all_data, options)
% AGGREGATE_METRICS - Weight-free, ratio-calibrated multi-metric aggregation for HERA Stage 1.
%
% Syntax:
%   [composite_matrix, diagnostics] = HERA.stats.aggregate_metrics(all_data)
%   [composite_matrix, diagnostics] = HERA.stats.aggregate_metrics(all_data, Name=Value)
%
% Description:
%   Aggregates M >= 2 paired subject-by-candidate metric matrices into a single
%   weight-free composite matrix engineered to harmonize with all HERA Stage 1 ('M1')
%   statistical kernels (paired Wilcoxon signed-rank, unpaired Cliff's Delta,
%   ratio-scale Relative Mean Difference, BCa bootstrap CI, and threshold bootstrap)
%   for arbitrary candidate counts (N >= 2, including N = 3 and N >= 5) and metric counts (M >= 2).
%
%   Mathematical Pipeline (strictly weight-free and parameter-free):
%     1. Polarity Alignment: Metrics marked as lower-is-better (-1 / 'lower') are
%        sign-inverted (-X) prior to ranking so higher values uniformly indicate superiority.
%     2. Global Pooled ECDF (Mid-Ranks): Each metric m is mapped onto (0, 1) via
%        u_ij^(m) = (tiedrank(X_ij^(m)) - 0.5) / n_valid^(m). Under NaNPolicy='strict',
%        all metrics are ranked on the exact same common-complete cell support.
%     3. Unweighted Geometric Mean (Log-Space): g_ij = exp(mean_m(log(u_ij^(m)))) in (0, 1).
%        Provides idempotent, strictly monotone "soft-veto" protection against single-metric
%        collapse while preventing numerical underflow for arbitrarily large M.
%     4. Exponential Ratio Calibration: C_ij = exp(g_ij - 0.5) in (exp(-0.5), exp(0.5))
%        ~= (0.6065, 1.6487). Eliminates top-vs-bottom RelDiff asymmetry on [0, 1], prevents
%        zero-denominator blow-ups in HERA.stats.relative_difference, and preserves Cliff's Delta
%        and paired Wilcoxon signs via strict monotonicity.
%
% Workflow:
%   1. Resolve centralized defaults from HERA.default().prepare and validate threshold bounds.
%   2. Validate all M input matrices (real, finite/NaN, consistent [n x N] size, M >= 2, n >= 2, N >= 2).
%   3. Stack polarity-aligned matrices (+X for higher-is-better, -X for lower-is-better).
%   4. Compute global pooled ECDF mid-ranks per metric (common-complete support under 'strict').
%   5. Aggregate via log-space unweighted geometric mean and apply exp(g - 0.5) ratio calibration.
%   6. Compute Spearman collinearity, constant-metric flags, and pairwise subject completeness diagnostics.
%   7. Emit advisory console warnings unless Quiet = true.
%
% Inputs:
%   all_data - {1 x M} cell array of [n x N] real numeric matrices (M >= 2, n >= 2, N >= 2, no Inf).
%
% Name-Value Options (defaults sourced from HERA.default().prepare):
%   Direction             - [] (all +1) or [1 x M] vector of +1/-1 or 'higher'/'lower' labels.
%   NaNPolicy             - 'strict' (default, common complete support) or 'omitnan'.
%   MinValidMetrics       - [] (auto max(2, ceil(M/2)) for 'omitnan') or integer in [1, M].
%   CollinearityThreshold - Spearman |rho| threshold for redundancy diagnostics (default: 0.85).
%   MinDataCompleteness   - Minimum valid pairwise subject fraction warning threshold (default: 0.80).
%   MinPairwiseSubjects   - Minimum valid paired subjects per candidate pair warning threshold (default: 2).
%   ConstantTol           - Spread tolerance (max - min) for constant-metric detection (default: 1e-12).
%   MetricNames           - Optional {1 x M} cellstr or string array for diagnostic labeling.
%   Quiet                 - Logical flag to suppress non-fatal console warnings (default: false).
%
% Outputs:
%   composite_matrix - [n x N] double matrix in (exp(-0.5), exp(0.5)) (NaN where incomplete).
%   diagnostics      - Struct containing metadata, Spearman correlation matrix, collinearity pairs,
%                      constant-metric flags, NaN/completeness statistics, and pairwise valid counts.
%
% Author: Lukas von Erdmannsdorff

arguments
    all_data (1,:) cell
    options.Direction = []
    options.NaNPolicy (1,1) string = ""
    options.MinValidMetrics = []
    options.CollinearityThreshold (1,1) double = NaN
    options.MinDataCompleteness (1,1) double = NaN
    options.MinPairwiseSubjects (1,1) double = NaN
    options.ConstantTol (1,1) double = NaN
    options.MetricNames = string.empty(1, 0)
    options.Quiet (1,1) logical = false
end

    %% 1. Resolve Centralized Defaults (Single Source of Truth)
    prep_defaults = HERA.default().prepare;

    if options.NaNPolicy == ""
        nan_policy = string(prep_defaults.nan_policy);
    else
        nan_policy = lower(strtrim(options.NaNPolicy));
    end
    if ~ismember(nan_policy, ["strict", "omitnan"])
        error('HERA:Stats:AggregateMetrics:InvalidNaNPolicy', ...
            'Invalid NaNPolicy "%s". Allowed values are "strict" or "omitnan".', nan_policy);
    end

    if isnan(options.CollinearityThreshold)
        collinearity_thr = prep_defaults.collinearity_threshold;
    else
        collinearity_thr = options.CollinearityThreshold;
    end
    if ~isfinite(collinearity_thr) || collinearity_thr <= 0 || collinearity_thr > 1
        error('HERA:Stats:AggregateMetrics:InvalidThreshold', ...
            'CollinearityThreshold must be a finite scalar in (0, 1]. Provided: %g.', collinearity_thr);
    end

    if isnan(options.MinDataCompleteness)
        min_completeness = prep_defaults.min_data_completeness;
    else
        min_completeness = options.MinDataCompleteness;
    end
    if ~isfinite(min_completeness) || min_completeness < 0 || min_completeness > 1
        error('HERA:Stats:AggregateMetrics:InvalidThreshold', ...
            'MinDataCompleteness must be a finite scalar in [0, 1]. Provided: %g.', min_completeness);
    end

    if isnan(options.MinPairwiseSubjects)
        min_pairwise_subj = prep_defaults.min_pairwise_subjects;
    else
        min_pairwise_subj = options.MinPairwiseSubjects;
    end
    if ~isfinite(min_pairwise_subj) || min_pairwise_subj < 1 || min_pairwise_subj ~= floor(min_pairwise_subj)
        error('HERA:Stats:AggregateMetrics:InvalidThreshold', ...
            'MinPairwiseSubjects must be a finite integer >= 1. Provided: %g.', min_pairwise_subj);
    end

    if isnan(options.ConstantTol)
        constant_tol = prep_defaults.constant_tol;
    else
        constant_tol = options.ConstantTol;
    end
    if ~isfinite(constant_tol) || constant_tol < 0
        error('HERA:Stats:AggregateMetrics:InvalidThreshold', ...
            'ConstantTol must be a finite non-negative scalar. Provided: %g.', constant_tol);
    end

    %% 2. Validate Input Matrices and Dimensions
    num_metrics = numel(all_data);
    if num_metrics < 2
        error('HERA:Stats:AggregateMetrics:MinMetrics', ...
            'Multi-metric aggregation requires at least 2 metrics (M >= 2). Provided: %d.', num_metrics);
    end

    for m = 1:num_metrics
        mat = all_data{m};
        if ~isnumeric(mat) || ~isreal(mat) || ~ismatrix(mat) || size(mat, 1) < 2 || size(mat, 2) < 2 || any(isinf(mat), 'all')
            error('HERA:Stats:AggregateMetrics:InvalidData', ...
                'Metric %d must be a real, finite (or NaN) 2D numeric matrix with at least 2 rows and 2 columns.', m);
        end
    end

    [num_subjects, num_datasets] = size(all_data{1});
    for m = 2:num_metrics
        [r_m, c_m] = size(all_data{m});
        if r_m ~= num_subjects || c_m ~= num_datasets
            error('HERA:Stats:AggregateMetrics:InconsistentDimensions', ...
                'Metric %d dimensions [%d x %d] do not match Metric 1 [%d x %d].', ...
                m, r_m, c_m, num_subjects, num_datasets);
        end
    end

    % Resolve metric labels for diagnostics.
    if isempty(options.MetricNames)
        metric_names = arrayfun(@(k) sprintf('Metric_%d', k), 1:num_metrics, 'UniformOutput', false);
    else
        metric_names = cellstr(string(options.MetricNames(:)'));
        if numel(metric_names) ~= num_metrics
            error('HERA:Stats:AggregateMetrics:InvalidMetricNames', ...
                'MetricNames length (%d) must match number of metrics (%d).', numel(metric_names), num_metrics);
        end
    end

    % Resolve polarity directions (+1 = higher is better, -1 = lower is better).
    dir_vec = parse_directions(options.Direction, num_metrics);

    % Resolve minimum valid metrics required per cell under 'omitnan' policy.
    if isempty(options.MinValidMetrics)
        if strcmp(nan_policy, "strict")
            min_valid_metrics = num_metrics;
        else
            min_valid_metrics = min(num_metrics, max(2, ceil(num_metrics / 2)));
        end
    else
        if ~isnumeric(options.MinValidMetrics) || ~isscalar(options.MinValidMetrics) || ...
                ~isfinite(options.MinValidMetrics) || options.MinValidMetrics ~= floor(options.MinValidMetrics) || ...
                options.MinValidMetrics < 1 || options.MinValidMetrics > num_metrics
            error('HERA:Stats:AggregateMetrics:InvalidMinValidMetrics', ...
                'MinValidMetrics must be an integer between 1 and M (%d).', num_metrics);
        end
        min_valid_metrics = double(options.MinValidMetrics);
    end

    %% 3. Stack Polarity-Aligned Matrices and Inspect Missingness
    X_3d = NaN(num_subjects, num_datasets, num_metrics);
    per_metric_nan_counts = zeros(1, num_metrics);
    for m = 1:num_metrics
        mat = double(all_data{m});
        per_metric_nan_counts(m) = sum(isnan(mat), 'all');
        if dir_vec(m) < 0
            X_3d(:, :, m) = -mat;
        else
            X_3d(:, :, m) = mat;
        end
    end

    %% 4. Global Pooled ECDF (Mid-Ranks) per Metric
    % Under 'strict', every metric is ranked on the exact same common-complete cell support
    % so partial missingness in one metric never shifts another metric's ECDF quantiles.
    U_3d = NaN(num_subjects, num_datasets, num_metrics);
    constant_metrics = false(1, num_metrics);

    if strcmp(nan_policy, "strict")
        common_valid = all(~isnan(X_3d), 3);
        n_common = sum(common_valid, 'all');
        if n_common == 0
            error('HERA:Stats:AggregateMetrics:NoValidData', ...
                'No subject-candidate cells have complete data across all %d metrics under NaNPolicy="strict".', num_metrics);
        end

        for m = 1:num_metrics
            mat_m = X_3d(:, :, m);
            vals = mat_m(common_valid);
            % Collapse near-constant metrics within constant_tol to neutral u = 0.5 so
            % floating-point rounding dust (~1e-15) is never amplified across (0, 1) by tiedrank.
            if (max(vals) - min(vals)) <= constant_tol
                constant_metrics(m) = true;
                u_vals = repmat(0.5, n_common, 1);
            else
                % Open-interval Hazen mid-ranks (r - 0.5) / n stay strictly inside (0, 1),
                % preventing log(0) singularities and symmetric endpoint bias across all N >= 2.
                ranks = tiedrank(vals);
                u_vals = max((ranks - 0.5) / n_common, realmin);
            end
            u_mat = NaN(num_subjects, num_datasets);
            u_mat(common_valid) = u_vals;
            U_3d(:, :, m) = u_mat;
        end

        % Log-space unweighted geometric mean prevents underflow for arbitrarily large M.
        g_mat = exp(mean(log(U_3d), 3));
        partial_cell_count = 0;
    else
        for m = 1:num_metrics
            mat_m = X_3d(:, :, m);
            valid_m = ~isnan(mat_m);
            n_val_m = sum(valid_m, 'all');
            if n_val_m == 0
                constant_metrics(m) = true;
                continue;
            end
            vals = mat_m(valid_m);
            if (max(vals) - min(vals)) <= constant_tol
                constant_metrics(m) = true;
                u_vals = repmat(0.5, n_val_m, 1);
            else
                ranks = tiedrank(vals);
                u_vals = max((ranks - 0.5) / n_val_m, realmin);
            end
            u_mat = NaN(num_subjects, num_datasets);
            u_mat(valid_m) = u_vals;
            U_3d(:, :, m) = u_mat;
        end

        % Require at least min_valid_metrics finite metrics per cell before aggregating;
        % count partially aggregated cells transparently for diagnostics and warnings.
        valid_count = sum(~isnan(U_3d), 3);
        keep_mask = valid_count >= min_valid_metrics;
        if ~any(keep_mask, 'all')
            error('HERA:Stats:AggregateMetrics:NoValidData', ...
                'No subject-candidate cells meet MinValidMetrics = %d under NaNPolicy="omitnan".', min_valid_metrics);
        end

        partial_cell_count = sum(keep_mask & (valid_count < num_metrics), 'all');
        log_mean = mean(log(U_3d), 3, 'omitnan');
        log_mean(~keep_mask) = NaN;
        g_mat = exp(log_mean);
    end

    %% 5. Exponential Ratio Calibration for HERA Stage 1
    % Maps g_ij in (0, 1) strictly monotonically onto (exp(-0.5), exp(0.5)) ~= (0.6065, 1.6487),
    % yielding exact top-vs-bottom RelDiff symmetry while preserving Cliff's Delta and Wilcoxon signs.
    composite_matrix = exp(g_mat - 0.5);

    %% 6. Diagnostics: Collinearity (Spearman), Constant Metrics & Pairwise Completeness
    % Compute pairwise Spearman correlation on the active cell support so diagnostics match the aggregated data.
    X_flat = reshape(X_3d, num_subjects * num_datasets, num_metrics);
    if strcmp(nan_policy, "strict")
        X_corr = X_flat(common_valid(:), :);
    else
        X_corr = X_flat;
    end

    % Diagonal is fixed to 1.0 by definition; off-diagonal entries require >= 3 shared finite
    % observations and non-trivial spread in both metrics so Spearman rank correlation is well-defined.
    spearman_corr = NaN(num_metrics, num_metrics);
    for m = 1:num_metrics
        spearman_corr(m, m) = 1.0;
    end
    for m1 = 1:(num_metrics - 1)
        if constant_metrics(m1), continue; end
        v1 = X_corr(:, m1);
        for m2 = (m1 + 1):num_metrics
            if constant_metrics(m2), continue; end
            v2 = X_corr(:, m2);
            both_ok = ~isnan(v1) & ~isnan(v2);
            if sum(both_ok) >= 3
                s1 = v1(both_ok);
                s2 = v2(both_ok);
                if (max(s1) - min(s1)) > constant_tol && (max(s2) - min(s2)) > constant_tol
                    rho = corr(s1, s2, 'Type', 'Spearman');
                    spearman_corr(m1, m2) = rho;
                    spearman_corr(m2, m1) = rho;
                end
            end
        end
    end

    high_collinearity_pairs = zeros(num_metrics * (num_metrics - 1) / 2, 3);
    hc_idx = 0;
    for m1 = 1:(num_metrics - 1)
        for m2 = (m1 + 1):num_metrics
            rho = spearman_corr(m1, m2);
            if isfinite(rho) && abs(rho) >= collinearity_thr
                hc_idx = hc_idx + 1;
                high_collinearity_pairs(hc_idx, :) = [m1, m2, rho];
            end
        end
    end
    high_collinearity_pairs = high_collinearity_pairs(1:hc_idx, :);

    % Verify pairwise valid subject coverage across all candidate pairs (consistent with HERA.load_data).
    pair_idx_all = nchoosek(1:num_datasets, 2);
    num_pairs = size(pair_idx_all, 1);
    pairwise_valid_counts = zeros(num_pairs, 1);
    for p = 1:num_pairs
        c1 = composite_matrix(:, pair_idx_all(p, 1));
        c2 = composite_matrix(:, pair_idx_all(p, 2));
        pairwise_valid_counts(p) = sum(~isnan(c1) & ~isnan(c2));
    end

    if any(pairwise_valid_counts == 0)
        error('HERA:Stats:AggregateMetrics:EmptyPair', ...
            'Aggregation produced at least one candidate pair with 0 valid paired subjects. Check missing data or NaNPolicy.');
    end

    min_pair_count = min(pairwise_valid_counts);
    min_pair_completeness = min_pair_count / num_subjects;
    has_low_sample_pairs = any(pairwise_valid_counts < min_pairwise_subj);
    has_low_completeness = (min_pair_completeness < min_completeness);

    valid_vals = composite_matrix(~isnan(composite_matrix));
    value_range = [min(valid_vals), max(valid_vals)];

    % Assemble structured diagnostics report.
    diagnostics = struct();
    diagnostics.method = 'ratio_calibrated_geometric_ecdf';
    diagnostics.formula = 'C_ij = exp(exp(mean_m(log(u_ij^(m)))) - 0.5)';
    diagnostics.num_metrics = num_metrics;
    diagnostics.num_subjects = num_subjects;
    diagnostics.num_datasets = num_datasets;
    diagnostics.metric_names = metric_names;
    diagnostics.direction = dir_vec;
    diagnostics.nan_policy = char(nan_policy);
    diagnostics.min_valid_metrics = min_valid_metrics;
    diagnostics.collinearity_threshold = collinearity_thr;
    diagnostics.min_data_completeness = min_completeness;
    diagnostics.min_pairwise_subjects = min_pairwise_subj;
    diagnostics.constant_tol = constant_tol;
    diagnostics.spearman_corr = spearman_corr;
    diagnostics.high_collinearity_pairs = high_collinearity_pairs;
    diagnostics.constant_metrics = constant_metrics;
    diagnostics.per_metric_nan_counts = per_metric_nan_counts;
    diagnostics.partial_cell_count = partial_cell_count;
    diagnostics.valid_cell_fraction = numel(valid_vals) / (num_subjects * num_datasets);
    diagnostics.pairwise_valid_counts = pairwise_valid_counts;
    diagnostics.min_pairwise_valid_count = min_pair_count;
    diagnostics.min_pairwise_completeness = min_pair_completeness;
    diagnostics.has_low_sample_pairs = has_low_sample_pairs;
    diagnostics.has_low_completeness = has_low_completeness;
    diagnostics.value_range = value_range;

    %% 7. Advisory Console Warnings (Skipped When Quiet = true)
    if ~options.Quiet
        if any(constant_metrics)
            const_names = strjoin(metric_names(constant_metrics), ', ');
            warning('HERA:Stats:AggregateMetrics:ConstantMetric', ...
                'Constant / zero-variance metric(s) detected (mapped to neutral u = 0.5): %s.', const_names);
        end
        if ~isempty(high_collinearity_pairs)
            pair_strs = cell(size(high_collinearity_pairs, 1), 1);
            for k = 1:size(high_collinearity_pairs, 1)
                m1 = high_collinearity_pairs(k, 1);
                m2 = high_collinearity_pairs(k, 2);
                pair_strs{k} = sprintf('%s vs %s (rho = %+.3f)', metric_names{m1}, metric_names{m2}, high_collinearity_pairs(k, 3));
            end
            warning('HERA:Stats:AggregateMetrics:HighCollinearity', ...
                'High inter-metric Spearman collinearity (|rho| >= %.2f) detected: %s. Weight-free aggregation implicitly double-counts strongly redundant dimensions.', ...
                collinearity_thr, strjoin(pair_strs, '; '));
        end
        if partial_cell_count > 0
            warning('HERA:Stats:AggregateMetrics:PartialAggregation', ...
                'NaNPolicy="omitnan" partially aggregated %d cell(s) using fewer than %d metrics (MinValidMetrics = %d).', ...
                partial_cell_count, num_metrics, min_valid_metrics);
        end
        if has_low_sample_pairs
            warning('HERA:Stats:AggregateMetrics:LowPairwiseSubjects', ...
                'At least one candidate pair has fewer than %d valid paired subjects (minimum: %d).', ...
                min_pairwise_subj, min_pair_count);
        elseif has_low_completeness
            warning('HERA:Stats:AggregateMetrics:LowDataCompleteness', ...
                'Minimum pairwise data completeness is %.1f%% (below threshold %.1f%%).', ...
                min_pair_completeness * 100, min_completeness * 100);
        end
    end
end

%% Local Helper: Parse and Validate Metric Polarity Directions
function dir_vec = parse_directions(raw_dir, num_metrics)
% PARSE_DIRECTIONS - Normalizes polarity flags into a [1 x M] numeric vector of +1 / -1.
%
% Inputs:
%   raw_dir     - Empty (all +1), numeric vector of +1/-1, or char/string/cell labels ('higher'/'lower').
%   num_metrics - Expected number of metrics M.
%
% Outputs:
%   dir_vec     - [1 x M] double vector (+1 = higher is better, -1 = lower is better).
    if isempty(raw_dir)
        dir_vec = ones(1, num_metrics);
        return;
    end

    if isnumeric(raw_dir)
        vals = double(raw_dir(:)');
        if numel(vals) ~= num_metrics || any(~ismember(vals, [-1, 1]))
            error('HERA:Stats:AggregateMetrics:InvalidDirection', ...
                'Numeric Direction must be a [1 x %d] vector containing only +1 or -1.', num_metrics);
        end
        dir_vec = vals;
        return;
    end

    if isstring(raw_dir) || iscell(raw_dir) || ischar(raw_dir)
        if ischar(raw_dir)
            tokens = {raw_dir};
        elseif isstring(raw_dir)
            tokens = cellstr(raw_dir(:)');
        else
            tokens = raw_dir(:)';
        end
        if numel(tokens) ~= num_metrics
            error('HERA:Stats:AggregateMetrics:InvalidDirection', ...
                'Direction length (%d) must match number of metrics (%d).', numel(tokens), num_metrics);
        end
        dir_vec = zeros(1, num_metrics);
        for m = 1:num_metrics
            tok = tokens{m};
            if isnumeric(tok) && isscalar(tok) && ismember(double(tok), [-1, 1])
                dir_vec(m) = double(tok);
            elseif ischar(tok) || (isstring(tok) && isscalar(tok))
                s = lower(strtrim(char(tok)));
                if ismember(s, {'higher', 'high', 'max', '+', '+1', '1', 'up'})
                    dir_vec(m) = 1;
                elseif ismember(s, {'lower', 'low', 'min', '-', '-1', 'down', 'invert'})
                    dir_vec(m) = -1;
                else
                    error('HERA:Stats:AggregateMetrics:InvalidDirection', ...
                        'Invalid direction token "%s" for metric %d. Use +1/"higher" or -1/"lower".', s, m);
                end
            else
                error('HERA:Stats:AggregateMetrics:InvalidDirection', ...
                    'Invalid direction entry for metric %d. Use +1/"higher" or -1/"lower".', m);
            end
        end
        return;
    end

    error('HERA:Stats:AggregateMetrics:InvalidDirection', ...
        'Direction must be empty, a numeric [+1/-1] vector, or a string/cell array of "higher"/"lower".');
end
