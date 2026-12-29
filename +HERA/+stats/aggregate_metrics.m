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
%   Lang                  - Optional pre-loaded language pack struct (auto-loaded via HERA.get_language if empty).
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
    options.Lang (1,1) struct = struct()
end

    %% 1. Resolve Centralized Defaults (Single Source of Truth) & Localization
    prep_defaults = HERA.default().prepare;
    if isfield(options.Lang, 'prepare_data')
        lang_prep = options.Lang.prepare_data;
    else
        lang_prep = HERA.get_language().prepare_data;
    end

    if options.NaNPolicy == ""
        nan_policy = string(prep_defaults.nan_policy);
    else
        nan_policy = lower(strtrim(options.NaNPolicy));
    end
    if ~ismember(nan_policy, ["strict", "omitnan"])
        error('HERA:Stats:AggregateMetrics:InvalidNaNPolicy', lang_prep.err_invalid_nan_policy, nan_policy);
    end

    if isnan(options.CollinearityThreshold)
        collinearity_thr = prep_defaults.collinearity_threshold;
    else
        collinearity_thr = options.CollinearityThreshold;
    end
    if ~isreal(collinearity_thr) || ~isfinite(collinearity_thr) || collinearity_thr <= 0 || collinearity_thr > 1
        error('HERA:Stats:AggregateMetrics:InvalidThreshold', lang_prep.err_collinearity_range, real(collinearity_thr));
    end

    if isnan(options.MinDataCompleteness)
        min_completeness = prep_defaults.min_data_completeness;
    else
        min_completeness = options.MinDataCompleteness;
    end
    if ~isreal(min_completeness) || ~isfinite(min_completeness) || min_completeness < 0 || min_completeness > 1
        error('HERA:Stats:AggregateMetrics:InvalidThreshold', lang_prep.err_completeness_range, real(min_completeness));
    end

    if isnan(options.MinPairwiseSubjects)
        min_pairwise_subj = prep_defaults.min_pairwise_subjects;
    else
        min_pairwise_subj = options.MinPairwiseSubjects;
    end
    if ~isreal(min_pairwise_subj) || ~isfinite(min_pairwise_subj) || min_pairwise_subj < 1 || min_pairwise_subj ~= floor(min_pairwise_subj)
        error('HERA:Stats:AggregateMetrics:InvalidThreshold', lang_prep.err_pairwise_subjects_range, real(min_pairwise_subj));
    end

    if isnan(options.ConstantTol)
        constant_tol = prep_defaults.constant_tol;
    else
        constant_tol = options.ConstantTol;
    end
    if ~isreal(constant_tol) || ~isfinite(constant_tol) || constant_tol < 0
        error('HERA:Stats:AggregateMetrics:InvalidThreshold', lang_prep.err_constant_tol_range, real(constant_tol));
    end

    %% 2. Validate Input Matrices and Dimensions
    num_metrics = numel(all_data);
    if num_metrics < 2
        error('HERA:Stats:AggregateMetrics:MinMetrics', lang_prep.err_min_metrics, num_metrics);
    end

    for m = 1:num_metrics
        mat = all_data{m};
        if ~isnumeric(mat) || ~isreal(mat) || ~ismatrix(mat) || size(mat, 1) < 2 || size(mat, 2) < 2 || any(isinf(mat), 'all')
            error('HERA:Stats:AggregateMetrics:InvalidData', lang_prep.err_invalid_metric_matrix, m);
        end
    end

    [num_subjects, num_datasets] = size(all_data{1});
    for m = 2:num_metrics
        [r_m, c_m] = size(all_data{m});
        if r_m ~= num_subjects || c_m ~= num_datasets
            error('HERA:Stats:AggregateMetrics:InconsistentDimensions', lang_prep.err_inconsistent_dimensions, ...
                m, r_m, c_m, num_subjects, num_datasets);
        end
    end

    % Resolve metric labels for diagnostics.
    if isempty(options.MetricNames)
        metric_names = arrayfun(@(k) sprintf('Metric_%d', k), 1:num_metrics, 'UniformOutput', false);
    else
        metric_names = cellstr(string(options.MetricNames(:)'));
        if numel(metric_names) ~= num_metrics
            error('HERA:Stats:AggregateMetrics:InvalidMetricNames', lang_prep.err_metric_names_mismatch, ...
                numel(metric_names), num_metrics);
        end
    end

    % Resolve polarity directions (+1 = higher is better, -1 = lower is better).
    dir_vec = parse_directions(options.Direction, num_metrics, lang_prep);

    % Resolve minimum valid metrics required per cell.
    % Always validate explicit bounds first; under 'strict', all M metrics are always required,
    % so record any ignored user-supplied value < M for a transparent warning.
    strict_ignored_min_valid = [];
    if isempty(options.MinValidMetrics)
        if strcmp(nan_policy, "strict")
            min_valid_metrics = num_metrics;
        else
            % Require a strict majority of metrics and at least 2 so a cell never collapses
            % to a single-metric score during multi-metric aggregation under 'omitnan'.
            min_valid_metrics = min(num_metrics, max(2, ceil(num_metrics / 2)));
        end
    else
        if ~isnumeric(options.MinValidMetrics) || ~isscalar(options.MinValidMetrics) || ...
                ~isreal(options.MinValidMetrics) || ~isfinite(options.MinValidMetrics) || options.MinValidMetrics ~= floor(options.MinValidMetrics) || ...
                options.MinValidMetrics < 1 || options.MinValidMetrics > num_metrics
            error('HERA:Stats:AggregateMetrics:InvalidMinValidMetrics', lang_prep.err_invalid_min_valid_metrics, num_metrics);
        end
        if strcmp(nan_policy, "strict")
            if double(options.MinValidMetrics) < num_metrics
                strict_ignored_min_valid = double(options.MinValidMetrics);
            end
            min_valid_metrics = num_metrics;
        else
            min_valid_metrics = double(options.MinValidMetrics);
        end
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

    %% 4. Global Pooled ECDF (Mid-Ranks) per Metric & Log-Space Geometric Mean
    [constant_metrics, all_nan_metrics, active_mask, partial_cell_count, g_mat] = ...
        compute_ecdf_midranks(X_3d, nan_policy, min_valid_metrics, constant_tol, lang_prep);

    %% 5. Exponential Ratio Calibration for HERA Stage 1
    % Maps g_ij in (0, 1) strictly monotonically onto (exp(-0.5), exp(0.5)) ~= (0.6065, 1.6487),
    % yielding exact top-vs-bottom RelDiff symmetry while preserving Cliff's Delta and Wilcoxon signs.
    composite_matrix = exp(g_mat - 0.5);

    %% 6. Diagnostics: Collinearity (Spearman), Constant Metrics & Pairwise Completeness
    diagnostics = compute_aggregation_diagnostics(X_3d, composite_matrix, active_mask, ...
        constant_metrics, all_nan_metrics, per_metric_nan_counts, partial_cell_count, ...
        metric_names, dir_vec, nan_policy, min_valid_metrics, collinearity_thr, ...
        min_completeness, min_pairwise_subj, constant_tol, lang_prep);

    %% 7. Advisory Console Warnings (Localized via lang.prepare_data, Skipped When Quiet = true)
    if ~options.Quiet
        emit_advisory_warnings(diagnostics, strict_ignored_min_valid, lang_prep);
    end
end

%% Local Helper: Global Pooled ECDF Mid-Ranks & Geometric Mean
function [constant_metrics, all_nan_metrics, active_mask, partial_cell_count, g_mat] = ...
        compute_ecdf_midranks(X_3d, nan_policy, min_valid_metrics, constant_tol, lang_prep)
% COMPUTE_ECDF_MIDRANKS - Maps polarity-aligned metrics to (0, 1) mid-ranks and aggregates via log-space geometric mean.
%
% Inputs:
%   X_3d              - [n x N x M] polarity-aligned numeric metric array.
%   nan_policy        - (string) 'strict' or 'omitnan'.
%   min_valid_metrics - (double) Minimum finite metrics required per cell under 'omitnan'.
%   constant_tol      - (double) Range threshold below which a metric collapses to neutral u = 0.5.
%   lang_prep         - (struct) Localized prepare_data error strings.
%
% Outputs:
%   constant_metrics   - [1 x M] logical mask of near-constant metrics.
%   all_nan_metrics    - [1 x M] logical mask of all-NaN metrics.
%   active_mask        - [n x N] logical mask of cells included in aggregation.
%   partial_cell_count - (double) Count of partially aggregated cells (0 under 'strict').
%   g_mat              - [n x N] geometric mean matrix before ratio calibration.
    [num_subjects, num_datasets, num_metrics] = size(X_3d);
    U_3d = NaN(num_subjects, num_datasets, num_metrics);
    constant_metrics = false(1, num_metrics);
    all_nan_metrics = false(1, num_metrics);

    if strcmp(nan_policy, "strict")
        % Under 'strict', every metric is ranked on the exact same common-complete cell support
        % so partial missingness in one metric never shifts another metric's ECDF quantiles.
        active_mask = all(~isnan(X_3d), 3);
        n_common = sum(active_mask, 'all');
        if n_common == 0
            error('HERA:Stats:AggregateMetrics:NoValidData', lang_prep.err_no_valid_strict, num_metrics);
        end
        for m = 1:num_metrics
            mat_m = X_3d(:, :, m);
            vals = mat_m(active_mask);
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
            u_mat(active_mask) = u_vals;
            U_3d(:, :, m) = u_mat;
        end
        % Log-space unweighted geometric mean prevents underflow for arbitrarily large M.
        g_mat = exp(mean(log(U_3d), 3));
        partial_cell_count = 0;
    else
        % Under 'omitnan', each metric is ranked on its own valid_m support to retain available
        % observations when other metrics contain NaNs (at the cost of differing per-metric supports).
        for m = 1:num_metrics
            mat_m = X_3d(:, :, m);
            valid_m = ~isnan(mat_m);
            n_val_m = sum(valid_m, 'all');
            if n_val_m == 0
                all_nan_metrics(m) = true;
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
        active_mask = valid_count >= min_valid_metrics;
        if ~any(active_mask, 'all')
            error('HERA:Stats:AggregateMetrics:NoValidData', lang_prep.err_no_valid_omitnan, min_valid_metrics);
        end
        partial_cell_count = sum(active_mask & (valid_count < num_metrics), 'all');
        log_mean = mean(log(U_3d), 3, 'omitnan');
        % Re-mask cells below min_valid_metrics because mean(..., 'omitnan') still yields
        % finite averages for cells with 1..(min_valid_metrics - 1) valid metrics.
        log_mean(~active_mask) = NaN;
        g_mat = exp(log_mean);
    end
end

%% Local Helper: Compute Collinearity & Completeness Diagnostics
function diagnostics = compute_aggregation_diagnostics(X_3d, composite_matrix, active_mask, ...
        constant_metrics, all_nan_metrics, per_metric_nan_counts, partial_cell_count, ...
        metric_names, dir_vec, nan_policy, min_valid_metrics, collinearity_thr, ...
        min_completeness, min_pairwise_subj, constant_tol, lang_prep)
% COMPUTE_AGGREGATION_DIAGNOSTICS - Computes Spearman collinearity, pairwise validity, and summary metadata.
%
% Inputs:
%   X_3d, composite_matrix, active_mask - Polarity-aligned tensor, calibrated matrix, and active cell mask.
%   constant_metrics, all_nan_metrics   - [1 x M] logical diagnostic flags from compute_ecdf_midranks.
%   per_metric_nan_counts               - [1 x M] NaN counts per input metric.
%   partial_cell_count                  - (double) Count of cells aggregated from fewer than M metrics.
%   metric_names, dir_vec               - Metric labels and resolved polarity signs.
%   nan_policy, min_valid_metrics       - Aggregation missing-data policy and threshold.
%   collinearity_thr, min_completeness, min_pairwise_subj, constant_tol - Threshold settings.
%   lang_prep                           - (struct) Localized prepare_data error strings.
%
% Outputs:
%   diagnostics - (struct) Structured collinearity, completeness, and metadata report.
    [num_subjects, num_datasets, num_metrics] = size(X_3d);

    % Compute pairwise Spearman correlation on the active cell support so diagnostics match the aggregated data.
    X_flat = reshape(X_3d, num_subjects * num_datasets, num_metrics);
    X_corr = X_flat(active_mask(:), :);

    % Diagonal is fixed to 1.0 by definition; off-diagonal entries require >= 3 shared finite
    % observations and non-trivial spread in both metrics so Spearman rank correlation is well-defined.
    spearman_corr = NaN(num_metrics, num_metrics);
    for m = 1:num_metrics
        spearman_corr(m, m) = 1.0;
    end
    for m1 = 1:(num_metrics - 1)
        if constant_metrics(m1) || all_nan_metrics(m1), continue; end
        v1 = X_corr(:, m1);
        for m2 = (m1 + 1):num_metrics
            if constant_metrics(m2) || all_nan_metrics(m2), continue; end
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
        error('HERA:Stats:AggregateMetrics:EmptyPair', '%s', lang_prep.err_empty_pair);
    end

    min_pair_count = min(pairwise_valid_counts);
    min_pair_completeness = min_pair_count / num_subjects;
    valid_vals = composite_matrix(~isnan(composite_matrix));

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
    diagnostics.all_nan_metrics = all_nan_metrics;
    diagnostics.per_metric_nan_counts = per_metric_nan_counts;
    diagnostics.partial_cell_count = partial_cell_count;
    diagnostics.valid_cell_fraction = numel(valid_vals) / (num_subjects * num_datasets);
    diagnostics.pairwise_valid_counts = pairwise_valid_counts;
    diagnostics.min_pairwise_valid_count = min_pair_count;
    diagnostics.min_pairwise_completeness = min_pair_completeness;
    diagnostics.has_low_sample_pairs = any(pairwise_valid_counts < min_pairwise_subj);
    diagnostics.has_low_completeness = (min_pair_completeness < min_completeness);
    diagnostics.value_range = [min(valid_vals), max(valid_vals)];
end

%% Local Helper: Emit Localized Advisory Warnings
function emit_advisory_warnings(diagnostics, strict_ignored_min_valid, lang_prep)
% EMIT_ADVISORY_WARNINGS - Prints non-fatal diagnostic warnings for multi-metric aggregation.
%
% Inputs:
%   diagnostics              - (struct) Aggregation diagnostics struct with warning flags and pairs.
%   strict_ignored_min_valid - (double or []) User-supplied min_valid_metrics < M ignored under 'strict'.
%   lang_prep                - (struct) Localized prepare_data warning format strings.
    metric_names = diagnostics.metric_names;
    if ~isempty(strict_ignored_min_valid)
        warning('HERA:Stats:AggregateMetrics:StrictIgnoresMinValid', lang_prep.warn_strict_ignores_min_valid, ...
            diagnostics.num_metrics, strict_ignored_min_valid, diagnostics.num_metrics);
    end
    if any(diagnostics.all_nan_metrics)
        nan_names = strjoin(metric_names(diagnostics.all_nan_metrics), ', ');
        warning('HERA:Stats:AggregateMetrics:AllNaNMetric', lang_prep.warn_all_nan_metric, nan_names);
    end
    if any(diagnostics.constant_metrics)
        const_names = strjoin(metric_names(diagnostics.constant_metrics), ', ');
        warning('HERA:Stats:AggregateMetrics:ConstantMetric', lang_prep.warn_constant_metric, const_names);
    end
    hc_pairs = diagnostics.high_collinearity_pairs;
    if ~isempty(hc_pairs)
        pair_strs = cell(size(hc_pairs, 1), 1);
        for k = 1:size(hc_pairs, 1)
            m1 = hc_pairs(k, 1);
            m2 = hc_pairs(k, 2);
            pair_strs{k} = sprintf('%s vs %s (rho = %+.3f)', metric_names{m1}, metric_names{m2}, hc_pairs(k, 3));
        end
        warning('HERA:Stats:AggregateMetrics:HighCollinearity', lang_prep.warn_high_collinearity, ...
            diagnostics.collinearity_threshold, strjoin(pair_strs, '; '));
    end
    if diagnostics.partial_cell_count > 0
        warning('HERA:Stats:AggregateMetrics:PartialAggregation', lang_prep.warn_partial_aggregation, ...
            diagnostics.partial_cell_count, diagnostics.num_metrics, diagnostics.min_valid_metrics);
    end
    if diagnostics.has_low_sample_pairs
        warning('HERA:Stats:AggregateMetrics:LowPairwiseSubjects', lang_prep.warn_low_pairwise_subjects, ...
            diagnostics.min_pairwise_subjects, diagnostics.min_pairwise_valid_count);
    % Suppress LowDataCompleteness when LowPairwiseSubjects fires: low pair count is the stricter
    % missingness alert, avoiding duplicate overlapping warnings for the same sparse pairs.
    elseif diagnostics.has_low_completeness
        warning('HERA:Stats:AggregateMetrics:LowDataCompleteness', lang_prep.warn_low_data_completeness, ...
            diagnostics.min_pairwise_completeness * 100, diagnostics.min_data_completeness * 100);
    end
end

%% Local Helper: Parse and Validate Metric Polarity Directions
function dir_vec = parse_directions(raw_dir, num_metrics, lang_prep)
% PARSE_DIRECTIONS - Normalizes polarity flags into a [1 x M] numeric vector of +1 / -1.
%
% Inputs:
%   raw_dir     - Empty (all +1), numeric vector of +1/-1, or char/string/cell labels ('higher'/'lower').
%   num_metrics - Expected number of metrics M.
%   lang_prep   - Localized prepare_data string struct from HERA.get_language().
%
% Outputs:
%   dir_vec     - [1 x M] double vector (+1 = higher is better, -1 = lower is better).
    if isempty(raw_dir)
        dir_vec = ones(1, num_metrics);
        return;
    end

    if isnumeric(raw_dir)
        if ~isreal(raw_dir)
            error('HERA:Stats:AggregateMetrics:InvalidDirection', lang_prep.err_direction_numeric, num_metrics);
        end
        vals = double(raw_dir(:)');
        if numel(vals) ~= num_metrics || any(~ismember(vals, [-1, 1]))
            error('HERA:Stats:AggregateMetrics:InvalidDirection', lang_prep.err_direction_numeric, num_metrics);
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
            error('HERA:Stats:AggregateMetrics:InvalidDirection', lang_prep.err_direction_length, ...
                numel(tokens), num_metrics);
        end
        dir_vec = zeros(1, num_metrics);
        for m = 1:num_metrics
            tok = tokens{m};
            if isnumeric(tok) && isscalar(tok) && isreal(tok) && ismember(double(tok), [-1, 1])
                dir_vec(m) = double(tok);
            elseif ischar(tok) || (isstring(tok) && isscalar(tok))
                s = lower(strtrim(char(tok)));
                if ismember(s, {'higher', 'high', 'h', 'max', '+', '+1', '1', 'up'})
                    dir_vec(m) = 1;
                elseif ismember(s, {'lower', 'low', 'l', 'min', '-', '-1', 'down', 'invert'})
                    dir_vec(m) = -1;
                else
                    error('HERA:Stats:AggregateMetrics:InvalidDirection', lang_prep.err_direction_token, s, m);
                end
            else
                error('HERA:Stats:AggregateMetrics:InvalidDirection', lang_prep.err_direction_entry, m);
            end
        end
        return;
    end

    error('HERA:Stats:AggregateMetrics:InvalidDirection', '%s', lang_prep.err_direction_type);
end
