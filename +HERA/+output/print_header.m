function print_header(thresholds, shared_info)
% PRINT_HEADER - Prints the general information and thresholds to the console.
%
% Syntax:
%   HERA.output.print_header(thresholds, shared_info)
%
% Description:
%   Displays the initial header information for the HERA analysis output, including:
%   - Metric names and mean/SD introduction.
%   - Comparison details (number of datasets, subjects, etc.).
%   - Descriptions of statistical tests (Wilcoxon, Cliff's Delta, etc.).
%   - Threshold values for Cliff's Delta, relative differences, and SEM protection.
%   - Win criteria explanations.
%   - Bootstrap parameters summary.
%
% Workflow:
%   1. Resolve metric metadata, subject counts, and optional fixed-threshold / SEM-cap flags.
%   2. Print dataset/test overview and dynamic, fixed, or mixed effect-size thresholds.
%   3. Print SEM lower bound, conjunctive win criteria, and bootstrap B-count summary.
%
% Inputs:
%   thresholds  - Struct with the thresholds for Cliff's Delta and relative differences.
%   shared_info - Struct with general information like metric and dataset names.
%
% Outputs:
%   None (prints directly to console).
%
% Author: Lukas von Erdmannsdorff

    % Unpack necessary variables
    lang = shared_info.lang;
    metric_names = shared_info.metric_names;
    num_metrics = numel(metric_names);
    pair_idx_all = shared_info.pair_idx_all;
    num_datasets = shared_info.num_datasets;
    if isfield(shared_info, 'num_subjects') && ~isempty(shared_info.num_subjects)
        num_subjects = shared_info.num_subjects;
    else
        % Backward-compatible fallback for legacy num_probanden callers
        num_subjects = shared_info.num_probanden;
    end
    
    d_thresh = thresholds.d_thresh;
    rel_thresh = thresholds.rel_thresh;
    rel_thresh_b = thresholds.rel_thresh_b;
    min_rel_thresh = thresholds.min_rel_thresh;

    % Resolve optional fixed-threshold metadata (backward-compatible with legacy callers)
    is_fixed_d = false(1, num_metrics);
    is_fixed_rel = false(1, num_metrics);
    fixed_rel_sem_cap = false;
    fixed_rel_raw = NaN(1, num_metrics);
    if isfield(thresholds, 'is_fixed_d') && numel(thresholds.is_fixed_d) == num_metrics
        is_fixed_d = logical(thresholds.is_fixed_d);
    end
    if isfield(thresholds, 'is_fixed_rel') && numel(thresholds.is_fixed_rel) == num_metrics
        is_fixed_rel = logical(thresholds.is_fixed_rel);
    end
    if isfield(thresholds, 'fixed_rel_sem_cap') && ~isempty(thresholds.fixed_rel_sem_cap)
        fixed_rel_sem_cap = logical(thresholds.fixed_rel_sem_cap);
    end
    % Re-resolve fixed_rel_raw from config so rel_thresh(i) > fixed_rel_raw(i) detects when the
    % optional SEM lower bound raised the user's requested fixed threshold (printed as raw -> effective).
    if isfield(shared_info, 'config') && isstruct(shared_info.config)
        thr_spec = HERA.run.resolve_fixed_thresholds(shared_info.config, num_metrics, lang);
        fixed_rel_raw = thr_spec.fixed_rel;
    end
    any_fixed = any(is_fixed_d) || any(is_fixed_rel);
    all_fixed = all(is_fixed_d) && all(is_fixed_rel);
    
    %% Console Output: General Information and Thresholds
    metric_name_list_str = strjoin(metric_names, ', ');
    fprintf(['\n' lang.output.info.header '\n'], metric_name_list_str);
    fprintf([lang.output.info.mean_sd_intro '\n']);
    for i = 1:num_metrics
        fprintf(' -> %s \n', metric_names{i});
    end

    fprintf(['\n' lang.output.info.significance_intro '\n']);
    fprintf([lang.output.info.comparison_details '\n'],...
        size(pair_idx_all, 1), num_datasets, num_subjects, metric_name_list_str);
    fprintf([lang.output.info.wilcoxon_desc '\n']);
    fprintf([lang.output.info.cliffs_delta_desc '\n']);
    fprintf([lang.output.info.rel_diff_desc '\n']);

    % Cliff's Delta thresholds (Dynamic, Fixed, or Mixed)
    if all(is_fixed_d)
        fprintf(['\n' lang.output.thresholds.delta_header_fixed '\n']);
        for i = 1:num_metrics
            fprintf(' %s: %.3f\n', metric_names{i}, d_thresh(i));
        end
    elseif any(is_fixed_d)
        fprintf(['\n' lang.output.thresholds.delta_header_mixed '\n'], shared_info.config.ci_level * 100);
        for i = 1:num_metrics
            if is_fixed_d(i)
                fprintf(' %s: %.3f (%s)\n', metric_names{i}, d_thresh(i), lang.output.thresholds.tag_fixed);
            else
                fprintf(' %s: %.3f (%s)\n', metric_names{i}, d_thresh(i), lang.output.thresholds.tag_bootstrap);
            end
        end
    else
        fprintf(['\n' lang.output.thresholds.delta_header '\n'], shared_info.config.ci_level * 100);
        for i = 1:num_metrics
            fprintf(' %s: %.3f\n', metric_names{i}, d_thresh(i));
        end
    end

    % Relative Difference thresholds (Dynamic, Fixed, or Mixed)
    % Fixed branches display effective rel_thresh (including any SEM cap), whereas dynamic branches
    % display raw bootstrap rel_thresh_b because the SEM floor min_rel_thresh prints separately below.
    if all(is_fixed_rel)
        fprintf(['\n' lang.output.thresholds.rel_diff_header_fixed '\n']);
        for i = 1:num_metrics
            if fixed_rel_sem_cap && isfinite(fixed_rel_raw(i)) && rel_thresh(i) > fixed_rel_raw(i)
                fprintf([' %s: ' lang.output.thresholds.tag_sem_capped '\n'], metric_names{i}, fixed_rel_raw(i), rel_thresh(i));
            else
                fprintf(' %s: %.3f\n', metric_names{i}, rel_thresh(i));
            end
        end
    elseif any(is_fixed_rel)
        fprintf(['\n' lang.output.thresholds.rel_diff_header_mixed '\n'], shared_info.config.ci_level * 100);
        for i = 1:num_metrics
            if is_fixed_rel(i)
                if fixed_rel_sem_cap && isfinite(fixed_rel_raw(i)) && rel_thresh(i) > fixed_rel_raw(i)
                    fprintf([' %s: ' lang.output.thresholds.tag_sem_capped '\n'], metric_names{i}, fixed_rel_raw(i), rel_thresh(i));
                else
                    fprintf(' %s: %.3f (%s)\n', metric_names{i}, rel_thresh(i), lang.output.thresholds.tag_fixed);
                end
            else
                fprintf(' %s: %.3f (%s)\n', metric_names{i}, rel_thresh_b(i), lang.output.thresholds.tag_bootstrap);
            end
        end
    else
        fprintf(['\n' lang.output.thresholds.rel_diff_header '\n'], shared_info.config.ci_level * 100);
        for i = 1:num_metrics
            fprintf(' %s: %.3f\n', metric_names{i}, rel_thresh_b(i));
        end
    end

    % SEM-based lower bound (enforced for dynamic metrics, optional for fixed metrics, or informational)
    fprintf([lang.output.thresholds.sem_protection_header]);
    if all(is_fixed_rel) && ~fixed_rel_sem_cap
        fprintf(['\n-> ' lang.output.thresholds.sem_protection_info_only '\n'], shared_info.config.ci_level * 100);
    elseif all(is_fixed_rel) && fixed_rel_sem_cap
        fprintf(['\n-> ' lang.output.thresholds.sem_protection_fixed_enforced '\n'], shared_info.config.ci_level * 100);
    elseif any(is_fixed_rel) && fixed_rel_sem_cap
        fprintf(['\n-> ' lang.output.thresholds.sem_protection_mixed_enforced '\n'], shared_info.config.ci_level * 100);
    elseif any(is_fixed_rel) && ~fixed_rel_sem_cap
        fprintf(['\n-> ' lang.output.thresholds.sem_protection_mixed_dynamic_only '\n'], shared_info.config.ci_level * 100);
    else
        fprintf(['\n-> ' lang.output.thresholds.sem_protection_desc '\n'], shared_info.config.ci_level * 100);
    end
    for i = 1:num_metrics
        fprintf(' %s: %.3f\n', metric_names{i}, min_rel_thresh(i));
    end

    fprintf(lang.output.info.win_criteria_header);
    fprintf(['\n 1. ' lang.output.info.win_criterion1]);
    fprintf(['\n 2. ' lang.output.info.win_criterion2]);
    fprintf(['\n 3. ' lang.output.info.win_criterion3]);

    % Check selected_B_thresholds == 0 for backward compatibility with callers omitting is_fixed_* flags
    % (threshold bootstrapping is skipped with B = 0 whenever all thresholds are fixed).
    if all_fixed || shared_info.selected_B_thresholds == 0
        fprintf(['\n\n' lang.output.info.bootstrap_summary_thr_fixed '\n']);
    elseif any_fixed
        fprintf(['\n\n' lang.output.info.bootstrap_summary_thr_mixed '\n'], shared_info.selected_B_thresholds);
    else
        fprintf(['\n\n' lang.output.info.bootstrap_summary_thr '\n'], shared_info.selected_B_thresholds);
    end
    fprintf([lang.output.info.bootstrap_summary_ci '\n'], shared_info.selected_B_ci, shared_info.config.ci_level * 100);
    fprintf([lang.output.info.bootstrap_summary_rank '\n'], shared_info.config.ci_level * 100, shared_info.selected_B_rank);

end
