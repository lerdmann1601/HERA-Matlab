function [is_significant, adjusted_alphas] = holm_bonferroni(p_values, alpha_global)
% HOLM_BONFERRONI - Performs Holm-Bonferroni step-down correction.
%
% Syntax:
%   [is_significant, adjusted_alphas] = HERA.stats.holm_bonferroni(p_values, alpha_global)
%
% Description:
%   Applies the Holm-Bonferroni method to control the family-wise error rate (FWER).
%   Calculates adjusted thresholds for ALL valid hypotheses, even non-significant ones.
%   Non-finite p-values (NaN, e.g., pairs skipped due to insufficient valid data) are
%   excluded from the family size m so unexecuted tests do not over-penalize valid pairs.
%
% Inputs:
%   p_values     - Vector of p-values (NaN indicates an unexecuted/invalid test).
%   alpha_global - Scalar global significance level (e.g., 0.05).
%
% Outputs:
%   is_significant  - Logical vector indicating rejected hypotheses (false for NaN entries).
%   adjusted_alphas - Vector of critical alpha thresholds for each test (NaN for NaN entries).
%
% Author: Lukas von Erdmannsdorff

    % Ensure column vector for stable processing
    p_values = p_values(:);
    n_total = numel(p_values);

    % Initialize outputs
    is_significant = false(n_total, 1);
    if nargout > 1
        adjusted_alphas = NaN(n_total, 1);
    end

    % 1. Identify valid (finite) p-values so unexecuted NaN comparisons do not inflate m
    valid_mask = ~isnan(p_values);
    m = sum(valid_mask);
    if m == 0
        return;
    end

    if m == n_total
        % Fast path: All p-values are valid (no NaNs present)
        [sorted_p, sort_idx] = sort(p_values);
        k_vec = (1:m)';
        adjusted_alphas_sorted = alpha_global ./ (m - k_vec + 1);

        is_significant_sorted = false(m, 1);
        for k = 1:m
            if sorted_p(k) <= adjusted_alphas_sorted(k)
                is_significant_sorted(k) = true;
            else
                % Stop Rule: If a hypothesis k is not rejected, all subsequent
                % hypotheses (k+1...m) must also be retained.
                break;
            end
        end

        is_significant(sort_idx) = is_significant_sorted;
        if nargout > 1
            adjusted_alphas(sort_idx) = adjusted_alphas_sorted;
        end
    else
        % Robust path: Exclude NaN entries from the multiplicity family size m
        valid_indices = find(valid_mask);
        [sorted_p, local_sort_idx] = sort(p_values(valid_indices));
        k_vec = (1:m)';
        adjusted_alphas_sorted = alpha_global ./ (m - k_vec + 1);

        is_significant_sorted = false(m, 1);
        for k = 1:m
            if sorted_p(k) <= adjusted_alphas_sorted(k)
                is_significant_sorted(k) = true;
            else
                break;
            end
        end

        orig_sorted_indices = valid_indices(local_sort_idx);
        is_significant(orig_sorted_indices) = is_significant_sorted;
        if nargout > 1
            adjusted_alphas(orig_sorted_indices) = adjusted_alphas_sorted;
        end
    end
end