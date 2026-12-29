function handles_list = detail_comparison(metric_idx, results, thresholds, shared_info, styles, lang, subfolder_detail_comp)
% DETAIL_COMPARISON - Generates and saves detailed pairwise comparison plots.
%
% Syntax:
%   handles_list = HERA.plot.detail_comparison(metric_idx, results, thresholds, ...
%                  shared_info, styles, lang, subfolder_detail_comp)
%
% Description:
%   This function creates detailed graphical comparisons for all dataset pairs regarding
%   a specific metric. For each pair, it visualizes:
%   1. Statistical significance (p-value with Holm-Bonferroni thresholds).
%   2. Effect size (Cliff's Delta with BCa Confidence Intervals).
%   3. Relative mean difference (with BCa Confidence Intervals).
%
%   Pairs are grouped by decision outcome (significant vs. neutral) and ordered by
%   descending effect size (|Cliff's Delta|, then relative mean difference), with
%   raw p-value and original pair index as deterministic tie-breakers. Incomplete
%   or untestable comparisons (non-finite p-value, delta, or relative difference)
%   are placed at the bottom of their significance group.
%
%   Due to the potentially large number of pairs, the function supports pagination,
%   generating multiple PNG files if necessary (default: 25 comparisons per page).
%   It returns a list of figure handles for subsequent PDF report generation.
%
% Workflow:
%   1. Extract pairwise p-values, Holm alphas, significance flags, and effect sizes into plot_data.
%   2. Sort pairs by outcome, completeness, |Cliff's Delta|, RelDiff, raw p-value, and index.
%   3. Paginate (25 pairs/page), render 1x3 comparison panels with dynamic sizing, and export 300 DPI PNGs.
%
% Inputs:
%   metric_idx            - (int) Index of the metric to analyze (1 to N).
%   results               - (struct) Contains all calculation results (p-values, CIs, etc.).
%   thresholds            - (struct) Contains statistical thresholds (delta, rel. diff).
%   shared_info           - (struct) General info (names, global indices).
%   styles                - (struct) Style definitions for plots.
%   lang                  - (struct) Language pack.
%   subfolder_detail_comp - (string) Path to save the PNG files.
%
% Outputs:
%   handles_list          - (gobjects) Array of handles to the created figures.
%
% Author: Lukas von Erdmannsdorff

%% 1. Initialization & Data Extraction
% Unpack necessary variables from the shared structures for easier access.
metric_names = shared_info.metric_names;
dataset_names = shared_info.dataset_names;
pair_idx_all = shared_info.pair_idx_all;
d_thresh = thresholds.d_thresh;
rel_thresh = thresholds.rel_thresh;
num_pairs = size(pair_idx_all, 1); % Total number of pairwise comparisons.
if num_pairs == 0
    handles_list = gobjects(1, 0);
    return;
end

% Define pagination: set the max number of comparisons per plot page.
items_per_page = 25;
% Calculate the total number of pages needed and preallocate handle array.
num_pages = ceil(num_pairs / items_per_page);
handles_list = gobjects(1, num_pages);

% Prepare and sort all plot data once into a single table for efficient handling.
plot_data = table();
% Store original indices to retrieve CI data later after sorting and for deterministic tie-breaking.
plot_data.pair_idx = (1:num_pairs)';

% Extract the p-values, Holm-Bonferroni corrected alpha thresholds, and significance flags
% for the current metric from the full result matrices using linear indexing.
p_mat = results.all_p_value_matrices{metric_idx};
alpha_mat = results.all_alpha_matrices{metric_idx};
sig_mat = results.all_sig_matrices{metric_idx};
lin_ij = sub2ind(size(p_mat), pair_idx_all(:,1), pair_idx_all(:,2));
lin_ji = sub2ind(size(sig_mat), pair_idx_all(:,2), pair_idx_all(:,1));

p_values = p_mat(lin_ij);
alpha_holm = alpha_mat(lin_ij);
plot_data.p_values = p_values(:);
plot_data.alpha_holm = alpha_holm(:);

% Extract effect size data for the current metric.
delta_vals = results.d_vals_all(:, metric_idx);
rel_vals = results.rel_vals_all(:, metric_idx);
plot_data.delta = delta_vals(:);
plot_data.abs_delta = abs(plot_data.delta); % Sign-invariant magnitude used for sorting.
plot_data.reldiff = rel_vals(:);

% Check the final significance matrix (which includes p, delta, and rel_diff criteria).
% A pair is significant (non-neutral) if either (i,j) or (j,i) was marked as a "win".
is_sig_pair = logical(sig_mat(lin_ij)) | logical(sig_mat(lin_ji));
plot_data.is_significant_p = is_sig_pair(:);
                             
% Generate Y-axis labels for each comparison (e.g., "DatasetA vs DatasetB").
y_labels = cell(num_pairs, 1);
for i = 1:num_pairs, y_labels{i} = sprintf('%s vs %s', dataset_names{pair_idx_all(i,1)}, dataset_names{pair_idx_all(i,2)}); end
plot_data.labels = y_labels;

% Flag comparisons with complete, finite statistics across all three plotted criteria.
% This keeps untestable or incomplete pairs (e.g., n_valid = 1 yielding p = NaN despite a
% finite point estimate |d| = 1, or disjoint n_valid = 0 all-NaN pairs) at the bottom of
% their significance group rather than ahead of genuinely tested neutral pairs.
plot_data.has_complete_stats = isfinite(plot_data.p_values) & ...
                               isfinite(plot_data.abs_delta) & ...
                               isfinite(plot_data.reldiff);

%% 2. Sort Pairs & Compute Uniform Page Geometry
% Apply a minimal floating-point tie guard (1e-12, consistent with HERA's zero tolerance)
% ONLY to the sorting keys so IEEE-754 rounding noise (~1e-16, e.g., between rank-based and
% matrix Cliff's Delta paths or opposite signs) does not prevent relative difference tie-breaking.
% Map any non-finite values (NaN/Inf) to NaN in sort keys so 'MissingPlacement', 'last'
% places them consistently without modifying the raw plotted values.
sort_tol_digits = 12;
abs_delta_sort = round(plot_data.abs_delta, sort_tol_digits);
abs_delta_sort(~isfinite(abs_delta_sort)) = NaN;
reldiff_sort = round(plot_data.reldiff, sort_tol_digits);
reldiff_sort(~isfinite(reldiff_sort)) = NaN;
p_sort = plot_data.p_values;
p_sort(~isfinite(p_sort)) = NaN;

plot_data.abs_delta_sort = abs_delta_sort;
plot_data.reldiff_sort = reldiff_sort;
plot_data.p_sort = p_sort;

% Sort the data table for plotting using an effect-size-first hierarchy, cleanly decoupled
% from the visual log-axis floor (1e-4) used in Subplot 1:
% 1. Decision outcome ('is_significant_p', 'descend'): significant (non-neutral) pairs above neutral pairs.
% 2. Statistical completeness ('has_complete_stats', 'descend'): complete finite pairs above untestable/incomplete pairs.
% 3. Primary effect size ('abs_delta_sort', 'descend'): sign-invariant magnitude |Cliff's Delta|.
% 4. Secondary effect size ('reldiff_sort', 'descend'): relative mean difference (breaks ties, e.g. at |d| = 1).
% 5. Raw p-value ('p_sort', 'ascend'): unclamped statistical tie-breaker.
% 6. Original pair index ('pair_idx', 'ascend'): deterministic fallback for exact ties.
% Missing/NaN entries are always placed at the bottom of each subgroup.
plot_data_sorted = sortrows(plot_data, ...
    {'is_significant_p', 'has_complete_stats', 'abs_delta_sort', 'reldiff_sort', 'p_sort', 'pair_idx'}, ...
    {'descend', 'descend', 'descend', 'descend', 'ascend', 'ascend'}, ...
    'MissingPlacement', 'last');

% Compute uniform physical figure width once across all pairs so every page of a
% multi-page detail comparison (and every metric in Ranking_Report.pdf) has identical width.
% Dividing by 96 converts legacy 96-DPI Full-HD (1920x1080, 32 px/row) specs into physical inches;
% / 35 is the max label character budget before horizontal expansion across the 3-column layout.
base_height_in     = 280 / 96;
height_per_item_in = 32 / 96;
base_width_in      = 1920 / 96;
min_height_in      = 500 / 96;
max_height_in      = 1080 / 96;
scale_w = max(1.0, max(cellfun(@strlength, plot_data.labels)) / 35);

%% 3. Paginated 1x3 Panel Rendering & Export
% Loop through each page and generate a separate figure.
for page = 1:num_pages
    % Extract the data for the current page based on pagination settings.
    start_idx = (page - 1) * items_per_page + 1;
    end_idx = min(page * items_per_page, num_pairs);
    current_indices = start_idx:end_idx;
    num_current_items = numel(current_indices);

    % Get the sorted data subset for this page.
    page_data = plot_data_sorted(current_indices, :);
    % Get the corresponding CI data using the original pair indices.
    sorted_ci_d = results.ci_d_all(page_data.pair_idx, :, metric_idx);
    sorted_ci_r = results.ci_r_all(page_data.pair_idx, :, metric_idx);
    % Get the significance flag for this page's data.
    is_fully_significant = page_data.is_significant_p;
    
    % Assign bar colors: one color for non-significant, another for significant.
    colors_combined = repmat(styles.colors.p_nonsignificant, num_current_items, 1);
    colors_combined(is_fully_significant, :) = repmat(styles.colors.p_significant, sum(is_fully_significant), 1);
    
    % Dynamically calculate page height (in inches) to preserve uniform bar thickness per item
    % while keeping the precomputed uniform figure width identical across all pages.
    new_height_in = min(max(base_height_in + (num_current_items * height_per_item_in), min_height_in), max_height_in);
    
    h_fig = figure('Name', sprintf(lang.plots.figure_names.comparison_by_metric, metric_names{metric_idx}, page), ...
                   'Color', styles.colors.background, 'Visible', 'off');
    HERA.plot.set_figure_size(h_fig, scale_w, 1.0, [base_width_in, new_height_in]);
    % Store the figure handle in the preallocated array for PDF export.
    handles_list(page) = h_fig;
    
    % Create a 1x3 tiled layout for the three subplots.
    tcl = tiledlayout(h_fig, 1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
    
    % Subplot 1: p-values (log scale)
    ax1 = nexttile(tcl);
    hold(ax1, 'on');
    % Derive display-only log-axis floor and ticks from Holm-Bonferroni alpha (preserving 1e-4 default).
    pos_alphas = page_data.alpha_holm(isfinite(page_data.alpha_holm) & page_data.alpha_holm > 0);
    min_alpha = min(pos_alphas);
    if isempty(min_alpha) || min_alpha >= 1e-3
        p_min_display_floor = 1e-4;
        xlim_min = 1e-5;
        p_ticks_fixed = [1e-4, 1e-3, 1e-2, 1e-1, 1];
    else
        min_exp = max(-300, floor(log10(min_alpha)) - 1);
        p_min_display_floor = 10^min_exp;
        xlim_min = 10^(min_exp - 1);
        tick_step = max(1, ceil((0 - min_exp) / 6));
        p_ticks_fixed = unique([10.^(min_exp:tick_step:0), 1]);
    end
    % Add tiny deterministic jitter (local stream) to separate identical p-values without mutating global RNG.
    rng_jitter = RandStream('mt19937ar', 'Seed', 0);
    jitter = rand(rng_jitter, size(page_data.p_values)) * (p_min_display_floor * 1e-5);
    p_values_for_plot = max(page_data.p_values + jitter, p_min_display_floor, 'includenan');
    % Plot the horizontal bars with significance-based colors.
    barh(ax1, 1:num_current_items, p_values_for_plot, 'FaceColor', 'flat', 'CData', colors_combined, 'BarWidth', 0.7);
    % Overlay the Holm-Bonferroni threshold markers.
    plot(ax1, page_data.alpha_holm, 1:num_current_items, styles.marker.holm{:});
    hold(ax1, 'off');

    % Subplot 2: Cliff's Delta
    ax2 = nexttile(tcl);
    hold(ax2, 'on');
    % Plot the horizontal bars for the effect size.
    barh(ax2, 1:num_current_items, page_data.delta, 'FaceColor', 'flat', 'CData', colors_combined, 'BarWidth', 0.7);
    % Overlay the 95% BCa confidence intervals as error bars.
    % Uses asymmetric lower/upper half-lengths (val - lo, hi - val) at shared_info.config.ci_level because BCa CIs are skewed.
    errorbar(ax2, page_data.delta, 1:num_current_items, ...
        page_data.delta - sorted_ci_d(:,1), sorted_ci_d(:,2) - page_data.delta, styles.errorbar.detail_ci{:});
    % Draw vertical lines for the positive and negative significance thresholds.
    plot(ax2, [d_thresh(metric_idx) d_thresh(metric_idx)], [0.5, num_current_items + 0.5], styles.line.threshold{:});
    plot(ax2, [-d_thresh(metric_idx) -d_thresh(metric_idx)], [0.5, num_current_items + 0.5], styles.line.threshold{:});
    hold(ax2, 'off');

    % Subplot 3: Relative Difference
    ax3 = nexttile(tcl);
    hold(ax3, 'on');
    % Plot the horizontal bars for the relative difference.
    barh(ax3, 1:num_current_items, page_data.reldiff, 'FaceColor', 'flat', 'CData', colors_combined, 'BarWidth', 0.7);
    % Overlay the 95% BCa confidence intervals as error bars.
    % Asymmetric lower/upper half-lengths accommodate skewed BCa intervals at shared_info.config.ci_level.
    errorbar(ax3, page_data.reldiff, 1:num_current_items, ...
        page_data.reldiff - sorted_ci_r(:,1), sorted_ci_r(:,2) - page_data.reldiff, styles.errorbar.detail_ci{:});
    % Draw the vertical line for the significance threshold.
    plot(ax3, [rel_thresh(metric_idx) rel_thresh(metric_idx)], [0.5, num_current_items + 0.5], styles.line.threshold{:});
    hold(ax3, 'off');

    % Configure Subplot 1 (p-values): reverse Y-axis (Rank 1 at top), log X-axis with dynamic ticks
    configure_detail_axes(ax1, num_current_items, page_data.labels, ...
        [xlim_min, 1.1], p_ticks_fixed, cellstr(num2str(p_ticks_fixed(:))), ...
        {lang.plots.xlabels.p_value_log, lang.plots.xlabels.holm_threshold}, ...
        sprintf([lang.plots.titles.stat_significance '\n']), styles, 'log');

    % Configure Subplot 2 (Cliff's Delta): full [-1, 1] range with horizontal buffer.
    configure_detail_axes(ax2, num_current_items, page_data.labels, ...
        [-1.1, 1.1], [], [], ...
        {sprintf(lang.plots.xlabels.cliffs_delta_ci, shared_info.config.ci_level * 100), lang.plots.xlabels.red_line_threshold}, ...
        sprintf([lang.plots.titles.effect_size_delta '\n']), styles, 'linear');

    % Configure Subplot 3 (Relative Difference): [0, 2] default or expanded dynamically if values exceed 2.0.
    finite_rel = [page_data.reldiff(:); sorted_ci_r(:); rel_thresh(metric_idx)];
    finite_rel = finite_rel(isfinite(finite_rel));
    max_rel_val = 0;
    if ~isempty(finite_rel)
        max_rel_val = max(finite_rel);
    end
    if max_rel_val > 2.0
        rel_xlim = [0.0, max_rel_val * 1.05];
        rel_ticks = [];
    else
        rel_xlim = [0.0, 2.1];
        rel_ticks = [0, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2.0];
    end
    configure_detail_axes(ax3, num_current_items, page_data.labels, ...
        rel_xlim, rel_ticks, [], ...
        {sprintf(lang.plots.xlabels.rel_mean_diff_ci, shared_info.config.ci_level * 100), lang.plots.xlabels.red_line_threshold}, ...
        sprintf([lang.plots.titles.rel_mean_diff '\n']), styles, 'linear');

    % Set the main title for the entire figure.
    % Add a page indicator if there are multiple pages.
    part_str = '';
    if num_pages > 1, part_str = sprintf(lang.plots.titles.part_indicator, page, num_pages); end
    % Format the final title string.
    title_str_detail = sprintf([lang.plots.titles.detailed_comparison '\n'], metric_names{metric_idx}, part_str);
    sgtitle(tcl, title_str_detail, 'FontSize', styles.font.title, 'FontWeight', 'bold', 'Color', styles.colors.text, 'Interpreter', 'none');

    % Force MATLAB to commit the final physical layout before saving.
    % Prevents cold-start / HiDPI layout collapse in asynchronous JS figure rendering.
    HERA.plot.set_figure_size(h_fig, scale_w, 1.0, [base_width_in, new_height_in]);
    % Brief pause stabilizes consecutive multi-page asynchronous JS figure exports before drawnow.
    if num_pages > 1
        pause(0.2);
    end
    drawnow; % Double refresh to ensure tiledlayout expands correctly

    % Re-assert off-screen visibility before exportgraphics in case layout flushing modified window state.
    set(h_fig, 'Visible', 'off');
    
    % Save the final graphic (sanitize path-unsafe characters in metric names).
    filename_part = '';
    if num_pages > 1, filename_part = ['_Part' num2str(page)]; end
    safe_metric_name = regexprep(strtrim(char(metric_names{metric_idx})), '[\\/:*?"<>|]', '_');
    base_fname = sprintf(lang.files.detail_plot, safe_metric_name, filename_part);
    [~, fName, fExt] = fileparts(base_fname);
    filename = fullfile(subfolder_detail_comp, [fName, '_', shared_info.config.timestamp, fExt]);
    exportgraphics(h_fig, filename, 'Resolution', 300, 'BackgroundColor', styles.colors.background, 'Padding', 30);
    fprintf(['  ' lang.plots.log_messages.graphic_saved '\n'], filename);
end 

end

function configure_detail_axes(ax, num_items, y_labels, x_lim, x_ticks, x_tick_labels, x_label, title_str, styles, x_scale)
% CONFIGURE_DETAIL_AXES - Applies uniform styling, labels, limits, and grid to one detail-comparison panel.
%
% Inputs:
%   ax            - (Axes) Target subplot axes handle.
%   num_items     - (double) Number of pairs plotted on this page.
%   y_labels      - {num_items x 1} pair labels rendered literally ('TickLabelInterpreter', 'none').
%   x_lim         - [1 x 2] x-axis limits including visual buffer.
%   x_ticks       - Optional tick vector ([] leaves automatic ticks unchanged).
%   x_tick_labels - Optional tick label cell array ([] leaves labels unchanged).
%   x_label       - (char or cellstr) X-axis label text.
%   title_str     - (char) Subplot title text.
%   styles        - (struct) Theme/font style specification from HERA.design.
%   x_scale       - (char) 'linear' or 'log'.
    set(ax, 'Color', styles.colors.background, 'GridColor', styles.colors.grid_color, ...
        'YDir', 'reverse', 'XScale', x_scale, 'YTick', 1:num_items, 'YTickLabel', y_labels, ...
        'FontSize', styles.font.tick, 'XColor', styles.colors.text, 'YColor', styles.colors.text, ...
        'TickLabelInterpreter', 'none');
    % Fit Y-axis tightly around the horizontal bars.
    ylim(ax, [0.5, num_items + 0.5]);
    if ~isempty(x_ticks)
        xticks(ax, x_ticks);
    end
    if ~isempty(x_tick_labels)
        xticklabels(ax, x_tick_labels);
    end
    xlim(ax, x_lim);
    xlabel(ax, x_label, 'FontSize', styles.font.label, 'Color', styles.colors.text, 'Interpreter', 'none');
    title(ax, title_str, 'FontSize', styles.font.label, 'Color', styles.colors.text, 'Interpreter', 'none');
    grid(ax, 'on');
    box(ax, 'on');
    ax.GridLineStyle = styles.line.grid;
end
