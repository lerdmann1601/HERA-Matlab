function generate_plots(results, thresholds, shared_info, styles)
% GENERATE_PLOTS - Creates and saves all ranking graphics.
%
% Syntax:
%   generate_plots(results, thresholds, shared_info, styles)
%
% Description:
%   This function visualizes the results of the ranking algorithm by creating a series of graphics.
%   All figures are automatically saved as high-resolution PNG files.
%   Additionally, the graphics are grouped thematically and compiled into several PDF reports for easy sharing.
%
% Workflow:
%   1.  Creation of intermediate ranking plots: Visualizes the rankings after sorting by Metric 1
%       (or the pooled Net-Win barplot in 'M1_POOLED' mode). Plots for Metric 2 and 3 are created conditionally based on 'ranking_mode'.
%   2.  Creation of detailed comparison plots: Displays all pairwise comparisons (p-value, delta, rel. diff.) for each loaded metric.
%   3.  Creation of a win-loss matrix to visualize direct duels, dynamically showing 1, 2, or 3 matrices.
%   4.  Creation of a Sankey diagram to visualize rank shifts across the executed stages (dynamically 1, 2, or 3 stages).
%   5.  Creation of the final summary plot: Combines the final ranking (with bootstrap CI) with a table of metric values (dynamically 1-3 columns).
%   6.  Creation of the Borda plot (optional): Visualizes the result of the sensitivity analysis as a consensus ranking.
%   7.  Compilation into PDF reports: Saves the created graphics in thematic PDF files (e.g., Final_Report.pdf, Ranking_Report.pdf).
%
% Inputs:
%   results     - (struct) Contains all calculated results (ranks, CIs, p-values, etc.).
%   thresholds  - (struct) Contains the calculated statistical thresholds.
%   shared_info - (struct) Contains general data (names, paths) and configurations (incl. 'config' struct with 'ranking_mode').
%   styles      - (struct) Contains all color and style settings from the 'design' function.
%
% Outputs:
%   The function has no direct return values. 
%   Instead, it generates files:
%   Ranking plots           - PNG files of intermediate and final rankings.
%   Detail comparison plots - PNG files of pairwise comparisons for each metric.
%   Win-Loss Matrix         - PNG file of the duel overview.
%   Sankey Diagram          - PNG file of the rank shifts.
%   Borda Plot              - PNG file of the consensus ranking (if calculated).
%   PDF reports             - Several PDF files that bundle the graphics thematically.
%
% Author: Lukas von Erdmannsdorff

arguments
    results (1,1) struct
    thresholds (1,1) struct
    shared_info (1,1) struct
    styles (1,1) struct
end

%% 1. Initialization and Style Definition
% Unpack the passed structures into local variables for easier access.
metric_names = shared_info.metric_names;
output_dir = shared_info.output_dir;
graphics_dir = shared_info.graphics_dir;
pdf_dir      = shared_info.pdf_dir;
plot_theme = shared_info.plot_theme;
lang = shared_info.lang; % Load the full language pack.
ts = shared_info.config.timestamp; 

% Get dynamic metric count and ranking logic
num_metrics = numel(metric_names);
ranking_mode = shared_info.config.ranking_mode;

% Create subfolders for detailed comparison and ranking plots.
subfolder_detail_comp = fullfile(graphics_dir, 'Detail_Comparison');
if ~exist(subfolder_detail_comp, 'dir')
    mkdir(subfolder_detail_comp);
end
subfolder_ranking = fullfile(graphics_dir, 'Ranking');
if ~exist(subfolder_ranking, 'dir')
    mkdir(subfolder_ranking);
end

% Close only figures created inside generate_plots if an error aborts before normal export cleanup.
pre_existing_figs = findall(groot, 'Type', 'figure');
cleanup_created_figs = onCleanup(@() close(setdiff(findall(groot, 'Type', 'figure'), pre_existing_figs)));

% Initialize array to collect ranking figure handles for PDF export.
ranking_report_handles = gobjects(0);

% Log the start of the plot creation process.
fprintf(['\n' lang.plots.log_messages.start_creation '\n'], upper(plot_theme));

% Save current global graphics defaults and restore them automatically on exit.
orig_axes_font = get(0, 'DefaultAxesFontName');
orig_text_font = get(0, 'DefaultTextFontName');
orig_axes_color = get(0, 'DefaultAxesColor');
cleanup_defaults = onCleanup(@() set(0, ...
    'DefaultAxesFontName', orig_axes_font, ...
    'DefaultTextFontName', orig_text_font, ...
    'DefaultAxesColor', orig_axes_color));

% Set global background and font for consistency across all plots.
set(0, 'DefaultAxesFontName', 'Arial');
set(0, 'DefaultTextFontName', 'Arial');
set(0, 'DefaultAxesColor', styles.colors.background);

%% 2-7. Ranking Barplots and Detailed Pairwise Comparisons
if strcmp(ranking_mode, 'M1_POOLED')
    % Non-hierarchical pooled mode: dedicated pooled Net-Win (Copeland) barplot followed by
    % detailed pairwise comparison plots for every loaded metric (loop-based over 1:num_metrics).
    h_fig_pooled = HERA.plot.pooled_ranking_bar(results, shared_info, styles, lang, subfolder_detail_comp);
    detail_handles = cell(1, num_metrics);

    for metric_idx = 1:num_metrics
        detail_handles{metric_idx} = HERA.plot.detail_comparison(metric_idx, results, thresholds, shared_info, styles, lang, subfolder_detail_comp);
    end
    ranking_report_handles = [ranking_report_handles, h_fig_pooled, detail_handles{:}];
else
    %% 2. Plot: Ranking by Metric 1
    % Generate the initial ranking plot based on the primary metric.
    % This is always created for hierarchical modes.
    h_fig = HERA.plot.ranking_bar(1, ...
        results.intermediate_orders.after_metric1, ...
        lang.plots.figure_names.initial_ranking, ...
        lang.plots.ylabels.rank_metric_1, ...
        lang.plots.titles.initial_ranking, ...
        lang.files.initial_ranking_metric1, ...
        shared_info, styles, lang, subfolder_detail_comp);
    ranking_report_handles(end+1) = h_fig;

    %% 3. Plot: Detailed Pairwise Comparisons for Metric 1
    % Generate the detailed comparison plots for the primary metric.
    handles = HERA.plot.detail_comparison(1, results, thresholds, shared_info, styles, lang, subfolder_detail_comp);
    ranking_report_handles = [ranking_report_handles, handles];

    %% 4. Plot: Ranking by Metric 2
    % Conditional plotting based on logic
    if num_metrics >= 2 && (strcmp(ranking_mode, 'M1_M2') || strcmp(ranking_mode, 'M1_M2_M3'))
        % Generate the ranking plot after corrections based on the second metric.
        h_fig = HERA.plot.ranking_bar(2, ...
            results.intermediate_orders.after_metric2, ...
            lang.plots.figure_names.rank_correction_m2, ...
            lang.plots.ylabels.rank_metric_2, ...
            sprintf(lang.plots.titles.ranking_after_correction_m2, metric_names{2}), ...
            lang.files.correction_metric2, ...
            shared_info, styles, lang, subfolder_detail_comp);
        ranking_report_handles(end+1) = h_fig;
    elseif num_metrics == 3 && strcmp(ranking_mode, 'M1_M3B_M3B')
        % Generate the intermediate ranking plot after lexicographic Stage 3B resolution by Metric 2.
        h_fig = HERA.plot.ranking_bar(2, ...
            results.intermediate_orders.after_metric2, ...
            lang.plots.figure_names.rank_correction_m2, ...
            lang.plots.ylabels.rank_metric_2, ...
            sprintf(lang.plots.titles.ranking_after_correction_m3b, metric_names{2}), ...
            lang.files.correction_metric2, ...
            shared_info, styles, lang, subfolder_detail_comp);
        ranking_report_handles(end+1) = h_fig;
    end

    %% 5. Plot: Detailed Pairwise Comparisons for Metric 2
    % Conditional plotting (if metric 2 exists, except 2-metric M1_M3A / M1_M3B which are handled in Sec 6)
    if num_metrics >= 2 && ~(num_metrics == 2 && (strcmp(ranking_mode, 'M1_M3A') || strcmp(ranking_mode, 'M1_M3B')))
        % Generate the detailed comparison plots for the second metric.
        handles = HERA.plot.detail_comparison(2, results, thresholds, shared_info, styles, lang, subfolder_detail_comp);
        ranking_report_handles = [ranking_report_handles, handles];
    end

    %% 6. Plot: Ranking by Metric 3
    % Conditional plotting based on logic
    if num_metrics == 2 && strcmp(ranking_mode, 'M1_M3A')
        % Plot the final ranking after M3A logic (which used M2 data)
        h_fig = HERA.plot.ranking_bar(2, ... % Uses M2 data
            results.intermediate_orders.after_metric3, ... % Uses final order
            lang.plots.figure_names.rank_correction_m3, ...
            lang.plots.ylabels.rank_metric_2, ...
            sprintf(lang.plots.titles.ranking_after_correction_m3a, metric_names{2}), ...
            lang.files.correction_metric3, ... % Saves as M3 correction
            shared_info, styles, lang, subfolder_detail_comp);
        ranking_report_handles(end+1) = h_fig;

        handles = HERA.plot.detail_comparison(2, results, thresholds, shared_info, styles, lang, subfolder_detail_comp);
        ranking_report_handles = [ranking_report_handles, handles];

    elseif num_metrics == 2 && strcmp(ranking_mode, 'M1_M3B')
        % Plot the final ranking after lexicographic Stage 3B logic (which used M2 data)
        h_fig = HERA.plot.ranking_bar(2, ... % Uses M2 data
            results.intermediate_orders.after_metric3, ... % Uses final order
            lang.plots.figure_names.rank_correction_m3, ...
            lang.plots.ylabels.rank_metric_2, ...
            sprintf(lang.plots.titles.ranking_after_correction_m3b, metric_names{2}), ...
            lang.files.correction_metric3, ... % Saves as M3 correction
            shared_info, styles, lang, subfolder_detail_comp);
        ranking_report_handles(end+1) = h_fig;

        handles = HERA.plot.detail_comparison(2, results, thresholds, shared_info, styles, lang, subfolder_detail_comp);
        ranking_report_handles = [ranking_report_handles, handles];

    elseif num_metrics == 3 && strcmp(ranking_mode, 'M1_M2_M3')
        % Plot the final ranking after M3 (A+B) logic
        % Generate the ranking plot after corrections based on the third metric.
        h_fig = HERA.plot.ranking_bar(3, ...
            results.intermediate_orders.after_metric3, ...
            lang.plots.figure_names.rank_correction_m3, ...
            lang.plots.ylabels.rank_metric_3, ...
            sprintf(lang.plots.titles.ranking_after_correction_m3, metric_names{3}), ...
            lang.files.correction_metric3, ...
            shared_info, styles, lang, subfolder_detail_comp);
        ranking_report_handles(end+1) = h_fig;

    elseif num_metrics == 3 && strcmp(ranking_mode, 'M1_M3B_M3B')
        % Plot the final ranking after lexicographic Stage 3B resolution by Metric 3.
        h_fig = HERA.plot.ranking_bar(3, ...
            results.intermediate_orders.after_metric3, ...
            lang.plots.figure_names.rank_correction_m3, ...
            lang.plots.ylabels.rank_metric_3, ...
            sprintf(lang.plots.titles.ranking_after_correction_m3b, metric_names{3}), ...
            lang.files.correction_metric3, ...
            shared_info, styles, lang, subfolder_detail_comp);
        ranking_report_handles(end+1) = h_fig;
    end

    %% 7. Plot: Detailed Pairwise Comparisons for Metric 3
    % Conditional plotting (if metric 3 exists, regardless of logic)
    if num_metrics == 3
        % Generate the detailed comparison plots for the third metric.
        handles = HERA.plot.detail_comparison(3, results, thresholds, shared_info, styles, lang, subfolder_detail_comp);
        ranking_report_handles = [ranking_report_handles, handles];
    end
end

%% 8. Plot: Win-Loss-Matrix
h_fig_winloss = HERA.plot.win_loss_matrix(results, shared_info, styles, lang, subfolder_ranking);

%% 9. Plot: Sankey-Diagram of Rank Shifts
h_fig_sankey = HERA.plot.sankey_diagram(results, shared_info, styles, lang, subfolder_ranking);

%% 10. Plot: Final Summary (Ranking + Metrics Table)
h_fig_summary = HERA.plot.final_summary(results, shared_info, styles, lang, output_dir);

%% 11. Borda-Plot (if sensitivity analysis was performed)
h_fig_borda = HERA.plot.borda_consensus(results, shared_info, styles, lang, subfolder_ranking);

%% 12. Compile all graphics into PDF files
% Collect handles for the Convergence Report PDF.
h_fig_thr_global = shared_info.h_fig_thr_global;
h_fig_thr_detailed = shared_info.h_fig_thr_detailed;
h_fig_bca_global = shared_info.h_fig_bca_global;
h_fig_bca_detailed = shared_info.h_fig_bca_detailed;
h_fig_rank_conv = shared_info.h_fig_rank_conv;
convergence_report_handles = [h_fig_thr_global, h_fig_thr_detailed, h_fig_bca_global, h_fig_bca_detailed, h_fig_rank_conv];
convergence_report_handles = convergence_report_handles(isgraphics(convergence_report_handles));

% Collect handles for the Bootstrap Report PDF.
h_fig_hist_thr = shared_info.h_fig_hist_thr;
h_fig_hist_raw = shared_info.h_fig_hist_raw;
h_fig_hist_z0 = shared_info.h_fig_hist_z0;
h_fig_hist_a = shared_info.h_fig_hist_a;
h_fig_hist_widths = shared_info.h_fig_hist_widths;
h_fig_hist_rank = shared_info.h_fig_hist_rank;
bootstrap_report_handles = [h_fig_hist_thr, h_fig_hist_raw, h_fig_hist_z0, h_fig_hist_a, h_fig_hist_widths];
bootstrap_report_handles = bootstrap_report_handles(isgraphics(bootstrap_report_handles));

% Collect handles for the Final Report PDF.
final_report = gobjects(0);
if isgraphics(h_fig_summary)
    final_report(end+1) = h_fig_summary;
end
if isgraphics(h_fig_borda) % Check if borda plot was created
    final_report(end+1) = h_fig_borda;
end
if isgraphics(h_fig_winloss)
    final_report(end+1) = h_fig_winloss;
end
if isgraphics(h_fig_sankey) % Check if sankey plot was created
    final_report(end+1) = h_fig_sankey;
end
if isgraphics(h_fig_hist_rank)
    final_report(end+1) = h_fig_hist_rank;
end

ranking_report_handles = ranking_report_handles(isgraphics(ranking_report_handles));

% Collect all figure handles to close them after saving.
all_handles_to_close = unique([ranking_report_handles, final_report, convergence_report_handles, bootstrap_report_handles]);
all_handles_to_close = all_handles_to_close(isgraphics(all_handles_to_close));

% Export grouped PDF reports via local helper
export_pdf_report(convergence_report_handles, pdf_dir, lang.files.convergence_report, ts, styles, lang);
export_pdf_report(bootstrap_report_handles,   pdf_dir, lang.files.bootstrap_report,   ts, styles, lang);
export_pdf_report(ranking_report_handles,     pdf_dir, lang.files.ranking_report,     ts, styles, lang);
export_pdf_report(final_report,               output_dir, lang.files.final_report,  ts, styles, lang);

% Close all generated figures to free up memory, then disarm error-path cleanup.
close(all_handles_to_close);
clear cleanup_created_figs;

fprintf([lang.plots.log_messages.creation_finished '\n']);
end

function export_pdf_report(handles, target_dir, file_tpl, ts, styles, lang)
% EXPORT_PDF_REPORT - Deletes any stale PDF and appends each valid figure handle as a vector page.
%
% Inputs:
%   handles    - Array of candidate figure handles (filtered via isgraphics before export).
%   target_dir - (char) Destination folder for the PDF report.
%   file_tpl   - (char) Localized filename template from lang.files.
%   ts         - (char) Timestamp string appended to the filename.
%   styles     - (struct) Theme/font style specification (uses background color).
%   lang       - (struct) Localized string table containing pdf_saved log format.
    [~, fName, fExt] = fileparts(file_tpl);
    pdf_filename = fullfile(target_dir, [fName, '_', ts, fExt]);
    if exist(pdf_filename, 'file')
        delete(pdf_filename);
    end
    handles = handles(isgraphics(handles));
    if isempty(handles)
        return;
    end
    for i = 1:numel(handles)
        exportgraphics(handles(i), pdf_filename, 'ContentType', 'vector', ...
            'Append', i > 1, 'BackgroundColor', styles.colors.background, 'Padding', 30);
    end
    fprintf(['  ' lang.plots.log_messages.pdf_saved '\n'], pdf_filename);
end
