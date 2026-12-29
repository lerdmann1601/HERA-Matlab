function save_log(results, thresholds, config, shared_info)
% SAVE_LOG - Generates and saves the detailed log of all comparisons.
%
% Syntax:
%   HERA.output.save_log(results, thresholds, config, shared_info)
%
% Description:
%   Creates a comprehensive log file containing every pairwise comparison, 
%   the statistical results (p-value, Cliff's Delta, etc.), and the specific 
%   reasoning used by the HERA logic for ranking decisions.
%   Saves to a CSV file and prints a formatted version to the console.
%
% Workflow:
%   1. Format localized CI headers, select with-power vs no-power schema, and write UTF-8 CSV header.
%   2. Build O(1) pair lookup table and collect mode-specific log rows with trailing sort_key.
%   3. Sort globally by [metric, sort_key], print aligned console table, and append formatted CSV rows.
%
% Inputs:
%   results     - Struct containing all statistical results and matrices.
%   thresholds  - Struct with comparison thresholds.
%   config      - Struct with configuration (ranking_mode, etc.).
%   shared_info - Struct with general info (names, paths, etc.).
%
% Outputs:
%   None (prints to console, saves CSV).
%
% Author: Lukas von Erdmannsdorff

    import HERA.output.format_text

    % Unpack necessary variables
    lang = shared_info.lang;
    metric_names = shared_info.metric_names;
    
    % Format columns 7 (Cliff's Delta CI) and 10 (RelDiff CI) once on the local value-copy of lang.
    ci_val = shared_info.config.ci_level * 100;
    lang.output.log.headers_with_power{7} = ...
        sprintf(lang.output.log.headers_with_power{7}, ci_val);
    lang.output.log.headers_with_power{10} = ...
        sprintf(lang.output.log.headers_with_power{10}, ci_val);
    lang.output.log.headers_no_power{7} = ...
        sprintf(lang.output.log.headers_no_power{7}, ci_val);
    lang.output.log.headers_no_power{10} = ...
        sprintf(lang.output.log.headers_no_power{10}, ci_val);
    csv_dir = shared_info.csv_dir;
    ts = shared_info.config.timestamp;
    pair_idx_all = shared_info.pair_idx_all;
    
    num_metrics = numel(metric_names);
    ranking_mode = config.ranking_mode;
    
    d_thresh = thresholds.d_thresh;
    rel_thresh = thresholds.rel_thresh;
    
    swap_details = results.swap_details;
    point_estimate_ranks = results.final_rank;
    
    all_sig_matrices = results.all_sig_matrices;
    all_alpha_matrices = results.all_alpha_matrices;
    
    ci_d_all = results.ci_d_all;
    ci_r_all = results.ci_r_all;
    
    %% 7. Log CSV (_log.csv)
    % Generate the full filename for the log file
    [~, fName, fExt] = fileparts(lang.files.log_details);
    fName = strrep(fName, '%s_', '');
    csv_filename_log = fullfile(csv_dir, [fName, '_', ts, fExt]);

    try
        % Check if a power analysis was performed
        power_analysis_done = isfield(results, 'power_results') && ~isempty(results.power_results);

        % Define headers
        % COLUMN-COUNT INVARIANT: num_log_cols is +1 wider than header_parts_log because the trailing
        % column stores an internal sort_key for global stage ordering, stripped before console/CSV output.
        if power_analysis_done
            header_parts_log = lang.output.log.headers_with_power;
            csv_header = strjoin(cellfun(@(c) ['"' strrep(char(c), '"', '""') '"'], header_parts_log, 'UniformOutput', false), ',');
            num_log_cols = 16; 
        else
            header_parts_log = lang.output.log.headers_no_power;
            csv_header = strjoin(cellfun(@(c) ['"' strrep(char(c), '"', '""') '"'], header_parts_log, 'UniformOutput', false), ',');
            num_log_cols = 15; 
        end

        % Write the UTF-8 CSV header fail-fast (closes file handle before writetable appends)
        writelines(string(csv_header), csv_filename_log);

        % Print the header for the detailed log table to the console
        fprintf(['\n' lang.output.log.header '\n\n']);

        % Build O(1) symmetric pair lookup table (with warning fallback if missing).
        % Guard bounds/finiteness/integer indices and keep first occurrence to match find(..., 1).
        m = size(pair_idx_all, 1);
        num_datasets_log = size(all_sig_matrices{1}, 1);
        pair_lookup = zeros(num_datasets_log, num_datasets_log, 'int32');
        for p_idx = 1:m
            u = pair_idx_all(p_idx, 1);
            v = pair_idx_all(p_idx, 2);
            if isfinite(u) && isfinite(v) && u >= 1 && u <= num_datasets_log && ...
                    v >= 1 && v <= num_datasets_log && u == floor(u) && v == floor(v) && pair_lookup(u, v) == 0
                pair_lookup(u, v) = p_idx;
                pair_lookup(v, u) = p_idx;
            end
        end

        % Bundle immutable formatting context for row/stage helpers
        ctx = struct( ...
            'metric_names', {metric_names}, ...
            'pair_lookup', pair_lookup, ...
            'all_sig_matrices', {all_sig_matrices}, ...
            'all_alpha_matrices', {all_alpha_matrices}, ...
            'ci_d_all', ci_d_all, ...
            'ci_r_all', ci_r_all, ...
            'd_thresh', d_thresh, ...
            'rel_thresh', rel_thresh, ...
            'point_estimate_ranks', point_estimate_ranks, ...
            'power_done', power_analysis_done, ...
            'lang', lang);
        if power_analysis_done
            ctx.power_matrices = results.power_results.power_matrices;
        else
            ctx.power_matrices = {};
        end

        % Pre-allocate a single array to collect all log rows so they can be sorted globally before output.
        log_data = cell(m * num_metrics, num_log_cols);
        log_idx = 0;

        if strcmp(ranking_mode, 'M1_POOLED')
            [log_data, log_idx] = append_pooled_rows(log_data, log_idx, swap_details, m, num_metrics, num_datasets_log, ctx);
        else
            [log_data, log_idx] = append_m1_rows(log_data, log_idx, swap_details, m, ctx);
            if num_metrics >= 2 && (strcmp(ranking_mode, 'M1_M2') || strcmp(ranking_mode, 'M1_M2_M3'))
                [log_data, log_idx] = append_m2_global_rows(log_data, log_idx, swap_details, m, ctx);
            elseif num_metrics == 3 && strcmp(ranking_mode, 'M1_M3B_M3B')
                [log_data, log_idx] = append_m2_stage3b_rows(log_data, log_idx, swap_details, m, ctx);
            end
            if num_metrics == 2 && strcmp(ranking_mode, 'M1_M3A')
                [log_data, log_idx] = append_m1_m3a_rows(log_data, log_idx, swap_details, m, ctx);
            elseif num_metrics == 2 && strcmp(ranking_mode, 'M1_M3B')
                [log_data, log_idx] = append_m1_m3b_rows(log_data, log_idx, swap_details, m, ctx);
            elseif num_metrics == 3 && strcmp(ranking_mode, 'M1_M2_M3')
                [log_data, log_idx] = append_m1_m2_m3_rows(log_data, log_idx, swap_details, m, ctx);
            elseif num_metrics == 3 && strcmp(ranking_mode, 'M1_M3B_M3B')
                [log_data, log_idx] = append_m3_stage3b_rows(log_data, log_idx, swap_details, m, ctx);
            end
        end

        % Trim the pre-allocated cell array to remove any unused rows.
        log_data = log_data(1:log_idx, :);

        % After collecting all data, sort it for a structured and readable output.
        if ~isempty(log_data)
            % Sentinel 99 pushes any unrecognized metric name deterministically to the end during sortrows.
            test_types = repmat(99, size(log_data, 1), 1);
            for i = 1:size(log_data, 1)
                testname = log_data{i, 3};
                for m_idx = 1:num_metrics
                    if strcmp(testname, metric_names{m_idx})
                        test_types(i) = m_idx;
                        break;
                    end
                end
            end

            % Sort globally by [metric index, internal logic sort_key] for structured stage grouping.
            sort_key_col_idx = size(log_data, 2);
            sort_matrix = [test_types, cell2mat(log_data(:, sort_key_col_idx))];
            [~, sorted_indices] = sortrows(sort_matrix);
            sorted_log_data = log_data(sorted_indices, :);

            % Restructure the header for a more intuitive console display ("Dataset 1 vs Dataset 2").
            header_line2_parts = {lang.csv.headers.dataset1, 'vs', lang.csv.headers.dataset2, header_parts_log{3:end}};

            table_data_console = cell(size(sorted_log_data, 1), numel(header_line2_parts));
            for i = 1:size(sorted_log_data, 1)
                % Slice 1:(end-1) drops the trailing internal sort_key column.
                row_data_orig = sorted_log_data(i, 1:(end-1));
                table_data_console{i, 1} = row_data_orig{1};
                table_data_console{i, 2} = 'vs';
                table_data_console{i, 3} = row_data_orig{2};
                table_data_console{i, 4} = row_data_orig{3};                   % Metric
                table_data_console{i, 5} = sprintf('%.4f', row_data_orig{4});  % p
                table_data_console{i, 6} = sprintf('%.4f', row_data_orig{5});  % alpha
                table_data_console{i, 7} = sprintf('%+.3f', row_data_orig{6}); % d
                table_data_console{i, 8} = row_data_orig{7};                   % CI(d)
                table_data_console{i, 9} = sprintf('%.3f', row_data_orig{8});  % d_thresh
                table_data_console{i, 10} = sprintf('%.3f', row_data_orig{9}); % rel
                table_data_console{i, 11} = row_data_orig{10};                 % CI(rel)
                table_data_console{i, 12} = sprintf('%.3f', row_data_orig{11});% rel_thresh
                table_data_console{i, 13} = char(row_data_orig{12});           % Sig
                if power_analysis_done
                    table_data_console{i, 14} = char(row_data_orig{13});       % Power
                    table_data_console{i, 15} = char(row_data_orig{14});       % Swap
                    table_data_console{i, 16} = char(row_data_orig{15});       % Reason
                else
                    table_data_console{i, 14} = char(row_data_orig{13});       % Swap
                    table_data_console{i, 15} = char(row_data_orig{14});       % Reason
                end
            end

            % Dynamically calculate column widths for clean console table alignment.
            col_widths = cellfun(@strlength, header_line2_parts);
            for r = 1:size(table_data_console, 1)
                for c = 1:size(table_data_console, 2)
                    col_widths(c) = max(col_widths(c), strlength(table_data_console{r, c}));
                end
            end
            col_widths = col_widths + 2;

            num_cols_console = numel(header_line2_parts);
            alignments = repmat({'c'}, 1, num_cols_console);
            alignments{end} = 'l'; % Left-align the final 'Reason' column for readability.

            header_line = strjoin(arrayfun(@(c) format_text(header_line2_parts{c}, col_widths(c), alignments{c}), 1:num_cols_console, 'UniformOutput', false), '|');
            fprintf('%s\n', header_line);
            fprintf('%s\n', repmat('-', 1, strlength(header_line)));
            for i = 1:size(sorted_log_data, 1)
                row_line_console = strjoin(arrayfun(@(c) format_text(table_data_console{i, c}, col_widths(c), alignments{c}), 1:num_cols_console, 'UniformOutput', false), '|');
                fprintf('%s\n', row_line_console);
            end
            fprintf('%s\n', repmat('-', 1, strlength(header_line)));

            % Accelerated file writing using writetable (exclude internal sort_key column to match header)
            num_export_cols = numel(header_parts_log);
            export_cell_array = cell(size(sorted_log_data, 1), num_export_cols);
            for i = 1:size(sorted_log_data, 1)
                row_data = sorted_log_data(i, 1:num_export_cols);
                for j = 1:numel(row_data)
                    cell_content = row_data{j};
                    if isnumeric(cell_content)
                        % Column index legend: 4=p_obs, 5=alpha_k, 6=signed Cliff's d, 8=d_thresh, 9=rel_obs, 11=rel_thresh.
                        % Preserve precision for tiny non-zero p-values/alphas
                        if any(j == [4, 5])
                            if isfinite(cell_content) && cell_content > 0 && cell_content < 1e-4
                                export_cell_array{i, j} = sprintf('%.4e', cell_content);
                            else
                                export_cell_array{i, j} = sprintf('%.4f', cell_content);
                            end
                        elseif any(j == [8, 9, 11]), export_cell_array{i, j} = sprintf('%.3f', cell_content);
                        elseif j == 6, export_cell_array{i, j} = sprintf('%+.3f', cell_content);
                        else, export_cell_array{i, j} = num2str(cell_content);
                        end
                    else
                        export_cell_array{i, j} = string(strtrim(char(cell_content)));
                    end
                end
            end

            var_names = arrayfun(@(x) sprintf('Var%d', x), 1:num_export_cols, 'UniformOutput', false);
            log_table = cell2table(export_cell_array, 'VariableNames', var_names);
            writetable(log_table, csv_filename_log, 'Delimiter', ',', 'WriteMode', 'Append', 'WriteVariableNames', false, 'QuoteStrings', true);
        end
        fprintf(['\n' lang.output.files.log_file_saved '\n'], csv_filename_log);

    catch ME
        fprintf([lang.errors.file_save_error '\n'], ME.message);
    end
end

function row = build_log_row(res, m_idx, is_sig, swap_flag, reason, sort_key, ctx)
% BUILD_LOG_ROW - Formats one pairwise log entry using O(1) pair lookup and shared CI/power formatting.
%
% Inputs:
%   res       - {1 x 7} result row: {name_i, name_j, p_obs, d_obs, rel_obs, i_idx, j_idx}.
%   m_idx     - (double) Metric index (1..M).
%   is_sig    - (logical) True when the pair is statistically significant and practically relevant.
%   swap_flag - (char) Swap indicator ('0', '1', or ' ').
%   reason    - (char) Localized decision rationale string.
%   sort_key  - (double) Internal secondary sorting priority (stripped before output).
%   ctx       - (struct) Immutable formatting context (matrices, thresholds, power, lang).
%
% Outputs:
%   row - {1 x 16} (with power) or {1 x 15} (without power) cell row including trailing sort_key.
    name_i = res{1};
    name_j = res{2};
    p_obs = res{3};
    d_obs = res{4};
    rel_obs = res{5};
    i_idx = res{6};
    j_idx = res{7};

    alpha_k = ctx.all_alpha_matrices{m_idx}(i_idx, j_idx);
    pair_row_idx = double(ctx.pair_lookup(i_idx, j_idx));
    if pair_row_idx == 0
        warning('HERA:Output:PairIndexNotFound', ctx.lang.warnings.pair_index_not_found, name_i, name_j);
        % Emit NaN placeholders instead of aliasing to row 1 when a pair lookup misses.
        ci_d_str = '[NaN, NaN]';
        ci_r_str = '[NaN, NaN]';
        power_str = 'NaN';
    else
        ci_d_str = sprintf('[%+.3f, %+.3f]', ctx.ci_d_all(pair_row_idx, 1, m_idx), ctx.ci_d_all(pair_row_idx, 2, m_idx));
        ci_r_str = sprintf('[%.3f, %.3f]', ctx.ci_r_all(pair_row_idx, 1, m_idx), ctx.ci_r_all(pair_row_idx, 2, m_idx));
        if ctx.power_done
            power_str = sprintf('%.1f', ctx.power_matrices{m_idx}(pair_row_idx) * 100);
        end
    end
    sig_str = sprintf('%d', is_sig);

    if ctx.power_done
        row = {name_i, name_j, ctx.metric_names{m_idx}, p_obs, alpha_k, d_obs, ci_d_str, ...
            ctx.d_thresh(m_idx), rel_obs, ci_r_str, ctx.rel_thresh(m_idx), sig_str, power_str, swap_flag, reason, sort_key};
    else
        row = {name_i, name_j, ctx.metric_names{m_idx}, p_obs, alpha_k, d_obs, ci_d_str, ...
            ctx.d_thresh(m_idx), rel_obs, ci_r_str, ctx.rel_thresh(m_idx), sig_str, swap_flag, reason, sort_key};
    end
end

function [winner, loser] = resolve_winner_loser(sig_mat, i_idx, j_idx)
% RESOLVE_WINNER_LOSER - Returns [winner, loser] indices from a metric's win matrix.
%
% Precondition: Caller must verify the pair is statistically significant and practically
% relevant (sig_mat(i_idx, j_idx) || sig_mat(j_idx, i_idx) == true).
%
% Inputs:
%   sig_mat      - [N x N] logical win matrix for the active metric.
%   i_idx, j_idx - Dataset indices of the compared pair.
%
% Outputs:
%   winner, loser - Ordered dataset indices for the winning and losing datasets.
    if sig_mat(i_idx, j_idx)
        winner = i_idx;
        loser = j_idx;
    else
        winner = j_idx;
        loser = i_idx;
    end
end

function [log_data, log_idx] = append_pooled_rows(log_data, log_idx, swap_details, m, num_metrics, num_datasets_log, ctx)
% APPEND_POOLED_ROWS - Appends log rows for non-hierarchical M1_POOLED mode.
%
% Inputs:
%   log_data, log_idx - Preallocated output cell buffer and running row cursor.
%   swap_details      - (struct) Ranking diagnostics containing pooled scores and results_metric*.
%   m                 - (double) Number of dataset pairs.
%   num_metrics       - (double) Number of metrics M.
%   num_datasets_log  - (double) Number of datasets N.
%   ctx               - (struct) Immutable formatting context.
%
% Outputs:
%   log_data, log_idx - Updated cell buffer and row cursor.
    if isfield(swap_details, 'pooled_net_scores') && numel(swap_details.pooled_net_scores) == num_datasets_log
        p_wins = swap_details.pooled_wins;
        p_losses = swap_details.pooled_losses;
        p_net = swap_details.pooled_net_scores;
    else
        % Defensive recomputation: row sums = wins, column sums = losses, net = wins - losses (Copeland).
        w_mat = zeros(num_datasets_log, num_metrics);
        l_mat = zeros(num_datasets_log, num_metrics);
        for m_idx = 1:num_metrics
            w_mat(:, m_idx) = sum(ctx.all_sig_matrices{m_idx}, 2);
            l_mat(:, m_idx) = sum(ctx.all_sig_matrices{m_idx}, 1)';
        end
        p_wins = sum(w_mat, 2);
        p_losses = sum(l_mat, 2);
        p_net = p_wins - p_losses;
    end

    % Compute mean pairwise Cliff's Delta across metrics to identify tie-break stage accurately.
    d_all_log = NaN(m, num_metrics);
    for m_idx = 1:num_metrics
        res_m = swap_details.(sprintf('results_metric%d', m_idx));
        d_all_log(:, m_idx) = cell2mat(res_m(:, 4));
    end
    mean_d_pairs_log = mean(d_all_log, 2, 'omitnan');

    for m_idx = 1:num_metrics
        res_m = swap_details.(sprintf('results_metric%d', m_idx));
        for k = 1:m
            res = res_m(k, :);
            i_idx = res{6}; j_idx = res{7};
            is_sig = ctx.all_sig_matrices{m_idx}(i_idx, j_idx) || ctx.all_sig_matrices{m_idx}(j_idx, i_idx);
            net_i = p_net(i_idx); net_j = p_net(j_idx);
            % sort_key 1/2/3 mirrors calculate_ranking's M1_POOLED tie-break hierarchy:
            % Copeland net score -> mean pairwise Cliff's d (beyond 1e-9 float tolerance) -> mean RelDiff.
            if net_i ~= net_j
                reason = sprintf(ctx.lang.output.log.reason_pooled_net, net_i, net_j, p_wins(i_idx), p_wins(j_idx), p_losses(i_idx), p_losses(j_idx));
                sort_key = 1;
            elseif ~isnan(mean_d_pairs_log(k)) && abs(mean_d_pairs_log(k)) > 1e-9
                reason = sprintf(ctx.lang.output.log.reason_pooled_tiebreak_d, net_i, net_j);
                sort_key = 2;
            else
                reason = sprintf(ctx.lang.output.log.reason_pooled_tiebreak_rel, net_i, net_j);
                sort_key = 3;
            end
            log_idx = log_idx + 1;
            log_data(log_idx, :) = build_log_row(res, m_idx, is_sig, ' ', reason, sort_key, ctx);
        end
    end
end

function [log_data, log_idx] = append_m1_rows(log_data, log_idx, swap_details, m, ctx)
% APPEND_M1_ROWS - Appends log rows for Stage 1 (Metric 1).
%
% Inputs:
%   log_data, log_idx - Preallocated output cell buffer and running row cursor.
%   swap_details      - (struct) Ranking diagnostics containing results_metric1 and metric1_wins.
%   m                 - (double) Number of dataset pairs.
%   ctx               - (struct) Immutable formatting context.
%
% Outputs:
%   log_data, log_idx - Updated cell buffer and row cursor.
    for k = 1:m
        res = swap_details.results_metric1(k, :);
        d_obs = res{4}; i_idx = res{6}; j_idx = res{7};
        is_sig = ctx.all_sig_matrices{1}(i_idx, j_idx) || ctx.all_sig_matrices{1}(j_idx, i_idx);
        wins_i = swap_details.metric1_wins(i_idx);
        wins_j = swap_details.metric1_wins(j_idx);

        if wins_i ~= wins_j
            % Case 1: Decided directly by higher Metric 1 win count.
            % Check for '%d' for backward compatibility with legacy/custom language packs lacking (%d vs %d).
            if contains(ctx.lang.output.log.reason_m1_wins, '%d')
                reason = sprintf(ctx.lang.output.log.reason_m1_wins, wins_i, wins_j);
            else
                reason = sprintf('%s (%d vs %d)', ctx.lang.output.log.reason_m1_wins, wins_i, wins_j);
            end
            sort_key = 1;
        elseif abs(d_obs) > 1e-9
            % Case 2: Equal win counts; tie-break by Stochastic Dominance (Cliff's Delta).
            if contains(ctx.lang.output.log.reason_m1_tiebreak_d, '%d')
                reason = sprintf(ctx.lang.output.log.reason_m1_tiebreak_d, wins_i, wins_j);
            else
                reason = sprintf('%s (%d vs %d)', ctx.lang.output.log.reason_m1_tiebreak_d, wins_i, wins_j);
            end
            sort_key = 2;
        else
            % Case 3: Exact d == 0 tie within epsilon; fallback to Metric 1 mean difference.
            if contains(ctx.lang.output.log.reason_m1_tiebreak_mean, '%d')
                reason = sprintf(ctx.lang.output.log.reason_m1_tiebreak_mean, ctx.metric_names{1}, wins_i, wins_j);
            else
                reason = sprintf([ctx.lang.output.log.reason_m1_tiebreak_mean, ' (%d vs %d)'], ctx.metric_names{1}, wins_i, wins_j);
            end
            sort_key = 3;
        end
        log_idx = log_idx + 1;
        log_data(log_idx, :) = build_log_row(res, 1, is_sig, ' ', reason, sort_key, ctx); % Swap column unused for M1
    end
end

function [log_data, log_idx] = append_m2_global_rows(log_data, log_idx, swap_details, m, ctx)
% APPEND_M2_GLOBAL_ROWS - Appends log rows for compensatory Stage 2 (Metric 2).
%
% Inputs:
%   log_data, log_idx - Preallocated output cell buffer and running row cursor.
%   swap_details      - (struct) Ranking diagnostics containing results_metric2 and metric2_global_swaps.
%   m                 - (double) Number of dataset pairs.
%   ctx               - (struct) Immutable formatting context.
%
% Outputs:
%   log_data, log_idx - Updated cell buffer and row cursor.
    for k = 1:m
        res = swap_details.results_metric2(k, :);
        i_idx = res{6}; j_idx = res{7};
        is_sig = ctx.all_sig_matrices{2}(i_idx, j_idx) || ctx.all_sig_matrices{2}(j_idx, i_idx);
        swap_detected = is_pair_in_list(swap_details.metric2_global_swaps, i_idx, j_idx);
        swap_flag = sprintf('%d', swap_detected);

        if is_sig
            [winner, loser] = resolve_winner_loser(ctx.all_sig_matrices{2}, i_idx, j_idx);
            if swap_details.cycle_m2 && (ctx.point_estimate_ranks(winner) > ctx.point_estimate_ranks(loser))
                % Win contradicted Stage 1 order, but swap rolled back due to cycle detection.
                reason = ctx.lang.output.log.reason_m2_cycle; sort_key = 4;
            elseif ~swap_detected
                % Statistically significant and practically relevant win already agrees with current order.
                reason = ctx.lang.output.log.reason_m2_correct; sort_key = 2;
            else
                % Statistically significant and practically relevant win triggered a swap (blank reason intentionally).
                reason = ' '; sort_key = 1;
            end
        else
            % No statistically significant and practically relevant win on Metric 2.
            reason = sprintf(ctx.lang.output.log.reason_m2_no_win, ctx.metric_names{2}); sort_key = 3;
        end
        log_idx = log_idx + 1;
        log_data(log_idx, :) = build_log_row(res, 2, is_sig, swap_flag, reason, sort_key, ctx);
    end
end

function [log_data, log_idx] = append_m2_stage3b_rows(log_data, log_idx, swap_details, m, ctx)
% APPEND_M2_STAGE3B_ROWS - Appends log rows for M1_M3B_M3B Stage 2 (Metric 2 under M1 neutrality).
%
% Inputs:
%   log_data, log_idx - Preallocated output cell buffer and running row cursor.
%   swap_details      - (struct) Ranking diagnostics containing results_metric2 and metric2_swaps_b.
%   m                 - (double) Number of dataset pairs.
%   ctx               - (struct) Immutable formatting context.
%
% Outputs:
%   log_data, log_idx - Updated cell buffer and row cursor.
    for k = 1:m
        res = swap_details.results_metric2(k, :);
        i_idx = res{6}; j_idx = res{7};
        is_sig = ctx.all_sig_matrices{2}(i_idx, j_idx) || ctx.all_sig_matrices{2}(j_idx, i_idx);
        metric1_neutral = ~ctx.all_sig_matrices{1}(i_idx, j_idx) && ~ctx.all_sig_matrices{1}(j_idx, i_idx);
        is_swap_b2 = is_pair_in_list(swap_details.metric2_swaps_b, i_idx, j_idx);
        swap_flag = sprintf('%d', is_swap_b2);

        if is_swap_b2
            sort_key = 1;
            reason = sprintf(ctx.lang.output.log.reason_m3b_single, ctx.metric_names{1});
        elseif metric1_neutral && is_sig
            [winner, loser] = resolve_winner_loser(ctx.all_sig_matrices{2}, i_idx, j_idx);
            if ctx.point_estimate_ranks(winner) < ctx.point_estimate_ranks(loser)
                sort_key = 2; reason = ctx.lang.output.log.reason_m3b_correct;
            elseif swap_details.cycle_m2
                sort_key = 4; reason = ctx.lang.output.log.reason_m2_cycle;
            else
                % Non-adjacent / separate-cluster pair prevented direct swap without cycle rollback.
                sort_key = 4; reason = ctx.lang.output.log.reason_m3b_no_direct;
            end
        elseif metric1_neutral
            sort_key = 5;
            reason = sprintf(ctx.lang.output.log.reason_m3b_no_win, ctx.metric_names{2});
        else
            % M1 already decided the pair; M2 is not allowed to override M1 wins.
            sort_key = 3;
            reason = sprintf(ctx.lang.output.log.reason_m3b_no_comp, ctx.metric_names{1});
        end
        log_idx = log_idx + 1;
        log_data(log_idx, :) = build_log_row(res, 2, is_sig, swap_flag, reason, sort_key, ctx);
    end
end

function [log_data, log_idx] = append_m1_m3a_rows(log_data, log_idx, swap_details, m, ctx)
% APPEND_M1_M3A_ROWS - Appends log rows for 2-metric M1_M3A tie-breaking (uses Metric 2 data).
%
% Inputs:
%   log_data, log_idx - Preallocated output cell buffer and running row cursor.
%   swap_details      - (struct) Ranking diagnostics containing results_metric2 and metric3_swaps_a.
%   m                 - (double) Number of dataset pairs.
%   ctx               - (struct) Immutable formatting context.
%
% Outputs:
%   log_data, log_idx - Updated cell buffer and row cursor.
    for k = 1:m
        res = swap_details.results_metric2(k, :);
        i_idx = res{6}; j_idx = res{7};
        is_swap_a = is_pair_in_list(swap_details.metric3_swaps_a, i_idx, j_idx);
        swap_flag = sprintf('%d', is_swap_a);
        metric1_neutral = ~ctx.all_sig_matrices{1}(i_idx, j_idx) && ~ctx.all_sig_matrices{1}(j_idx, i_idx);
        is_sig = ctx.all_sig_matrices{2}(i_idx, j_idx) || ctx.all_sig_matrices{2}(j_idx, i_idx);

        if is_swap_a
            sort_key = 1;
            reason = sprintf(ctx.lang.output.log.reason_m3a, ctx.metric_names{1});
        elseif metric1_neutral && is_sig
            [winner, loser] = resolve_winner_loser(ctx.all_sig_matrices{2}, i_idx, j_idx);
            if ctx.point_estimate_ranks(winner) < ctx.point_estimate_ranks(loser)
                sort_key = 2; reason = ctx.lang.output.log.reason_m3a_correct;
            else
                % Non-adjacent pair could not be swapped in Stage 3A's single-pass adjacent rule.
                sort_key = 4; reason = ctx.lang.output.log.reason_m3a_no_direct;
            end
        elseif metric1_neutral
            sort_key = 4;
            reason = sprintf(ctx.lang.output.log.reason_m3a_no_win, ctx.metric_names{2});
        else
            % M1 already decided the rank. Log for completeness to avoid missing pairs in the output.
            sort_key = 3;
            reason = sprintf(ctx.lang.output.log.reason_m3_no_comp1_m1m3a, ctx.metric_names{1});
        end
        log_idx = log_idx + 1;
        log_data(log_idx, :) = build_log_row(res, 2, is_sig, swap_flag, reason, sort_key, ctx);
    end
end

function [log_data, log_idx] = append_m1_m3b_rows(log_data, log_idx, swap_details, m, ctx)
% APPEND_M1_M3B_ROWS - Appends log rows for 2-metric M1_M3B cluster resolution (uses Metric 2 data).
%
% Inputs:
%   log_data, log_idx - Preallocated output cell buffer and running row cursor.
%   swap_details      - (struct) Ranking diagnostics containing results_metric2 and metric3_swaps_b.
%   m                 - (double) Number of dataset pairs.
%   ctx               - (struct) Immutable formatting context.
%
% Outputs:
%   log_data, log_idx - Updated cell buffer and row cursor.
    for k = 1:m
        res = swap_details.results_metric2(k, :);
        i_idx = res{6}; j_idx = res{7};
        is_swap_b = is_pair_in_list(swap_details.metric3_swaps_b, i_idx, j_idx);
        swap_flag = sprintf('%d', is_swap_b);
        metric1_neutral = ~ctx.all_sig_matrices{1}(i_idx, j_idx) && ~ctx.all_sig_matrices{1}(j_idx, i_idx);
        is_sig = ctx.all_sig_matrices{2}(i_idx, j_idx) || ctx.all_sig_matrices{2}(j_idx, i_idx);

        if is_swap_b
            sort_key = 1;
            reason = sprintf(ctx.lang.output.log.reason_m3b_single, ctx.metric_names{1});
        elseif metric1_neutral && is_sig
            [winner, loser] = resolve_winner_loser(ctx.all_sig_matrices{2}, i_idx, j_idx);
            if ctx.point_estimate_ranks(winner) < ctx.point_estimate_ranks(loser)
                sort_key = 2; reason = ctx.lang.output.log.reason_m3b_correct;
            elseif swap_details.cycle_m3b
                sort_key = 4; reason = ctx.lang.output.log.reason_m3_cycle;
            else
                % Non-adjacent / separate-cluster pair prevented direct swap without cycle rollback.
                sort_key = 4; reason = ctx.lang.output.log.reason_m3b_no_direct;
            end
        elseif metric1_neutral
            sort_key = 5;
            reason = sprintf(ctx.lang.output.log.reason_m3b_no_win, ctx.metric_names{2});
        else
            % M1 already decided the pair; M2 cannot override M1 wins.
            sort_key = 3;
            reason = sprintf(ctx.lang.output.log.reason_m3b_no_comp, ctx.metric_names{1});
        end
        log_idx = log_idx + 1;
        log_data(log_idx, :) = build_log_row(res, 2, is_sig, swap_flag, reason, sort_key, ctx);
    end
end

function [log_data, log_idx] = append_m1_m2_m3_rows(log_data, log_idx, swap_details, m, ctx)
% APPEND_M1_M2_M3_ROWS - Appends log rows for 3-metric M1_M2_M3 Stage 3 (Metric 3).
%
% Inputs:
%   log_data, log_idx - Preallocated output cell buffer and running row cursor.
%   swap_details      - (struct) Ranking diagnostics containing results_metric3 and stage-3 swaps.
%   m                 - (double) Number of dataset pairs.
%   ctx               - (struct) Immutable formatting context.
%
% Outputs:
%   log_data, log_idx - Updated cell buffer and row cursor.
    for k = 1:m
        res = swap_details.results_metric3(k, :);
        i_idx = res{6}; j_idx = res{7};
        is_swap_a = is_pair_in_list(swap_details.metric3_swaps_a, i_idx, j_idx);
        is_swap_b = is_pair_in_list(swap_details.metric3_swaps_b, i_idx, j_idx);
        metric1_neutral = ~ctx.all_sig_matrices{1}(i_idx, j_idx) && ~ctx.all_sig_matrices{1}(j_idx, i_idx);
        metric2_neutral = ~ctx.all_sig_matrices{2}(i_idx, j_idx) && ~ctx.all_sig_matrices{2}(j_idx, i_idx);
        % Log if the pair was tied on M1 and M2, making this a "peer comparison".
        is_a_peer_comparison = metric1_neutral && metric2_neutral;
        is_sig = ctx.all_sig_matrices{3}(i_idx, j_idx) || ctx.all_sig_matrices{3}(j_idx, i_idx);
        swap_flag = '0';

        if is_swap_a
            sort_key = 1; swap_flag = '1';
            reason = sprintf(ctx.lang.output.log.reason_m3a, ctx.metric_names{2});
        elseif is_swap_b
            sort_key = 2; swap_flag = '1';
            reason = sprintf(ctx.lang.output.log.reason_m3b, ctx.metric_names{1}, ctx.metric_names{2});
        elseif is_a_peer_comparison
            if is_sig
                sort_key = 4;
                [winner, loser] = resolve_winner_loser(ctx.all_sig_matrices{3}, i_idx, j_idx);
                if ctx.point_estimate_ranks(winner) < ctx.point_estimate_ranks(loser)
                    reason = ctx.lang.output.log.reason_m3_correct;
                elseif swap_details.cycle_m3b
                    reason = ctx.lang.output.log.reason_m3_cycle;
                else
                    reason = ctx.lang.output.log.reason_m3_no_direct;
                end
            else
                sort_key = 8; reason = sprintf(ctx.lang.output.log.reason_m3_no_win, ctx.metric_names{3});
            end
        elseif metric2_neutral
            if is_sig
                [winner, loser] = resolve_winner_loser(ctx.all_sig_matrices{3}, i_idx, j_idx);
                if ctx.point_estimate_ranks(winner) < ctx.point_estimate_ranks(loser)
                    % M3 confirmed the existing rank order from M1.
                    sort_key = 3; reason = ctx.lang.output.log.reason_m3_correct;
                else
                    % M3 contradicted M1, and no swap occurred (e.g., not adjacent).
                    sort_key = 4; reason = ctx.lang.output.log.reason_m3_no_direct;
                end
            else
                sort_key = 7; reason = sprintf(ctx.lang.output.log.reason_m3_no_win, ctx.metric_names{3});
            end
        else
            % A previous metric already decided the rank. M3 is ignored regardless of its outcome.
            % Credit M1 only when M1 was decisive and M2 did not overturn it; otherwise M2 decided this pair.
            is_swap_m2 = is_pair_in_list(swap_details.metric2_global_swaps, i_idx, j_idx);
            if ~metric1_neutral && ~is_swap_m2
                sort_key = 6;
                reason = sprintf(ctx.lang.output.log.reason_m3_no_comp1_m1m2m3, ctx.metric_names{1});
            else
                sort_key = 5;
                reason = sprintf(ctx.lang.output.log.reason_m3_no_comp2, ctx.metric_names{2});
            end
        end
        log_idx = log_idx + 1;
        log_data(log_idx, :) = build_log_row(res, 3, is_sig, swap_flag, reason, sort_key, ctx);
    end
end

function [log_data, log_idx] = append_m3_stage3b_rows(log_data, log_idx, swap_details, m, ctx)
% APPEND_M3_STAGE3B_ROWS - Appends log rows for 3-metric M1_M3B_M3B Stage 3 (Metric 3).
%
% Inputs:
%   log_data, log_idx - Preallocated output cell buffer and running row cursor.
%   swap_details      - (struct) Ranking diagnostics containing results_metric3 and metric3_swaps_b.
%   m                 - (double) Number of dataset pairs.
%   ctx               - (struct) Immutable formatting context.
%
% Outputs:
%   log_data, log_idx - Updated cell buffer and row cursor.
    for k = 1:m
        res = swap_details.results_metric3(k, :);
        i_idx = res{6}; j_idx = res{7};
        is_swap_b = is_pair_in_list(swap_details.metric3_swaps_b, i_idx, j_idx);
        metric1_neutral = ~ctx.all_sig_matrices{1}(i_idx, j_idx) && ~ctx.all_sig_matrices{1}(j_idx, i_idx);
        metric2_neutral = ~ctx.all_sig_matrices{2}(i_idx, j_idx) && ~ctx.all_sig_matrices{2}(j_idx, i_idx);
        is_a_peer_comparison = metric1_neutral && metric2_neutral;
        is_sig = ctx.all_sig_matrices{3}(i_idx, j_idx) || ctx.all_sig_matrices{3}(j_idx, i_idx);
        swap_flag = '0';

        if is_swap_b
            sort_key = 1; swap_flag = '1';
            reason = sprintf(ctx.lang.output.log.reason_m3b, ctx.metric_names{1}, ctx.metric_names{2});
        elseif is_a_peer_comparison
            if is_sig
                [winner, loser] = resolve_winner_loser(ctx.all_sig_matrices{3}, i_idx, j_idx);
                if ctx.point_estimate_ranks(winner) < ctx.point_estimate_ranks(loser)
                    sort_key = 2; reason = ctx.lang.output.log.reason_m3b_correct;
                elseif swap_details.cycle_m3b
                    sort_key = 4; reason = ctx.lang.output.log.reason_m3_cycle;
                else
                    sort_key = 4; reason = ctx.lang.output.log.reason_m3b_no_direct;
                end
            else
                sort_key = 7; reason = sprintf(ctx.lang.output.log.reason_m3b_no_win, ctx.metric_names{3});
            end
        elseif ~metric1_neutral
            % Lexicographic protection: M1 win cannot be overridden by M3.
            sort_key = 5;
            reason = sprintf(ctx.lang.output.log.reason_m3b_no_comp, ctx.metric_names{1});
        else
            % Lexicographic protection: M2 win inside M1-neutral cluster cannot be overridden by M3.
            sort_key = 6;
            reason = sprintf(ctx.lang.output.log.reason_m3b_no_comp, ctx.metric_names{2});
        end
        log_idx = log_idx + 1;
        log_data(log_idx, :) = build_log_row(res, 3, is_sig, swap_flag, reason, sort_key, ctx);
    end
end

function tf = is_pair_in_list(swap_list, i_idx, j_idx)
% IS_PAIR_IN_LIST - Checks whether pair (i, j) appears in either orientation inside swap_list.
% Bidirectional check is needed because swap_list rows are [winner, loser]-oriented, potentially reversed vs results_metric*.
%
% Inputs:
%   swap_list    - [K x 2] double matrix of [winner, loser] dataset index pairs.
%   i_idx, j_idx - (double) Dataset indices to search for regardless of orientation.
%
% Outputs:
%   tf           - (logical) True if [i_idx, j_idx] or [j_idx, i_idx] occurs in swap_list.
    tf = ~isempty(swap_list) && ( ...
        any(all(swap_list == [i_idx, j_idx], 2)) || ...
        any(all(swap_list == [j_idx, i_idx], 2)));
end
