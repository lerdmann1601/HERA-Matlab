function save_bca_table(z0_d_all, a_d_all, z0_r_all, a_r_all, metric_names, lang, num_pairs, csv_dir, ts, quiet_mode, write_csv)
% SAVE_BCA_TABLE - Displays and saves the BCa correction factors table.
%
% Syntax:
%   HERA.output.save_bca_table(z0_d_all, a_d_all, z0_r_all, a_r_all, metric_names, lang, num_pairs, csv_dir, ts)
%   HERA.output.save_bca_table(..., quiet_mode, write_csv)
%
% Description:
%   Prints a structured table of BCa correction factors (Bias z0, Skewness a)
%   to the console and saves the data to a CSV file.
%
% Workflow:
%   1. Resolve optional quiet_mode and write_csv flags.
%   2. Format and print per-metric BCa factor summaries (median, mean, min, max) to console.
%   3. Write quoted UTF-8 CSV header and append formatted summary rows when write_csv is true.
%
% Inputs:
%   z0_d_all     - Bias correction factors for Cliff's Delta.
%   a_d_all      - Skewness correction factors for Cliff's Delta.
%   z0_r_all     - Bias correction factors for Relative Difference.
%   a_r_all      - Skewness correction factors for Relative Difference.
%   metric_names - Cell array of metric names.
%   lang         - Language structure for text output.
%   num_pairs    - Number of pairs in the analysis.
%   csv_dir      - Directory to save the CSV file.
%   ts           - Timestamp string for the filename.
%   quiet_mode   - (Optional) Logical flag to suppress console output (default: false).
%   write_csv    - (Optional) Logical flag to write the CSV file (default: true).
%
% Outputs:
%   None (prints summary tables to console and writes BCa factors CSV file when write_csv is true).
%
% Author: Lukas von Erdmannsdorff

    if nargin < 10 || isempty(quiet_mode)
        quiet_mode = false;
    end
    if nargin < 11 || isempty(write_csv)
        write_csv = true;
    end

    num_metrics = numel(metric_names);

    %% Console Output
    % Prints a formatted table with the summarized correction factors to the console.
    if ~quiet_mode
        fprintf(lang.bca.correction_factors.header, num_pairs);

        % Define headers and prepare for dynamic formatting.
        header_parts = {lang.bca.correction_factors.factor, lang.csv.headers.median, lang.csv.headers.mean, lang.csv.headers.min, lang.csv.headers.max};
        alignments = {'l', 'c', 'c', 'c', 'c'}; % First column left, others centered.

        for metric_idx = 1:num_metrics
            fprintf('\n%s:\n', metric_names{metric_idx});

            % Collect and format all data for this metric into a cell array.
            z0_d = z0_d_all(:, metric_idx);
            a_d = a_d_all(:, metric_idx);
            z0_r = z0_r_all(:, metric_idx);
            a_r = a_r_all(:, metric_idx);

            table_data = cell(4, numel(header_parts));
            table_data(1, :) = [{lang.bca.correction_factors.bias_delta}, format_factor_stats(z0_d)];
            table_data(2, :) = [{lang.bca.correction_factors.skew_delta}, format_factor_stats(a_d)];
            table_data(3, :) = [{lang.bca.correction_factors.bias_rel},   format_factor_stats(z0_r)];
            table_data(4, :) = [{lang.bca.correction_factors.skew_rel},   format_factor_stats(a_r)];

            print_formatted_table(header_parts, table_data, alignments);
        end
    end

    %% CSV Output
    % Save BCa factors as a CSV file
    if ~write_csv
        return;
    end
    if ~quiet_mode
        fprintf(['\n' lang.bca.saving_csv '\n']);
    end
    [~, fName, fExt] = fileparts(lang.files.bca_factors);
    % Strip optional leading '%s_' prefix placeholder shared with localized templates before appending timestamp.
    fName = strrep(fName, '%s_', ''); 
    csv_filename = fullfile(csv_dir, [fName, '_', ts, fExt]);

    try
        % Header for the CSV file
        header = {lang.csv.headers.metric, lang.csv.headers.effect_size, lang.csv.headers.correction_factor, ...
                  lang.csv.headers.median, lang.csv.headers.mean, ...
                  lang.csv.headers.min, lang.csv.headers.max};
        % Write the quoted UTF-8 header using comma delimiter (matching the numeric rows below)
        % Manual writelines + append avoids MATLAB table VariableNames mangling spaces/punctuation in localized headers.
        header_quoted = cellfun(@(c) ['"' strrep(char(c), '"', '""') '"'], header, 'UniformOutput', false);
        writelines(string(strjoin(header_quoted, ',')), csv_filename);
        
        % Pre-allocate cell array for string formatting
        num_rows = numel(metric_names) * 4;
        export_cells = cell(num_rows, 7);
        row_idx = 1;
        
        % Loop over all metrics to prepare data
        for metric_idx = 1:numel(metric_names)
            metric_name = metric_names{metric_idx};
            
            z0_d = z0_d_all(:, metric_idx);
            a_d  = a_d_all(:, metric_idx);
            z0_r = z0_r_all(:, metric_idx);
            a_r  = a_r_all(:, metric_idx);
            
            export_cells(row_idx, :) = [{metric_name, lang.output.tables.cliffs_delta_full, lang.bca.correction_factors.bias}, format_factor_stats(z0_d)];
            row_idx = row_idx + 1;
            export_cells(row_idx, :) = [{metric_name, lang.output.tables.cliffs_delta_full, lang.bca.correction_factors.skew}, format_factor_stats(a_d)];
            row_idx = row_idx + 1;
            export_cells(row_idx, :) = [{metric_name, lang.output.tables.rel_diff_full, lang.bca.correction_factors.bias}, format_factor_stats(z0_r)];
            row_idx = row_idx + 1;
            export_cells(row_idx, :) = [{metric_name, lang.output.tables.rel_diff_full, lang.bca.correction_factors.skew}, format_factor_stats(a_r)];
            row_idx = row_idx + 1;
        end
        
        % Create table and write to CSV
        T = cell2table(export_cells);
        writetable(T, csv_filename, 'Delimiter', ',', 'WriteMode', 'Append', 'WriteVariableNames', false, 'QuoteStrings', true);
        
        if ~quiet_mode
            fprintf([lang.bca.csv_saved '\n'], csv_filename);
        end

    catch ME
        if ~quiet_mode
            fprintf([lang.errors.file_save_error '\n'], ME.message);
        end
    end
end

function stats_cells = format_factor_stats(vec)
% FORMAT_FACTOR_STATS - Formats [median, mean, min, max] summary strings with explicit sign formatting.
% Uses 'omitnan' so degenerate zero-variance pairs (NaN z0/a) do not turn the whole metric summary into NaN.
%
% Inputs:
%   vec         - (double vector) Bias-correction (z0) or acceleration (a) values.
%
% Outputs:
%   stats_cells - {1 x 4} cellstr of formatted median, mean, min, and max strings.
    stats_cells = { ...
        sprintf('%+.3f', median(vec, 'omitnan')), ...
        sprintf('%+.3f', mean(vec, 'omitnan')), ...
        sprintf('%+.3f', min(vec, [], 'omitnan')), ...
        sprintf('%+.3f', max(vec, [], 'omitnan'))};
end

function print_formatted_table(header_parts, table_data, alignments)
% PRINT_FORMATTED_TABLE - Prints an ASCII table with dynamic column widths and specified alignments.
%
% Inputs:
%   header_parts - {1 x C} cell array of header strings.
%   table_data   - {R x C} cell array of formatted row strings.
%   alignments   - {1 x C} alignment specs ('l', 'c', 'r') applied to both headers and data rows.
    num_cols = numel(header_parts);
    col_widths = cellfun(@strlength, header_parts);
    for r = 1:size(table_data, 1)
        for c = 1:num_cols
            col_widths(c) = max(col_widths(c), strlength(table_data{r, c}));
        end
    end
    col_widths = col_widths + 2; % Add 2 spaces for padding.
    header_line = strjoin(arrayfun(@(c) HERA.output.format_text(header_parts{c}, col_widths(c), alignments{c}), 1:num_cols, 'UniformOutput', false), '|');
    fprintf('%s\n', header_line);
    fprintf('%s\n', repmat('-', 1, strlength(header_line)));
    for r = 1:size(table_data, 1)
        row_line = strjoin(arrayfun(@(c) HERA.output.format_text(table_data{r, c}, col_widths(c), alignments{c}), 1:num_cols, 'UniformOutput', false), '|');
        fprintf('%s\n', row_line);
    end
    fprintf('%s\n', repmat('-', 1, strlength(header_line)));
end
