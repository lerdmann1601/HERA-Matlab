function save_ranking_table(final_bootstrap_ranks, final_rank, dataset_names, selected_B_final, lang, csv_dir, ts, quiet_mode, write_csv)
% SAVE_RANKING_TABLE - Displays and saves the bootstrap ranking distribution.
%
% Syntax:
%   HERA.output.save_ranking_table(final_bootstrap_ranks, final_rank, dataset_names, selected_B_final, lang, csv_dir, ts)
%   HERA.output.save_ranking_table(..., quiet_mode, write_csv)
%
% Description:
%   Prints the distribution of bootstrap ranks for each dataset to the console
%   and saves the detailed stats to a CSV file.
%
% Workflow:
%   1. Resolve optional quiet_mode and write_csv flags.
%   2. Compute per-dataset rank frequencies sorted by final_rank and print ASCII summary table.
%   3. Write quoted UTF-8 CSV header and append one row per observed (dataset, bootstrap_rank) pair.
%
% Inputs:
%   final_bootstrap_ranks - [num_datasets x B] matrix of rank distributions.
%   final_rank            - Vector of primary ranking for sorting output.
%   dataset_names         - Cell array of dataset names.
%   selected_B_final      - Number of bootstrap samples.
%   lang                  - Language structure.
%   csv_dir               - Directory to save the CSV file.
%   ts                    - Timestamp string.
%   quiet_mode            - (Optional) Logical flag to suppress console output (default: false).
%   write_csv             - (Optional) Logical flag to write the CSV file (default: true).
%
% Outputs:
%   None (prints rank distribution table to console and writes CSV file when write_csv is true).
%
% Author: Lukas von Erdmannsdorff

    import HERA.output.format_text

    if nargin < 8 || isempty(quiet_mode)
        quiet_mode = false;
    end
    if nargin < 9 || isempty(write_csv)
        write_csv = true;
    end

    num_datasets_b = length(dataset_names);
    
    %% Console Output
    % This section calculates the rank distribution and prints a formatted table to the console, sorted by the final rank.
    if ~quiet_mode
        fprintf(lang.ranking.distribution_header, selected_B_final);

        % Get the sorting order based on the final rank
        [~, sort_idx] = sort(final_rank);

        % Define headers and prepare for dynamic formatting
        header_parts = {lang.ranking.table_rank, lang.ranking.table_dataset, lang.ranking.table_dist};
        alignments = {'c', 'l', 'l'}; % Center, Left, Left
        table_data = cell(num_datasets_b, 3);

        % Loop over datasets in the order of their final rank
        for i_sorted = 1:num_datasets_b
            i = sort_idx(i_sorted); % Get the original index
            
            % Get corresponding data
            current_final_rank = final_rank(i);
            dataset_name = dataset_names{i};
            rank_data = final_bootstrap_ranks(i, :);
            rank_data = rank_data(isfinite(rank_data));

            % Calculate the counts and percentages of unique finite ranks
            if isempty(rank_data)
                distribution_string = '';
            else
                [unique_ranks, ~, group_idx] = unique(rank_data);
                counts = accumarray(group_idx, 1);
                percentages = (counts / numel(rank_data)) * 100;

                % Create the compact distribution string (e.g., "1: 70.0%, 2: 30.0%")
                dist_parts = cell(1, numel(unique_ranks));
                for j = 1:numel(unique_ranks)
                    dist_parts{j} = sprintf('%d: %.1f%%', unique_ranks(j), percentages(j));
                end
                distribution_string = strjoin(dist_parts, ', ');
            end
            
            % Store data for the table row
            table_data(i_sorted, :) = {sprintf('%d', current_final_rank), dataset_name, distribution_string};
        end

        % Calculate dynamic column widths based on content
        col_widths = cellfun(@strlength, header_parts);
        for r = 1:size(table_data, 1)
            for c = 1:size(table_data, 2)
                col_widths(c) = max(col_widths(c), strlength(table_data{r, c}));
            end
        end
        col_widths = col_widths + 2; % Add 2 spaces for padding

        % Create the header row
        header_line_parts = arrayfun(@(c) format_text(header_parts{c}, col_widths(c), alignments{c}), 1:numel(header_parts), 'UniformOutput', false);
        header_line = ['|' strjoin(header_line_parts, '|')];

        % Create the external continuous separator 
        % Its length must match the total width of the other table rows.
        total_width = strlength(header_line);
        external_separator_line = repmat('-', 1, total_width);

        % Print the formatted table
        fprintf('%s\n', header_line);
        fprintf('%s\n', external_separator_line); % Print continuous separator under header

        % Print the table content
        for r = 1:size(table_data, 1)
            row_line_parts = arrayfun(@(c) format_text(table_data{r, c}, col_widths(c), alignments{c}), 1:numel(header_parts), 'UniformOutput', false);
            % Create the data row 
            row_line = ['|' strjoin(row_line_parts, '|')];
            fprintf('%s\n', row_line);
            
            % Use the continuous external separator *between* data rows
            if r < size(table_data, 1)
                fprintf('%s\n', external_separator_line);
            end
        end
        fprintf('%s\n', external_separator_line); % Print continuous bottom border
    end

    %% CSV Output
    % This section calculates the frequency of each rank for each dataset from bootstrap analysis and saves it to a CSV file.
    if ~write_csv
        return;
    end

    % Inform the user about the CSV saving process.
    if ~quiet_mode
        fprintf(['\n' lang.ranking.saving_csv '\n']);
    end
    % Define the output filename.
    [~, fName, fExt] = fileparts(lang.files.bootstrap_rank_csv);
    % Strip optional leading '%s_' prefix placeholder shared with localized templates before appending timestamp.
    fName = strrep(fName, '%s_', '');
    csv_filename = fullfile(csv_dir, [fName, '_', ts, fExt]);

    try
        % Write the quoted UTF-8 header row to the CSV file.
        header = {lang.ranking.table_rank, ...         
                  lang.ranking.table_dataset, ...       
                  lang.ranking.csv_bootstrap_rank, ...  
                  lang.ranking.csv_frequency_percent, ... 
                  lang.ranking.csv_frequency_count};     
        
        % Write the header using comma as delimiter (to match the data writetable below)
        % Manual writelines + append avoids MATLAB table VariableNames mangling spaces/punctuation in localized headers.
        header_quoted = cellfun(@(c) ['"' strrep(char(c), '"', '""') '"'], header, 'UniformOutput', false);
        writelines(string(strjoin(header_quoted, ',')), csv_filename);
        
        % Get the sorting order based on the final rank
        [~, sort_idx] = sort(final_rank);

        % Calculate how many total rows we will have to pre-allocate
        total_rows = 0;
        for i_sorted = 1:num_datasets_b
            i = sort_idx(i_sorted);
            rank_data = final_bootstrap_ranks(i, :);
            rank_data = rank_data(isfinite(rank_data));
            if ~isempty(rank_data)
                total_rows = total_rows + numel(unique(rank_data));
            end
        end
        
        % Pre-allocate arrays for table columns
        rank_col = zeros(total_rows, 1);
        dataset_col = cell(total_rows, 1);
        bootstrap_rank_col = zeros(total_rows, 1);
        freq_percent_col = zeros(total_rows, 1);
        freq_count_col = zeros(total_rows, 1);
        
        row_idx = 1;
        % Loop over each dataset in the order of their final rank
        for i_sorted = 1:num_datasets_b
            i = sort_idx(i_sorted); % Get the original index
            
            % Get the corresponding final rank and dataset name.
            current_final_rank = final_rank(i);
            dataset_name = dataset_names{i};
            
            % Get all finite bootstrap ranks for the current dataset.
            rank_data = final_bootstrap_ranks(i, :);
            rank_data = rank_data(isfinite(rank_data));
            if isempty(rank_data)
                continue;
            end

            % Calculate the counts of unique ranks.
            [unique_ranks, ~, group_idx] = unique(rank_data);
            counts = accumarray(group_idx, 1);

            % Convert counts to percentages over finite draws.
            percentages = (counts / numel(rank_data)) * 100;
            
            % Store one row in the arrays for each observed rank.
            for j = 1:numel(unique_ranks)
                rank_col(row_idx) = current_final_rank;
                dataset_col{row_idx} = dataset_name;
                bootstrap_rank_col(row_idx) = unique_ranks(j);
                freq_percent_col(row_idx) = round(percentages(j), 2); % Match the %.2f formatting
                freq_count_col(row_idx) = counts(j);
                row_idx = row_idx + 1;
            end
        end
        
        % Create table
        T = table(rank_col, dataset_col, bootstrap_rank_col, freq_percent_col, freq_count_col);
        
        % Write to CSV using writetable
        writetable(T, csv_filename, 'Delimiter', ',', 'WriteMode', 'Append', 'WriteVariableNames', false, 'QuoteStrings', true);
        
        if ~quiet_mode
            fprintf([lang.ranking.csv_saved '\n'], csv_filename);
        end
        
    catch ME
        % In case of an error (e.g., file permissions), report failure.
        if ~quiet_mode
            fprintf([lang.errors.save_bootstrap_rank_error '\n'], ME.message);
        end
    end
end
