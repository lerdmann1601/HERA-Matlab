function save_sensitivity(results, shared_info, metric_names)
% SAVE_SENSITIVITY - Displays and saves the Borda count sensitivity analysis.
%
% Syntax:
%   HERA.output.save_sensitivity(results, shared_info, metric_names)
%
% Description:
%   If the Borda analysis was performed (permutation of metric orders), this 
%   function outputs the consensus Borda rank and score, alongside the ranks 
%   for each permutation. Saves to a CSV file.
%
% Workflow:
%   1. Skip silently unless borda_results is populated.
%   2. Map permutation indices to local metric labels and compute dynamic column widths.
%   3. Print consensus-sorted sensitivity table to console and export quoted UTF-8 CSV.
%
% Inputs:
%   results      - Struct containing borda_results and permutations.
%   shared_info  - Struct with file paths and general info.
%   metric_names - Cell array of metric names.
%
% Outputs:
%   None (prints to console, saves CSV).
%
% Author: Lukas von Erdmannsdorff

    import HERA.output.format_text

    % Unpack necessary variables
    lang = shared_info.lang;
    num_datasets = shared_info.num_datasets;
    dataset_names = shared_info.dataset_names;
    csv_dir = shared_info.csv_dir;
    ts = shared_info.config.timestamp;
    
    %% Borda Results
    if isfield(results, 'borda_results') && ~isempty(results.borda_results)
        fprintf(['\n' lang.output.sensitivity.header '\n\n']);
        num_perms = size(results.all_permutation_ranks, 2);
        
        % Dynamically calculate column widths
        % Column 1: Borda Rank
        width_borda = max(strlength(lang.output.sensitivity.borda_rank), strlength(sprintf('%d', num_datasets))) + 2; % +2 for padding
        
        % Column 2: Borda Score (%)
        width_score = max(strlength(lang.output.sensitivity.borda_score), strlength('100.0%')) + 2; 
        
        % Column 3: Dataset
        width_dataset = max(strlength(lang.csv.headers.dataset), max(cellfun(@strlength, dataset_names))) + 2;
        
        % Initialize lists for header texts and their widths
        header_parts_list = {lang.output.sensitivity.borda_rank, ...
                             lang.output.sensitivity.borda_score, ...
                             lang.csv.headers.dataset};
        col_widths = zeros(1, 3 + num_perms);
        col_widths(1:3) = [width_borda, width_score, width_dataset];
        
        % Columns 4 to end: Permutations
        perm_header_parts = cell(1, num_perms);
        for p = 1:num_perms
            perm_indices = results.selected_permutations(p, :);
            primary_hierarchy_indices = results.selected_permutations(1, :);
            % This local_indices lookup correctly handles 2 or 3 metrics
            % selected_permutations stores global folder indices while metric_names holds only the selected
            % subset in row-1 order; ismember maps global indices to local 1:M positions.
            [~, local_indices] = ismember(perm_indices, primary_hierarchy_indices);
            perm_names = metric_names(local_indices);
            col_name_full = strjoin(perm_names, ' -> ');
            perm_header_parts{p} = col_name_full;
            % Width is determined by the length of the permutation title or dataset rank digits
            width_perm = max(strlength(col_name_full), strlength(sprintf('%d', num_datasets))) + 2;
            col_widths(3 + p) = width_perm;
        end
        header_parts_list = [header_parts_list, perm_header_parts];
    
        % Prepare header for the CSV file (RFC-4180 quote escaping)
        header_list_csv = cellfun(@(s) ['"' strrep(char(s), '"', '""') '"'], header_parts_list, 'UniformOutput', false);
    
        % Define alignment for each column for console output
        alignments = {'c', 'c', 'l'}; % Borda Rank (c), Borda Score (c), Dataset (l)
        alignments(4:3+num_perms) = {'c'}; % All permutation columns centered
        
        % Output headers to the console using the helper function (all centered)
        header_line = strjoin(arrayfun(@(c) format_text(header_parts_list{c}, col_widths(c), 'c'), 1:numel(header_parts_list), 'UniformOutput', false), ' | ');
        fprintf('%s\n', header_line);
        fprintf('%s\n', repmat('-', 1, strlength(header_line)));
    
        % Prepare filename for the sensitivity report
        [~, fName, fExt] = fileparts(lang.files.sensitivity_details);
        % Strip optional leading '%s_' prefix placeholder shared with localized templates before appending timestamp.
        fName = strrep(fName, '%s_', '');
        csv_filename_sensitivity = fullfile(csv_dir, [fName, '_', ts, fExt]);
        
        try
            % Pre-allocate arrays for table columns
            borda_rank_col = zeros(num_datasets, 1);
            borda_score_col = cell(num_datasets, 1);
            dataset_col = cell(num_datasets, 1);
            perm_cols = zeros(num_datasets, num_perms);
        
            [~, sort_idx_c] = sort(results.borda_results.rank); % Sort by consensus rank
            
            for r_idx = 1:num_datasets
                d_idx = sort_idx_c(r_idx);
                
                % Prepare numeric and string data for table
                borda_rank_col(r_idx) = r_idx;
                borda_score_col{r_idx} = sprintf('%.1f%%', results.borda_results.score(d_idx));
                dataset_col{r_idx} = dataset_names{d_idx};
                
                for p = 1:num_perms
                    perm_cols(r_idx, p) = results.all_permutation_ranks(d_idx, p);
                end
                
                % Format and print the console row using the helper function
                console_row = cell(1, numel(header_parts_list));
                console_row{1} = sprintf('%d', borda_rank_col(r_idx));
                console_row{2} = borda_score_col{r_idx};
                console_row{3} = dataset_col{r_idx};
                for p = 1:num_perms
                    console_row{3 + p} = sprintf('%d', perm_cols(r_idx, p));
                end
                
                row_line_console = strjoin(arrayfun(@(c) format_text(console_row{c}, col_widths(c), alignments{c}), ...
                    1:numel(header_parts_list), 'UniformOutput', false), ' | ');
                fprintf('%s\n', row_line_console);
            end
            
            % Create the valid table
            T = table(borda_rank_col, borda_score_col, dataset_col);
            for p = 1:num_perms
                var_name = sprintf('Perm_%d', p);
                T.(var_name) = perm_cols(:, p);
            end
            
            % Write explicit UTF-8 header (closes file handle before writetable appends)
            % Manual writelines + append avoids MATLAB table VariableNames mangling spaces/punctuation in localized headers.
            writelines(string(strjoin(header_list_csv, ',')), csv_filename_sensitivity);
            
            % Write accelerated data using writetable append
            writetable(T, csv_filename_sensitivity, 'Delimiter', ',', 'WriteMode', 'Append', 'WriteVariableNames', false, 'QuoteStrings', true);
            
            fprintf(['\n' lang.output.files.sensitivity_results_saved '\n'], csv_filename_sensitivity);
    
        catch ME
            fprintf([lang.errors.file_save_error '\n'], ME.message);
        end
    end
end
