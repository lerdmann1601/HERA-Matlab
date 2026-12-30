function save_csv(command, varargin)
% SAVE_CSV - Saves the raw simulation results of the convergence analysis to CSV files.
%
% Syntax:
%   HERA.analysis.convergence.save_csv('config', modes, scenarios, params, out_dir, ts_str)
%   HERA.analysis.convergence.save_csv('results', results, modes, out_dir, ts_str)
%   HERA.analysis.convergence.save_csv(results, modes, out_dir, ts_str)  % Legacy struct-first form
%
% Description:
%   Handles writing configuration setups and raw simulation results to structured CSV files.
%
% Workflow:
%   1. Dispatch 'config', 'results', or legacy struct-first calls to the matching writer helper.
%   2. Write exact UTF-8 CSV headers followed by appended writetable rows (idempotent/crash-safe).
%
% Inputs:
%   command  - (char) Subcommand ('config' or 'results') or legacy results struct array.
%   varargin - Arguments forwarded to save_config_csv or save_results_csv.
%
% Outputs:
%   None (writes CSV files into out_dir).
%
% Author: Lukas von Erdmannsdorff

    if isstruct(command)
        % Backward compatibility for calls without the 'results' string prefix
        save_results_csv(command, varargin{:});
        return;
    end

    switch command
        case 'config'
            save_config_csv(varargin{:});
        case 'results'
            save_results_csv(varargin{:});
        otherwise
            error('HERA:Convergence:UnknownSaveCommand', 'Unknown save_csv command: %s', command);
    end
end

function save_config_csv(modes, scenarios, params, out_dir, ts_str)
    % SAVE_CONFIG_CSV - Exports static Scenarios and Method_Parameters CSV tables once per study folder.
    %
    % Inputs:
    %   modes, scenarios, params - Mode labels, scenario structs, and parameter sweep structs.
    %   out_dir, ts_str          - Destination CSV folder and timestamp suffix.
    % Creates Configuration CSVs (Scenarios & Methods)
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    scenarios_filename = fullfile(out_dir, sprintf('Scenarios_%s.csv', ts_str));
    % Idempotency guard ensures static configuration CSVs are written only once per timestamped folder.
    if ~exist(scenarios_filename, 'file')
        try
            s_fid = fopen(scenarios_filename, 'w', 'n', 'UTF-8');
            if s_fid ~= -1
                cleanSFid = onCleanup(@() fclose(s_fid));
                % Two-phase write (fprintf header + writetable append) preserves exact headers instead of Var1..VarN.
                fprintf(s_fid, 'Index,Scenario_Name,n,Distribution,Data_Summary\n');
                clear cleanSFid;
                
                s_T = cell(length(scenarios), 5);
                for i = 1:length(scenarios)
                    sc = scenarios(i);
                    % Replace embedded commas with semicolons so naive CSV parsers never split text fields.
                    clean_name = strrep(sc.name, ',', ';');
                    clean_dist = strrep(sc.Dist, ',', ';');
                    clean_summary = strrep(sc.DataSummary, ',', ';');
                    s_T(i, :) = {i, clean_name, sc.n, clean_dist, clean_summary};
                end
                writetable(cell2table(s_T), scenarios_filename, 'Delimiter', ',', 'WriteMode', 'Append', 'WriteVariableNames', false, 'QuoteStrings', true);
            end
            
            p_filename = fullfile(out_dir, sprintf('Method_Parameters_%s.csv', ts_str));
            p_fid = fopen(p_filename, 'w', 'n', 'UTF-8');
            if p_fid ~= -1
                cleanPFid = onCleanup(@() fclose(p_fid));
                mode_str = strjoin(modes, ',');
                fprintf(p_fid, 'Metric,Parameter,%s\n', mode_str);
                clear cleanPFid;
                
                param_metrics = {};
                param_structs = {};
                if isfield(params, 'thr')
                    param_metrics{end+1} = 'Bootstrap Thresholds';
                    param_structs{end+1} = params.thr;
                end
                if isfield(params, 'bca')
                    param_metrics{end+1} = 'BCa Confidence Intervals';
                    param_structs{end+1} = params.bca;
                end
                if isfield(params, 'rnk')
                    param_metrics{end+1} = 'Ranking Stability';
                    param_structs{end+1} = params.rnk;
                end
                lbls = {'Trials (n)', 'Smoothing (sm)', 'Streak (st)', 'Tolerance (tol)', 'Step Size (B)', 'B Range'};
                fields = {'n', 'sm', 'st', 'tol', 'step', 'range'};
                
                num_rows = length(param_metrics) * length(lbls);
                num_cols = 2 + length(modes);
                p_T = cell(num_rows, num_cols);
                row_idx = 1;
                
                for m_idx = 1:length(param_metrics)
                    m_name = param_metrics{m_idx};
                    p_cell = param_structs{m_idx};
                    
                    for r = 1:length(lbls)
                        p_T{row_idx, 1} = m_name;
                        p_T{row_idx, 2} = lbls{r};
                        for c = 1:length(p_cell)
                            p_T{row_idx, 2 + c} = format_param_value(p_cell{c}, fields{r});
                        end
                        row_idx = row_idx + 1;
                    end
                end
                writetable(cell2table(p_T), p_filename, 'Delimiter', ',', 'WriteMode', 'Append', 'WriteVariableNames', false, 'QuoteStrings', true);
            end
        catch ME_cfg
            warning('HERA:Convergence:ConfigCsvFailed', 'Could not write configuration CSVs: %s', ME_cfg.message);
        end
    end
end

function save_results_csv(results, modes, out_dir, ts_str)
    % SAVE_RESULTS_CSV - Writes raw per-scenario CSVs and appends aggregated rows to Global_Summary.
    %
    % Inputs:
    %   results - (struct array) Scenario simulation result structs.
    %   modes   - {1 x K} mode name labels.
    %   out_dir - (string) Destination CSV directory.
    %   ts_str  - (string) Timestamp suffix.
    % Writes detailed and aggregated results for each scenario
    arguments
        results (:,1) struct
        modes (1,:) cell
        out_dir (1,1) string
        ts_str (1,1) string
    end

    % Ensure base output directory exists
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    
    % 1. Setup Folders
    % Create a single subfolder for all detailed results
    results_subfolder = fullfile(out_dir, sprintf('Results_%s', ts_str));
    if ~exist(results_subfolder, 'dir'), mkdir(results_subfolder); end
    
    % 2. Create Global Summary CSV (Aggregated)
    % This file will stay in the main CSV folder for easy access
    global_filename = fullfile(out_dir, sprintf('Global_Summary_%s.csv', ts_str));
    
    % Check if file exists to determine if we need a header
    % Append mode lets simulate.m persist each scenario incrementally so partial runs survive crashes.
    write_header = ~exist(global_filename, 'file');
    
    global_fid = fopen(global_filename, 'a', 'n', 'UTF-8'); % Open in Append mode
    can_write_global = (global_fid ~= -1);
    if can_write_global
        cleanGFid = onCleanup(@() fclose(global_fid));
        if write_header
            % Header for Aggregated Data
            fprintf(global_fid, 'Scenario,Metric,Mode,Median_Cliffs_d,Median_Error,IQR_Error,Error_Q1,Error_Q3,CI95_Lower,CI95_Upper,Min_Error,Max_Error,Median_Cost_B,IQR_Cost_B,Cost_Q1,Cost_Q3,Cost_CI95_Lower,Cost_CI95_Upper,Min_Cost,Max_Cost,Failure_Rate_Percent\n');
        end
        clear cleanGFid;
    else
        warning('HERA:Convergence:FileOpenFailed', 'Could not create/open Global Summary CSV: %s', global_filename);
    end

    % Check across ALL scenarios (including 100%-failure methods where err is NaN but fail is true)
    [metric_names, metric_fields] = detect_active_metrics(results);
    used_safe_names = repmat({''}, 1, length(results));
    try
        % Iterate over each scenario
        for s = 1:length(results)
            sc = results(s);
            
            % Reuse precomputed unique safe_name when available (preserves collision disambiguation across
            % incremental per-scenario calls), falling back to local sanitization for direct callers.
            if isfield(sc, 'safe_name') && ~isempty(sc.safe_name)
                safe_name = char(string(sc.safe_name));
            else
                safe_name = regexprep(char(string(sc.name)), '[^a-zA-Z0-9]+', '_');
                safe_name = regexprep(safe_name, '^_|_$', '');
                if isempty(safe_name)
                    safe_name = sprintf('Scenario_%d', s);
                end
            end
            if ismember(safe_name, used_safe_names(1:s-1))
                safe_name = sprintf('%s_%d', safe_name, s);
            end
            used_safe_names{s} = safe_name;
            
            % Scenario Filename (Saved in the Results_timestamp subfolder)
            filename = fullfile(results_subfolder, sprintf('%s_%s.csv', safe_name, ts_str));
            
            fileID = fopen(filename, 'w', 'n', 'UTF-8');
            if fileID == -1
                warning('HERA:Convergence:FileOpenFailed', 'Could not open file for writing: %s', filename);
                continue;
            end
            cleanRFid = onCleanup(@() fclose(fileID));

            % Write Header for Detailed Scenario File (Raw Data)
            fprintf(fileID, 'SimID,Metric,Mode,Error,Cost,Fail\n');
            clear cleanRFid;
            
            % Iterate over each metric type
            for m_id = 1:length(metric_fields)
                field = metric_fields{m_id};
                m_name = metric_names{m_id};
                
                % Get data matrices: [Sims x Modes]
                err_mat = sc.(field).err;
                cost_mat = sc.(field).cost;
                fail_mat = sc.(field).fail;
                
                [n_sims, n_modes] = size(err_mat);
                
                % Process each mode
                for mode_idx = 1:n_modes
                    % Map mode index to name
                    if mode_idx <= length(modes)
                        mode_name = modes{mode_idx};
                    else
                        mode_name = sprintf('Mode_%d', mode_idx);
                    end
                    
                    % --- A. Write Raw Data to Scenario File ---
                    t_T_raw = cell(n_sims, 6);
                    for sim_idx = 1:n_sims
                        val_err = err_mat(sim_idx, mode_idx);
                        val_cost = cost_mat(sim_idx, mode_idx);
                        val_fail = fail_mat(sim_idx, mode_idx);
                        
                        % Round errors/Cliff's d to 4 decimals and B-step costs/failure rates to 1 decimal for clean CSV readability.
                        t_T_raw(sim_idx, :) = {sim_idx, m_name, mode_name, round(val_err, 4), val_cost, val_fail};
                    end
                    writetable(cell2table(t_T_raw), filename, 'Delimiter', ',', 'WriteMode', 'Append', 'WriteVariableNames', false, 'QuoteStrings', true);
                    
                    % --- B. Calculate & Write Aggregated Stats to Global Summary ---
                    if can_write_global
                        e_stats = summarize_vector_stats(err_mat(:, mode_idx));
                        c_stats = summarize_vector_stats(cost_mat(:, mode_idx));
                        fail_rate = (sum(fail_mat(:, mode_idx)) / n_sims) * 100;

                        row_data = {safe_name, m_name, mode_name, round(sc.eff_median, 4), ...
                            round(e_stats.median, 4), round(e_stats.iqr, 4), round(e_stats.q1, 4), ...
                            round(e_stats.q3, 4), round(e_stats.ci_lower, 4), round(e_stats.ci_upper, 4), ...
                            round(e_stats.min, 4), round(e_stats.max, 4), ...
                            round(c_stats.median, 1), round(c_stats.iqr, 1), round(c_stats.q1, 1), ...
                            round(c_stats.q3, 1), round(c_stats.ci_lower, 1), round(c_stats.ci_upper, 1), ...
                            round(c_stats.min, 1), round(c_stats.max, 1), round(fail_rate, 1)};
                        writetable(cell2table(row_data), global_filename, 'Delimiter', ',', 'WriteMode', 'Append', 'WriteVariableNames', false, 'QuoteStrings', true);
                    end
                end
            end
        end
        
    catch ME
        fprintf('Error saving CSV results: %s\n', ME.message);
    end
end
