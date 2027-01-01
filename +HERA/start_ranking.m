function start_ranking(varargin)
% START_RANKING - Interactive script to configure and start the ranking.
%
% Syntax:
%   HERA.start_ranking()                                    1. Interactive Mode
%   HERA.start_ranking('configFile', 'path/to/config.json') 2. Batch/Server Mode
%   HERA.start_ranking('runtest', 'true')                                   3. Unit Test Mode (Default Log Path)
%   HERA.start_ranking('runtest', 'true', 'logPath', 'interactive')         4. Unit Test Mode (Select Log Path Interactively)
%   HERA.start_ranking('runtest', 'true', 'logPath', 'path/to/log')         5. Unit Test Mode (Custom Log Path)
%   HERA.start_ranking('convergence', 'true')                               6. Convergence Analysis (Default Log Path)
%   HERA.start_ranking('convergence', 'true', 'logPath', 'interactive')     7. Convergence Analysis (Select Log Path Interactively)
%   HERA.start_ranking('convergence', 'true', 'logPath', 'path/to/log')     8. Convergence Analysis (Custom Log Path)
%   HERA.start_ranking('convergence', 'true', 'sims', 50)                   9. Convergence Analysis (Custom Sims)
%   HERA.start_ranking('convergence', 'path/to/config.json')                10. Convergence Analysis (JSON Config Mode)
%   HERA.start_ranking('prepare', 'true')                                   11. Multi-Metric Data Preparation (Interactive CLI)
%   HERA.start_ranking('prepare', 'path/to/prepare_config.json')            12. Multi-Metric Data Preparation (JSON Batch Mode)
%   HERA.start_ranking('multitask', 'true')                                 13. Multi-Task Aggregation (Interactive CLI)
%   HERA.start_ranking('multitask', 'path/to/multitask_config.json')        14. Multi-Task Aggregation (JSON Batch Mode)

% Description:
%   This function serves as the primary interface for configuring and starting the ranking process.
%   In interactive mode, it guides the user through all necessary settings. 
%   Alternatively, a configuration file can be provided to start the analysis non-interactively (e.g., on a server).
%   All settings are collected in a structure and passed to the main function 'run_ranking.m'.
%
%   It supports five operation modes:
%
%   1. Interactive:          Guides the user through settings via CLI prompts (default).
%   2. Config File:          Loads settings from a JSON file for automated runs.
%   3. Unit Tests:           Triggers the HERA validation suite ('runtest', 'true').
%   4. Convergence Analysis: Runs Monte Carlo bootstrap validation ('convergence', 'true' | '*.json').
%   5. Data Preparation:     Runs multi-metric preprocessing for Stage 1 'M1' ('prepare', 'true' | '*.json').
%   6. Multi-Task Aggregation: Aggregates T >= 2 independent HERA tasks ('multitask', 'true' | '*.json').
%
% Workflow:
%   1.  Interactive Mode Initialization: Defines default configuration parameters in a central helper function.
%
%   2.  Mode Selection: Offers a quick start (uses defaults), manual configuration, or loading an existing configuration file.
%
%   3.  Manual Configuration (optional): Guides the user through all detailed settings.
%       - Reproducibility: Option to use a fixed seed for the random number generator (RNG) for repeatable results.
%       - Parallel Processing: Sets the number of CPU cores to use for calculations ('auto' or a specific number).
%       - Bootstrap Method: For three separate analysis (thresholds, confidence intervals, rank stability), the user can choose
%                           Manual: A fixed number of bootstrap samples (B-value).
%                           Automatic: A convergence search (robust or simple) to find a stable B-value automatically.
%                           System: Automatic or manual tuning of RAM targets and parallelization thresholds.
%
%   4.  Data Selection:
%       - Selects the file type of the metric data (.csv or .xlsx).
%       - Loads all metric files from a user-selected folder.
%       - Selects the number of metrics (1, 2, or 3) for the hierarchy.
%       - Defines the primary hierarchical order of the selected metrics.
%       - Selects the ranking logic (e.g., M1+M2 or M1+M3A) if 2 metrics are chosen.
%
%   5.  Additional Analyses Configuration:
%       - Sensitivity Analysis:
%         If enabled (only for >= 2 metrics), the user can select which alternative metric hierarchies should be analyzed.
%       - Power Analysis:
%         If enabled, the user specifies the number of simulations for the post-hoc power analysis.
%
%   6.  Statistical Parameters:
%       - Adjusts the significance level (alpha values) individually for each metric in the hierarchy.
%       - Sets the confidence level for the confidence interval calculations.
%
%   7.  Graphics & Output:
%       - Selects the graphical theme for all plots ('light', 'dark', 'colourblind light', or 'colourblind dark').
%       - Report & Plot Generation: Option to enable/disable the creation of PDF reports
%         and all graphic plots ('create_reports'), including convergence plots.
%         Disabling this puts the tool in "Data-Only Mode" (faster execution,
%         only JSON/CSV data and log files are saved).
%       - Defines the main output folder where all results will be saved.
%       - Offers to save the current settings as a reusable .json configuration file.
%
%   8.  Final Review & Start:
%       - Displays a complete summary of all chosen settings for a final check.
%       - Prompts the user to start the analysis, restart the configuration, or abort the process.
%       - Calls the main function 'run_ranking.m' with the final configuration structure.
%
% Inputs:
%   The function can receive optional input arguments to control it non-interactively.
%   This is useful for automated calls, e.g., from the terminal.
%
%   'configFile'     - (char/string) Optional path to a .json file containing the 'userInput' structure.
%                      Skips interactive prompts and starts the ranking analysis directly.
%   'runtest'        - (char/string) Set to 'true' to run the automated validation suite.
%   'logPath'        - (char/string) Optional output folder (or 'interactive') for test/convergence logs.
%   'convergence'    - (char/string) Set to 'true' or pass a .json config path to run convergence analysis.
%   'sims'           - (int) Optional simulations per scenario for convergence analysis (default: 15).
%   'prepare'        - (char/string) Set to 'true' for interactive preprocessing or pass a .json config path.
%   'multitask'      - (char/string) Set to 'true' for interactive multi-task wizard or pass a .json config path.
%   'exitOnComplete' - (logical) Call quit() on batch completion (default: isdeployed; false under Python).
%
% Outputs:
%   The function has no direct return values. Its purpose is to configure and start the ranking process.
%
% Example for creating a configuration file for non-interactive mode:
%   The script can be run without interactive prompts by providing a .json configuration file.
%   This is ideal for automated or server-based analysis.
%
%   Method 1 for Non-Matlab Users (Creating the JSON file manually):
%   Create a plain text file with a .json extension (e.g., 'my_analysis.json') using any text editor.
%   The file must contain a 'userInput' object with the following minimal required fields.
%   The script will automatically fill in all other missing options with default values.
%
%   Minimal example for a .json file:
%   {
%     "userInput": {
%       "folderPath": "C:\\Data\\My_Study",
%       "fileType": ".csv",
%       "metric_names": [
%         "Metric 1",
%         "Metric 2",
%         "Metric 3"
%       ],
%       "ranking_mode": "M1_M2_M3",
%       "output_dir": "C:\\Results\\My_Study"
%     }
%   }
%
%   Important:
%   - In JSON, Windows paths must use double backslashes (\\). macOS/Linux paths use single forward slashes (/).
%   - 'metric_names' defines the hierarchical order of the analysis.
%   - 'ranking_mode' must be specified ('M1', 'M1_M2', 'M1_M3A', 'M1_M3B', 'M1_M2_M3', 'M1_M3B_M3B', 'M1_POOLED') and must match the number of metrics.
%
%   You can optionally add more settings to override the defaults. For example:
%   {
%     "userInput": {
%       "folderPath": "C:\\Data\\My_Study",
%       "fileType": ".csv",
%       "metric_names": [ "Metric 1", "Metric 2" ],
%       "ranking_mode": "M1_M2",
%       "output_dir": "C:\\Results\\My_Study",
%       "reproducible": true,
%       "seed": 42,
%       "plot_theme": "dark"
%     }
%   }
%
%   Method 2 for Matlab Users (Creating the JSON file programmatically):
%
%   % 1. Create the main structure
%   userInput = struct();
%
%   % 2. Fill the necessary fields
%   userInput.folderPath   = 'C:\Data\My_Study'; % Use your path
%   userInput.fileType     = '.csv';
%   userInput.metric_names = {'Metric 1', 'Metric 2'}; % Note the order!
%   userInput.ranking_mode = 'M1_M2'; % Must match metric_names
%   userInput.output_dir   = 'C:\Results\My_Study'; % Use your path
%
%   % 3. Optionally add more settings to override defaults
%   userInput.reproducible = true;
%   userInput.seed = 42;
%   userInput.run_power_analysis = true;
%   userInput.plot_theme = 'dark';
%
%   % 4. Save the structure in a .json file
%   data_to_save = struct('userInput', userInput); % Wrap in a struct for compatibility
%   json_text = jsonencode(data_to_save, 'PrettyPrint', true);
%   fid = fopen('C:\Configs\my_analysis.json', 'w');
%   fprintf(fid, '%s', json_text);
%   fclose(fid);
%
% Author: Lukas von Erdmannsdorff
         
% Import the HERA namespace to find internal functions
import HERA.*
import HERA.start.MainConfig
import HERA.start.DataSelection
import HERA.start.Statistics
import HERA.start.Summary
import HERA.start.ConfigValidator
import HERA.start.Utils
% Load the language file containing all user-facing strings.
lang = Utils.language_code('en');

% HERA Dependency Check
% (Only check in MATLAB environment; Runtime has them bundled)
if ~isdeployed
    required_toolboxes = {'Statistics and Machine Learning Toolbox', 'Parallel Computing Toolbox'};
    installed_ver = ver;
    installed_toolboxes = {installed_ver.Name};
    missing_toolboxes = required_toolboxes(~ismember(required_toolboxes, installed_toolboxes));

    if ~isempty(missing_toolboxes)
        error_msg = sprintf(lang.load_data.toolboxes_missing_header);
        for i = 1:length(missing_toolboxes)
            error_msg = sprintf('%s - %s\n', error_msg, missing_toolboxes{i});
        end
        error('HERA:StartRanking:MissingToolboxes', ['%s' lang.load_data.toolboxes_install_instruction], error_msg);
    end
end

% Check if the function is called directly with a 'userInput' struct.
if nargin == 1 && isstruct(varargin{1})
    run_ranking(varargin{1});
    return;
else
    % Parse optional command-line arguments using a local helper with arguments block
    args = parse_args(lang, varargin{:});

    %% Batch/Server Mode
    % If a configuration file is provided, load it and start the analysis non-interactively.
    if args.configFile ~= ""
        % Check if the specified configuration file exists.
        if exist(args.configFile, 'file')
            fprintf([lang.start_ranking.loading_config_file '\n'], args.configFile);
            try
                % Read the entire content of the JSON file into a string.
                json_text = fileread(args.configFile); 
                % Decode the JSON string into a MATLAB structure.
                loadedData = jsondecode(json_text);            
                % Check if the loaded data contains a scalar 'userInput' struct.
                if isstruct(loadedData) && isscalar(loadedData) && isfield(loadedData, 'userInput') ...
                        && isstruct(loadedData.userInput) && isscalar(loadedData.userInput)
                    raw_ui = loadedData.userInput;
                    % Migrate legacy split-brain nested 'config' fields before fill_defaults and strip .config.
                    if isfield(raw_ui, 'config')
                        if isstruct(raw_ui.config) && isscalar(raw_ui.config)
                            target_fields = {'manual_B_thr', 'bootstrap_thresholds', ...
                                             'manual_B_ci', 'bootstrap_ci', ...
                                             'manual_B_rank', 'bootstrap_ranks', ...
                                             'fixed_d_thresh', 'fixed_rel_thresh', 'fixed_rel_sem_cap', ...
                                             'ci_level', 'alphas'};
                            for lf_idx = 1:numel(target_fields)
                                tf = target_fields{lf_idx};
                                if isfield(raw_ui.config, tf)
                                    raw_ui.(tf) = raw_ui.config.(tf);
                                end
                            end
                        end
                        raw_ui = rmfield(raw_ui, 'config');
                    end
                    % Load defaults from central library
                    userInput_defaults = HERA.default();
                    % Merge the loaded settings with the defaults, filling in any missing fields.
                    userInput = Utils.fill_defaults(raw_ui, userInput_defaults);
                    
                    % Verify that essential paths, fileType, and metric names are not empty.
                    if isempty(userInput.folderPath) || isempty(userInput.fileType) || isempty(userInput.metric_names) || isempty(userInput.output_dir) || isempty(userInput.ranking_mode)
                        fprintf(['\n' lang.errors.missing_critical_batch '\n']);
                        error('HERA:StartRanking:IncompleteConfig', '%s', lang.errors.batch_config_incomplete);
                    end
                    try
                        userInput.available_metrics = Utils.list_metric_files(userInput.folderPath, userInput.fileType);
                    catch ME_term
                        fprintf([lang.errors.metrics_read_error '\n'], userInput.folderPath, ME_term.message);
                        userInput.available_metrics = {}; 
                    end
                    fprintf([lang.start_ranking.batch_defaults_filled '\n']);
                    
                    % Sanitize configuration to ensure data integrity.
                    % Also handles string-to-number conversion for manual entries and marks non-interactive execution.
                    userInput = Utils.clean_struct(userInput);
                    userInput.non_interactive = true;
                else
                    % Error if the JSON file is not structured correctly.
                    fprintf('%s\n', lang.errors.invalid_config_file);
                    error('HERA:StartRanking:InvalidConfig', lang.errors.invalid_config_missing_field, args.configFile);
                end
            catch ME
                % Display load error and propagate so batch/Python callers detect failure cleanly.
                fprintf([lang.errors.load_error '\n'], ME.message);
                if args.exitOnComplete
                    quit(1);
                else
                    rethrow(ME);
                end
            end
            try
                % Run the analysis separately so runtime errors are never mislabeled as config load errors.
                run_ranking(userInput);
            catch ME
                fprintf('%s\n', lang.errors.analysis_aborted);
                fprintf('%s: %s\n', lang.errors.error_message, ME.message);
                if args.exitOnComplete
                    quit(1);
                else
                    rethrow(ME);
                end
            end
        else
            % Error if the specified file path is invalid.
            fprintf([lang.errors.config_file_not_found '\n'], args.configFile);
            if args.exitOnComplete
                quit(1);
            else
                error('HERA:StartRanking:ConfigNotFound', lang.errors.config_file_not_found, args.configFile);
            end
        end
        return; % Exit the script after non-interactive execution.
    end

    %% Unit Test Mode
    % Check if the 'runtest' flag is set 
    if args.runtest ~= ""
        rt_arg = strtrim(args.runtest);
        if any(strcmpi(rt_arg, ["false", "0"]))
            % Explicit false skips unit tests cleanly (do not run the suite).
        elseif ~any(strcmpi(rt_arg, ["true", "1"]))
            error('HERA:StartRanking:InvalidRuntestArg', lang.errors.invalid_runtest_arg, rt_arg);
        else
            fprintf('=======================\n');
            fprintf([lang.start_ranking.header_unit_test '\n']);
            fprintf('=======================\n');
            
            last_error = [];
            try
                % Call the test suite. 
                % If logPath argument is provided, pass it through.
                % If empty, call without args to trigger auto-detection in run_unit_test.
                if args.logPath ~= ""
                    run_unit_test(args.logPath);
                else
                    run_unit_test(); 
                end
                
                fprintf(['\n' lang.start_ranking.unit_test_complete '\n']);
            catch ME
                fprintf(['\n' lang.start_ranking.unit_test_error '\n'], ME.message);
                if ~isempty(ME.stack)
                    fprintf([lang.start_ranking.unit_test_file_line '\n'], ME.stack(1).file, ME.stack(1).line);
                end
                last_error = ME;
            end
            finalize_batch_mode(args, last_error);
            return;
        end
    end
    
    %% Convergence Analysis Mode
    % Check if the 'convergence' flag is set
    if args.convergence ~= ""
        cv_arg = strtrim(args.convergence);
        if any(strcmpi(cv_arg, ["false", "0"]))
            % Explicit false skips convergence analysis cleanly.
        elseif ~endsWith(cv_arg, ".json", "IgnoreCase", true) && ~any(strcmpi(cv_arg, ["true", "1"]))
            error('HERA:StartRanking:InvalidConvergenceArg', lang.errors.invalid_convergence_arg, cv_arg);
        else
            fprintf('=======================\n');
            fprintf([lang.start_ranking.header_convergence '\n']);
            fprintf('=======================\n');
            
            last_error = [];
            try
                % convergence argument can be "true" (default path), "true" + logPath, OR a path to a .json file.
                if endsWith(cv_arg, ".json", "IgnoreCase", true)
                    fprintf([lang.start_ranking.convergence_using_json '\n'], cv_arg);
                    HERA.analysis.convergence_analysis(cv_arg);
                else
                    HERA.analysis.convergence_analysis(args.sims, args.logPath);
                end
                
                fprintf(['\n' lang.start_ranking.convergence_complete '\n']);
            catch ME
                fprintf(['\n' lang.start_ranking.convergence_error '\n'], ME.message);
                if ~isempty(ME.stack)
                    fprintf([lang.start_ranking.unit_test_file_line '\n'], ME.stack(1).file, ME.stack(1).line);
                end
                last_error = ME;
            end
            finalize_batch_mode(args, last_error);
            return;
        end
    end

    %% Multi-Metric Data Preparation Mode
    % Check if the 'prepare' flag is set (standalone CLI or JSON batch preparation for Stage 1 'M1')
    if args.prepare ~= ""
        fprintf('========================================================================\n');
        fprintf('%s\n', lang.prepare_data.header);
        fprintf('========================================================================\n');

        last_error = [];
        try
            prep_arg = strtrim(args.prepare);
            prep_completed = true;
            if endsWith(prep_arg, ".json", "IgnoreCase", true)
                [~, ~, prep_files] = HERA.prepare_data(char(prep_arg));
                if ~isstruct(prep_files) || ~isfield(prep_files, 'data_file') || isempty(prep_files.data_file)
                    % In headless batch mode, omitting output_dir would silently discard the prepared composite matrix.
                    error('HERA:StartRanking:MissingOutputDir', '%s', lang.prepare_data.error_missing_output_dir_batch);
                end
            elseif any(strcmpi(prep_arg, ["true", "1", "interactive"]))
                [comp_mat, ~, ~] = HERA.prepare_data();
                prep_completed = ~isempty(comp_mat);
            else
                error('HERA:StartRanking:InvalidPrepareArg', lang.prepare_data.err_invalid_prepare_arg, prep_arg);
            end
            if prep_completed
                fprintf(['\n' lang.prepare_data.prepare_complete '\n']);
            end
        catch ME
            fprintf(['\n' lang.prepare_data.prepare_error '\n'], ME.message);
            if ~isempty(ME.stack)
                fprintf([lang.start_ranking.unit_test_file_line '\n'], ME.stack(1).file, ME.stack(1).line);
            end
            last_error = ME;
        end
        finalize_batch_mode(args, last_error);
        return;
    end

    %% Multi-Task Aggregation Mode
    % Check if the 'multitask' flag is set (interactive wizard or JSON batch multi-task aggregation).
    if args.multitask ~= ""
        fprintf('========================================================================\n');
        fprintf('%s\n', lang.multitask.start_header);
        fprintf('========================================================================\n');

        last_error = [];
        try
            mt_arg = strtrim(args.multitask);
            mt_completed = true;
            if endsWith(mt_arg, ".json", "IgnoreCase", true)
                HERA.aggregate_tasks(char(mt_arg));
            elseif any(strcmpi(mt_arg, ["true", "1", "interactive"]))
                mt_res = HERA.aggregate_tasks();
                mt_completed = isstruct(mt_res) && ~isempty(fieldnames(mt_res));
            else
                error('HERA:StartRanking:InvalidMultitaskArg', lang.multitask.err_invalid_multitask_arg, mt_arg);
            end
            if mt_completed
                fprintf(['\n' lang.multitask.complete '\n']);
            end
        catch ME
            fprintf(['\n' lang.multitask.error '\n'], ME.message);
            if ~isempty(ME.stack)
                fprintf([lang.start_ranking.unit_test_file_line '\n'], ME.stack(1).file, ME.stack(1).line);
            end
            last_error = ME;
        end
        finalize_batch_mode(args, last_error);
        return;
    end
     % Safety catch: If we are here, neither struct, configFile, runtest, convergence, prepare, nor multitask was valid.
    if nargin > 0
        error('HERA:StartRanking:InvalidArguments', '%s', lang.errors.invalid_start_arguments);
    end
end


% Start of the interactive main loop for user configuration.
% The loop allows the user to restart the configuration process.
while true
    %% Interactive Mode Initialization and Default Configuration
    clc; 
    
    % Display the main title of the script.
    fprintf('=====================\n');
    fprintf('%s\n', lang.start_ranking.main_title);
    fprintf('=====================\n');
    fprintf([lang.start_ranking.version_info '\n'], HERA.get_version());
    pause(0.5);
    
    % Load default settings from central configuration function.
    defaults = HERA.default();
    
    % Optional: Automatic Update Check
    % Placed after 'clc' and the header so the notice remains visible in the console.
    try
        if isfield(defaults, 'check_updates') && defaults.check_updates
            HERA.start.check_updates(lang);
        end
    catch
        % Failure in update check should never block the main app
    end
    
    try
        %% 1. Main Configuration (Standard vs Manual vs Config)
        [userInput, config, configLoadedFromFile, main_choice, useFixedThresholds] = MainConfig(defaults, lang);
        
        %% 2. Data Selection (if not loaded from file)
        userInput = DataSelection(userInput, configLoadedFromFile, main_choice, defaults, lang);
        % Check if selection was successful
        if ~configLoadedFromFile && isempty(userInput.folderPath)
            return; 
        end
    
        %% 3. Statistics & Output Configuration
        [userInput, config] = Statistics(userInput, config, configLoadedFromFile, main_choice, defaults, lang, useFixedThresholds);
        if ~configLoadedFromFile && isempty(userInput.output_dir)
            return; 
        end
        
        %% Finalize Configuration, Optionally Save, and Start Analysis
        % Nest the detailed 'config' structure inside the main 'userInput' structure.
        userInput.config = config;
        % If the configuration was not loaded, ask the user if they want to save it.
        if ~configLoadedFromFile
            while true
                save_prompt = sprintf('%s (%s/%s) [%s]: ', lang.prompts.save_config, lang.general.yes_char, lang.general.no_char, lang.general.no_char);
                user_input = input(save_prompt, 's');
                HERA.start.UserInterface.check_exit_command(user_input, lang);
                
                [isValid, error_msg, val] = ConfigValidator.validate_save_choice(user_input, lang);
                
                if isValid
                    save_choice = val;
                    break;
                else
                    fprintf('%s\n', error_msg);
                end
            end
            if strcmpi(save_choice, lang.general.yes_char)
                % Open a file dialog to specify the save location for the .json file.
                [file, path] = uiputfile('ranking_config.json', lang.prompts.save_config_title);
                if ischar(file) % Check if a valid file name was provided (not cancelled).
                    try
                        % Wrap the userInput struct in another struct to match the loading format.
                        % Remove internal system heuristics and redundant config struct before saving
                        userInputToSave = userInput;
                        % Strip hardware/performance tuning heuristics (preserve rng_chunk_size for RNG reproducibility)
                        if isfield(userInputToSave, 'system')
                            userInputToSave.system = Utils.strip_system_heuristics(userInputToSave.system);
                        end
                        if isfield(userInputToSave, 'config')
                             userInputToSave = rmfield(userInputToSave, 'config');
                        end
                        if isfield(userInputToSave, 'prepare')
                             userInputToSave = rmfield(userInputToSave, 'prepare');
                        end
                        if isfield(userInputToSave, 'multitask')
                             userInputToSave = rmfield(userInputToSave, 'multitask');
                        end
                        data_to_save = struct('userInput', userInputToSave);
                        % Encode the MATLAB struct into a nicely formatted JSON string.
                        json_text = jsonencode(data_to_save, 'PrettyPrint', true);                
                        % Write the UTF-8 JSON string to the selected file.
                        writelines(string(json_text), fullfile(path, file));
                        fprintf([lang.prompts.save_success '\n'], fullfile(path, file));
                    catch ME
                        % Handle any errors during file writing.
                        fprintf([lang.errors.save_error '\n'], ME.message);
                    end
                else
                    % Inform the user if the save operation was cancelled.
                    fprintf('%s\n', lang.prompts.save_cancelled);
                end
            end
        end
        
        %% 4. Configuration Summary
        Summary(userInput, configLoadedFromFile, lang);
    
        %% Final Action
        final_choice = HERA.start.UserInterface.prompt_final_action(lang);
        
        switch lower(final_choice)
            case lang.general.start_char
                fprintf([lang.prompts.starting_analysis '\n\n']);
                try
                    % Sanitize configuration to ensure data integrity.
                    % Also handles string-to-number conversion for manual entries.
                    userInput = Utils.clean_struct(userInput);
                   
                    % Call the main analysis function.
                    run_ranking(userInput);
                catch ME
                    % Catch and display any errors that occur during the analysis.
                    fprintf('%s\n', lang.errors.analysis_aborted);
                    fprintf('%s: %s\n', lang.errors.error_message, ME.message);
                    if ~isempty(ME.stack)
                        fprintf('%s: %s, %s: %d\n', lang.errors.in_file, ME.stack(1).file, lang.errors.at_line, ME.stack(1).line);
                    end
                end
                break; % Exit the main configuration loop.
            case lang.general.new_char
                % Restart the main while loop for a new configuration.
                fprintf('%s\n', lang.prompts.restarting_config);
            case lang.general.abort_char
                % Abort the process and exit the script.
                fprintf('%s\n', lang.prompts.ranking_aborted);
                return; 
        end
    catch ME
        % Graceful exit catch block
        if strcmp(ME.identifier, 'HERA:UserExit')
            fprintf('\n%s\n', ME.message);
            return;
        elseif args.exitOnComplete && nargin == 0 && (contains(lower(ME.identifier), 'input') || contains(lower(ME.message), 'input'))
            % Intercept errors caused by input() failing in non-interactive streams without arguments
            fprintf('\n%s\n', lang.errors.non_interactive_missing_args);
            quit(1);
        else
            rethrow(ME);
        end
    end
end % End of "while true" loop
end % End of start_ranking function

% Helper Function to parse command-line arguments
function args = parse_args(lang, options)
% PARSE_ARGS - Parses and validates optional name-value CLI arguments for HERA.start_ranking.
%
% Inputs:
%   lang    - (struct) Localized language pack for validation errors.
%   options - Name-Value CLI flags (configFile, runtest, logPath, convergence, prepare, sims, exitOnComplete).
%
% Outputs:
%   args    - (struct) Validated argument structure with numeric scalar sims.
    arguments
        lang (1,1) struct
        options.configFile (1,1) string = ""
        options.runtest (1,1) string = ""
        options.logPath (1,1) string = ""
        options.convergence (1,1) string = ""
        options.prepare (1,1) string = ""
        options.multitask (1,1) string = ""
        options.sims = 15
        options.exitOnComplete (1,1) logical = isdeployed
    end
    % Accept scalar char/string integers because compiled standalone CLI binaries pass all flags as strings.
    if (ischar(options.sims) && isrow(options.sims)) || (isstring(options.sims) && isscalar(options.sims))
        parsed_sims = str2double(options.sims);
        % Require isreal because str2double parses strings like '5+2i' into finite complex doubles.
        if isnan(parsed_sims) || ~isreal(parsed_sims) || ~isfinite(parsed_sims) || parsed_sims < 1 || parsed_sims ~= floor(parsed_sims)
            error('HERA:StartRanking:InvalidSims', lang.errors.invalid_sims_value, string(options.sims));
        end
        options.sims = parsed_sims;
    elseif ~isnumeric(options.sims) || ~isscalar(options.sims) || ~isreal(options.sims) || ...
            isnan(options.sims) || ~isfinite(options.sims) || options.sims < 1 || options.sims ~= floor(options.sims)
        error('HERA:StartRanking:InvalidSims', '%s', lang.errors.invalid_sims_type);
    else
        options.sims = double(options.sims);
    end
    args = options;
end

function finalize_batch_mode(args, last_error)
% FINALIZE_BATCH_MODE - Exits standalone runtimes or propagates errors to MATLAB/Python callers.
%
% Inputs:
%   args       - (struct) Parsed CLI arguments containing exitOnComplete.
%   last_error - (MException or []) Captured batch-mode error, or empty on success.
    % Determine environment and exit accordingly (never call quit() when hosted by Python / matlab_pysdk).
    exit_code = double(~isempty(last_error));
    if args.exitOnComplete
        % In compiled standalone runtime: Quit application with status code.
        quit(exit_code);
    elseif ~isempty(last_error)
        % In MATLAB Editor or Python host: Propagate error to caller.
        rethrow(last_error);
    end
end


