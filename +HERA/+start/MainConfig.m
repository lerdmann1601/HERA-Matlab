function [userInput, config, configLoadedFromFile, main_choice, useFixedThresholds] = MainConfig(defaults, lang)
% MAINCONFIG - Handles the main menu selection (Standard, Manual, Load).
%
% Syntax:
%   [userInput, config, configLoadedFromFile, main_choice, useFixedThresholds] = MainConfig(defaults, lang)
%
% Description:
%   Display the main menu to the user, offering "Standard", "Manual", or "Load Config" modes.
%   Initializes the `userInput` and `config` structures based on the selection.
%
% Workflow:
%   1. Display centralized default settings from HERA.default().
%   2. Prompt for Standard [s], Manual [m], or Load Config [l] mode.
%   3. Initialize/merge userInput and synchronized config structs (plus legacy JSON field migration).
%
% Inputs:
%   defaults - (struct) Default configuration values.
%   lang     - (struct) Language pack for prompts and messages.
%
% Outputs:
%   userInput            - (struct) Initialized user input structure.
%   config               - (struct) Initialized configuration structure.
%   configLoadedFromFile - (logical) True if a configuration was loaded from simple file.
%   main_choice          - (char) The user's main menu choice (e.g., 's', 'm', 'l').
%   useFixedThresholds   - (logical) True if user selected fixed thresholds in manual mode.
%
% Author: Lukas von Erdmannsdorff

    import HERA.start.ConfigValidator
    import HERA.start.UserInterface
    import HERA.start.Utils

    userInput = defaults;
    configLoadedFromFile = false;
    useFixedThresholds = false;

    %% 1. Display Defaults & Main Menu Selection
    % Display a summary of the standard (default) settings to the user.
    fprintf('\n%s\n', lang.start_ranking.default_intro); pause(0.5);
    if defaults.reproducible
        fprintf([' - ' lang.start_ranking.default_reproducibility_true '\n'], defaults.seed); 
    else
        fprintf([' - ' lang.start_ranking.default_reproducibility_false '\n']); 
    end
    pause(0.5);
    fprintf([' - ' lang.start_ranking.default_ci_level '\n'], defaults.ci_level); pause(0.5);
    fprintf([' - ' lang.start_ranking.default_alpha '\n'], defaults.alphas(1)); pause(0.5);
    fprintf([' - ' lang.start_ranking.default_bootstrap '\n']); pause(0.5);
    fprintf([' - ' lang.start_ranking.default_analyses '\n']); pause(0.5);
    fprintf([' - ' lang.start_ranking.default_report '\n']); pause(0.5);
    fprintf([' - ' lang.start_ranking.default_theme '\n'], defaults.plot_theme); pause(0.5);
    
    % Loop to get a valid main action choice from the user (standard, manual, load).
    while true
        fprintf('\n%s\n', lang.start_ranking.prompt_hint); pause(0.5); 
        % Format and display the main prompt using strings from the language file.
        main_prompt_str = sprintf(lang.start_ranking.main_prompt_formatted, ...
            lang.start_ranking.main_prompt, ...
            lang.start_ranking.action_standard, ...
            lang.start_ranking.action_manual, ...
            lang.start_ranking.action_load, ...
            lang.general.standard_char);
        % Process the user's choice.
        user_input = input(main_prompt_str, 's'); 
        UserInterface.check_exit_command(user_input, lang); 
        [isValid, error_msg, main_choice] = ConfigValidator.validate_main_action(user_input, lang);
        
        if ~isValid
            fprintf('%s\n', error_msg);
            continue;
        end
        
        switch lower(main_choice)
            %% 2. Handle Selected Mode (Standard / Manual / Load Config)
            % Case 1: Use standard settings.
            case lang.general.standard_char
                % For standard mode, ensure manual bootstrap and fixed threshold overrides are cleared.
                userInput.manual_B_thr = [];
                userInput.manual_B_ci = [];
                userInput.manual_B_rank = [];
                userInput.fixed_d_thresh = [];
                userInput.fixed_rel_thresh = [];
                userInput.fixed_rel_sem_cap = false;
                
                % Explicitly set key parameters to their default values.
                userInput.reproducible = defaults.reproducible;
                userInput.seed = defaults.seed;
                userInput.num_workers = defaults.num_workers;
                userInput.run_sensitivity_analysis = defaults.run_sensitivity_analysis;
                userInput.run_power_analysis = defaults.run_power_analysis;
                userInput.power_simulations = defaults.power_simulations;
                userInput.plot_theme = defaults.plot_theme;
                userInput.ranking_mode = defaults.ranking_mode; 
                config = userInput;
                break; % Exit the choice loop.
            % Case 2: Manual configuration.
            case lang.general.manual_char
                fprintf('\n--- %s ---\n', lang.start_ranking.manual_header);
                fprintf('\n%s\n', lang.start_ranking.prompt_hint);
                pause(0.5);
                
                % Guide the user through detailed settings using helper functions.
                % Reproducibility and parallel processing settings.
                userInput.reproducible = UserInterface.get_yes_no_input(lang.prompts.reproducible, defaults.reproducible, lang);
                if userInput.reproducible
                    userInput.seed = UserInterface.get_numeric_input(lang.prompts.seed, defaults.seed, true, lang, 0, 2^32 - 1, false, false);
                else
                    userInput.seed = []; % Seed is not needed if not reproducible.
                end
                userInput.num_workers = UserInterface.get_worker_input(lang.prompts.workers, defaults.num_workers, lang);
                
                % Individual bootstrap settings for each analysis step.
                % Fallback prompt suggestions when defaults.manual_B_* is empty (Automatic Mode default).
                if ~isempty(defaults.manual_B_thr), manual_b_thr_default = defaults.manual_B_thr; else, manual_b_thr_default = 2000; end
                if ~isempty(defaults.manual_B_ci),  manual_b_ci_default  = defaults.manual_B_ci;  else, manual_b_ci_default  = 10000; end
                if ~isempty(defaults.manual_B_rank),manual_b_rank_default = defaults.manual_B_rank;else, manual_b_rank_default = 500; end
                
                fprintf('\n%s:\n', lang.prompts.thresholds_mode_header);
                [userInput.manual_B_thr, userInput.bootstrap_thresholds, useFixedThresholds] = UserInterface.configure_bootstrap_step( ...
                    defaults.bootstrap_thresholds, manual_b_thr_default, lang.prompts.bootstrap_thresholds, lang, true);
                
                fprintf('\n%s:\n', lang.prompts.bootstrap_bca);
                [userInput.manual_B_ci, userInput.bootstrap_ci] = UserInterface.configure_bootstrap_step(defaults.bootstrap_ci, ...
                    manual_b_ci_default, lang.prompts.bootstrap_bca, lang);
                
                fprintf('\n%s:\n', lang.prompts.bootstrap_ranking);
                [userInput.manual_B_rank, userInput.bootstrap_ranks] = UserInterface.configure_bootstrap_step(defaults.bootstrap_ranks, ...
                    manual_b_rank_default, lang.prompts.bootstrap_ranking, lang);
                config = userInput;
                break; % Exit the choice loop.
            % Case 3: Load configuration from a file.
            case lang.general.load_char
                % Open a file dialog to select a .json configuration file.
                [file, path] = uigetfile('*.json', lang.prompts.load_config_title);
                % If the user cancels the dialog, restart the choice loop.
                if isequal(file, 0)
                    fprintf('%s\n', lang.errors.selection_cancelled);
                    continue; 
                end                
                fullFilePath = fullfile(path, file);
                fprintf(['\n' lang.prompts.loading_config '\n'], fullFilePath);
                try
                    % Read and decode the selected JSON file.
                    json_text = fileread(fullFilePath); 
                    loadedData = jsondecode(json_text);
                    % Check for a scalar 'userInput' struct.
                    if isstruct(loadedData) && isscalar(loadedData) && isfield(loadedData, 'userInput') ...
                            && isstruct(loadedData.userInput) && isscalar(loadedData.userInput)
                        raw_ui = loadedData.userInput;
                        % Migrate legacy split-brain nested 'config' fields BEFORE fill_defaults so
                        % partial legacy bootstrap_* structs inherit missing fields from HERA.default().
                        if isfield(raw_ui, 'config')
                            if isstruct(raw_ui.config) && isscalar(raw_ui.config)
                                target_fields = {'manual_B_thr', 'bootstrap_thresholds', ...
                                                 'manual_B_ci', 'bootstrap_ci', ...
                                                 'manual_B_rank', 'bootstrap_ranks', ...
                                                 'fixed_d_thresh', 'fixed_rel_thresh', 'fixed_rel_sem_cap', ...
                                                 'ci_level', 'alphas'};
                                for i = 1:numel(target_fields)
                                    tf = target_fields{i};
                                    if isfield(raw_ui.config, tf)
                                        raw_ui.(tf) = raw_ui.config.(tf);
                                    end
                                end
                            end
                            raw_ui = rmfield(raw_ui, 'config');
                        end
                        % Load defaults, merge, sanitize, and strictly parse boolean flags so string 'false'
                        % never crashes logical && or evaluates as true inside Summary / DataSelection.
                        userInput_defaults = HERA.default();
                        userInput = Utils.fill_defaults(raw_ui, userInput_defaults);
                        userInput = Utils.clean_struct(userInput);
                        for bf_cell = {'reproducible', 'create_reports', 'run_sensitivity_analysis', 'run_power_analysis', 'check_updates'}
                            bf = bf_cell{1};
                            userInput.(bf) = Utils.parse_logical_flag(userInput.(bf), bf, lang, 'HERA:InvalidInput');
                        end
                        % Validate fileType, text paths, and metric_names element types before accepting complete config.
                        has_valid_folder = (ischar(userInput.folderPath) || (isstring(userInput.folderPath) && isscalar(userInput.folderPath))) ...
                            && ~isempty(strtrim(char(userInput.folderPath)));
                        has_valid_out = (ischar(userInput.output_dir) || (isstring(userInput.output_dir) && isscalar(userInput.output_dir))) ...
                            && ~isempty(strtrim(char(userInput.output_dir)));
                        has_valid_ft = (ischar(userInput.fileType) || (isstring(userInput.fileType) && isscalar(userInput.fileType))) ...
                            && any(strcmpi(strtrim(char(userInput.fileType)), {'.csv', '.xlsx'}));
                        has_valid_metrics = ~ischar(userInput.metric_names) && ~isempty(userInput.metric_names) && ...
                            (isstring(userInput.metric_names) || ...
                            (iscell(userInput.metric_names) && all(cellfun(@(c) ischar(c) || (isstring(c) && isscalar(c)), userInput.metric_names))));
                        if has_valid_metrics
                            userInput.metric_names = cellstr(string(userInput.metric_names(:)'));
                        end
                        if ~has_valid_folder || ~has_valid_ft || ~has_valid_metrics || ...
                                ~has_valid_out || isempty(userInput.ranking_mode)
                            fprintf('%s\n', lang.warnings.incomplete_config);
                            configLoadedFromFile = false; % Treat as incomplete, forcing user to select paths.
                            % Reset dynamic paths to ensure they are re-queried.
                            userInput.folderPath = '';
                            userInput.fileType = '';
                            userInput.metric_names = {};
                            userInput.output_dir = '';
                            % Clearing ranking_mode is required because incomplete configs re-run DataSelection,
                            % preventing a stale mode from conflicting with a newly chosen metric count.
                            userInput.ranking_mode = '';
                        else
                            fprintf('%s\n', lang.prompts.load_success);
                            configLoadedFromFile = true; % Flag that config is complete.
                        end
                        config = userInput;
                        break; % Exit the choice loop.
                    else
                        % If file is invalid, inform user and restart the choice loop.
                        fprintf('%s\n', lang.errors.invalid_config_file);
                        continue; 
                    end
                catch ME
                    % Handle file reading/parsing errors.
                    fprintf([lang.errors.load_error '\n'], ME.message);
                    continue; 
                end
            otherwise
                % Handle invalid input for the main action choice.
                fprintf('%s\n', sprintf(lang.errors.invalid_input_sml, lang.general.standard_char, lang.general.manual_char, lang.general.load_char));
        end
    end
end
