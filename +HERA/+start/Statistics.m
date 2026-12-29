function [userInput, config] = Statistics(userInput, config, configLoadedFromFile, main_choice, defaults, lang, useFixedThresholds)
% STATISTICS - Handles statistics, optional fixed thresholds, power analysis, reports, and output folder.
%
% Syntax:
%   [userInput, config] = Statistics(userInput, config, configLoadedFromFile, main_choice, defaults, lang)
%   [userInput, config] = Statistics(..., useFixedThresholds)
%
% Description:
%   Configures statistical parameters (alpha, CI), optional per-metric fixed effect-size
%   thresholds, power analysis settings, reporting options, and prompts the user to select
%   the output directory.
%
% Workflow:
%   1. Configure CI level, per-metric alphas, optional fixed thresholds, power analysis, and report theme.
%   2. Select and verify a writable output directory when not loaded from a config file.
%   3. Synchronize config with userInput and return both structures.
%
% Inputs:
%   userInput            - (struct) Current user input structure.
%   config               - (struct) Current detailed configuration.
%   configLoadedFromFile - (logical) Flag if config was loaded.
%   main_choice          - (char) Main menu choice.
%   defaults             - (struct) Default settings.
%   lang                 - (struct) Language pack.
%   useFixedThresholds   - (logical, optional) If true, prompts for fixed thresholds per metric (default: false).
%
% Outputs:
%   userInput            - (struct) Updated user input with stats and output dir.
%   config               - (struct) Updated configuration with stats.
%
% Author: Lukas von Erdmannsdorff

    import HERA.start.ConfigValidator
    import HERA.start.UserInterface

    if nargin < 7 || isempty(useFixedThresholds)
        useFixedThresholds = false;
    end

    %% Statistical Parameters and Power Analysis
    % Run only in Manual mode so incomplete loaded JSON configs keep their statistical/report/theme overrides.
    if strcmpi(main_choice, lang.general.manual_char) && ~configLoadedFromFile
        fprintf('%s\n', lang.prompts.stat_params_header);
        % Get the confidence level for CIs strictly within (0, 1).
        userInput.ci_level = UserInterface.get_numeric_input(lang.prompts.ci_level, defaults.ci_level, false, lang, 0, 1, true, true);
    
        % Get the alpha level for each metric in the hierarchy strictly within (0, 1).
        num_metrics = numel(userInput.metric_names);
        alphas = zeros(1, num_metrics);
        for i = 1:num_metrics
            alpha_prompt = sprintf(lang.prompts.alpha_level, i, userInput.metric_names{i});
            alphas(i) = UserInterface.get_numeric_input(alpha_prompt, defaults.alphas(1), false, lang, 0, 1, true, true);
        end
        userInput.alphas = alphas; 

        % Optional per-metric Fixed Effect-Size Thresholds (when selected in MainConfig)
        if useFixedThresholds
            fprintf('%s\n', lang.prompts.fixed_thresholds_header);
            fprintf('%s\n', lang.prompts.fixed_thresholds_hint);
            fixed_d = NaN(1, num_metrics);
            fixed_rel = NaN(1, num_metrics);
            for i = 1:num_metrics
                d_prompt = sprintf(lang.prompts.fixed_delta_prompt, i, userInput.metric_names{i});
                fixed_d(i) = UserInterface.get_optional_threshold_input(d_prompt, 0, 1, lang);
                r_prompt = sprintf(lang.prompts.fixed_rel_prompt, i, userInput.metric_names{i});
                fixed_rel(i) = UserInterface.get_optional_threshold_input(r_prompt, 0, Inf, lang);
            end

            % Collapse all-NaN vectors to canonical [] ("all dynamic") sentinel expected by resolve_fixed_thresholds and JSON export.
            if any(~isnan(fixed_d))
                userInput.fixed_d_thresh = fixed_d;
            else
                userInput.fixed_d_thresh = [];
            end
            if any(~isnan(fixed_rel))
                userInput.fixed_rel_thresh = fixed_rel;
                % Only prompt SEM cap when at least one fixed RelDiff exists (dynamic thresholds always enforce the SEM floor).
                userInput.fixed_rel_sem_cap = UserInterface.get_yes_no_input(lang.prompts.fixed_rel_sem_cap, defaults.fixed_rel_sem_cap, lang);
            else
                userInput.fixed_rel_thresh = [];
                userInput.fixed_rel_sem_cap = false;
            end

            % If any metric/effect was left dynamic (mixed mode), configure bootstrap settings for the remaining entries
            if any(isnan(fixed_d)) || any(isnan(fixed_rel))
                fprintf('%s\n', lang.prompts.fixed_mixed_bootstrap_prompt);
                if ~isempty(defaults.manual_B_thr), manual_b_thr_default = defaults.manual_B_thr; else, manual_b_thr_default = 2000; end
                % Pass allow_fixed = false to prevent recursive re-entry into fixed-threshold mode.
                [userInput.manual_B_thr, userInput.bootstrap_thresholds] = UserInterface.configure_bootstrap_step( ...
                    defaults.bootstrap_thresholds, manual_b_thr_default, lang.prompts.bootstrap_thresholds, lang, false);
            else
                % Threshold bootstrap is skipped completely when every threshold is fixed.
                userInput.manual_B_thr = [];
            end
        end 
        
        % Configuration of Power Analysis.
        userInput.run_power_analysis = UserInterface.get_yes_no_input(lang.prompts.run_power, defaults.run_power_analysis, lang);
        if userInput.run_power_analysis
            fprintf('%s\n', lang.prompts.power_description);
            pause(0.5);
            % Get the number of simulations for the power analysis (>= 1).
            userInput.power_simulations = UserInterface.get_numeric_input(lang.prompts.power_sims, defaults.power_simulations, true, lang, 1, Inf, false, false);
        else
            userInput.power_simulations = []; % Set to empty if disabled.
        end

        %% Report Generation and Graphics Style
        userInput.create_reports = UserInterface.get_yes_no_input(lang.prompts.create_reports, defaults.create_reports, lang);
        
        userInput.plot_theme = defaults.plot_theme; % Default theme from HERA.default().
        % Only ask for Theme when graphic reports and plots are enabled (create_reports == false skips all plots).
        if userInput.create_reports
            fprintf('%s\n', lang.prompts.graphics_theme);
            while true
                % Prompt for theme choice.
                theme_prompt = sprintf('%s (%s/%s/%s/%s) [%s]: ', ...
                    lang.prompts.theme_choice, lang.general.dark_char, lang.general.light_char, lang.general.cb_light_char, lang.general.cb_dark_char, lang.general.light_char);
                user_input = input(theme_prompt, 's');
                HERA.start.UserInterface.check_exit_command(user_input, lang);
                
                [isValid, error_msg, val] = ConfigValidator.validate_theme_choice(user_input, lang);
                
                if isValid
                    userInput.plot_theme = val;
                    break;
                else
                    fprintf('%s\n', error_msg);
                end
            end
        end
    end
    
    %% Set Path for Saving
    if ~configLoadedFromFile
        output_dir = UserInterface.select_writable_output_folder(lang);
        if isempty(output_dir)
            return;
        end
        userInput.output_dir = output_dir;
    end
    
    % Ensure config stays perfectly in sync with userInput
    config = userInput;
end
