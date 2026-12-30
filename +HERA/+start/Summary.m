function Summary(userInput, configLoadedFromFile, lang)
% SUMMARY - Displays a final summary of the configuration before execution.
%
% Syntax:
%   Summary(userInput, configLoadedFromFile, lang)
%
% Description:
%   Prints a comprehensive summary of all settings (data path, metrics, statistics, output)
%   to the console, allowing the user to review their choices.
%
% Workflow:
%   1. Resolve localized ranking mode label, metric separator, and report-theme visibility.
%   2. Print data folder, RNG reproducibility, bootstrap settings, hierarchy, and optional analyses.
%   3. Validate loaded permutation indices against current folder contents before listing them.
%
% Inputs:
%   userInput            - (struct) Fully configured user input.
%   configLoadedFromFile - (logical) Flag if config was loaded.
%   lang                 - (struct) Language pack.
%
% Outputs:
%   None. Display only.
%
% Author: Lukas von Erdmannsdorff

    import HERA.start.UserInterface

    %% Configuration Summary
    % Display a final summary of all settings before starting the analysis.    
    % Get the logic mode string from language file
    logic_mode_str = '';
    if isfield(userInput, 'ranking_mode') % Check if field exists (for robustness)
        switch userInput.ranking_mode
            case 'M1'
                logic_mode_str = lang.summary.logic_M1;
            case 'M1_M2'
                logic_mode_str = lang.summary.logic_M1_M2;
            case 'M1_M3A'
                logic_mode_str = lang.summary.logic_M1_M3A;
            case 'M1_M3B'
                logic_mode_str = lang.summary.logic_M1_M3B;
            case 'M1_M2_M3'
                logic_mode_str = lang.summary.logic_M1_M2_M3;
            case 'M1_M3B_M3B'
                logic_mode_str = lang.summary.logic_M1_M3B_M3B;
            case 'M1_POOLED'
                logic_mode_str = lang.summary.logic_M1_POOLED;
            otherwise
                logic_mode_str = lang.general.unknown;
        end
    end
    metric_sep = ' -> ';
    % Pooled mode is non-hierarchical and permutation-invariant, so priority arrows would misrepresent it.
    if isfield(userInput, 'ranking_mode') && strcmp(userInput.ranking_mode, 'M1_POOLED')
        metric_sep = ', ';
    end
    % Determine if the graphics theme is relevant for the summary.
    % All graphic outputs (including convergence plots) are controlled by create_reports.
    % When reports are disabled, no graphics are created, so the theme is irrelevant.
    show_theme_summary = userInput.create_reports;
    if ~configLoadedFromFile
        fprintf('\n%s\n', lang.summary.title);
    else
        fprintf(['\n' lang.start_ranking.config_loaded_from_file '\n']);
    end
    pause(0.5);
    fprintf(' -> %s: %s\n', lang.summary.data_folder, userInput.folderPath);
    pause(0.5);
    if userInput.reproducible
        repro_str = sprintf(lang.summary.reproducible_yes, userInput.seed);
    else
        repro_str = lang.summary.reproducible_no;
    end
    fprintf(' -> %s: %s\n', lang.summary.reproducibility, repro_str);
    pause(0.5);
    fprintf(' -> %s:\n%s\n', lang.summary.bootstrap_config, UserInterface.get_bootstrap_string(userInput.config, lang));
    pause(0.5);
    fprintf(' -> %s:\n', sprintf(lang.summary.metric_hierarchy, logic_mode_str));
    fprintf('       %s\n', strjoin(userInput.metric_names, metric_sep));
    pause(0.5);

    % Display sensitivity analysis details if enabled (derive default permutations for minimal loaded JSONs).
    is_pooled_mode = isfield(userInput, 'ranking_mode') && strcmp(userInput.ranking_mode, 'M1_POOLED');
    perms_to_show = userInput.selected_permutations;
    % Normalize 1-row JSON arrays decoded by jsondecode as [M x 1] column vectors before checking row count.
    if isnumeric(perms_to_show) && isvector(perms_to_show) && numel(perms_to_show) == numel(userInput.metric_names)
        perms_to_show = reshape(perms_to_show, 1, numel(userInput.metric_names));
    end
    if ~is_pooled_mode && userInput.run_sensitivity_analysis && numel(userInput.metric_names) > 1 && isempty(perms_to_show)
        perms_to_show = flipud(perms(1:numel(userInput.metric_names)));
    end
    if ~is_pooled_mode && userInput.run_sensitivity_analysis && size(perms_to_show, 1) > 1
        fprintf([' -> ' lang.summary.sensitivity_analysis '\n'], size(perms_to_show, 1));
        if configLoadedFromFile && ~isempty(userInput.selected_permutations)
            % Re-read metric names and validate/display permutations inside try/catch so
            % stale or mismatched loaded configs trigger files_changed_warning cleanly.
            try
                available_metrics_check = HERA.start.Utils.list_metric_files(userInput.folderPath, userInput.fileType);
                perms_mat = perms_to_show;
                if any(~ismember(userInput.metric_names, available_metrics_check)) || ...
                        size(perms_mat, 2) ~= numel(userInput.metric_names) || ...
                        any(perms_mat(:) < 1 | perms_mat(:) > numel(available_metrics_check)) || ...
                        any(~ismember(perms_mat(:), perms_mat(1, :)))
                        % Row 1 holds the canonical primary-hierarchy indices into available_metrics; verifying all rows
                        % permute row 1 guarantees valid non-zero local_indices inside print_selected_permutations.
                    error('HERA:Summary:FilesChanged', 'Metric files changed.');
                end
                userInput_disp = userInput;
                userInput_disp.selected_permutations = perms_mat;
                print_selected_permutations(userInput_disp);
            catch
                fprintf([lang.start_ranking.files_changed_warning '\n']);
                pause(0.5);
            end
        else
            userInput_disp = userInput;
            userInput_disp.selected_permutations = perms_to_show;
            print_selected_permutations(userInput_disp);
        end
    end

    % Display power analysis details if enabled.
    if userInput.run_power_analysis
        fprintf([' -> ' lang.summary.power_analysis '\n'], userInput.power_simulations);
        pause(0.5);
    end
    % Display the chosen graphics theme only if graphics are actually generated.
    if show_theme_summary
        theme_key = strrep(lower(strtrim(char(userInput.plot_theme))), '_', ' ');
        switch theme_key
            case 'dark'
                theme_str = lang.summary.theme_dark;
            case 'colourblind dark'
                theme_str = lang.summary.theme_cb_dark;
            case 'colourblind light'
                theme_str = lang.summary.theme_cb_light;
            otherwise
                theme_str = lang.summary.theme_light;
        end
        fprintf(' -> %s: %s\n', lang.summary.graphics_theme, theme_str);
        pause(0.5);
    end
    fprintf(' -> %s: %s\n', lang.summary.output_dir, userInput.output_dir);
    pause(0.5);
    if userInput.create_reports
        report_str = lang.summary.report_yes;
    else
        report_str = lang.summary.report_no;
    end
    fprintf(' -> %s: %s\n', lang.summary.create_reports, report_str);
    pause(0.5);
end

function print_selected_permutations(userInput)
% PRINT_SELECTED_PERMUTATIONS - Prints each configured metric hierarchy permutation.
%
% Inputs:
%   userInput - (struct) Configuration containing selected_permutations and metric_names.
    primary_hierarchy_indices = userInput.selected_permutations(1, :);
    for p = 1:size(userInput.selected_permutations, 1)
        perm_indices = userInput.selected_permutations(p, :);
        % selected_permutations stores 1-based indices into the folder's full available_metrics list,
        % while metric_names holds only the selected subset in row-1 order; ismember maps global to local 1:M.
        [~, local_indices] = ismember(perm_indices, primary_hierarchy_indices);
        perm_names = userInput.metric_names(local_indices);
        fprintf('       %s\n', strjoin(perm_names, ' -> '));
        pause(0.5);
    end
end
