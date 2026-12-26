function [userInput, setupData] = setup_environment(userInput)
% SETUP_ENVIRONMENT - Initialize the analysis environment.
%
% Syntax:
%   [userInput, setupData] = setup_environment(userInput)
%
% Description:
%   This function handles the initialization steps (1-4) of the ranking analysis.
%   It sets up defaults (deep merge), creates output directories, configures the RNG,
%   and initializes the parallel pool. It ensures full system configuration 
%   propagation (including internal limits) to the analysis struct.
%
% Inputs:
%   userInput - (struct) Initial configuration structure provided by the user.
%
% Outputs:
%   userInput - (struct) Updated configuration structure with defaults applied.
%   setupData - (struct) Structure containing environment variables:
%       .output_dir   - Path to the main output directory.
%       .graphics_dir - Path to the graphics subdirectory.
%       .pdf_dir      - Path to the PDF subdirectory (if reports enabled).
%       .csv_dir      - Path to the CSV output subdirectory.
%       .log_path     - Full path to the log file.
%       .base_name    - Base name for files (derived from log filename).
%       .lang         - Language structure.
%       .config       - Validated configuration struct.
%       .s             - Random number stream.
%       .timestamp     - Timestamp string used for folder naming.
%       .diary_cleanup - RAII onCleanup handle keeping the diary active until run_ranking exits.
%
% Author: Lukas von Erdmannsdorff

    %% 1. Configuration Setup
    
    % Import the HERA namespace to find internal functions
    import HERA.*

    % Load Central Defaults 
    defaults = HERA.default(); 

    % Ensure language is set immediately as it is needed for logging/error messages
    if ~isfield(userInput, 'language')
        userInput.language = defaults.language;
    end

    % Load the specified language pack using the centralized Utils helper (supports standard and deployed CTF paths).
    lang = HERA.start.Utils.language_code(userInput.language); 

    % Check if at least one data source is provided (File or Memory).
    if ~isfield(userInput, 'folderPath') && ~isfield(userInput, 'custom_data')
        error('HERA:InvalidInput', '%s', lang.errors.missing_data_source);
    end

    % Validate Metric Names (Critical: Cannot be defaulted)
    if ~isfield(userInput, 'metric_names') || isempty(userInput.metric_names)
        error('HERA:Setup:MissingMetricNames', '%s', lang.errors.metric_names_missing);
    end
    num_metrics = numel(userInput.metric_names);
    if num_metrics < 1 || num_metrics > 3
        error('HERA:InvalidInput', lang.errors.invalid_metric_count_range, num_metrics);
    end

    % Use Utils helper for deep merge of defaults (ensures nested structs like 'system' are merged)
    userInput = HERA.start.Utils.fill_defaults(userInput, defaults);

    % Sanitize configuration (handles string-to-number conversion for JSON or manual input)
    userInput = HERA.start.Utils.clean_struct(userInput);

    % Normalize 1-metric mode defaults (sensitivity analysis and multi-metric modes are invalid for 1 metric)
    if num_metrics == 1
        userInput.ranking_mode = 'M1';
        userInput.run_sensitivity_analysis = false;
    end

    % Validate ranking_mode fail-fast before initializing parallel pools or running bootstraps
    valid_ranking_modes = {'M1', 'M1_M2', 'M1_M3A', 'M1_M3B', 'M1_M2_M3', 'M1_M3B_M3B', 'M1_POOLED'};
    if ~(ischar(userInput.ranking_mode) || (isstring(userInput.ranking_mode) && isscalar(userInput.ranking_mode))) ...
            || ~any(strcmp(char(userInput.ranking_mode), valid_ranking_modes))
        error('HERA:InvalidRankingMode', lang.errors.invalid_ranking_mode, strjoin(valid_ranking_modes, ', '));
    end
    userInput.ranking_mode = char(userInput.ranking_mode);

    % Fail-fast metric-count compatibility check for strict lexicographic and pooled modes
    if strcmp(userInput.ranking_mode, 'M1_M3B') && num_metrics ~= 2
        error('HERA:InvalidRankingMode', lang.errors.invalid_ranking_mode_metric_count, userInput.ranking_mode, 2, num_metrics);
    elseif strcmp(userInput.ranking_mode, 'M1_M3B_M3B') && num_metrics ~= 3
        error('HERA:InvalidRankingMode', lang.errors.invalid_ranking_mode_metric_count, userInput.ranking_mode, 3, num_metrics);
    elseif strcmp(userInput.ranking_mode, 'M1_POOLED') && num_metrics < 2
        error('HERA:InvalidRankingMode', lang.errors.invalid_ranking_mode_min_metrics, userInput.ranking_mode, 2, num_metrics);
    end

    % Non-hierarchical pooled mode is strictly permutation-invariant across metrics;
    % disable redundant hierarchy-permutation sensitivity analysis.
    if strcmp(userInput.ranking_mode, 'M1_POOLED')
        userInput.run_sensitivity_analysis = false;
        userInput.selected_permutations = 1:num_metrics;
    end

    % Automatic Target Memory Calculation
    % If target_memory is empty (default), calculate it based on system RAM
    if isfield(userInput, 'system') && isstruct(userInput.system)
        % Check if user manually set it (non-empty and not 'auto')
        manual_mem = [];
        has_mem = isfield(userInput.system, 'target_memory');
        if has_mem
            manual_mem = userInput.system.target_memory;
        end
        
        is_auto = (isstring(manual_mem) && manual_mem == "auto") || (ischar(manual_mem) && strcmp(manual_mem, 'auto'));
        
        if has_mem && ~isempty(manual_mem) && ~is_auto
             fprintf([lang.run_ranking.ram_manual '\n'], manual_mem);
        else
            % Auto calculation (respects custom mem_per_gb_ram / min_target_memory if configured)
            [calc_mem, ram_gb, ram_status] = HERA.run.get_target_memory(userInput);
            userInput.system.target_memory = calc_mem;
            
            if isnan(ram_gb)
                 % Fallback case
                 fprintf([lang.run_ranking.ram_fallback '\n'], ram_status, calc_mem);
            else
                 % Success case
                 fprintf([lang.run_ranking.ram_auto '\n'], ram_gb, calc_mem);
            end
        end
    else
         % Should not happen if defaults are loaded correctly, but safe fallback
         [calc_mem, ram_gb, ram_status] = HERA.run.get_target_memory(userInput);
         userInput.system.target_memory = calc_mem;
         if isnan(ram_gb)
             fprintf([lang.run_ranking.ram_fallback '\n'], ram_status, calc_mem);
         else
             fprintf([lang.run_ranking.ram_auto '\n'], ram_gb, calc_mem);
         end
    end
    
    % Propagate system configuration (including computed target_memory) to config struct.
    % In manual mode, .config needs to be synchronized with the fully defaulted userInput.system.
    if isfield(userInput, 'config')
        % Overwrite/Create system struct to ensure all defaults and computed values are present
        userInput.config.system = userInput.system;
    end

    % Logic Auto-Correction (Dependencies that depend on User Input)
    % Ensure Alphas match metric count (if generic default was loaded)
    if numel(userInput.alphas) ~= num_metrics
        % Expand scalar default to vector
        userInput.alphas = repmat(userInput.alphas(1), 1, num_metrics);
    end

    % Validate and normalize optional fixed effect-size thresholds fail-fast before pool startup
    thr_spec = HERA.run.resolve_fixed_thresholds(userInput, num_metrics, lang);
    if any(thr_spec.is_fixed_d)
        userInput.fixed_d_thresh = thr_spec.fixed_d;
    else
        userInput.fixed_d_thresh = [];
    end
    if any(thr_spec.is_fixed_rel)
        userInput.fixed_rel_thresh = thr_spec.fixed_rel;
    else
        userInput.fixed_rel_thresh = [];
    end
    userInput.fixed_rel_sem_cap = thr_spec.fixed_rel_sem_cap;

    % Ensure Permutations exist (Row 1 is always the primary hierarchy [1, 2, ..., M])
    if isempty(userInput.selected_permutations)
        if userInput.run_sensitivity_analysis && num_metrics > 1
            % Full permutations for sensitivity analysis with primary order in row 1
            userInput.selected_permutations = flipud(perms(1:num_metrics));
        else
            % Only primary hierarchy if sensitivity is disabled
            userInput.selected_permutations = 1:num_metrics;
        end
    end

    % Ensure compatibility for direct calls. If input has no .config, wrap it to match expected structure.
    if ~isfield(userInput, 'config')
        userInput.config = userInput;
    end
    
    % Ensure metric_names and auto-corrected parameters are synced to config (critical for interactive mode)
    userInput.config.metric_names = userInput.metric_names;
    userInput.config.alphas = userInput.alphas;
    userInput.config.selected_permutations = userInput.selected_permutations;
    userInput.config.fixed_d_thresh = userInput.fixed_d_thresh;
    userInput.config.fixed_rel_thresh = userInput.fixed_rel_thresh;
    userInput.config.fixed_rel_sem_cap = userInput.fixed_rel_sem_cap;
    
    % Ensure ranking_mode is synced to config (critical for calculate_ranking logic)
    if isfield(userInput, 'ranking_mode')
        userInput.config.ranking_mode = userInput.ranking_mode;
    end
    
    % Ensure create_reports and optional output control flags are synced to config for deep functions
    userInput.config.create_reports = userInput.create_reports;
    if isfield(userInput, 'quiet_mode')
        userInput.config.quiet_mode = userInput.quiet_mode;
    end
    if isfield(userInput, 'create_csvs')
        userInput.config.create_csvs = userInput.create_csvs;
    end

    %% 2. Environment Initialization
    % Create a unique output folder name using the current timestamp.
    base_ts = string(datetime('now'), 'yyyyMMdd_HHmmss');
    
    % Try-Create loop to ensure unique folder names (safe for parallel processing)
    counter = 0;
    while true
        if counter == 0
            timestamp_folder = base_ts;
        else
            timestamp_folder = base_ts + "_" + counter;
        end
        
        output_dir_name = "Ranking_" + timestamp_folder;
        output_dir = fullfile(userInput.output_dir, output_dir_name);
        
        % Try to create directory
        [status, msg, msgID] = mkdir(output_dir);
        
        % If status is 0, it means an error occurred (e.g., invalid path, no permissions).
        % We must abort to prevent an infinite loop.
        if status == 0
            error('HERA:InvalidOutputPath', lang.errors.invalid_output_path, char(output_dir), msg);
        end
        
        % Success if we created it (msgID is empty). If msgID is 'DirectoryExists', retry.
        if status == 1 && isempty(msgID)
            break; 
        end
        counter = counter + 1;
    end

    % Create subdirectories for organized output.
    % The 'Graphics' and 'PDF' folders are only created if full reports are requested.
    if userInput.create_reports
        graphics_dir = fullfile(output_dir, "Graphics");
        mkdir(graphics_dir);
        pdf_dir = fullfile(output_dir, "PDF");
        mkdir(pdf_dir);
    else
        graphics_dir = ''; % Leave empty if not needed
        pdf_dir = ''; % Leave empty if not needed
    end
    csv_dir = fullfile(output_dir, "Output");
    mkdir(csv_dir);

    % Set up the diary to log all console output to a text file.
    log_filename = "Ranking_" + timestamp_folder + ".txt";
    log_path = fullfile(output_dir, log_filename);
    [~, base_name, ~] = fileparts(log_filename);
    diary(char(log_path));
    % Transfer onCleanup ownership via setupData so the diary closes automatically
    % on any abort/Ctrl+C inside setup_environment, yet stays active when returned to run_ranking.
    setupData.diary_cleanup = onCleanup(@() diary('off'));
    
    % Determine execution mode to suppress interactive console pauses in batch/developer runs
    is_in_memory = isfield(userInput, 'custom_data') && ~isempty(userInput.custom_data);
    is_quiet = isfield(userInput, 'quiet_mode') && userInput.quiet_mode;
    is_diagnostic_batch = isfield(userInput, 'create_reports') && ~userInput.create_reports;
    use_pause = ~is_in_memory && ~is_quiet && ~is_diagnostic_batch;

    fprintf('=======================\n');
    fprintf('%s\n', lang.run_ranking.header);
    fprintf('=======================\n');
    fprintf('Version: %s\n', HERA.get_version());
    if use_pause, pause(0.5); end

    % Optional: Automatic Update Check
    % Executed if enabled in userInput (default: true). Runs at most once per session.
    try
        if isfield(userInput, 'check_updates') && userInput.check_updates
            HERA.start.check_updates(lang);
        end
    catch
        % Failure in update check should never block the main analysis
    end

    % Save the complete user configuration to a JSON file for reproducibility.
    config_path = fullfile(output_dir, "configuration.json"); 
    try
        userInputToSave = userInput;
        % Strip hardware/performance tuning heuristics (preserve rng_chunk_size for RNG reproducibility)
        heuristic_fields = {'target_memory', 'mem_per_gb_ram', 'min_target_memory', ...
                            'min_batch_size', 'max_batch_size', 'respect_ram_over_min_batch', ...
                            'jack_parfor_thr', 'jack_vec_limit', 'delta_mat_limit'};
        
        % Clean root system struct
        if isfield(userInputToSave, 'system')
            for hf = heuristic_fields
                if isfield(userInputToSave.system, hf{1})
                    userInputToSave.system = rmfield(userInputToSave.system, hf{1});
                end
            end
        end
        
        % Remove redundant internal config struct and in-memory raw matrices before saving
        if isfield(userInputToSave, 'config')
            userInputToSave = rmfield(userInputToSave, 'config');
        end
        if isfield(userInputToSave, 'custom_data')
            userInputToSave = rmfield(userInputToSave, 'custom_data');
        end
        
        data_to_save = struct('userInput', userInputToSave);
        json_text = jsonencode(data_to_save, 'PrettyPrint', true);     
        
        writelines(string(json_text), config_path);
    catch ME
        fprintf([lang.errors.file_save_error '\n'], ME.message);
    end

    % Extract the configuration struct for easier access.
    config = userInput.config;
    fprintf('\n%s\n', lang.run_ranking.config_loaded);

    % Display a summary of the chosen bootstrap configurations in the console.
    fprintf('--------------------------------------------------\n');
    fprintf([lang.run_ranking.cpu_cores '\n'], num2str(userInput.num_workers));
    if userInput.reproducible
        fprintf([lang.run_ranking.reproducibility_true '\n'], userInput.seed); 
    else
        fprintf([lang.run_ranking.reproducibility_false '\n']); 
    end
    if use_pause, pause(0.5); end

    % Display settings for threshold calculation.
    cfg = config; % local alias
    fprintf(['\n-> ' lang.run_ranking.percentile_bootstrap '\n']); if use_pause, pause(0.5); end
    if thr_spec.all_fixed
        fprintf(['   ' lang.run_ranking.method_fixed '\n']); if use_pause, pause(0.5); end
        fprintf(['   ' lang.run_ranking.fixed_delta_values '\n'], format_threshold_list(thr_spec.fixed_d, lang)); if use_pause, pause(0.5); end
        fprintf(['   ' lang.run_ranking.fixed_rel_values '\n'], format_threshold_list(thr_spec.fixed_rel, lang)); if use_pause, pause(0.5); end
        if thr_spec.fixed_rel_sem_cap
            fprintf(['   ' lang.run_ranking.fixed_sem_cap_on '\n']); if use_pause, pause(0.5); end
        else
            fprintf(['   ' lang.run_ranking.fixed_sem_cap_off '\n']); if use_pause, pause(0.5); end
        end
    else
        if thr_spec.any_fixed
            fprintf(['   ' lang.run_ranking.method_mixed '\n']); if use_pause, pause(0.5); end
            fprintf(['   ' lang.run_ranking.fixed_delta_values '\n'], format_threshold_list(thr_spec.fixed_d, lang)); if use_pause, pause(0.5); end
            fprintf(['   ' lang.run_ranking.fixed_rel_values '\n'], format_threshold_list(thr_spec.fixed_rel, lang)); if use_pause, pause(0.5); end
            if any(thr_spec.is_fixed_rel)
                if thr_spec.fixed_rel_sem_cap
                    fprintf(['   ' lang.run_ranking.fixed_sem_cap_on '\n']); if use_pause, pause(0.5); end
                else
                    fprintf(['   ' lang.run_ranking.fixed_sem_cap_off '\n']); if use_pause, pause(0.5); end
                end
            end
        end
        if ~isempty(cfg.manual_B_thr)
            fprintf(['   ' lang.run_ranking.method_manual '\n'], cfg.manual_B_thr); if use_pause, pause(0.5); end
        else
            cfg_thr = cfg.bootstrap_thresholds;
            fprintf(['   ' lang.run_ranking.method_auto '\n']); if use_pause, pause(0.5); end
            if isempty(cfg_thr.smoothing_window)
                fprintf(['   ' lang.run_ranking.convergence_simple '\n']); if use_pause, pause(0.5); end
            else
                fprintf(['   ' lang.run_ranking.convergence_robust '\n']); if use_pause, pause(0.5); end
                fprintf(['   ' lang.run_ranking.smoothing_window '\n'], cfg_thr.smoothing_window); if use_pause, pause(0.5); end
                fprintf(['   ' lang.run_ranking.stable_runs '\n'], cfg_thr.convergence_streak_needed); if use_pause, pause(0.5); end
            end
            fprintf(['   ' lang.run_ranking.b_range '\n'], cfg_thr.B_start, cfg_thr.B_step, cfg_thr.B_end); if use_pause, pause(0.5); end
            fprintf(['   ' lang.run_ranking.trials_per_b '\n'], cfg_thr.n_trials); if use_pause, pause(0.5); end
            fprintf(['   ' lang.run_ranking.tolerance '\n'], cfg_thr.convergence_tolerance * 100); if use_pause, pause(0.5); end
        end
    end

    % Display settings for BCa confidence interval calculation.
    fprintf(['\n-> ' lang.run_ranking.bca_bootstrap '\n']); if use_pause, pause(0.5); end
    if ~isempty(cfg.manual_B_ci)
        fprintf(['   ' lang.run_ranking.method_manual '\n'], cfg.manual_B_ci); if use_pause, pause(0.5); end
    else
        cfg_ci = cfg.bootstrap_ci;
        fprintf(['   ' lang.run_ranking.method_auto '\n']); if use_pause, pause(0.5); end
        if isempty(cfg_ci.smoothing_window)
            fprintf(['   ' lang.run_ranking.convergence_simple '\n']); if use_pause, pause(0.5); end
        else
            fprintf(['   ' lang.run_ranking.convergence_robust '\n']); if use_pause, pause(0.5); end
            fprintf(['   ' lang.run_ranking.smoothing_window '\n'], cfg_ci.smoothing_window); if use_pause, pause(0.5); end
            fprintf(['   ' lang.run_ranking.stable_runs '\n'], cfg_ci.convergence_streak_needed); if use_pause, pause(0.5); end
        end
        fprintf(['   ' lang.run_ranking.b_range '\n'], cfg_ci.B_start, cfg_ci.B_step, cfg_ci.B_end); if use_pause, pause(0.5); end
        fprintf(['   ' lang.run_ranking.trials_per_b '\n'], cfg_ci.n_trials); if use_pause, pause(0.5); end
        fprintf(['   ' lang.run_ranking.tolerance '\n'], cfg_ci.convergence_tolerance * 100); if use_pause, pause(0.5); end
    end

    % Display settings for rank stability analysis.
    fprintf(['\n-> ' lang.run_ranking.cluster_bootstrap '\n']); if use_pause, pause(0.5); end
    if ~isempty(cfg.manual_B_rank)
        fprintf(['   ' lang.run_ranking.method_manual '\n'], cfg.manual_B_rank); if use_pause, pause(0.5); end
    else
        cfg_rank = cfg.bootstrap_ranks;
        fprintf(['   ' lang.run_ranking.method_auto '\n']); if use_pause, pause(0.5); end
        if isempty(cfg_rank.smoothing_window)
            fprintf(['   ' lang.run_ranking.convergence_simple '\n']); if use_pause, pause(0.5); end
        else
            fprintf(['   ' lang.run_ranking.convergence_robust '\n']); if use_pause, pause(0.5); end
            fprintf(['   ' lang.run_ranking.smoothing_window '\n'], cfg_rank.smoothing_window); if use_pause, pause(0.5); end
            fprintf(['   ' lang.run_ranking.stable_runs '\n'], cfg_rank.convergence_streak_needed); if use_pause, pause(0.5); end
        end
        fprintf(['   ' lang.run_ranking.b_range '\n'], cfg_rank.B_start, cfg_rank.B_step, cfg_rank.B_end); if use_pause, pause(0.5); end
        fprintf(['   ' lang.run_ranking.trials_per_b '\n'], cfg_rank.n_trials); if use_pause, pause(0.5); end
        fprintf(['   ' lang.run_ranking.tolerance '\n'], cfg_rank.convergence_tolerance * 100); if use_pause, pause(0.5); end
    end

    fprintf('--------------------------------------------------\n');
    
    % Update config with timestamp
    config.timestamp = char(timestamp_folder);
    
    %% 3. Reproducibility Setup
    orig_stream = RandStream.getGlobalStream();
    % Create four independent substream-capable streams (Thresholds, BCa, Ranking, Power)
    % to guarantee stage isolation without cross-stage substream collisions.
    if userInput.reproducible
        % Use a fixed seed for reproducible results.
        streams_cell = RandStream.create('mlfg6331_64', 'NumStreams', 4, 'Seed', userInput.seed, 'CellOutput', true);
        fprintf(['\n' lang.run_ranking.rng_reproducible '\n'], userInput.seed);
    else
        % Use a shuffled seed for non-deterministic results.
        streams_cell = RandStream.create('mlfg6331_64', 'NumStreams', 4, 'Seed', 'shuffle', 'CellOutput', true);
        fprintf(['\n' lang.run_ranking.rng_shuffle '\n']);
    end
    s = streams_cell{1};
    stage_streams = struct( ...
        'thresholds', streams_cell{1}, ...
        'bca',        streams_cell{2}, ...
        'ranks',      streams_cell{3}, ...
        'power',      streams_cell{4});
    RandStream.setGlobalStream(s); % Set the primary stream as the global default.

    %% 4. Parallel Processing Initialization
    % Determine intended number of workers (accept both char 'auto' and MATLAB string "auto")
    is_auto_workers = (ischar(userInput.num_workers) && strcmpi(strtrim(userInput.num_workers), 'auto')) || ...
                      (isstring(userInput.num_workers) && isscalar(userInput.num_workers) && strcmpi(strtrim(userInput.num_workers), "auto"));
    if is_auto_workers
        target_workers = max(1, parcluster('local').NumWorkers);
        is_auto = true;
    else
        target_workers = double(userInput.num_workers);
        is_auto = false;
    end

    % Check if a pool is already running 
    currentPool = gcp('nocreate');

    if ~isempty(currentPool)
        if currentPool.NumWorkers ~= target_workers
            % Mismatch -> Restart
            fprintf([lang.run_ranking.pool_restart_mismatch '\n'], currentPool.NumWorkers, target_workers);
            delete(currentPool);
            currentPool = []; % Ensure it enters the creation block below
        else
            % Match -> Reuse
            fprintf([lang.run_ranking.pool_active_skip '\n'], currentPool.NumWorkers);
        end
    end

    if isempty(currentPool)
        % No pool exists (or was just deleted) -> Start one
        if is_auto
            fprintf([lang.run_ranking.parallel_start_auto '\n'], target_workers);
        else
            fprintf([lang.run_ranking.parallel_start_manual '\n'], target_workers);
        end
        % SpmdEnabled=false reduces overhead since HERA only uses parfor, not SPMD features.
        % This optimization is recommended for pure parfor workloads.
        currentPool = parpool(target_workers, 'SpmdEnabled', false);
    end
    
    % Store actual worker count in config for use by all bootstrap functions.
    config.num_workers = currentPool.NumWorkers;
    
    % Explicitly tell the parallel workers where the +HERA package is located.
    if ~isempty(currentPool)
        try
            % Get the directory containing this file (which is inside +HERA/+run)
            [functionPath, ~, ~] = fileparts(mfilename('fullpath'));
            % We need the Parent of Parent of functionPath to get the root of package
            % Setup file is in .../+HERA/+run/
            % functionPath is .../+HERA/+run
            % parent is .../+HERA
            % grandParent is .../
            packageParentDir = fileparts(fileparts(functionPath)); 
            
            % Ensure it is on the Client path
            addpath(packageParentDir);
            
            % Force all workers to add this path AND WAIT until they are done
            F = parfevalOnAll(currentPool, @addpath, 0, packageParentDir);
            wait(F); 
            
        catch ME
            fprintf([lang.run_ranking.path_warning '\n'], ME.message);
        end
    end
    
    % Pack outputs
    setupData.output_dir = output_dir;
    setupData.graphics_dir = graphics_dir;
    setupData.pdf_dir = pdf_dir;
    setupData.csv_dir = csv_dir;
    setupData.log_path = log_path;
    setupData.base_name = base_name;
    setupData.lang = lang;
    setupData.config = config;
    setupData.s = s;
    setupData.stage_streams = stage_streams;
    setupData.orig_stream = orig_stream;
    setupData.timestamp = timestamp_folder;
    setupData.num_workers = currentPool.NumWorkers; % Store actual worker count for bootstrap functions
end

function out_str = format_threshold_list(vals, lang)
% FORMAT_THRESHOLD_LIST - Formats a [1 x M] threshold vector with 'auto' for NaN entries.
    tokens = cell(1, numel(vals));
    for idx = 1:numel(vals)
        if isnan(vals(idx))
            tokens{idx} = lang.general.auto;
        else
            tokens{idx} = sprintf('%.3f', vals(idx));
        end
    end
    out_str = ['[', strjoin(tokens, ', '), ']'];
end
