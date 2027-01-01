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
% Workflow:
%   1. Load language pack and defaults, deep-merge/sanitize userInput, and validate modes/thresholds.
%   2. Create unique timestamped output folders, start diary logging, and persist configuration.json.
%   3. Create four independent substream-capable RNG streams (Thresholds, BCa, Ranks, Power).
%   4. Start or reuse the parallel pool, synchronize +HERA on workers, and pack setupData.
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
%       .stage_streams - Struct of 4 independent RNG streams (.thresholds, .bca, .ranks, .power).
%       .orig_stream   - Original global RandStream captured for RAII restoration on exit.
%       .num_workers   - Active parallel pool worker count.
%       .timestamp     - Timestamp string used for folder naming.
%       .diary_cleanup  - RAII onCleanup handle keeping the diary active until run_ranking exits.
%       .stream_cleanup - RAII onCleanup handle keeping the global RandStream active until caller exits.
%
% Author: Lukas von Erdmannsdorff

    %% 1. Configuration Setup
    
    % Import the HERA namespace to find internal functions
    import HERA.*

    % Load Central Defaults 
    defaults = HERA.default(); 

    % Ensure language is set immediately as it is needed for logging/error messages
    if ~isfield(userInput, 'language') || isempty(userInput.language) || ...
            (ischar(userInput.language) && isempty(strtrim(userInput.language))) || ...
            (isstring(userInput.language) && isscalar(userInput.language) && strlength(strtrim(userInput.language)) == 0)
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
    % Normalize string arrays or cell arrays to {1 x M} cellstr before numel() so scalar char 'AUC' fails fast.
    if isstring(userInput.metric_names)
        userInput.metric_names = cellstr(userInput.metric_names(:)');
    elseif iscell(userInput.metric_names) && all(cellfun(@(c) ischar(c) || (isstring(c) && isscalar(c)), userInput.metric_names))
        userInput.metric_names = cellstr(string(userInput.metric_names(:)'));
    else
        error('HERA:Setup:MissingMetricNames', '%s', lang.errors.metric_names_missing);
    end
    num_metrics = numel(userInput.metric_names);
    if num_metrics < 1 || num_metrics > 3
        error('HERA:InvalidInput', lang.errors.invalid_metric_count_range, num_metrics);
    end

    % Capture whether caller explicitly provided ranking_mode before fill_defaults inserts default 'M1_M2_M3'.
    has_explicit_mode = isfield(userInput, 'ranking_mode') && ~isempty(userInput.ranking_mode);

    % Migrate legacy split-brain nested userInput.config fields to root before fill_defaults and strip .config.
    if isfield(userInput, 'config')
        if isstruct(userInput.config) && isscalar(userInput.config)
            legacy_fields = {'manual_B_thr', 'bootstrap_thresholds', ...
                             'manual_B_ci', 'bootstrap_ci', ...
                             'manual_B_rank', 'bootstrap_ranks', ...
                             'fixed_d_thresh', 'fixed_rel_thresh', 'fixed_rel_sem_cap', ...
                             'ci_level', 'alphas'};
            for lf_idx = 1:numel(legacy_fields)
                lf = legacy_fields{lf_idx};
                if isfield(userInput.config, lf) && ~isfield(userInput, lf)
                    userInput.(lf) = userInput.config.(lf);
                end
            end
        end
        userInput = rmfield(userInput, 'config');
    end

    % Capture whether caller explicitly provided alphas (including via legacy .config) before fill_defaults inserts 3-element default.
    has_explicit_alphas = isfield(userInput, 'alphas') && ~isempty(userInput.alphas);

    % Use Utils helper for deep merge of defaults (ensures nested structs like 'system' are merged)
    userInput = HERA.start.Utils.fill_defaults(userInput, defaults);

    % Sanitize configuration (handles string-to-number conversion for JSON or manual input)
    userInput = HERA.start.Utils.clean_struct(userInput);

    % Strictly parse boolean flags so string 'false' never evaluates as true.
    bool_fields = {'reproducible', 'create_reports', 'run_sensitivity_analysis', 'run_power_analysis', 'check_updates'};
    for bf_idx = 1:numel(bool_fields)
        bf = bool_fields{bf_idx};
        userInput.(bf) = HERA.start.Utils.parse_logical_flag(userInput.(bf), bf, lang, 'HERA:InvalidInput');
    end
    for opt_bf = {'quiet_mode', 'create_csvs', 'non_interactive'}
        bf = opt_bf{1};
        if isfield(userInput, bf)
            if isempty(userInput.(bf))
                % Strip empty sentinels (JSON null / Python None / []) so downstream logical && guards never crash.
                userInput = rmfield(userInput, bf);
            else
                userInput.(bf) = HERA.start.Utils.parse_logical_flag(userInput.(bf), bf, lang, 'HERA:InvalidInput');
            end
        end
    end

    % Validate fileType fail-fast in file-based mode before pool startup or folder creation.
    has_custom_data = isfield(userInput, 'custom_data') && ~isempty(userInput.custom_data);
    if ~has_custom_data
        ft_ok = ischar(userInput.fileType) || (isstring(userInput.fileType) && isscalar(userInput.fileType));
        ft_val = '';
        if ft_ok
            ft_val = lower(strtrim(char(userInput.fileType)));
        end
        if ~ft_ok || ~any(strcmp(ft_val, {'.csv', '.xlsx'}))
            error('HERA:InvalidInput', lang.errors.invalid_file_type_config, ft_val);
        end
        userInput.fileType = ft_val;
    end

    % Default ranking_mode by metric count only when omitted by the caller (never mask explicit invalid modes).
    if ~has_explicit_mode
        if num_metrics == 1
            userInput.ranking_mode = 'M1';
        elseif num_metrics == 2
            userInput.ranking_mode = 'M1_M2';
        else
            userInput.ranking_mode = 'M1_M2_M3';
        end
    end

    % Validate ranking_mode fail-fast before initializing parallel pools or running bootstraps
    valid_ranking_modes = {'M1', 'M1_M2', 'M1_M3A', 'M1_M3B', 'M1_M2_M3', 'M1_M3B_M3B', 'M1_POOLED'};
    if ~(ischar(userInput.ranking_mode) || (isstring(userInput.ranking_mode) && isscalar(userInput.ranking_mode))) ...
            || ~any(strcmp(char(userInput.ranking_mode), valid_ranking_modes))
        error('HERA:InvalidRankingMode', lang.errors.invalid_ranking_mode, strjoin(valid_ranking_modes, ', '));
    end
    userInput.ranking_mode = char(userInput.ranking_mode);

    % Fail-fast metric-count compatibility check for every ranking mode
    if strcmp(userInput.ranking_mode, 'M1') && num_metrics ~= 1
        error('HERA:InvalidRankingMode', lang.errors.invalid_ranking_mode_metric_count, userInput.ranking_mode, 1, num_metrics);
    elseif any(strcmp(userInput.ranking_mode, {'M1_M2', 'M1_M3A', 'M1_M3B'})) && num_metrics ~= 2
        error('HERA:InvalidRankingMode', lang.errors.invalid_ranking_mode_metric_count, userInput.ranking_mode, 2, num_metrics);
    elseif any(strcmp(userInput.ranking_mode, {'M1_M2_M3', 'M1_M3B_M3B'})) && num_metrics ~= 3
        error('HERA:InvalidRankingMode', lang.errors.invalid_ranking_mode_metric_count, userInput.ranking_mode, 3, num_metrics);
    elseif strcmp(userInput.ranking_mode, 'M1_POOLED') && num_metrics < 2
        error('HERA:InvalidRankingMode', lang.errors.invalid_ranking_mode_min_metrics, userInput.ranking_mode, 2, num_metrics);
    end

    % Disable hierarchy-permutation sensitivity analysis for single-metric and permutation-invariant pooled modes.
    if num_metrics == 1 || strcmp(userInput.ranking_mode, 'M1_POOLED')
        userInput.run_sensitivity_analysis = false;
        userInput.selected_permutations = 1:num_metrics;
    end

    % Detect worker execution context upfront (prevents nested parpool/parcluster/addpath inside parfeval workers).
    try
        is_on_worker = ~isempty(getCurrentTask());
    catch
        is_on_worker = false;
    end

    % Validate num_workers fail-fast before creating output folders or mutating global RNG stream.
    is_auto = false;
    target_workers = 1;
    if is_on_worker
        userInput.num_workers = 1;
    else
        [is_auto, target_workers, max_local_workers] = validate_and_resolve_workers(userInput.num_workers, lang);
        if ~is_auto
            if target_workers > max_local_workers
                warning('HERA:Setup:WorkersClamped', lang.warnings.workers_clamped, ...
                    target_workers, max_local_workers, max_local_workers);
                target_workers = max_local_workers;
            end
            userInput.num_workers = target_workers;
        end
    end

    % Validate and compute target memory (deferred logging runs after diary starts below).
    [userInput, ram_log_info] = resolve_target_memory(userInput, lang);

    % Validate statistical parameters (alphas, ci_level, seed) fail-fast before creating output dirs or pools.
    % Checking numeric/domain before length expansion prevents char inputs (e.g. '0.05%') from turning into ASCII codes.
    raw_alphas = userInput.alphas;
    if ~isnumeric(raw_alphas) || ~isreal(raw_alphas) || ~isvector(raw_alphas) || ...
            any(~isfinite(raw_alphas)) || any(raw_alphas <= 0 | raw_alphas >= 1)
        error('HERA:InvalidInput', lang.errors.invalid_alphas, num_metrics);
    end
    raw_alphas = reshape(double(raw_alphas), 1, []);
    if isscalar(raw_alphas)
        userInput.alphas = repmat(raw_alphas, 1, num_metrics);
    elseif numel(raw_alphas) == num_metrics
        userInput.alphas = raw_alphas;
    elseif ~has_explicit_alphas || (num_metrics < numel(defaults.alphas) && isequal(raw_alphas, reshape(defaults.alphas, 1, [])))
        % Default 3-element alphas from HERA.default() (incl. pre-filled by start_ranking/MainConfig) shrinks cleanly for 1-2 metrics.
        userInput.alphas = repmat(raw_alphas(1), 1, num_metrics);
    else
        error('HERA:InvalidInput', lang.errors.invalid_alphas, num_metrics);
    end

    if ~isnumeric(userInput.ci_level) || ~isscalar(userInput.ci_level) || ~isreal(userInput.ci_level) || ...
            ~isfinite(userInput.ci_level) || userInput.ci_level <= 0 || userInput.ci_level >= 1
        error('HERA:InvalidInput', '%s', lang.errors.invalid_ci_level);
    end
    userInput.ci_level = double(userInput.ci_level);

    if userInput.reproducible
        if ~isnumeric(userInput.seed) || ~isscalar(userInput.seed) || ~isreal(userInput.seed) || ...
                ~isfinite(userInput.seed) || userInput.seed < 0 || userInput.seed > (2^32 - 1) || ...
                userInput.seed ~= floor(userInput.seed)
            error('HERA:InvalidInput', '%s', lang.errors.invalid_seed);
        end
        userInput.seed = double(userInput.seed);
    end

    % Validate plot_theme fail-fast (HERA.design runs unconditionally at Step 5b regardless of create_reports).
    if ~(ischar(userInput.plot_theme) || (isstring(userInput.plot_theme) && isscalar(userInput.plot_theme))) || ...
            isempty(strtrim(char(userInput.plot_theme)))
        error('HERA:InvalidInput', '%s', lang.errors.invalid_plot_theme);
    end
    userInput.plot_theme = char(strtrim(userInput.plot_theme));

    % Validate power_simulations fail-fast when power analysis is enabled (avoids failing only at Step 10).
    if userInput.run_power_analysis
        if ~isnumeric(userInput.power_simulations) || ~isscalar(userInput.power_simulations) || ...
                ~isreal(userInput.power_simulations) || ~isfinite(userInput.power_simulations) || ...
                userInput.power_simulations < 1 || userInput.power_simulations ~= floor(userInput.power_simulations)
            error('HERA:PowerAnalysis:InvalidSimulations', '%s', lang.errors.invalid_sims_type);
        end
        userInput.power_simulations = double(userInput.power_simulations);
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

    % Validate active bootstrap stages (manual B or convergence grid/trials) fail-fast before pool startup.
    if ~thr_spec.all_fixed
        validate_bootstrap_stage(userInput.manual_B_thr, userInput.bootstrap_thresholds, 'Thresholds', lang);
    end
    validate_bootstrap_stage(userInput.manual_B_ci, userInput.bootstrap_ci, 'BCa', lang);
    validate_bootstrap_stage(userInput.manual_B_rank, userInput.bootstrap_ranks, 'BootstrapRanking', lang);

    % Normalize and validate selected_permutations (Row 1 is always the primary hierarchy).
    % Handles jsondecode turning a 1-row JSON array [1, 2] into an [M x 1] column vector [1; 2].
    if ~userInput.run_sensitivity_analysis || num_metrics == 1
        userInput.selected_permutations = 1:num_metrics;
    elseif isempty(userInput.selected_permutations)
        % Full permutations for sensitivity analysis with primary order in row 1
        % flipud is required because MATLAB's perms() emits reverse lexicographic order ([1..M] last).
        userInput.selected_permutations = flipud(perms(1:num_metrics));
    else
        userInput.selected_permutations = validate_selected_permutations(userInput.selected_permutations, num_metrics, lang);
    end

    % Build synchronized config directly from root userInput (never carrying nested .config/.prepare/.multitask).
    userInput.config = userInput;
    if isfield(userInput.config, 'prepare')
        userInput.config = rmfield(userInput.config, 'prepare');
    end
    if isfield(userInput.config, 'multitask')
        userInput.config = rmfield(userInput.config, 'multitask');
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
    is_batch_mode = isfield(userInput, 'non_interactive') && userInput.non_interactive;
    is_diagnostic_batch = isfield(userInput, 'create_reports') && ~userInput.create_reports;
    use_pause = ~is_in_memory && ~is_quiet && ~is_diagnostic_batch && ~is_batch_mode && ~batchStartupOptionUsed;

    fprintf('=======================\n');
    fprintf('%s\n', lang.run_ranking.header);
    fprintf('=======================\n');
    fprintf([lang.start_ranking.version_info '\n'], HERA.get_version());
    if use_pause, pause(0.5); end

    % Log target memory inside diary so Ranking_*.txt records effective RAM budget.
    if ram_log_info.has_manual
        fprintf('%s', sprintf(lang.run_ranking.ram_manual, ram_log_info.target_memory));
    elseif isnan(ram_log_info.ram_gb)
        fprintf('%s', sprintf(lang.run_ranking.ram_fallback, ram_log_info.ram_status, ram_log_info.target_memory));
    else
        fprintf('%s', sprintf(lang.run_ranking.ram_auto, ram_log_info.ram_gb, ram_log_info.target_memory));
    end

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
        if isfield(userInputToSave, 'system')
            userInputToSave.system = HERA.start.Utils.strip_system_heuristics(userInputToSave.system);
        end
        
        % Remove redundant internal config struct and in-memory raw matrices before saving
        if isfield(userInputToSave, 'config')
            userInputToSave = rmfield(userInputToSave, 'config');
        end
        if isfield(userInputToSave, 'custom_data')
            userInputToSave = rmfield(userInputToSave, 'custom_data');
        end
        if isfield(userInputToSave, 'prepare')
            userInputToSave = rmfield(userInputToSave, 'prepare');
        end
        if isfield(userInputToSave, 'multitask')
            userInputToSave = rmfield(userInputToSave, 'multitask');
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
        print_bootstrap_stage_summary(config.manual_B_thr, config.bootstrap_thresholds, lang, use_pause);
    end

    % Display settings for BCa confidence interval calculation.
    fprintf(['\n-> ' lang.run_ranking.bca_bootstrap '\n']); if use_pause, pause(0.5); end
    print_bootstrap_stage_summary(config.manual_B_ci, config.bootstrap_ci, lang, use_pause);

    % Display settings for rank stability analysis.
    fprintf(['\n-> ' lang.run_ranking.cluster_bootstrap '\n']); if use_pause, pause(0.5); end
    print_bootstrap_stage_summary(config.manual_B_rank, config.bootstrap_ranks, lang, use_pause);

    fprintf('--------------------------------------------------\n');
    
    % Update config with timestamp
    config.timestamp = char(timestamp_folder);
    
    %% 3. Reproducibility Setup
    % Capture caller's global stream so run_ranking's onCleanup restores it without global side effects.
    orig_stream = RandStream.getGlobalStream();
    % Create four independent substream-capable streams (Thresholds, BCa, Ranking, Power)
    % to guarantee stage isolation without cross-stage substream collisions.
    % 'mlfg6331_64' is used because it supports independent parallel streams and Substream (unlike default 'mt19937ar').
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
    % Transfer onCleanup ownership via setupData (mirroring diary_cleanup) so orig_stream is restored
    % automatically on Section 4 errors or caller exit without prematurely reverting on return.
    setupData.stream_cleanup = onCleanup(@() RandStream.setGlobalStream(orig_stream));

    %% 4. Parallel Processing Initialization
    % Worker-guard & serial bypass:
    % - On a parfeval worker (is_on_worker), nested gcp/parpool/addpath calls are illegal; force 1 worker.
    % - When explicit num_workers == 1 is requested on the client, run serially without destroying or
    %   restarting any active parallel pool (get_parfor_limit returns 0 for num_workers <= 1).
    if is_on_worker || (~is_auto && target_workers == 1)
        config.num_workers = 1;
        setupData.num_workers = 1;
    else
        % Check if a pool is already running.
        currentPool = gcp('nocreate');

        if ~isempty(currentPool)
            if is_auto
                % Preserve any active cluster/Slurm/local pool unchanged under 'auto' (never destroy user pools).
                fprintf([lang.run_ranking.pool_active_skip '\n'], currentPool.NumWorkers);
            elseif currentPool.NumWorkers ~= target_workers
                % Explicit numeric worker count differs -> Restart pool.
                fprintf([lang.run_ranking.pool_restart_mismatch '\n'], currentPool.NumWorkers, target_workers);
                delete(currentPool);
                currentPool = [];
            else
                % Exact match -> Reuse active pool.
                fprintf([lang.run_ranking.pool_active_skip '\n'], currentPool.NumWorkers);
            end
        end

        if isempty(currentPool)
            % No pool exists (or was just restarted) -> Start a local pool respecting HPC scheduler CPU limits.
            if is_auto
                fprintf([lang.run_ranking.parallel_start_auto '\n'], target_workers);
            else
                fprintf([lang.run_ranking.parallel_start_manual '\n'], target_workers);
            end
            % SpmdEnabled=false reduces overhead since HERA only uses parfor/parfeval, not SPMD blocks.
            currentPool = parpool(target_workers, 'SpmdEnabled', false);
        end

        % Store actual worker count in config for use by all bootstrap functions.
        config.num_workers = currentPool.NumWorkers;

        % Explicitly tell the parallel workers where the +HERA package is located.
        % Skipped in deployed CTF runtimes where packaged paths are managed internally and addpath is disallowed.
        if ~isdeployed
            try
                % Resolve package root two levels above .../+HERA/+run/ (parent of +HERA).
                [functionPath, ~, ~] = fileparts(mfilename('fullpath'));
                packageParentDir = fileparts(fileparts(functionPath));
                % Ensure the root is on the client path and wait until all workers register it.
                addpath(packageParentDir);
                F = parfevalOnAll(currentPool, @addpath, 0, packageParentDir);
                % wait(F) blocks until every worker registers +HERA, preventing intermittent Undefined function races in parfor.
                wait(F);
            catch ME
                fprintf([lang.run_ranking.path_warning '\n'], ME.message);
            end
        end

        setupData.num_workers = currentPool.NumWorkers;
    end
    
    % Pack remaining outputs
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
end

function [is_auto_workers, target_workers, max_local_workers] = validate_and_resolve_workers(raw_workers, lang)
% VALIDATE_AND_RESOLVE_WORKERS - Strictly validates num_workers ('auto' or finite positive integer).
%
% Inputs:
%   raw_workers - Candidate num_workers value from config.
%   lang        - (struct) Localized language pack.
%
% Outputs:
%   is_auto_workers   - (logical) True when 'auto' was requested.
%   target_workers    - (double) Requested integer worker count (>= 1).
%   max_local_workers - (double) Maximum worker count reported by parcluster('local').
    max_local_workers = max(1, parcluster('local').NumWorkers);
    is_auto_workers = (ischar(raw_workers) && strcmpi(strtrim(raw_workers), 'auto')) || ...
                      (isstring(raw_workers) && isscalar(raw_workers) && strcmpi(strtrim(raw_workers), "auto"));
    if is_auto_workers
        % Respect HPC scheduler CPU allocations (Slurm/PBS/SGE) when auto-sizing a new local pool.
        hpc_cpus = detect_hpc_scheduler_cpus();
        if isfinite(hpc_cpus) && hpc_cpus >= 1
            target_workers = min(max_local_workers, hpc_cpus);
        else
            target_workers = max_local_workers;
        end
        return;
    end
    if ~isnumeric(raw_workers) || ~isscalar(raw_workers) || ~isreal(raw_workers) || ...
            ~isfinite(raw_workers) || raw_workers < 1 || raw_workers ~= floor(raw_workers)
        error('HERA:Setup:InvalidWorkers', '%s', lang.errors.invalid_workers);
    end
    target_workers = double(raw_workers);
end

function hpc_cpus = detect_hpc_scheduler_cpus()
% DETECT_HPC_SCHEDULER_CPUS - Reads CPU allocation from SLURM_CPUS_PER_TASK, PBS_NP, or NSLOTS.
%
% Outputs:
%   hpc_cpus - (double) Positive integer CPU allocation, or NaN if no HPC scheduler env var is set.
    hpc_cpus = NaN;
    env_vars = {'SLURM_CPUS_PER_TASK', 'PBS_NP', 'NSLOTS'};
    for k = 1:numel(env_vars)
        raw = strtrim(getenv(env_vars{k}));
        if ~isempty(raw)
            val = str2double(raw);
            if isreal(val) && isfinite(val) && val >= 1 && val == floor(val)
                hpc_cpus = double(val);
                return;
            end
        end
    end
end

function perm_mat = validate_selected_permutations(raw_perms, num_metrics, lang)
% VALIDATE_SELECTED_PERMUTATIONS - Normalizes 1D JSON column vectors and validates permutation rows.
%
% Inputs:
%   raw_perms   - Candidate selected_permutations vector or matrix.
%   num_metrics - (double) Number of selected metrics M.
%   lang        - (struct) Localized language pack.
%
% Outputs:
%   perm_mat    - [P x M] validated permutation matrix.
    if ~isnumeric(raw_perms) || ~isreal(raw_perms) || ~ismatrix(raw_perms) || ...
            any(~isfinite(raw_perms), 'all') || any(raw_perms ~= floor(raw_perms), 'all')
        error('HERA:Setup:InvalidPermutations', lang.errors.invalid_permutations, num_metrics);
    end
    perm_mat = double(raw_perms);
    % jsondecode turns a 1-row JSON array [1, 2] into an [M x 1] column vector [1; 2].
    if isvector(perm_mat) && numel(perm_mat) == num_metrics
        perm_mat = reshape(perm_mat, 1, num_metrics);
    end
    if size(perm_mat, 2) ~= num_metrics || any(perm_mat < 1, 'all') || ...
            numel(unique(perm_mat(1, :))) ~= num_metrics || ...
            size(unique(perm_mat, 'rows'), 1) ~= size(perm_mat, 1)
        error('HERA:Setup:InvalidPermutations', lang.errors.invalid_permutations, num_metrics);
    end
    ref_sorted = sort(perm_mat(1, :));
    for r = 2:size(perm_mat, 1)
        if ~isequal(sort(perm_mat(r, :)), ref_sorted)
            error('HERA:Setup:InvalidPermutations', lang.errors.invalid_permutations, num_metrics);
        end
    end
end

function [userInput, log_info] = resolve_target_memory(userInput, lang)
% RESOLVE_TARGET_MEMORY - Validates manual target_memory or computes automatic RAM-based budget.
%
% Inputs:
%   userInput - (struct) User/default configuration containing optional system.target_memory.
%   lang      - (struct) Localized language pack containing run_ranking error strings.
%
% Outputs:
%   userInput - (struct) Updated configuration with numeric userInput.system.target_memory.
%   log_info  - (struct) Deferred logging metadata emitted after diary startup.
    has_manual_mem = false;
    manual_mem = [];
    if isfield(userInput, 'system') && isstruct(userInput.system) && isfield(userInput.system, 'target_memory')
        manual_mem = userInput.system.target_memory;
        is_auto = (isstring(manual_mem) && isscalar(manual_mem) && strcmpi(strtrim(manual_mem), "auto")) || ...
                  (ischar(manual_mem) && strcmpi(strtrim(manual_mem), 'auto'));
        if ~isempty(manual_mem) && ~is_auto
            if ~isnumeric(manual_mem) || ~isscalar(manual_mem) || ~isreal(manual_mem) || ...
                    ~isfinite(manual_mem) || manual_mem <= 0
                error('HERA:Setup:InvalidTargetMemory', '%s', lang.errors.invalid_target_memory);
            end
            has_manual_mem = true;
            manual_mem = double(manual_mem);
            userInput.system.target_memory = manual_mem;
        end
    end

    log_info = struct('has_manual', has_manual_mem, 'target_memory', manual_mem, 'ram_gb', NaN, 'ram_status', "");
    if ~has_manual_mem
        [calc_mem, ram_gb, ram_status] = HERA.run.get_target_memory(userInput);
        userInput.system.target_memory = calc_mem;
        log_info.target_memory = calc_mem;
        log_info.ram_gb = ram_gb;
        log_info.ram_status = ram_status;
    end
end

function print_bootstrap_stage_summary(manual_B, stage_cfg, lang, use_pause)
% PRINT_BOOTSTRAP_STAGE_SUMMARY - Prints manual or automatic convergence settings for one bootstrap stage.
%
% Inputs:
%   manual_B  - (double or []) Manual bootstrap iteration count, or empty for auto-convergence.
%   stage_cfg - (struct) Stage bootstrap configuration (B_start/step/end, n_trials, smoothing/tolerance).
%   lang      - (struct) Localized language pack containing run_ranking summary strings.
%   use_pause - (logical) Whether to pause briefly between console lines.
    if ~isempty(manual_B)
        fprintf(['   ' lang.run_ranking.method_manual '\n'], manual_B); if use_pause, pause(0.5); end
        return;
    end
    fprintf(['   ' lang.run_ranking.method_auto '\n']); if use_pause, pause(0.5); end
    [use_robust, smooth_win, streak_req] = HERA.start.Utils.resolve_robust_convergence(stage_cfg);
    if ~use_robust
        fprintf(['   ' lang.run_ranking.convergence_simple '\n']); if use_pause, pause(0.5); end
    else
        fprintf(['   ' lang.run_ranking.convergence_robust '\n']); if use_pause, pause(0.5); end
        fprintf(['   ' lang.run_ranking.smoothing_window '\n'], smooth_win); if use_pause, pause(0.5); end
        fprintf(['   ' lang.run_ranking.stable_runs '\n'], streak_req); if use_pause, pause(0.5); end
    end
    fprintf(['   ' lang.run_ranking.b_range '\n'], stage_cfg.B_start, stage_cfg.B_step, stage_cfg.B_end); if use_pause, pause(0.5); end
    fprintf(['   ' lang.run_ranking.trials_per_b '\n'], stage_cfg.n_trials); if use_pause, pause(0.5); end
    fprintf(['   ' lang.run_ranking.tolerance '\n'], stage_cfg.convergence_tolerance * 100); if use_pause, pause(0.5); end
end

function validate_bootstrap_stage(manual_B, stage_cfg, stage_tag, lang)
% VALIDATE_BOOTSTRAP_STAGE - Validates manual_B or automatic convergence grid fail-fast before pool startup.
%
% Inputs:
%   manual_B  - Manual bootstrap iteration count ([] = automatic convergence search).
%   stage_cfg - (struct) Stage bootstrap configuration (B_start, B_step, B_end, n_trials).
%   stage_tag - (char) Error identifier stage tag ('Thresholds', 'BCa', or 'BootstrapRanking').
%   lang      - (struct) Localized language pack.
    if ~isempty(manual_B)
        if ~isnumeric(manual_B) || ~isscalar(manual_B) || ~isreal(manual_B) || ...
                ~isfinite(manual_B) || manual_B < 1 || manual_B ~= floor(manual_B)
            error(['HERA:' stage_tag ':InvalidManualB'], '%s', lang.errors.invalid_manual_b);
        end
        return;
    end
    b_s = NaN; b_st = NaN; b_e = NaN;
    if isstruct(stage_cfg) && isscalar(stage_cfg)
        if isfield(stage_cfg, 'B_start') && isnumeric(stage_cfg.B_start) && isscalar(stage_cfg.B_start) && isreal(stage_cfg.B_start)
            b_s = double(stage_cfg.B_start);
        end
        if isfield(stage_cfg, 'B_step') && isnumeric(stage_cfg.B_step) && isscalar(stage_cfg.B_step) && isreal(stage_cfg.B_step)
            b_st = double(stage_cfg.B_step);
        end
        if isfield(stage_cfg, 'B_end') && isnumeric(stage_cfg.B_end) && isscalar(stage_cfg.B_end) && isreal(stage_cfg.B_end)
            b_e = double(stage_cfg.B_end);
        end
    end
    if ~isfinite(b_s) || b_s < 1 || b_s ~= floor(b_s) || ...
            ~isfinite(b_st) || b_st <= 0 || b_st ~= floor(b_st) || ...
            ~isfinite(b_e) || b_e < b_s || b_e ~= floor(b_e)
        error(['HERA:' stage_tag ':InvalidBootstrapGrid'], lang.errors.invalid_bootstrap_grid, b_s, b_st, b_e);
    end
    if ~isfield(stage_cfg, 'n_trials') || ~isnumeric(stage_cfg.n_trials) || ~isscalar(stage_cfg.n_trials) || ...
            ~isreal(stage_cfg.n_trials) || ~isfinite(stage_cfg.n_trials) || ...
            stage_cfg.n_trials < 1 || stage_cfg.n_trials ~= floor(stage_cfg.n_trials)
        error(['HERA:' stage_tag ':InvalidBootstrapTrials'], '%s', lang.errors.invalid_bootstrap_trials);
    end
end

function out_str = format_threshold_list(vals, lang)
% FORMAT_THRESHOLD_LIST - Formats a [1 x M] threshold vector with 'auto' for NaN entries.
%
% Inputs:
%   vals    - [1 x M] double vector of threshold values (NaN = dynamic/auto).
%   lang    - (struct) Localized language pack providing lang.general.auto.
%
% Outputs:
%   out_str - (char) Bracketed comma-separated threshold summary string.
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
