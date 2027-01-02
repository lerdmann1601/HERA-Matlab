function results = convergence_analysis(n_sims_per_cond, log_path_or_mode)
% CONVERGENCE_ANALYSIS - Scientific validation of bootstrap and ranking parameters.
%
% Syntax:
%   results = HERA.analysis.convergence_analysis(n_sims_per_cond)
%   results = HERA.analysis.convergence_analysis(n_sims_per_cond, log_path_or_mode)
%
% Description:
%   This function performs a Monte Carlo study to validate the robustness and accuracy
%   of the HERA bootstrap algorithms (Thresholds, BCa CI, Ranking). It simulates various
%   data scenarios (Normal, Skewed, Likert, Bimodal, Small/Large Effects) and compares
%   three different parameter configurations (Relaxed, Default, Strict) against
%   a high-precision Reference ("Truth"). Supports JSON overrides for N and scenarios.
%
% Workflow:
%   1. User Input & Initialization:
%      - Determines output location via Auto-Log logic or User Dialog.
%   2. Configuration:
%      - Defines data scenarios (n=25/50/100, different distributions).
%      - Defines parameter sets for Thresholds, BCa, and Ranking.
%   3. Setup Environment:
%      - Initializes the parallel pool and temporary directories.
%   4. Simulation Loop:
%      - Generates synthetic data for each simulation/scenario.
%      - Calculates the "Truth" (Reference) using very high bootstrap counts (B).
%      - Iteratively tests the three parameter configurations.
%      - Resets random seeds before every step to ensure strict reproducibility.
%   5. Reporting:
%      - Generates scientific plots for every scenario.
%      - Exports detailed simulation results to structured CSV files.
%      - Compiles a global summary PDF report.
%
% Inputs:
%   n_sims_per_cond  - (Optional) Number of simulations per scenario (Default: 15).
%                      Higher values (e.g., 50-100) yield more robust statistics.
%                      Alternatively, this can be a path to a .json configuration file.
%   log_path_or_mode - (Optional) Output configuration (Default: "" -> Auto-Log).
%                      - ""            : Auto-Log to 'Documents/HERA_convergence_Log'.
%                      - "interactive" : Opens folder selection dialog.
%                      - [Path String] : Uses the specified custom path.
%                      Note: Overridden in JSON mode by `output_dir`.
%
% Outputs:
%   results          - Struct containing the raw simulation data (Errors, Costs, Failures)
%                      for all scenarios and methods.
%
% Author: Lukas von Erdmannsdorff

arguments
    n_sims_per_cond = 15
    log_path_or_mode (1,1) string = ""
end

log_path_or_mode = strtrim(log_path_or_mode);
clc;

%% Parse JSON Config if provided
customConfig = struct();
if ischar(n_sims_per_cond) || isstring(n_sims_per_cond)
    configFile = string(n_sims_per_cond);
    if endsWith(configFile, ".json", "IgnoreCase", true)
        if exist(configFile, 'file')
            try
                json_text = fileread(configFile);
                loadedData = jsondecode(json_text);
                % Exported HERA batch configs wrap parameters under 'userInput'; standalone convergence JSONs store keys at top level.
                if isfield(loadedData, 'userInput')
                    customConfig = loadedData.userInput;
                else
                    customConfig = loadedData;
                end

                % Sanitize configuration (convert string numbers to pure doubles)
                customConfig = HERA.start.Utils.clean_struct(customConfig);

                % Extract n_sims_per_cond (fail fast on invalid JSON value instead of defaulting to 15)
                if isfield(customConfig, 'n_sims_per_cond')
                    raw_sims = customConfig.n_sims_per_cond;
                    if ~isnumeric(raw_sims) || ~isscalar(raw_sims) || ~isreal(raw_sims) || ~isfinite(raw_sims) ...
                            || raw_sims <= 0 || mod(raw_sims, 1) ~= 0
                        error('HERA:Convergence:InvalidSimCount', 'JSON field "n_sims_per_cond" must be a positive finite integer.');
                    end
                    n_sims_per_cond = double(raw_sims);
                else
                    n_sims_per_cond = 15;
                end

                % Extract output_dir (trim whitespace so " " triggers Auto-Log Mode)
                if isfield(customConfig, 'output_dir') && (ischar(customConfig.output_dir) || isstring(customConfig.output_dir))
                    log_path_or_mode = strtrim(string(customConfig.output_dir));
                end
            catch ME
                % Preserve explicit InvalidSimCount validation errors instead of wrapping them as ConfigReadError.
                if strcmp(ME.identifier, 'HERA:Convergence:InvalidSimCount')
                    rethrow(ME);
                end
                error('HERA:Convergence:ConfigReadError', 'Error reading configuration file: %s', ME.message);
            end
        else
            error('HERA:Convergence:ConfigNotFound', 'Configuration file not found: %s', configFile);
        end
    else
        error('HERA:Convergence:InvalidFirstArgument', 'First argument must be numeric (n_sims_per_cond) or a path to a .json config file.');
    end
end

% Validate n_sims_per_cond as real finite positive integer scalar
if ~isnumeric(n_sims_per_cond) || ~isscalar(n_sims_per_cond) || ~isreal(n_sims_per_cond) ...
        || ~isfinite(n_sims_per_cond) || n_sims_per_cond <= 0 || mod(n_sims_per_cond, 1) ~= 0
    error('HERA:Convergence:InvalidSimCount', 'n_sims_per_cond must be a positive finite integer.');
end

%% 1. User Input & Initialization
% Handle arguments for custom path or mode
if log_path_or_mode == ""
    % Default: Auto-Log Mode
    [out_dir, path_source] = get_writable_convergence_log_path();
    fprintf('Auto-Log Mode enabled. Saving to: %s (%s)\n', out_dir, path_source);
elseif strcmpi(log_path_or_mode, 'interactive')
    % Interactive Mode (guard headless sessions)
    % Detect headless sessions without usejava('desktop') so JVM-free Standalone Runtime (-R -nojvm) GUI dialogs still work.
    is_headless_gui = batchStartupOptionUsed || ~feature('ShowFigureWindows') || (~ispc && ~ismac && isempty(getenv('DISPLAY')));
    if is_headless_gui
        error('HERA:Convergence:InteractiveNotSupported', ...
            'Interactive folder selection is unavailable in headless mode. Provide an explicit output path.');
    end
    out_dir = uigetdir(pwd, 'Select Folder to Save Robustness Reports');
    if isequal(out_dir, 0)
        fprintf('Cancelled by user.\n');
        results = [];
        return;
    end
else
    % Custom Path Mode
    if ~exist(log_path_or_mode, 'dir')
        mkdir(log_path_or_mode);
    end
    out_dir = log_path_or_mode;
    fprintf('Custom Log Path enabled. Saving to: %s\n', out_dir);
end

base_name = 'Robustness_Report';
t_start = tic;

import HERA.analysis.convergence.*

%% 2. Configuration
% Retrieve all config parameters
[N, modes, scenarios, params, refs, limits, cfg_base, colors, ram_gb] = config(n_sims_per_cond, customConfig);

%% 3. Setup Environment
temp_dir = tempname;
if ~exist(temp_dir, 'dir'), mkdir(temp_dir); end
cleanTemp = onCleanup(@() rmdir(temp_dir, 's'));

try
    lang = HERA.get_language();
    styles = HERA.design('light', 2, true);
catch
    % Minimal stub prevents crashes inside HERA.calculate_thresholds / calculate_ranking if run headless without language/design assets.
    lang = struct('calculating', 'Calc', 'done', 'Done', ...
                  'ranking', struct('checking_stability', ''), ...
                  'warnings', struct('cycle_detected_m2', '', 'cycle_detected_m3', ''));
    styles = struct();
end

% Output Directories setup
ts_str = string(datetime('now'), 'yyyyMMdd_HHmmss');
timestamp_folder = [base_name, '_', char(ts_str)];
final_out_dir = fullfile(out_dir, timestamp_folder);
if ~exist(final_out_dir, 'dir'), mkdir(final_out_dir); end

dir_graphics = fullfile(final_out_dir, 'Graphics');
dirty_pdfs = fullfile(final_out_dir, 'PDF');
if ~exist(dir_graphics, 'dir'), mkdir(dir_graphics); end
if ~exist(dirty_pdfs, 'dir'), mkdir(dirty_pdfs); end

dir_csv = fullfile(final_out_dir, 'CSV');
if ~exist(dir_csv, 'dir'), mkdir(dir_csv); end

% Start logging terminal output to file (preserving caller diary state via RAII)
orig_diary_state = get(0, 'Diary');
orig_diary_file = get(0, 'DiaryFile');
log_filename = fullfile(final_out_dir, ['conv_log_', char(ts_str), '.txt']);
diary(log_filename);
cleanupDiary = onCleanup(@() cleanup_convergence_diary(orig_diary_state, orig_diary_file));  % Ensures diary restores on ANY exit (incl. Ctrl+C)

try
    pdf_full = fullfile(final_out_dir, ['Global_Summary_', char(ts_str), '.pdf']);

% Print Header and Config Summary to Console & Log
fprintf('\n==========================================================\n');
fprintf('   Scientific Bootstrap Robustness Study (Sims/Cond=%d)\n', n_sims_per_cond);
fprintf('   Configuration: %d Scenarios, %d Candidates (N)\n', length(scenarios), N);
fprintf('==========================================================\n');
has_mem_override = false;
if isfield(customConfig, 'system') && isstruct(customConfig.system) ...
        && isfield(customConfig.system, 'target_memory') && ~isempty(customConfig.system.target_memory)
    has_mem_override = isnumeric(customConfig.system.target_memory);
elseif isfield(customConfig, 'target_memory') && ~isempty(customConfig.target_memory)
    has_mem_override = isnumeric(customConfig.target_memory);
end
if has_mem_override
    fprintf(' Memory Limit:          %d MB (User Override)\n', cfg_base.system.target_memory);
else
    fprintf(' Detected RAM:          %.1f GB\n', ram_gb);
    fprintf(' Memory Limit:          %d MB\n', cfg_base.system.target_memory);
end
% Fallback seed-offset defaults mirror config.m's collision-free partitioning if cfg_base omits custom fields.
if isfield(cfg_base, 'simulation_seed'), sseed = cfg_base.simulation_seed; else, sseed = 123; end
if isfield(cfg_base, 'reference_step_offset'), ref_s_o = cfg_base.reference_step_offset; else, ref_s_o = max(1000, round(n_sims_per_cond) + 1); end
if isfield(cfg_base, 'reference_seed_offset'), ref_o = cfg_base.reference_seed_offset; else, ref_o = max(5000, round(n_sims_per_cond) + 1); end
if isfield(cfg_base, 'scenario_seed_offset'), sce_o = cfg_base.scenario_seed_offset; else, sce_o = max([10000, round(n_sims_per_cond) * 3, round(n_sims_per_cond) + ref_o + 4 * ref_s_o]); end
fprintf(' Simulation Base Seed:  %d\n', sseed);
fprintf(' Bootstrap Offset:      %d\n', cfg_base.bootstrap_seed_offset);
fprintf(' Scenario Offset:       %d\n', sce_o);
fprintf(' Reference Offset:      %d\n', ref_o);
fprintf(' Reference Step Offset: %d\n', ref_s_o);
fprintf('----------------------------------------------------------\n');
fprintf(' Reference Settings:\n');

if isstruct(refs.thr), r_t = sprintf('%d (Dyn)', refs.thr.end); else, r_t = sprintf('%d', refs.thr); end
if isstruct(refs.bca), r_b = sprintf('%d (Dyn)', refs.bca.end); else, r_b = sprintf('%d', refs.bca); end
if isstruct(refs.rnk), r_r = sprintf('%d (Dyn)', refs.rnk.end); else, r_r = sprintf('%d', refs.rnk); end

fprintf('  Thresholds: %s\n', r_t);
fprintf('  BCa CI:     %s\n', r_b);
fprintf('  Ranking:    %s\n', r_r);
fprintf('----------------------------------------------------------\n');
fprintf(' Method Params (CSV):   %s\n', fullfile(dir_csv, ['Method_Parameters_', char(ts_str), '.csv']));
fprintf('==========================================================\n\n');

% Overview Plot (Created BEFORE simulation to free RAM for batch processing)
plot('parameter_overview', params, scenarios, modes, refs, dir_graphics, char(ts_str), pdf_full, dirty_pdfs);

% Write Configuration CSVs (Created BEFORE simulation)
save_csv('config', modes, scenarios, params, dir_csv, ts_str);

% Save JSON Config
try
    json_file = fullfile(final_out_dir, ['configuration_', char(ts_str), '.json']);

    cfg_out = struct();
    cfg_out.n_sims_per_cond = n_sims_per_cond;
    cfg_out.output_dir = log_path_or_mode;

    % Not needed to add to JSON as this is a system parameter
    % cfg_out.system = struct();
    % cfg_out.system.num_workers = cfg_base.num_workers;
    % cfg_out.system.target_memory = cfg_base.system.target_memory;

    % Ensure we save the effective configuration applied
    cfg_out.simulation_seed = sseed;
    cfg_out.bootstrap_seed_offset = cfg_base.bootstrap_seed_offset;
    cfg_out.scenario_seed_offset = sce_o;
    cfg_out.reference_seed_offset = ref_o;
    cfg_out.reference_step_offset = ref_s_o;

    % Scientific Parameters (Data Scenarios & Methods)
    cfg_out.N = N;
    if isfield(customConfig, 'selected_scenarios')
        cfg_out.selected_scenarios = customConfig.selected_scenarios;
    elseif isfield(customConfig, 'num_scenarios')
        cfg_out.num_scenarios = customConfig.num_scenarios;
    end
    cfg_out.selected_methods = cfg_base.system.selected_methods;
    cfg_out.selected_modes = modes;
    cfg_out.scenarios = scenarios;
    cfg_out.refs = refs;

    % Reconstruct full 'modes' dict for clean JSON export
    cfg_out_modes = struct();
    for m_idx = 1:length(modes)
        m_name = modes{m_idx};
        m_struct = struct();
        if isfield(params, 'thr') && length(params.thr) >= m_idx
            m_struct.thr = params.thr{m_idx};
        end
        if isfield(params, 'bca') && length(params.bca) >= m_idx
            m_struct.bca = params.bca{m_idx};
        end
        if isfield(params, 'rnk') && length(params.rnk) >= m_idx
            m_struct.rnk = params.rnk{m_idx};
        end
        cfg_out_modes.(m_name) = m_struct;
    end
    cfg_out.modes = cfg_out_modes;

    % Copy only extra custom fields without overwriting resolved effective config fields
    fnames = fieldnames(customConfig);
    for i = 1:length(fnames)
        if isfield(cfg_out, fnames{i}) || ismember(fnames{i}, {'selected_modes', 'modes', 'params', 'system', 'num_workers', 'target_memory', 'selected_scenarios', 'num_scenarios'})
            continue; % Prevent overwriting resolved scenarios, refs, modes, or system parameters
        end
        cfg_out.(fnames{i}) = customConfig.(fnames{i});
    end

    json_text = jsonencode(cfg_out, 'PrettyPrint', true);
    writelines(string(json_text), json_file);
catch ME
    fprintf('Warning: Could not save configuration JSON: %s\n', ME.message);
end

    % Clear variables used only for preliminary setup
    clear json_text customConfig fnames cfg_out;

    %% 4. Simulation
    hWait = [];
    % Skip waitbar creation in headless / -nodisplay / -batch / -nojvm sessions to avoid GUI errors.
    if usejava('desktop')
        hWait = waitbar(0, 'Running Robustness Study...');

        % Resize waitbar: Slightly wider for 2-line text, and slightly taller
        pos = hWait.Position;
        width_increase = 5;
        height_increase = 15;
        hWait.Position = [pos(1)-(width_increase/2), pos(2), pos(3)+width_increase, pos(4)+height_increase];
    end

    cleanWait = onCleanup(@() delete_valid(hWait));

    % Parallel Pool
    pool = gcp('nocreate');

    % Determine target workers from config and clamp to local cluster capacity (mirrors setup_environment.m).
    max_local_workers = max(1, parcluster('local').NumWorkers);
    target_workers = cfg_base.num_workers;
    if (ischar(target_workers) && strcmp(target_workers, 'auto')) || ...
            (isstring(target_workers) && target_workers == "auto")
        target_workers = max_local_workers;
    elseif target_workers > max_local_workers
        warning('HERA:Convergence:WorkersClamped', ...
            'Requested num_workers (%d) exceeds local cluster limit (%d); clamping to %d.', ...
            target_workers, max_local_workers, max_local_workers);
        target_workers = max_local_workers;
    end

    % SpmdEnabled=false avoids SPMD coupling overhead for pure parfor/parfeval workloads;
    % restarting mismatched pools guarantees per-worker RAM budgeting (TARGET_MEMORY / num_workers) matches config.
    if isempty(pool)
        fprintf('Starting new parallel pool (%d workers)...\n', target_workers);
        pool = parpool(target_workers, 'SpmdEnabled', false);
    else
        if pool.NumWorkers ~= target_workers
            fprintf('Restarting parallel pool to match config (%d -> %d workers)...\n', pool.NumWorkers, target_workers);
            delete(pool);
            pool = parpool(target_workers, 'SpmdEnabled', false);
        else
            fprintf('Reusing existing parallel pool (%d workers).\n', pool.NumWorkers);
        end
    end
    cfg_base.num_workers = pool.NumWorkers;
    if ~isdeployed
        try
            packageParentDir = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            F_path = parfevalOnAll(pool, @addpath, 0, packageParentDir);
            % Wait for every worker to register +HERA before dispatching parfeval tasks (prevents path race).
            wait(F_path);
        catch
        end
    end
    fprintf('\n');

    % Run Simulation
    results = simulate(scenarios, params, n_sims_per_cond, refs, cfg_base, temp_dir, styles, lang, hWait, out_dir, ts_str, final_out_dir, colors, modes, limits, N);

    %% 5. Reporting
    fprintf('All simulations completed. Generating global summary...\n');
    if ~isempty(hWait) && isvalid(hWait)
        waitbar(1, hWait, 'Generating Global Report...'); drawnow;
    end

    plot('scientific_reports', results, modes, styles, refs, limits, params, final_out_dir, base_name, char(ts_str), colors);

    % Pooled CSV results of across all simulations (only if multiple scenarios exist)
    if length(results) > 1
        fprintf('Evaluating Pooled Statistics... ');
        HERA.analysis.convergence.calc_pooled_csv(results, modes, dir_csv, ts_str);
        fprintf('Done.\n');
    end

    % Final duration logging
    t_duration = toc(t_start);
    hrs = floor(t_duration / 3600); mins = floor(mod(t_duration, 3600) / 60); secs = round(mod(t_duration, 60));

    if hrs > 0, time_str = sprintf('%d hours, %d minutes, %d seconds', hrs, mins, secs);
    elseif mins > 0, time_str = sprintf('%d minutes, %d seconds', mins, secs);
    else, time_str = sprintf('%d seconds', secs);
    end
    fprintf('\nTotal Study Duration: %s\n', time_str);

    % Optional: Clean up parallel pool to free memory
    POOL = gcp('nocreate');
    if ~isempty(POOL)
        fprintf('Parallel pool active (%d workers). Run "delete(gcp)" to free memory.\n', POOL.NumWorkers);
    end

    % --- Final Summary of Saved Files ---
    fprintf('\n');
    fprintf('==================================\n');
    fprintf('   Study Completed Successfully\n');
    fprintf('==================================\n');
    fprintf('Summary Report (PDF):  %s\n', pdf_full);
    fprintf('Configuration (JSON):  %s\n', json_file);
    fprintf('Global Data (CSV):     %s\n', fullfile(dir_csv, ['Global_Summary_' char(ts_str) '.csv']));
    if length(results) > 1
        fprintf('Pooled Results (CSV):  %s\n', fullfile(dir_csv, ['Pooled_Results_' char(ts_str) '.csv']));
    end
    fprintf('Detailed Results:      %s\n', fullfile(final_out_dir, 'CSV', ['Results_' char(ts_str)]));
    fprintf('Graphics Folder:       %s\n', dir_graphics);
    fprintf('PDF Folder:            %s\n', dirty_pdfs);
    fprintf('Log File:              %s\n', log_filename);

    fprintf('\nIf you use this software and find it helpful, please cite:\n');
    fprintf('von Erdmannsdorff, L. (2026). HERA: Hierarchical-Compensatory, Effect-Size-Driven Ranking Algorithm.\n');
    fprintf('Preprint (Under Review): https://doi.org/10.2139/ssrn.7227474\n');
    ver_num = regexprep(HERA.get_version(), '^[vV]', '');
    fprintf('Software (Version %s): https://doi.org/10.5281/zenodo.18274870\n', ver_num);
catch ME
    % Ensure conv_log_<ts>.txt is active so full error details flush before cleanupDiary restores diary.
    if ~strcmpi(get(0, 'Diary'), 'on') || ~strcmp(get(0, 'DiaryFile'), log_filename)
        try
            diary(log_filename);
        catch
        end
    end
    if ~isempty(ME.identifier)
        fprintf('\n[%s] Error occurred during study: %s\n', ME.identifier, ME.message);
    else
        fprintf('\nError occurred during study: %s\n', ME.message);
    end
    fprintf('%s\n', getReport(ME, 'extended', 'hyperlinks', 'off'));
    rethrow(ME);
end
end

function [log_folder, source] = get_writable_convergence_log_path()
% GET_WRITABLE_CONVERGENCE_LOG_PATH - Resolves a writable log directory (Documents or tempdir fallback).
%
% Outputs:
%   log_folder - (char) Verified writable directory path.
%   source     - (char) Human-readable source label ('Documents (Persistent)' or 'TempDir (Fallback)').
% Determine a valid location for log files.
% Priority: 1. User Documents (Persistent), 2. TempDir (Fallback)

app_folder_name = 'HERA_convergence_Log';

% Try standard Documents folder first
if ispc
    docs_path = fullfile(getenv('USERPROFILE'), 'Documents');
else
    docs_path = fullfile(getenv('HOME'), 'Documents');
end

target_path = fullfile(docs_path, app_folder_name);

% Attempt to create/access Documents folder
try
    if ~exist(target_path, 'dir')
        mkdir(target_path);
    end
    % Simple write test to confirm permissions
    testFile = fullfile(target_path, 'write_test.tmp');
    fid = fopen(testFile, 'w');
    if fid == -1
        error('HERA:Convergence:NoWriteAccess', 'No write access');
    end
    cleanTestFid = onCleanup(@() fclose(fid));
    clear cleanTestFid;
    delete(testFile);

    log_folder = target_path;
    source = 'Documents (Persistent)';
    return;
catch
    % Fallback to tempdir if Documents fails (e.g. Restricted User)
    log_folder = fullfile(tempdir, app_folder_name);
    if ~exist(log_folder, 'dir')
        mkdir(log_folder);
    end
    source = 'TempDir (Fallback)';
end
end

function cleanup_convergence_diary(orig_diary_state, orig_diary_file)
% CLEANUP_CONVERGENCE_DIARY - Closes conv_log diary and restores any previously active caller diary.
%
% Inputs:
%   orig_diary_state - (char) Prior get(0, 'Diary') value ('on' or 'off').
%   orig_diary_file  - (char) Prior get(0, 'DiaryFile') path.
diary('off');
if strcmpi(orig_diary_state, 'on') && ~isempty(orig_diary_file)
    try
        diary(orig_diary_file);
    catch
    end
end
end

function delete_valid(h)
% DELETE_VALID - onCleanup helper that safely deletes a waitbar/graphics handle if still valid.
%
% Inputs:
%   h - Handle (or empty array) to validate and delete.
if ~isempty(h) && isvalid(h)
    delete(h);
end
end
