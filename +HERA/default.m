function defaults = default()
% DEFAULT - Returns the global default configuration for HERA.
%
% Syntax:
%   defaults = HERA.default()
%
% Description:
%   This function serves as the "Single Source of Truth" for all configuration
%   parameters. It is used by:
%   1. HERA.start_ranking (to populate the interactive GUI defaults)
%   2. HERA.run_ranking   (to fill missing fields in developer mode)
%
%   Centralizing these values ensures consistency across batch, interactive,
%   and developer usage scenarios.
%
% Outputs:
%   defaults - (struct) A structure containing all necessary configuration
%              fields with their standard values.
%
% Author: Lukas von Erdmannsdorff

defaults = struct();

%% General Settings
defaults.reproducible = true;
defaults.seed = 123;
defaults.num_workers = 'auto';
defaults.create_reports = true;
defaults.plot_theme = 'light';
defaults.language = 'en';
defaults.check_updates = true; % Enable/disable automatic update checks

%% Statistical Parameters
defaults.ci_level = 0.95;
% Fallback for alphas, will be dynamically expanded to match metric count later
defaults.alphas = [0.05, 0.05, 0.05];

%% Logic & Analysis Settings
% Default ranking logic (Full hierarchy)
defaults.ranking_mode = 'M1_M2_M3';
defaults.run_sensitivity_analysis = true;
defaults.run_power_analysis = true;
defaults.power_simulations = 10000;

% Data quality settings
% Warning threshold for missing data (0.80 = 80% valid pairs required)
defaults.min_data_completeness = 0.80;

%% System Configuration
% Target memory per batch slot (MB). Empty = automatic detection via HERA.run.get_target_memory.
defaults.system.target_memory = [];
defaults.system.mem_per_gb_ram = 25;               % Heuristic factor (MB per GB detected RAM)
defaults.system.min_target_memory = 200;           % Safety floor for automatic target memory (MB)

% Performance & Batching Heuristics (Hardware dependent / customizable)
% These values control hybrid algorithm switching (Serial vs. Vectorized vs. Parallel)
% and hardware-independent chunked RNG across HERA.calculate_thresholds, HERA.calculate_bca_ci,
% HERA.bootstrap_ranking, HERA.stats.jackknife, and HERA.stats.cliffs_delta.
defaults.system.jack_parfor_thr = 300;             % Min N to trigger parallel execution
defaults.system.jack_vec_limit = 150;              % Max N for vectorized Jackknife
defaults.system.delta_mat_limit = 30000;           % Max N*M product for matrix Cliff's Delta
defaults.system.min_batch_size = 100;              % Preferred minimum batch size for parfor efficiency
defaults.system.max_batch_size = 50000;            % Upper cap on batch size to limit worker memory/overhead
defaults.system.rng_chunk_size = 50;               % Fixed logical RNG chunk size for hardware-independent reproducibility
defaults.system.respect_ram_over_min_batch = true; % Allow batch_size < min_batch_size if RAM budget requires it

%% Bootstrap Configuration
% Base random seed offset for all bootstrap operations.
% Can be overwritten via JSON config to avoid substream collisions in advanced setups.
defaults.bootstrap_seed_offset = 1000;

% Manual Bootstrap Defaults (Empty = Automatic Mode)
defaults.manual_B_thr = [];
defaults.manual_B_ci = [];
defaults.manual_B_rank = [];

% Fixed Effect-Size Thresholds (Empty = Dynamic Bootstrap Mode)
% Scalar or [1 x M] vector; [] or NaN entries fall back to dynamic bootstrap per metric.
% Set fixed_rel_sem_cap = true to enforce the data-driven SEM minimum floor on fixed relative thresholds.
defaults.fixed_d_thresh = [];
defaults.fixed_rel_thresh = [];
defaults.fixed_rel_sem_cap = false;

% Thresholds (Percentile Bootstrap)
cfg_thr = struct();
cfg_thr.B_start = 100;
cfg_thr.B_step = 100;
cfg_thr.B_end = 15000;
cfg_thr.n_trials = 25;
cfg_thr.min_steps_for_convergence_check = 1;
cfg_thr.convergence_tolerance = 0.01;
cfg_thr.smoothing_window = 3;
cfg_thr.convergence_streak_needed = 3;
defaults.bootstrap_thresholds = cfg_thr;

% Confidence Intervals (BCa Bootstrap) - Needs more iterations
cfg_ci = struct();
cfg_ci.B_start = 100;
cfg_ci.B_step = 200;
cfg_ci.B_end = 20000;
cfg_ci.n_trials = 30;
cfg_ci.min_steps_for_convergence_check = 1;
cfg_ci.convergence_tolerance = 0.03;
cfg_ci.smoothing_window = 3;
cfg_ci.convergence_streak_needed = 3;
defaults.bootstrap_ci = cfg_ci;

% Rank Stability (Cluster Bootstrap) - Discrete distribution converges faster
cfg_rank = struct();
cfg_rank.B_start = 50;
cfg_rank.B_step = 25;
cfg_rank.B_end = 2500;
cfg_rank.n_trials = 15;
cfg_rank.min_steps_for_convergence_check = 1;
cfg_rank.convergence_tolerance = 0.005;
cfg_rank.smoothing_window = 3;
cfg_rank.convergence_streak_needed = 3;
defaults.bootstrap_ranks = cfg_rank;

%% Data Preparation / Multi-Metric Aggregation Defaults (HERA.prepare_data)
% Single Source of Truth for interactive CLI, JSON batch configs, and programmatic
% multi-metric preparation prior to Stage 1 ('M1') ranking.
cfg_prep = struct();
cfg_prep.nan_policy = 'strict';                         % 'strict' (common complete support) or 'omitnan'
cfg_prep.min_valid_metrics = [];                        % Empty = auto max(2, ceil(M/2)) when nan_policy == 'omitnan'
cfg_prep.collinearity_threshold = 0.85;                 % Spearman |rho| threshold for redundancy warning (0 < thr <= 1)
cfg_prep.min_data_completeness = defaults.min_data_completeness; % Min valid pair fraction warning (0.80)
cfg_prep.min_pairwise_subjects = 2;                     % Min valid paired subjects per candidate pair warning (>= 1)
cfg_prep.constant_tol = 1e-12;                          % Spread tolerance for detecting constant / zero-variance metrics
cfg_prep.directions = [];                               % Empty = all +1 ('higher'); or [1 x M] of +1/-1 or 'higher'/'lower'
cfg_prep.composite_name = 'Composite_Metric';           % Output composite metric name / file stem
cfg_prep.output_file_type = '';                         % Empty = inherit fileType ('.csv' in-memory), or '.csv'/'.xlsx'
cfg_prep.save_reports = true;                           % Save <composite_name>_preparation_report.json & .txt
cfg_prep.quiet = false;                                 % Suppress non-fatal console diagnostics
cfg_prep.folderPath = '';                               % Input folder for file-based preparation
cfg_prep.fileType = '.csv';                             % Input file extension ('.csv' or '.xlsx')
cfg_prep.metric_names = {};                             % Input metric filenames (M >= 2)
cfg_prep.output_dir = '';                               % Output folder for prepared composite file & reports
defaults.prepare = cfg_prep;

%% Multi-Task Aggregation Defaults (HERA.aggregate_tasks)
% Single Source of Truth for interactive CLI, JSON batch configs, and programmatic
% weight-free multi-task aggregation across T >= 2 independent tasks (fixed_tasks scope).
cfg_mt = struct();
cfg_mt.mode = 'additive';                         % 'additive' or 'soft_veto' (shadow mode always computed)
cfg_mt.rank_source = 'auto';                      % 'auto' (prefers weak_rank with raw fallback), 'weak', or 'raw'
cfg_mt.B_agg = 10000;                             % Fixed stratified recombination bootstrap draws (>= 100)
cfg_mt.ci_level = defaults.ci_level;              % Confidence level in (0, 1) for BC Score-CI, Rank-CI, and CLD
cfg_mt.missing_models = 'strict';                 % 'strict' (abort) or 'common_subset' (intersection + re-rank)
cfg_mt.collapse_rank_drop = 2;                    % Min rank drop (rank_sv - rank_add >= drop) for Collapse_Flag (>= 1)
cfg_mt.low_resolution_threshold = 0.15;           % Threshold for HERA win-resolution rate rho_t^win in [0, 1]
cfg_mt.min_task_B_warning = 500;                  % Warning threshold for input tasks with B_t < min_task_B_warning
cfg_mt.large_T_notice_threshold = 20;             % fixed_tasks scope notice threshold for large benchmarks (T >= 20)
cfg_mt.reproducible = defaults.reproducible;      % Deterministic seeding for Layer 1 & Layer 2
cfg_mt.seed = defaults.seed;                      % Base RNG seed in [0, 2^32 - 1]
cfg_mt.task_seed_stride = 1000;                   % Deterministic seed spacing between tasks in Layer 1
cfg_mt.rng_chunk_size = 500;                      % Fixed logical RNG chunk size for hardware-independent Layer 2
cfg_mt.num_workers = defaults.num_workers;        % Parallel worker count or 'auto' (preserves active cluster pools)
cfg_mt.scheduling_mode = 'auto';                  % 'auto', 'parallel_tasks', 'parallel_within_task', or 'serial'
cfg_mt.create_reports = defaults.create_reports;  % Generate Layer-2 PNGs & MultiTask_Report_<ts>.pdf
cfg_mt.plot_theme = defaults.plot_theme;          % 'light', 'dark', 'colourblind light', or 'colourblind dark'
cfg_mt.quiet_mode = false;                        % Suppress verbose console summaries and pauses
cfg_mt.output_dir = '';                           % Target directory ('' = pwd in file/batch mode; optional in-memory)

cfg_mt_task = struct();
cfg_mt_task.manual_B_thr = 2000;                  % Fixed Layer-1 bootstrap for effect-size thresholds
cfg_mt_task.manual_B_ci = 2000;                   % Fixed Layer-1 bootstrap for per-task BCa CIs
cfg_mt_task.manual_B_rank = 1000;                 % Fixed Layer-1 bootstrap for per-task rank distribution
cfg_mt_task.create_reports = false;               % Per-task plots/PDFs (false = CSVs + data_*.json in Tasks/<id>/)
cfg_mt_task.create_csvs = true;                   % Per-task CSV exports (false + quiet_mode=true for minimal mode)
cfg_mt_task.quiet_mode = false;                   % Per-task console verbosity
cfg_mt_task.run_sensitivity_analysis = false;     % Optional per-task metric-permutation sensitivity analysis
cfg_mt_task.run_power_analysis = false;           % Optional per-task post-hoc power analysis
cfg_mt.task_defaults = cfg_mt_task;
defaults.multitask = cfg_mt;

%% Placeholders for Input Data
% These fields are initialized empty and must be filled by the user/loader
defaults.folderPath = '';
defaults.fileType = '';
defaults.available_metrics = {};
defaults.metric_names = {};
defaults.output_dir = '';
defaults.selected_permutations = [];
end