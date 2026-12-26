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

%% Placeholders for Input Data
% These fields are initialized empty and must be filled by the user/loader
defaults.folderPath = '';
defaults.fileType = '';
defaults.available_metrics = {};
defaults.metric_names = {};
defaults.output_dir = '';
defaults.selected_permutations = [];
end