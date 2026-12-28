# Repository Structure

The codebase is organized as a MATLAB package (`+HERA`) to ensure namespace isolation.

```text
HERA-Matlab/
├── +HERA/                         % Main Package Namespace
│   ├── +output/                   % Report Generation (PDF, JSON, CSV)
│   ├── +analysis/                 % Scientific Analysis Modules
│   │   └── convergence_analysis.m % Robust Convergence Verification
│   ├── +plot/                     % Visualization (Sankey, Heatmaps)
│   ├── +run/                      % Execution Logic
│   ├── +start/                    % CLI & Configuration Logic
│   ├── +stats/                    % Statistical Core (Cliff's Delta, Aggregate Metrics, Convergence)
│   ├── +test/                     % Modular Validation Suite (4 TestCase Orchestrators)
│   │   ├── +unit/                 % Unit Test Modules (14 files)
│   │   ├── +stats/                % Statistical Kernel Test Modules (4 files)
│   │   ├── +cases/                % Scientific Test Cases (t01–t19)
│   │   └── +system/               % End-to-End System Test Modules (5 files)
│   ├── language/                  % Localization Files
│   ├── bootstrap_ranking.m        % Cluster Bootstrap Analysis
│   ├── borda_ranking.m            % Consensus Ranking
│   ├── calculate_bca_ci.m         % BCa Confidence Intervals
│   ├── calculate_ranking.m        % Core Ranking Logic
│   ├── calculate_thresholds.m     % Threshold Calculation
│   ├── Contents.m                 % Toolbox Documentation (ver, help)
│   ├── default.m                  % Global Defaults
│   ├── design.m                   % Style & Design Definitions
│   ├── generate_output.m          % Output Generation Controller
│   ├── generate_plots.m           % Plot Generation Controller
│   ├── get_language.m             % Language Loader
│   ├── get_version.m              % Version Retrieval
│   ├── load_data.m                % Data Import & Validation
│   ├── power_analysis.m           % Power Analysis
│   ├── prepare_data.m             % Multi-Metric Data Preparation Tool (M >= 2 -> Stage 1 'M1')
│   ├── run_ranking.m              % Core Function (Developer API)
│   ├── start_ranking.m            % Main Entry Point (User API)
│   └── run_unit_test.m            % Test Runner
├── assets/                        % Images & Logos
├── data/                          % Data Directory
│   ├── examples/                  % Synthetic & Empirical Example Datasets
│   ├── results/                   % Reference Outputs & Benchmark Baselines
│   ├── utils/                     % Simulation & Workflow Utilities
│   └── README.md                  % Data Documentation
├── deploy/                        % Build Scripts (Standalone App, Toolbox, PyPI)
├── docs/                          % Documentation & Guides
├── paper/                         % Paper Resources
├── tests/                         % Validation Logs, Analysis Reports & Python Tests
│   └── python/                    % Modular Python Test Suite (test_*.py + _helpers.py)
├── setup_HERA.m                   % Path Setup Script
├── CHANGELOG.md                   % Version History
├── CITATION.cff                   % Citation Metadata
├── CODE_OF_CONDUCT.md             % Community Standards
├── CONTRIBUTING.md                % Contribution Guidelines
├── license.txt                    % License File
└── README.md                      % Global Documentation
```

## Architecture & Developer Guide

### Execution Pipeline

```text
HERA.start_ranking (CLI / JSON / runtest / convergence / prepare)
  └── HERA.run_ranking (Programmatic API & Pipeline Controller)
        ├── HERA.run.setup_environment  (defaults via HERA.default, validation, RNG substreams, parpool)
        ├── HERA.load_data              (CSV/XLSX column-safe ingestion or custom_data, pairing checks)
        ├── HERA.run.execute_analysis   (thresholds, BCa CIs, calculate_ranking, Borda, cluster bootstrap, power)
        └── HERA.run.export_results     (generate_output CSVs, generate_plots PNGs/PDFs, data_*.json)
```

Optional preprocessing runs upstream via `HERA.prepare_data` → `HERA.stats.aggregate_metrics` and exports a Stage 1 (`'M1'`) composite table alongside diagnostic JSON/TXT reports.

### Core Engineering Conventions

* **Single Source of Truth**: Every default and threshold lives in `+HERA/default.m` and merges via `HERA.start.Utils.fill_defaults` + `Utils.clean_struct` (never hardcode thresholds or use bare `logical('false')`).
* **100 % Localization**: All user-facing console messages, warnings, errors, plots, and report labels reside in `+HERA/language/en.json`.
* **Pure Mathematical Kernels**: Keep statistical logic filesystem-free in `+HERA/+stats/`.
* **Local Quality Gates** (required before PR/merge):

```matlab
% 1. Static analysis gate (must report 0 errors, 0 warnings, 0 info)
run('.github/scripts/check_code_issues.m');

% 2. Full 4-suite MATLAB validation + native statement coverage
addpath('tests');
run_HERA_tests(true);
```

```bash
# 3. Python wrapper, launcher, packaging & simulation unit tests
python3 -m unittest discover -s tests/python -v
```

See [Automated Build & Release](Automated_Build.md) for packaging `.mltbx`, standalone Runtime, and PyPI artifacts, and [`CONTRIBUTING.md`](https://github.com/lerdmann1601/HERA-Matlab/blob/main/CONTRIBUTING.md) for collaboration guidelines.
