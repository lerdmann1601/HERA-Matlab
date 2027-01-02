# Repository Structure

The codebase is organized as a MATLAB package (`+HERA`) to ensure namespace isolation,
accompanied by standalone/Python packaging scripts, CI quality gates, documentation,
example datasets, and automated MATLAB and Python validation suites.

```text
HERA-Matlab/
├── +HERA/                                 % Main MATLAB Package Namespace
│   ├── +analysis/                         % Scientific Convergence Validation Framework
│   │   ├── +convergence/                  % Modular Study Sub-Package (config, simulate, plot, save_csv, calc_pooled_csv)
│   │   │   └── private/                   % Shared Convergence Helpers (3 files)
│   │   └── convergence_analysis.m         % Monte Carlo Robustness Study Controller
│   ├── +output/                           % Console Tables, CSV Logs/Tables & JSON Export (8 files)
│   ├── +plot/                             % High-Resolution, Theme-Aware Figures & Sizing (18 files)
│   │   └── private/                       % Shared Plot & Convergence-Pair Helpers (7 files)
│   ├── +run/                              % Setup, RAM/Batch Sizing, Execution, Multi-Task & Export (11 files)
│   ├── +start/                            % CLI Wizards, ConfigValidator & Shared Utils (10 files)
│   ├── +stats/                            % Pure, Filesystem-Free Statistical Kernels (9 files)
│   ├── +test/                             % Modular MATLAB Validation Suite (102 tests total)
│   │   ├── +unit/                         % Unit Test Modules (15 files, 46 tests)
│   │   ├── +stats/                        % Statistical Kernel & RNG Modules (4 files, 17 tests)
│   │   ├── +cases/                        % Scientific Validation Cases (t01–t19, 19 tests)
│   │   ├── +system/                       % End-to-End Pipeline Modules (6 files, 20 tests)
│   │   ├── UnitTests.m                    % Unit Suite Orchestrator
│   │   ├── StatsTests.m                   % Statistical Suite Orchestrator
│   │   ├── ScientificSuite.m              % Scientific Suite Orchestrator
│   │   ├── SystemTests.m                  % End-to-End Suite Orchestrator
│   │   └── TestHelper.m                   % Shared Diary-Safe Capture & Test Fixtures
│   ├── language/                          % Centralized JSON Localization (en.json)
│   ├── private/                           % Shared CSV/XLSX Metric Ingestion (read_metric_table.m)
│   ├── aggregate_tasks.m                  % Weight-Free Multi-Task Ranking Aggregation Controller
│   ├── bootstrap_ranking.m                % Cluster Bootstrap Rank Stability Analysis
│   ├── borda_ranking.m                    % Borda Count Consensus Ranking
│   ├── calculate_bca_ci.m                 % Bias-Corrected & Accelerated (BCa) Confidence Intervals
│   ├── calculate_ranking.m                % Core Ranking Logic (All 7 Modes)
│   ├── calculate_thresholds.m             % Percentile-Bootstrap & Fixed/Mixed Thresholds
│   ├── Contents.m                         % Toolbox Index (ver, help HERA)
│   ├── default.m                          % Centralized Single Source of Truth for Defaults
│   ├── design.m                           % Theme & Colorblind-Safe Style Definitions
│   ├── generate_output.m                  % Output Generation Controller
│   ├── generate_plots.m                   % Plot & Multi-Page PDF Report Controller
│   ├── get_language.m                     % Deployment-Aware Language Loader
│   ├── get_version.m                      % Version Retrieval (Git / Embedded Release)
│   ├── load_data.m                        % Data Import, Alignment & NaN Validation
│   ├── power_analysis.m                   % Resampling-Based Empirical Power Analysis
│   ├── prepare_data.m                     % Weight-Free Multi-Metric Preparation (M >= 2 -> Stage 1 'M1')
│   ├── run_ranking.m                      % Programmatic Core Pipeline (Developer API)
│   ├── run_unit_test.m                    % Validation & Native Code Coverage Runner
│   └── start_ranking.m                    % Main Entry Point (CLI / JSON / Batch Modes)
├── .github/                               % CI/CD Workflows, Quality Scripts & Templates
│   ├── ISSUE_TEMPLATE/                    % Bug Report & Feature Request Templates
│   ├── scripts/                           % check_code_issues.m, summarize_matlab_coverage.py, prepare_pypi.py, purge_java_macos.sh
│   ├── workflows/                         % 7 Workflows (MATLAB/Python Tests, JVM-Free macOS Check, Release/PyPI, Docs, Paper)
│   └── pull_request_template.md           % Pull Request Checklist Template
├── assets/                                % Logos (Light/Dark SVG) & Dark-Mode Example Plots
├── data/                                  % Datasets, Reference Outputs & Python Pipelines
│   ├── examples/                          % Synthetic MRI (1–2) & Empirical Clinical/Weather/LLM (3–5) Datasets
│   ├── results/                           % Reference HERA Outputs & Benchmark Baselines
│   ├── utils/                             % Python Workflow & Monte Carlo Simulation Suite
│   │   ├── simulation/                    % Modular Package (config, engine, mcdm, simulate, synthesis, output/, plot/)
│   │   ├── plot_results.py                % CLI Entry Point for Simulation Publication Plots & PDFs
│   │   ├── requirements.txt               % Python Dependencies for Utilities
│   │   ├── run_simulation.py              % CLI Entry Point for Ground-Truth Benchmarks
│   │   └── run_workflow.py                % Automated Stability Workflow Runner (Example 2)
│   └── README.md                          % Dataset Provenance & Simulation Usage
├── deploy/                                % Packaging & Cross-Platform Distribution
│   ├── dependencies/                      % macOS HERA_Launcher.command & App Icon
│   ├── python_assets/                     % runtime_wrapper.py, launcher.py, install_runtime.py, __init__.pyi, py.typed
│   ├── wrappers/                          % Python-Safe MATLAB Entry Wrappers (start_ranking, run_ranking, prepare_data, aggregate_tasks)
│   ├── build_HERA_matlab.m                % Standalone Application & Web Installer Build (-R -nojvm)
│   ├── build_hera_python.m                % Compiled Python Package Build (compiler.build.pythonPackage)
│   ├── build_and_prep_pypi.sh             % End-to-End Local PyPI Wheel/Sdist Build Script
│   ├── package_HERA_toolbox.m             % MATLAB Toolbox (.mltbx) Packaging Script
│   └── readme.txt                         % Bundled Standalone Runtime Quick-Start Guide
├── docs/                                  % MkDocs Documentation Pages, Overrides & Assets
├── paper/                                 % Manuscript Sources, BibTeX & Mermaid Diagrams
├── tests/                                 % Test Entry Points, Reference Logs & Python Suite
│   ├── python/                            % Modular Python Unit Tests (8 test_*.py suites + _helpers.py, 53 tests)
│   ├── Robustness_Report_Example/         % Reference Convergence Validation Study Outputs
│   ├── HERA_Validation_Example.txt        % Sanitized MATLAB Validation Example Log
│   ├── HERA_Python_Validation_Example.txt % Sanitized Python Validation Example Log
│   └── run_HERA_tests.m                   % Top-Level MATLAB CI & Coverage Entry Script
├── setup_HERA.m                           % Developer Path Setup Script
├── mkdocs.yml                             % Documentation Website Configuration
├── CHANGELOG.md                           % User-Facing Version History
├── CITATION.cff                           % Machine-Readable Citation Metadata
├── CODE_OF_CONDUCT.md                     % Community Standards (Contributor Covenant v2.1)
├── CONTRIBUTING.md                        % Contribution & Engineering Workflow Guide
├── license.txt                            % MIT License
└── README.md                              % Repository Overview & Quick Start
```

## Architecture & Developer Guide

### Execution Pipeline

```text
HERA.start_ranking (CLI / JSON / runtest / convergence / prepare / multitask)
  ├── HERA.run_ranking (Single-Task Programmatic API & Pipeline Controller)
  │     ├── HERA.run.setup_environment  (defaults via HERA.default, fail-fast guards, RNG substreams, HPC-aware parpool)
  │     ├── HERA.load_data              (CSV/XLSX ingestion via private/read_metric_table or custom_data)
  │     ├── HERA.run.execute_analysis   (thresholds, BCa CIs, calculate_ranking, compute_weak_rank, Borda, bootstrap, power)
  │     └── HERA.run.export_results     (generate_output CSVs/JSON, generate_plots PNGs/PDFs)
  └── HERA.aggregate_tasks (Decoupled Multi-Task Aggregation Controller)
        ├── HERA.run.run_multitask_tasks   (End-to-End Layer 1: hybrid Strategy A parfeval+LPT / Strategy B serial-with-pool)
        ├── HERA.run.load_multitask_inputs (Zero-Recompute loader & jsondecode normalizer)
        ├── HERA.stats.aggregate_tasks     (pure Layer-2 kernel: additive/soft_veto, recombination BC-CI, Piepho CLD, LOO, rho_t^win)
        └── HERA.run.export_multitask + HERA.plot.multitask_* (3 CSVs, JSON, 4 PNGs & MultiTask_Report.pdf)
```

Optional weight-free preprocessing runs upstream via `HERA.prepare_data` → `HERA.stats.aggregate_metrics` and exports a Stage 1 (`'M1'`) composite table alongside diagnostic JSON and TXT reports.

### Core Engineering Conventions

* **Single Source of Truth & Shared Helpers**: Every default and threshold lives in `+HERA/default.m` and merges via `HERA.start.Utils.fill_defaults` + `Utils.clean_struct` (never hardcode thresholds or coerce booleans with bare `logical(str)`). Keep pure validation/parsing logic in `HERA.start.ConfigValidator` / `HERA.start.Utils` and share package-scoped helpers via `private/` directories (`+HERA/private/`, `+HERA/+plot/private/`, `+HERA/+analysis/+convergence/private/`).
* **100 % Localization**: All user-facing console messages, warnings, errors, plots, and report labels reside in `+HERA/language/en.json`.
* **Pure Kernels, Compatibility & Resource Hygiene**: Keep statistical kernels filesystem-free in `+HERA/+stats/`, preserve backward compatibility and bit-identical results across existing ranking modes by default (intentional breaking changes should be discussed and justified beforehand), use RAII `onCleanup` handles for diaries/streams/figures/temp folders, and guard non-deployed MATLAB features with `if ~isdeployed`.
* **Cross-Interface Parity (MATLAB / Standalone / Python)**: Expose public entry points consistently across MATLAB, Standalone Runtime (`-R -nojvm`), and Python (`deploy/wrappers/`, `deploy/python_assets/runtime_wrapper.py`, `__init__.pyi`), enforcing `exitOnComplete = false` and non-interactive guards under `matlab_pysdk`.
* **Testing Policy**: Maintain substantive invariant, guard, and contract tests across the 4 MATLAB suites (102 tests) and 8 Python suites (53 tests) without trivial coverage-chasing tests or interactive terminal mocks.
* **Local Quality Gates** (required before commit / PR):

```matlab
% 1. Static analysis gate (must report 0 errors, 0 warnings, 0 info)
run('.github/scripts/check_code_issues.m');

% 2. Full 4-suite MATLAB validation + native statement coverage (102 tests)
addpath('tests');
run_HERA_tests(true);
```

```bash
# 3. Inspect coverage & static analysis dashboard
python3 .github/scripts/summarize_matlab_coverage.py \
  --coverage-xml tests/logs/coverage.xml \
  --code-issues-json tests/logs/code_issues.json

# 4. Python wrapper, launcher, packaging & simulation unit tests (53 tests)
python3 -m unittest discover -s tests/python -v

# 5. Python static type checking (for deploy/python_assets/)
mypy deploy/python_assets/
```

Remove temporary logs and caches (`tests/logs/`, `__pycache__/`, `*.pyc`, `.DS_Store`) before committing.

See [Automated Build & Release](Automated_Build.md) for packaging `.mltbx`, Standalone Runtime, and PyPI artifacts, and [`CONTRIBUTING.md`](https://github.com/lerdmann1601/HERA-Matlab/blob/main/CONTRIBUTING.md) for collaboration and commit conventions.
