
<div align="center">

<a href="https://lerdmann1601.github.io/HERA-Matlab/"><picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/lerdmann1601/HERA-Matlab/main/assets/hera_logo_dark.svg"><img src="https://raw.githubusercontent.com/lerdmann1601/HERA-Matlab/main/assets/hera_logo.svg" alt="HERA Logo" width="300"/></picture></a>

# Hierarchical-Compensatory, Effect-Size-Driven Ranking Algorithm

[![MATLAB Tests](https://img.shields.io/endpoint?url=https%3A%2F%2Fraw.githubusercontent.com%2Flerdmann1601%2FHERA-Matlab%2Fbadges%2Ftests.json&style=flat-square)](https://github.com/lerdmann1601/HERA-Matlab/actions/workflows/manual_test.yml)
[![Coverage](https://img.shields.io/endpoint?url=https%3A%2F%2Fraw.githubusercontent.com%2Flerdmann1601%2FHERA-Matlab%2Fbadges%2Fcoverage.json&style=flat-square)](https://github.com/lerdmann1601/HERA-Matlab/actions/workflows/manual_test.yml)
[![MATLAB](https://img.shields.io/badge/MATLAB-R2025b-EB5757?style=flat-square&labelColor=333333)](https://www.mathworks.com/products/matlab.html)
[![File Exchange](https://img.shields.io/badge/File_Exchange-MATLAB_Central-2F80ED?style=flat-square&labelColor=333333)](https://www.mathworks.com/matlabcentral/fileexchange/183089-hera)
[![PyPI](https://img.shields.io/pypi/v/hera-matlab?style=flat-square&label=PyPI&labelColor=333333&color=2F80ED&logo=pypi&logoColor=FFFFFF)](https://pypi.org/project/hera-matlab/)
[![GitHub](https://img.shields.io/github/v/release/lerdmann1601/HERA-Matlab?style=flat-square&label=GitHub&labelColor=333333&color=2F80ED&logo=github&logoColor=FFFFFF)](https://github.com/lerdmann1601/HERA-Matlab)
[![Issues](https://img.shields.io/github/issues/lerdmann1601/HERA-Matlab?style=flat-square&label=Issues&labelColor=333333&color=2F80ED)](https://github.com/lerdmann1601/HERA-Matlab/issues)<br>
[![License: MIT](https://img.shields.io/badge/License-MIT-F2C94C?style=flat-square&labelColor=333333)](https://opensource.org/licenses/MIT)
[![Zenodo](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.18274870-2F80ED?style=flat-square&labelColor=333333&logo=zenodo&logoColor=FFFFFF)](https://doi.org/10.5281/zenodo.18274870)
[![Preprint](https://img.shields.io/badge/Preprint-10.2139%2Fssrn.7227474-2F80ED?style=flat-square&labelColor=333333&logo=doi&logoColor=FFFFFF)](https://doi.org/10.2139/ssrn.7227474)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0009--3758--7363-27AE60?style=flat-square&labelColor=333333&logo=orcid&logoColor=FFFFFF)](https://orcid.org/0009-0009-3758-7363)

**A Scientific Ranking Framework for Paired Benchmarking**

[Key Features](#key-features) • [Installation](#installation) • [Quick Start](#quick-start) • [Documentation](#documentation) • [Citation](#citation)

</div>

---

> [!NOTE]
> HERA is currently under review. The associated preprint is available at SSRN: [doi:10.2139/ssrn.7227474](https://doi.org/10.2139/ssrn.7227474).
> The repository and code are actively being updated to reflect revisions made during the review process.

## Overview

**HERA (Hierarchical-Compensatory, Effect-Size-Driven Ranking Algorithm)**
is a MATLAB-based framework for scientific benchmarking with paired data,
designed to automate the objective comparison of algorithms, experimental
conditions, or other methods with repeated measurements across up to three
prioritized quality metrics. Unlike traditional ranking methods that rely solely
on mean values or p-values, HERA employs a **hierarchical-compensatory logic**
as its default (optionally complemented by established lexicographic, pooled, and
weight-free multi-metric preprocessing workflows) that integrates:

* **Significance Testing**: Wilcoxon signed-rank tests for paired data.
* **Effect Sizes**: Cliff's Delta and Relative Mean Difference for practical relevance.
* **Bootstrapping**: Data-driven thresholds and confidence intervals.

This ensures that a "win" is only counted if it is both **statistically significant** and
**practically relevant**.

For more information please refer to the Project
[Website](https://lerdmann1601.github.io/HERA-Matlab/).

---

## Key Features

* **Hierarchical-Compensatory Core Logic (+ Optional Classical Modes)**: Rank up to three
  metrics using HERA's core hierarchical-compensatory modes (`M1`, `M1_M2`, `M1_M3A`,
  `M1_M2_M3`). Two optional classical alternatives use the same dual-criteria win logic:
  strictly non-compensatory lexicographic semiorder (`M1_M3B`, `M1_M3B_M3B`) and
  non-hierarchical equal-weight Copeland net-wins (`M1_POOLED`).
* **Optional Multi-Metric Data Preparation (`M >= 2`)**: Standalone `HERA.prepare_data`
  utility (MATLAB, Standalone Runtime, and Python) for combining two or more metrics
  (including `M > 3`) into a Stage 1 (`'M1'`) composite. Uses global ECDF mid-ranks, an
  unweighted geometric mean (soft-veto), and exponential ratio calibration, with automatic
  Spearman collinearity diagnostics and JSON-configurable thresholds.
* **Weight-Free Multi-Task Aggregation (`T >= 2`)**: Decoupled `HERA.aggregate_tasks`
  workflow (MATLAB, Standalone Runtime, and Python) for aggregating rankings across
  independent benchmark tasks under the conditional `fixed_tasks` scope (End-to-End with
  hybrid cluster/workstation scheduling or Zero-Recompute on existing `Ranking_*` outputs).
  Uses noise-immune weak-order mid-ranks, parallel `additive` Mid-Rank Borda and
  `soft_veto` geometric utility scores with `Collapse_Flag` alerts, stratified
  recombination bootstrap Mid-$p$ BC Score-CIs, Piepho (2004) CLD groups, leave-one-task-out
  Kendall's $\tau_b$ leverage, and conjunctive HERA win-resolution rates ($\rho_t^{\text{win}}$).
* **Data-Driven (or Fixed) Thresholds**: Derives adaptive effect-size thresholds via
  Percentile Bootstrapping with a dynamic SEM guardrail to keep practical relevance above
  measurement noise. Fixed or mixed per-metric thresholds (`fixed_d_thresh`,
  `fixed_rel_thresh`, `fixed_rel_sem_cap`) are supported when domain cutoffs exist.
* **Robustness**: Utilizes Bias-Corrected and Accelerated (BCa) confidence
  intervals for effect sizes and Cluster Bootstrapping using the percentile method
  for rank stability.
* **Automated Reporting**: Generates PDF reports with high-resolution graphics
  (e.g., Win-Loss matrices, Sankey diagrams) and machine-readable JSON/CSV
  exports including the complete analysis and statistics.
* **Reproducibility**: Features automated convergence control for selecting bootstrap
  iterations (*B*), fixed-seed execution, and JSON configuration workflows.

---

## Installation

> [!WARNING]
> **Active Version Support**: Only the latest release is actively supported. Previous versions (including all versions prior to v1.6.0) are considered legacy. Please always ensure you are using the [latest release](https://github.com/lerdmann1601/HERA-Matlab/releases/latest).

### Requirements

* **For MATLAB Users (Toolbox / Source Code)**:
  * MATLAB (R2022a or later)
  * Statistics and Machine Learning Toolbox (Required)
  * Parallel Computing Toolbox (Required for performance)
* **For Standalone & Python Users**:
  * Both the Standalone Application and Python package run on the free MATLAB Runtime (R2025b); no MATLAB installation, commercial license, or manual JRE setup is required (standalone builds use JVM-free `-R -nojvm` mode; Python includes the cross-platform `hera-python` launcher and Jupyter kernel installer).
  * **macOS Requirement**: MATLAB Runtime R2025b requires **macOS 14 (Sonoma) or newer** (macOS 13 Ventura and earlier are not supported).

### Setup

#### Option A: Python Integration (For Python Data Science Pipelines)

Use HERA directly in Python (`numpy`, `pandas`):

1. Install via pip: `pip install hera-matlab`
2. Configure the free runtime: `python3 -m hera_matlab.install_runtime`
3. Run scripts on macOS, Linux, or Windows via `hera-python script.py` (or register a Jupyter/VS Code kernel via `hera-python --install-kernel`).
4. For full details and usage examples, see the 👉 [Python Integration Guide](https://lerdmann1601.github.io/HERA-Matlab/Python_Integration).

#### Option B: Standalone Application (Recommended for Non-MATLAB Users)

Run HERA as a pre-built desktop/CLI application:

1. Download the pre-built installer ZIP (currently provided for **macOS Apple Silicon, macOS 14+**) from [GitHub Releases](https://github.com/lerdmann1601/HERA-Matlab/releases).  
   *(Non-MATLAB users on Windows and Linux should use the **Python package** above, as compiling the standalone app from source requires a MATLAB Compiler license).*
2. Run the installer (it automatically downloads and configures the free MATLAB Runtime).
3. On macOS, authorize the files if prompted and simply double-click `HERA_Launcher.command` to start.
4. For step-by-step guidance, macOS security authorization, and troubleshooting, see the 👉 [Standalone Runtime Guide](https://lerdmann1601.github.io/HERA-Matlab/Standalone_Runtime).

#### Option C: MATLAB Toolbox (For MATLAB Users)

1. Download the latest `HERA_v1.6.0.mltbx` from the
   [Releases](https://github.com/lerdmann1601/HERA-Matlab/releases) page or [MATLAB File Exchange](https://de.mathworks.com/matlabcentral/fileexchange/183089-hera).
2. Double-click the file to install it into your MATLAB Add-Ons.
3. HERA is immediately available as a command (`HERA.start_ranking`) in MATLAB.
4. For full details and programmatic usage, see the 👉 [MATLAB Guide](https://lerdmann1601.github.io/HERA-Matlab/Advanced_Usage).

#### Option D: Git Clone (For Developers)

1. **Clone the repository:**

    ```bash
    git clone https://github.com/lerdmann1601/HERA-Matlab.git
    ```

2. **Install/Configure Path:**

    Navigate to the repository folder and run the setup script to add HERA to
    your MATLAB path:

    ```matlab
    cd HERA-Matlab
    setup_HERA
    ```

3. To build the `.mltbx` toolbox file from source, see [Packaging the MATLAB Toolbox](https://lerdmann1601.github.io/HERA-Matlab/Advanced_Usage#4-packaging-the-matlab-toolbox-from-source-for-developers).

---

## Quick Start

> [!TIP]
> **Using Python or the Standalone App?**
>
> * **Python / Jupyter:** After setup, run scripts via `hera-python script.py` (or the `Python (HERA-Matlab)` Jupyter kernel). Run the **same JSON config** via `hera.start_ranking('configFile', 'config.json', nargout=0)` or pass NumPy/Pandas arrays via `hera.run_ranking(config)`. All PDF/PNG/CSV/JSON reports are generated by default. See the [Python & Jupyter Guide](https://lerdmann1601.github.io/HERA-Matlab/Python_Integration).
> * **Standalone App (macOS Apple Silicon):** Double-click `HERA_Launcher.command` for the interactive CLI, or pass `configFile "/path/to/config.json"` for headless execution. See the [Standalone Runtime Guide](https://lerdmann1601.github.io/HERA-Matlab/Standalone_Runtime).

### MATLAB Toolbox

#### 1. Interactive Mode (Recommended for Beginners)

The interactive command-line interface guides you through every step of the configuration,
from data selection to statistical parameters.
If you are new to HERA, this is the recommended mode.
At any point, you can exit the interface by typing `exit` or `quit` or `q`.

```matlab
HERA.start_ranking()
```

#### 2. Config-Driven Mode (Single Run, Automated, or Server)

For reproducible research, automated scripts, or headless runs (whether performing a single analysis run or batch processing), use a JSON configuration file. This bypasses interactive prompts and ensures fully reproducible parameters:

```matlab
HERA.start_ranking('configFile', 'config.json')
```

For more details on configuration parameters and templates, see [Configuration & Parameters](https://lerdmann1601.github.io/HERA-Matlab/Configuration_&_Parameters).

#### 3. Unit Test Mode

Run the built-in validation suite to ensure HERA is working correctly on your system.
For more details, see the [Testing](#testing) section.

```matlab
% Run tests and save log to default location
HERA.start_ranking('runtest', 'true')

% Run tests and save log to a specific folder
HERA.start_ranking('runtest', 'true', 'logPath', '/path/to/logs')
```

#### 4. Convergence Analysis

Run the Monte Carlo convergence verification study for the default convergence parameters.
For more details, see [Convergence Analysis](https://lerdmann1601.github.io/HERA-Matlab/Convergence_Analysis).

```matlab
% Run analysis and save log to default location
HERA.start_ranking('convergence', 'true')

% Run analysis and save log to a specific folder
HERA.start_ranking('convergence', 'true', 'logPath', '/path/to/logs')

% Run analysis using a JSON configuration file
HERA.start_ranking('convergence', 'path/to/config.json')
```

#### 5. Multi-Metric Data Preparation (*M* ≥ 2 → Stage 1 `'M1'`)

Aggregate two or more metrics (including `M > 3`) into a single weight-free composite table ready for Stage 1 `'M1'`:

```matlab
% Interactive CLI wizard (Standard / Manual thresholds / Load JSON config):
HERA.prepare_data()

% Non-interactive JSON batch mode:
HERA.start_ranking('prepare', 'path/to/prepare_config.json')
```

#### 6. Multi-Task Aggregation (*T* ≥ 2 Independent Tasks)

Aggregate model rankings across independent benchmark tasks in End-to-End (Layer 1 + Layer 2) or Zero-Recompute mode:

```matlab
% Interactive CLI wizard (Zero-Recompute or End-to-End):
HERA.aggregate_tasks()

% Non-interactive JSON batch mode:
HERA.start_ranking('multitask', 'path/to/multitask_config.json')
```

For mathematical details, JSON schemas, and scheduling behavior, see [Multi-Task Aggregation](https://lerdmann1601.github.io/HERA-Matlab/Multi_Task_Aggregation).

---
> [!IMPORTANT]
> **Metric Polarity**: HERA assumes that **higher metric values indicate better performance**. Metrics where lower values are better (e.g., error rates, loss, or runtime/latency) must be inverted prior to input.
---
> [!NOTE]
> Example use cases with synthetic datasets and results are
> provided in the `data/examples` directory. See [Example Analysis](https://lerdmann1601.github.io/HERA-Matlab/Example_Analysis) for a
> walkthrough of the example use cases and visual examples of the ranking
> outputs.
---
> [!NOTE]
> HERA parallelizes bootstrap resampling and adjusts batch sizes automatically
> to available memory. Because bootstrapping is computationally intensive,
> running on a multi-core CPU is recommended.
---

## Documentation

👉 [Version History (Changelog)](https://github.com/lerdmann1601/HERA-Matlab/blob/main/CHANGELOG.md)

👉 [Repository Structure](https://lerdmann1601.github.io/HERA-Matlab/Repository_Structure)

👉 [Theoretical Background](https://lerdmann1601.github.io/HERA-Matlab/Methodology)

👉 [Ranking Modes Explained](https://lerdmann1601.github.io/HERA-Matlab/Ranking_Modes_Explained)

👉 [Convergence Modes Explained](https://lerdmann1601.github.io/HERA-Matlab/Convergence_Modes)

👉 [Multi-Task Aggregation](https://lerdmann1601.github.io/HERA-Matlab/Multi_Task_Aggregation)

👉 [Methodological Guidelines & Limitations](https://lerdmann1601.github.io/HERA-Matlab/Methodological_Guidelines_&_Limitations)

👉 [Example Analysis](https://lerdmann1601.github.io/HERA-Matlab/Example_Analysis)

👉 [Input Data Specification](https://lerdmann1601.github.io/HERA-Matlab/Input_Data_Specification)

👉 [Configuration & Parameters](https://lerdmann1601.github.io/HERA-Matlab/Configuration_&_Parameters)

👉 [Bootstrap Configuration](https://lerdmann1601.github.io/HERA-Matlab/Bootstrap_Configuration)

👉 [Convergence Analysis](https://lerdmann1601.github.io/HERA-Matlab/Convergence_Analysis)

👉 [MATLAB & Advanced Usage](https://lerdmann1601.github.io/HERA-Matlab/Advanced_Usage)

👉 [Python Integration Guide](https://lerdmann1601.github.io/HERA-Matlab/Python_Integration)

👉 [Standalone Runtime Guide](https://lerdmann1601.github.io/HERA-Matlab/Standalone_Runtime)

👉 [Results Structure Reference](https://lerdmann1601.github.io/HERA-Matlab/Results_Structure_Reference)

---

## Outputs

HERA generates a timestamped directory containing:

```text
Ranking_<Timestamp>/
├── Output/
│   ├── results_*.csv                 % Final ranking table (Mean ± SD of metrics and rank CI)
│   ├── data_*.json                   % Complete analysis record (Inputs, Config, Stats, Results)
│   ├── log_*.csv                     % Detailed log of pairwise comparisons and logic
│   ├── sensitivity_details_*.csv     % Results of the Borda sensitivity analysis
│   ├── BCa_Correction_Factors_*.csv  % Correction factors (Bias/Skewness) for BCa CIs
│   └── bootstrap_rank_*.csv          % Complete distribution of bootstrapped ranks
├── Graphics/                         % High-res PNGs organized in subfolders
│   ├── Ranking/
│   ├── Detail_Comparison/
│   ├── CI_Histograms/
│   └── Threshold_Analysis/
├── PDF/                              % Specialized reports
│   ├── Ranking_Report_*.pdf
│   ├── Convergence_Report_*.pdf
│   └── Bootstrap_Report_*.pdf
├── Final_Ranking_*.png               % Summary graphic of ranking result
├── Final_Report_*.pdf                % Consolidated graphical report of the main results
├── Ranking_*.txt                     % Complete console log of the session
└── configuration.json                % Reusable configuration file to reproduce the run
```

For multi-metric data preparation runs (`HERA.prepare_data`), HERA exports a Stage 1 (`'M1'`) composite table (`<composite_name>.csv`/`.xlsx`) alongside `<composite_name>_preparation_report.json` and `.txt` diagnostics (omitted in pure in-memory mode); see [Results Structure Reference](https://lerdmann1601.github.io/HERA-Matlab/Results_Structure_Reference#data-preparation-return-structure-heraprepare_data).

For multi-task aggregation runs (`HERA.aggregate_tasks`), HERA writes a matching `MultiTask_<Timestamp>/` directory containing `Output/multitask_*.csv`, `Output/multitask_data_*.json`, 300 DPI PNGs, `MultiTask_Report_*.pdf`, `multitask_configuration.json`, `MultiTask_*.txt`, and (in End-to-End mode) isolated per-task `Tasks/<Safe_Task_ID>/Ranking_<ts>/` folders; see [Multi-Task Aggregation](https://lerdmann1601.github.io/HERA-Matlab/Multi_Task_Aggregation#5-generated-outputs-visual-reports).

---

## Testing

HERA includes a validation suite (`run_unit_test.m`)
comprising **102 test cases** organized into four suites:

1. **Unit Tests** (46 cases across 15 modules in `+HERA/+test/+unit/`): Cover
    core helpers, execution logic (Run/Start packages), RAM-aware batch sizing,
    fixed/mixed threshold resolution, and config validation/defaults (including
    fail-fast `ranking_mode`, convergence, data-preparation, and multi-task
    checks). Also test lexicographic semiorder (`M1_M3B`/`M1_M3B_M3B`), pooled
    (`M1_POOLED`), `aggregate_metrics`/`prepare_data`, and `compute_weak_rank` /
    `aggregate_tasks` axioms (noise immunity, Mid-$p$ BC-CI, Piepho CLD, LOO
    Kendall's $\tau_b$, win-resolution $\rho_t^{\text{win}}$, and `common_subset`
    re-ranking), `.xlsx`/`.csv` loading and error guards, logs and console output
    across all modes, theme palettes, plot invariants, and Borda edge cases.
2. **Statistical Tests** (17 cases across 4 modules in `+HERA/+test/+stats/`):
    Verify core mathematical functions (Jackknife, Cliff's Delta, Relative
    Difference, BCa intervals, elbow detection, convergence checks), chunked RNG
    hardware invariance, column-order invariance, hybrid switching optimizations,
    and `NaN`/`Inf`/cycle guards.
3. **Scientific Tests** (19 cases in `+HERA/+test/+cases/`): Validate ranking
    logic, statistical accuracy, and robustness against edge cases (e.g., zero
    variance, outliers, missing data).
4. **System Tests** (20 cases across 6 modules in `+HERA/+test/+system/`): Run
    end-to-end pipelines for JSON batch configs, the Developer API, `NaN`
    handling, fixed/mixed thresholds, lexicographic (`M1_M3B`/`M1_M3B_M3B`) and
    pooled (`M1_POOLED`) modes, `prepare_data` → Stage 1 (`M1`) workflows, and
    `aggregate_tasks` End-to-End, Zero-Recompute, Legacy JSON, report/theme, and
    hybrid scheduling bit-identity workflows. Also verify quiet report/output
    integrity, subject-ID alignment, automatic bootstrap convergence reports,
    and the Monte Carlo convergence study.

In addition, the repository includes **53 Python unit tests**
(`tests/python/test_*.py`, 8 modular suites + `_helpers.py`) covering Python
wrapper marshaling (`run_ranking`, `prepare_data`, `aggregate_tasks`), diary log
capture, the cross-platform `hera-python` launcher & Jupyter kernel installer,
runtime health checking, PyPI packaging, CI coverage reporting, and simulation
utilities.

### Running Tests

You can run the MATLAB test suite in three ways:

1. **Auto-Log Mode (Default)**
    Automatically finds a writable folder (e.g., Documents) to save the log
    file.

    ```matlab
    HERA.run_unit_test()
    ```

2. **Interactive Mode**
    Opens a dialog to select where to save the log file.

    ```matlab
    HERA.run_unit_test('interactive')
    ```

3. **Custom Path Mode**
    Saves the log file to a specific directory.

    ```matlab
    HERA.run_unit_test('/path/to/my/logs')
    ```

To additionally generate native MATLAB statement coverage reports (Cobertura XML
`coverage.xml` and interactive HTML `coverage_html/index.html` for all
production `+HERA` files, excluding `+test`, `run_unit_test.m`, and `Contents.m`):

```matlab
HERA.run_unit_test('/path/to/my/logs', 'CollectCoverage', true)
% or via the CI entry script:
run_HERA_tests(true)
```

To run the Python interface and simulation unit tests (requires `numpy` and `pandas`):

```bash
python3 -m unittest discover -s tests/python -v
```

### GitHub Actions (Cloud Testing & Release Verification)

Whenever a new GitHub Release is published (`release: [published]`), the unified
**Release Verification & Publish to PyPI** pipeline (`publish_pypi.yml`) runs
three verification suites in parallel: **Testing HERA** (102 MATLAB tests, native
Code Coverage, and `codeIssues` static analysis), **Python Interface &
Simulation Tests** (53 Python tests and `mypy`), and **Verify JVM-Free Runtime
(macOS Apple Silicon)**. Pre-built release wheels are published to PyPI only
after all three suites pass (pre-releases are skipped). Each test workflow can
also be triggered individually at any time:

1. Go to the **Actions** tab in this repository.
2. Select **Testing HERA** (or **Python Interface & Simulation Tests**) from the left sidebar.
3. Click **Run workflow**.

Each **Testing HERA** run publishes a JUnit test check, a Markdown coverage
dashboard grouped by sub-package in the workflow Job Summary, and downloadable
`test-logs-and-coverage` artifacts (including `coverage.xml`, the interactive
MATLAB HTML report in `coverage_html/index.html`, and the Shields.io badge JSON
payloads). Runs on `main` and official releases also automatically update the
dynamic **MATLAB Tests** and **Coverage** README badges via the orphan `badges`
branch.

---

## Contributing

We welcome contributions! Please see [CONTRIBUTING.md](https://github.com/lerdmann1601/HERA-Matlab/blob/main/CONTRIBUTING.md) for guidelines, standards, and local quality gates.

1. Fork the repository.
2. Create a feature or fix branch (`feat/<topic>` or `fix/<topic>`).
3. Run the local quality gates (`check_code_issues.m`, MATLAB & Python tests) and commit using Conventional Commits.
4. Open a Pull Request.

---

## Citation

If you use HERA in your research, please cite the preprint:

```bibtex
@article{vonErdmannsdorff2026HERA,
  author = {von Erdmannsdorff, Lukas},
  title = {HERA: Hierarchical-Compensatory, Effect-Size-Driven Ranking Algorithm},
  journal = {SSRN},
  year = {2026},
  doi = {10.2139/ssrn.7227474},
  url = {https://doi.org/10.2139/ssrn.7227474}
}
```

You can also cite the software directly via Zenodo:

```bibtex
@software{HERA_Matlab,
  author = {von Erdmannsdorff, Lukas},
  title = {HERA: Hierarchical-Compensatory, Effect-Size-Driven Ranking Algorithm},
  url = {https://github.com/lerdmann1601/HERA-Matlab},
  version = {1.6.0},
  doi = {10.5281/zenodo.18274870},
  year = {2026}
}
```

---

## License

This project is licensed under the MIT License - see the [LICENSE](https://github.com/lerdmann1601/HERA-Matlab/blob/main/license.txt) file
for details.

---
