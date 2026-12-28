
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

**Made for Scientific Benchmarking**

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
**practically relevant**, providing a robust and nuanced
ranking system.

For more information please refer to the Project
[Website](https://lerdmann1601.github.io/HERA-Matlab/).

---

## Key Features

* **Hierarchical-Compensatory Core Logic (+ Optional Classical Modes)**: Define up to three metrics
  using HERA's core hierarchical-compensatory framework (`M1`, `M1_M2`, `M1_M3A`,
  `M1_M2_M3`)—or optionally switch to classical standard ranking modes powered by
  the same effect-size-gated engine: strictly non-compensatory lexicographic
  semiorder (`M1_M3B`, `M1_M3B_M3B`) or non-hierarchical equal-weight Copeland
  net-wins (`M1_POOLED`).
* **Optional Multi-Metric Data Preparation (`M >= 2`)**: Standalone
  `HERA.prepare_data` utility (MATLAB, Standalone Runtime, and Python) that
  aggregates arbitrary metric counts (`M > 3`) via global ECDF mid-ranks,
  unweighted geometric mean (soft-veto), and exponential ratio calibration into a
  Stage 1 (`'M1'`) composite with automatic Spearman collinearity diagnostics and
  fully JSON-configurable thresholds.
* **Data-Driven (or Fixed) Thresholds**: Automatically calculates adaptive effect size
  thresholds via Percentile Bootstrapping with a dynamic SEM guardrail to
  maintain practical relevance relative to measurement noise—while optionally
  allowing fixed or mixed user-defined thresholds per metric (`fixed_d_thresh`,
  `fixed_rel_thresh`, `fixed_rel_sem_cap`) for domain-specific cutoffs.
* **Robustness**: Utilizes Bias-Corrected and Accelerated (BCa) confidence
  intervals for effect sizes and Cluster Bootstrapping using the percentile method
  for rank stability.
* **Automated Reporting**: Generates PDF reports with high-resolution graphics
  (e.g., Win-Loss matrices, Sankey diagrams) and machine-readable JSON/CSV
  exports including the complete analysis and statistics.
* **Reproducibility**: Features automated convergence control to determine
  optimal bootstrap iterations (*B*) without guesswork, alongside
  fixed-seed execution and configuration-based workflows.

---

## Installation

> [!WARNING]
> **Active Version Support**: Only the latest release is actively supported. Previous versions (including all versions prior to v1.6.0) are considered legacy. Please always ensure you are using the [latest release](https://github.com/lerdmann1601/HERA-Matlab/releases/latest).

### Requirements

* **For MATLAB Users (Toolbox / Source Code)**:
  * MATLAB (R2022a or later)
  * Statistics and Machine Learning Toolbox (Required)
  * Parallel Computing Toolbox (Required for performance)
* **For Standalone & Python Users (No MATLAB License Required)**:
  * **No MATLAB installation or commercial license needed!**
  * Both the Standalone Application and Python package operate entirely on the free, downloadable MATLAB Runtime (R2025b). No manual JRE setup is required (standalone builds use JVM-free `-R -nojvm` mode; Python ships with the cross-platform `hera-python` launcher and Jupyter kernel installer).
  * **macOS Requirement**: MATLAB Runtime R2025b requires **macOS 14 (Sonoma) or newer** (macOS 13 Ventura and earlier are not supported).

### Setup

#### Option A: Python Integration (For Python Data Science Pipelines)

Use HERA directly in Python (`numpy`, `pandas`) without a MATLAB license:

1. Install via pip: `pip install hera-matlab`
2. Configure the free runtime: `python3 -m hera_matlab.install_runtime`
3. Run scripts on macOS, Linux, or Windows via `hera-python script.py` (or register a Jupyter/VS Code kernel via `hera-python --install-kernel`).
4. For full details and usage examples, see the 👉 [Python Integration Guide](https://lerdmann1601.github.io/HERA-Matlab/Python_Integration).

#### Option B: Standalone Application (Recommended for Non-MATLAB Users)

Run HERA without a MATLAB license:

1. Download the pre-built installer ZIP (currently provided for **macOS Apple Silicon, macOS 14 Sonoma or newer**) from [GitHub Releases](https://github.com/lerdmann1601/HERA-Matlab/releases).  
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
> * **Python / Jupyter (no MATLAB license):** `pip install hera-matlab` → `python3 -m hera_matlab.install_runtime` → `hera-python script.py` (or `hera-python --install-kernel`). Run the **same JSON config** via `hera.start_ranking('configFile', 'config.json', nargout=0)` or pass NumPy/Pandas arrays via `hera.run_ranking(config)`—all PDF/PNG/CSV/JSON reports are created automatically by default. See the [Python & Jupyter Guide](https://lerdmann1601.github.io/HERA-Matlab/Python_Integration).
> * **Standalone App (macOS Apple Silicon, no license):** Download `HERA_Runtime_*.zip`, run the installer, and double-click `HERA_Launcher.command` (or pass `configFile "/path/to/config.json"`). See the [Standalone Runtime Guide](https://lerdmann1601.github.io/HERA-Matlab/Standalone_Runtime).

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

Perform a robust scientific validation of the default convergence parameters.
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
> HERA is designed for high-performance scientific computing, featuring
> **fully parallelized bootstrap procedures** and **automatic memory management**
> to optimize efficiency. However, specifically due to the extensive use of
> bootstrapping, it remains a **CPU-intensive application**. Please ensure you
> have access to enough CPU cores for reasonable performance.
---

## Documentation

👉 [Version History (Changelog)](https://github.com/lerdmann1601/HERA-Matlab/blob/main/CHANGELOG.md)

👉 [Repository Structure](https://lerdmann1601.github.io/HERA-Matlab/Repository_Structure)

👉 [Theoretical Background](https://lerdmann1601.github.io/HERA-Matlab/Methodology)

👉 [Ranking Modes Explained](https://lerdmann1601.github.io/HERA-Matlab/Ranking_Modes_Explained)

👉 [Convergence Modes Explained](https://lerdmann1601.github.io/HERA-Matlab/Convergence_Modes)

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
│   ├── Ranking_Report.pdf
│   ├── Convergence_Report.pdf
│   └── Bootstrap_Report.pdf
├── Final_Ranking_*.png               % Summary graphic of ranking result
├── Final_Report_*.pdf                % Consolidated graphical report of the main results
├── Ranking_*.txt                     % Complete console log of the session
└── configuration.json                % Reusable configuration file to reproduce the run
```

---

## Testing

HERA includes a comprehensive validation framework (`run_unit_test.m`)
comprising **109 test cases** organized into four suites:

1. **Unit Tests** (56 cases across 14 modules in `+HERA/+test/+unit/`): Checks
    individual components, helper functions, execution logic (Run/Start packages),
    RAM-aware batch sizing, fixed/mixed threshold resolution, configuration
    validation/defaults (including fail-fast `ranking_mode`, convergence, and
    data-preparation validation), lexicographic semiorder (`M1_M3B`/`M1_M3B_M3B`),
    non-hierarchical pooled (`M1_POOLED`), and multi-metric
    `aggregate_metrics`/`prepare_data` axioms & edge cases, `.xlsx`/`.csv` data
    loading and error guards, log/console output across all modes, theme
    palettes, visual plot invariants (including pooled barplot, Sankey
    single-stage guard, BCa, and rank convergence plots), and Borda edge cases
    to ensure specific parts of the code work correctly.
2. **Statistical Tests** (16 cases across 4 modules in `+HERA/+test/+stats/`):
    Verifies the core mathematical functions (e.g., Jackknife, Cliff's Delta,
    Relative Difference, BCa intervals, elbow detection, convergence checks),
    chunked RNG hardware-invariance, column-order invariance, and ensures
    performance optimizations (hybrid switching) and `NaN`/`Inf`/cycle edge-case
    guards work as intended.
3. **Scientific Tests** (19 cases in `+HERA/+test/+cases/`): Comprehensive
    validation of ranking logic, statistical accuracy, and robustness against edge
    cases (e.g., zero variance, outliers, missing data).
4. **System Tests** (18 cases across 5 modules in `+HERA/+test/+system/`): Runs
    the entire HERA pipeline from start to finish to ensure that the JSON
    configuration (batch), Developer API, `NaN` data handling, fixed/mixed
    user-defined thresholds, lexicographic (`M1_M3B`/`M1_M3B_M3B`) and
    non-hierarchical pooled (`M1_POOLED`) modes, multi-metric `prepare_data` →
    Stage 1 (`M1`) workflows, quiet report/output integrity, subject-ID alignment
    validation, automatic bootstrap convergence reports, and the Monte Carlo
    convergence analysis study are working correctly.

In addition, the repository includes **50 Python unit tests**
(`tests/python/test_*.py`, 8 modular suites + `_helpers.py`) covering Python
wrapper marshaling, diary log capture, the cross-platform `hera-python` launcher
& Jupyter kernel installer, runtime health checking, PyPI packaging, CI coverage
reporting, and simulation utilities.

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
all three verification suites in parallel—**Testing HERA** (109 MATLAB tests +
native Code Coverage + `codeIssues` static analysis gate), **Python Interface &
Simulation Tests** (50 Python tests + `mypy`), and **Verify JVM-Free Runtime
(macOS Apple Silicon)**—and automatically publishes the pre-built release wheels
to PyPI only after all three suites pass (skipping pre-releases). Each test
workflow can also be triggered individually at any time:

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

We welcome contributions! Please see [CONTRIBUTING.md](https://github.com/lerdmann1601/HERA-Matlab/blob/main/CONTRIBUTING.md) for details.

1. Fork the repository.
2. Create a feature branch.
3. Commit your changes.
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
