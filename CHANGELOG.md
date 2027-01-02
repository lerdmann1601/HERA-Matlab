# Changelog

All notable changes to this project will be documented in this file.

> [!WARNING]
> For the time being, only the latest version is actively supported.
> Previous versions (including all versions prior to 1.6.0) are considered legacy.
> Corresponding GitHub releases may have been removed, but the code remains accessible via Git tags for reproducibility.

---

## [Unreleased]

### Added

* **Weight-Free Multi-Task Aggregation (`HERA.aggregate_tasks`):** Added a decoupled multi-task aggregation workflow across MATLAB, the Standalone Runtime (`start_ranking('multitask', ...)`), and Python (`hera.aggregate_tasks`) under the conditional `fixed_tasks` scope, supporting both End-to-End (Layer 1 hybrid cluster/workstation scheduling with HPC CPU/pool awareness) and Zero-Recompute (loading existing `Ranking_*` folders, `data_*.json`, or in-memory structs). Computes noise-immune symmetric weak-order mid-ranks (`weak_rank` / `final_bootstrap_weak_ranks`, exported by single-task runs with automatic legacy `'raw'` fallback), parallel `additive` Mid-Rank Borda and `soft_veto` geometric utility scores with `Collapse_Flag` alerts, stratified recombination bootstrap Mid-$p$ BC Score-CIs, empirical Rank-CIs, Piepho (2004) CLD groups, leave-one-task-out Kendall's $\tau_b$ leverage, conjunctive HERA win-resolution rates ($\rho_t^{\text{win}}$), 3 CSV tables, `multitask_data_*.json`, and 4 theme-aware PNG figures bundled into `MultiTask_Report_*.pdf`.

### Changed

* **Streamlined Built-In Validation Suite:** Consolidated and expanded the built-in validation suite to **102 focused MATLAB tests** and **53 Python tests** (covering core single-task ranking, data preparation, and multi-task aggregation axioms, scheduling bit-identity, and workflow parity), running noticeably faster while maintaining above 80% overall statement coverage.

### Fixed

* **Statistical, Ranking & Convergence Stability:** Fixed SEM floor calculations with fewer than two valid observations, BCa pole-crossing fallbacks and 1-ULP constant-ratio stability, robust convergence handling of `Inf` and trailing `NaN` steps, pooled `NaN` tie-breaks, fail-fast domain validation across bootstrap and power stages (`ci_level`, `manual_B`, grids, trials, `power_simulations`), and convergence analysis overrides (collision-free RNG spacing, heterogeneous JSON scenarios, unequal-simulation pooling, unique exports, and CVD-safe palette sizing).
* **Configuration, Setup, Plotting & Output Integrity:** Hardened CLI/JSON startup validation across all 7 ranking modes (including RAII `RandStream` lifecycle, `selected_permutations` round-trips, fail-fast `alphas`/`seed`/`plot_theme`/`prepare_data` checks, deployed `addpath` guards, Linux cgroup v1 ancestor limits, string-array fixed thresholds, and prerelease-aware SemVer checks), restored dark-theme, dynamic-bounds, and convergence plotting (`rank_convergence`, `smoothing_window <= 0`/fractional fallback, dynamic all-`Inf` curves, detail/histogram figures), and fixed swap-table headers (`M1_M3A`/`M1_M3B`) and signs, CSV escaping/log fallbacks, localization, and clean `.xlsx` sheet replacement.
* **Python Wrappers, Simulation & Workflow Pipelines:** Enforced non-interactive execution and complex-input rejection (NumPy, Pandas, scalars) across Python wrappers, aligned `run_hera_ranking` metric slicing to all 7 ranking modes with normalized TOPSIS weights and race-free MATLAB execution, and hardened `run_simulation.py`, `run_workflow.py`, and publication plotting (Seaborn 0.12 compatibility, isolated run discovery, `SIGINT` cleanup, non-zero exit codes, and `NaN`/missing-column guards).

---

## [1.6.0] - 2026-12-28

### Added

* **Optional Lexicographic Ranking Modes (`M1_M3B` & `M1_M3B_M3B`):** Added established, non-compensatory lexicographic tie-breaking options alongside HERA's default hierarchical-compensatory logic, resolving neutral clusters across 2 or 3 metrics without overturning higher-priority statistically significant and practically relevant wins.
* **Optional Pooled Multi-Metric Mode (`M1_POOLED`):** Added an equal-weight, effect-size-gated Copeland ranking option for benchmarks without a metric priority hierarchy, aggregating pairwise wins and losses symmetrically across metrics with a dedicated Net-Win summary barplot.
* **Optional Weight-Free Multi-Metric Preprocessing (`HERA.prepare_data`):** Added a standalone preprocessing utility across MATLAB, the Standalone Runtime, and Python to combine arbitrary numbers of metrics (two or more) into a single Stage 1 (`M1`) composite dataset using established building blocks (polarity alignment, global empirical rank scaling, unweighted geometric mean, and ratio calibration), accompanied by Spearman collinearity diagnostics and JSON/TXT reports.
* **Optional Fixed & Mixed Effect-Size Thresholds:** Added the option to supply fixed Cliff's Delta and/or Relative Mean Difference thresholds—or mix fixed and data-driven bootstrap thresholds per metric, with optional SEM floor protection—across interactive setup, JSON batch configurations, and adapted threshold and convergence plots.
* **Automated Quality Reporting & Live Status Badges:** Added native MATLAB statement coverage reporting, zero-warning static analysis checks, dynamic test and coverage status badges, and automated Java-free release verification on macOS Apple Silicon before PyPI publication.

### Changed

* **Faster Multi-Core Execution & MATLAB R2022a+ Baseline:** Improved parallel bootstrap workload distribution and streamlined ranking and power calculations for noticeably faster runs while preserving identical numerical results; updated the minimum required MATLAB version to **R2022a** (R2025b recommended).
* **Refined Visualizations & Documentation:** Improved histogram binning for effect sizes and thresholds, updated final summary bubble scaling, rank-ordered win-loss matrices, effect-size-sorted detail comparisons, refreshed dark-mode example figures, redesigned workflow diagrams, expanded methodological guidelines, and modernized the documentation website with quick-start cards, Python/JSON workflow guides, and a clear report/output overview.
* **Expanded Modular Validation Suite:** Reorganized and expanded automated testing to **109 MATLAB tests** and **50 Python tests** covering mathematical invariants, edge cases, and complete end-to-end analysis pipelines.

### Fixed

* **Interactive Setup, Input Safety & Python/Jupyter Reliability:** Clarified interactive prompts and units for fixed thresholds and data preparation, improved CSV/Excel input validation (catching non-numeric text entries and preserving leading-zero subject IDs), prevented interactive-only calls from hanging in non-interactive Python environments, improved live console and warning output in Jupyter notebooks alongside custom runtime and debugger compatibility, standardized localized warnings and error messages, and corrected small-cohort validation order in convergence analysis.
* **Release Packaging & Reliability:** Improved automated release validation, fail-fast CI licensing checks, and cross-platform packaging documentation (including macOS 14 Sonoma+ runtime requirements).

---

## [1.5.0] - 2026-12-14

### Added

* **JVM-Free macOS Standalone & `hera-python` Launcher:** Enabled `-R -nojvm` standalone builds on MATLAB R2025a+ (`deploy/build_HERA_matlab.m`) and added a cross-platform `hera-python` CLI launcher with `--install-kernel` Jupyter/IDE integration (`deploy/python_assets/launcher.py`), deferred CLI bootstrap in `__init__.py` (`prepare_pypi.py`), and `HERA_MATLAB_RUNTIME` parity in `install_runtime.py`, removing the manual JRE requirement on Apple Silicon macOS.
* **Validation Guards, CI & Dark-Mode Assets:** Added fail-fast `config.ranking_mode` validation with localized error messages, a Python test CI workflow, dark-mode example plots, and expanded test coverage (61 MATLAB + 17 Python tests, including dynamic thresholds under missing data in Test 11).

### Changed

* **RAM-Independent Reproducible RNG Substreams:** Decoupled chunk-aligned bootstrap RNG substreams (`draw_chunked_indices.m`) from RAM batch sizing with per-stage stream isolation and ranking bootstrap optimizations.
* **Unified Figure Sizing, Plotting & R2020b Baseline:** Centralized figure sizing (`set_figure_size`), redesigned the Borda consensus plot, aligned detail-comparison sorting and page widths, switched the default Sankey colormap to `turbo` (minimum MATLAB version now R2020b), and updated documentation guides.

### Fixed

* **Console Log Completeness & Edge Cases:** Fixed RAII `diary` lifecycle handling in `setup_environment.m` and added automatic Python-SDK `stdout`-tee diary backfill in `runtime_wrapper.py` (ensuring complete `Ranking_*.txt`, `HERA_Validation_*.txt`, and `conv_log_*.txt` logs across MATLAB, standalone, and Python runs), hardened statistical/plotting edge cases (power analysis, jackknife, elbow detection, large-N/NaN/tick guards), and resolved mypy typing, multiprocessing, simulation CI, and release upload issues.

---

## [1.4.11] - 2026-11-28

### Added

* **Expanded MATLAB & Python Unit Test Suites:** Added dedicated Python interface unit tests (`tests/python/test_python_interface.py`) covering PyPI packaging, type stubs, wrapper marshaling, and runtime discovery, and expanded MATLAB tests in `StatsTests.m`, `SystemTests.m`, and `UnitTests.m` for statistical edge cases, data validation, and CLI/config handling.
* **PEP 561 Typing & Ergonomics:** Added `py.typed` marker (`deploy/python_assets/py.typed`), Python context manager support (`__enter__`/`__exit__`) in `runtime_wrapper.py`, and the `HERA_NO_UPDATE_CHECK` opt-out environment variable in `+HERA/+start/check_updates.m`.

### Changed

* **Semantic Update Check & Deployed Version Handling:** Upgraded `+HERA/+start/check_updates.m` to semantic version comparison (only notifying when a newer release exists) and updated `+HERA/get_version.m` so deployed standalone/Python builds use the embedded version directly without invoking Git in the user's working directory.
* **Python Wrapper, Runtime Installer & Benchmark Workflow:** Hardened `runtime_wrapper.py` conversion for homogeneous numeric sequences and nullable Pandas dtypes while preserving cell-array config keys, refined `install_runtime.py` runtime lookup across platforms, and updated `data/utils/run_workflow.py` to reuse a single MCR handle across iterations with explicit opt-in (`HERA_AUTO_INSTALL=1`) for package auto-installation.

### Fixed

* **Statistical & Convergence Edge Cases:** Hardened BCa confidence intervals (`calculate_bca_ci.m`) with pairwise NaN pre-filtering and safe percentile fallbacks on pole crossings or inverted quantiles, and guarded `check_convergence.m`, `find_elbow_point.m`, `jackknife.m`, `relative_difference.m`, `borda_ranking.m`, `calculate_ranking.m`, `calculate_thresholds.m`, and `power_analysis.m` against `NaN`/`Inf`, empty inputs, and small-sample (`N <= 2`) edge cases.
* **Data Validation, Config Preservation & Export Parity:** Improved mixed-type cell parsing, subject ID consistency validation, and string-scalar path handling in `load_data.m`, preserved user configurations across CLI/batch entry points (`start_ranking.m`, `run_ranking.m`, `ConfigValidator.m`, `setup_environment.m`, `setup_HERA.m`), and aligned CSV/JSON/log export parity across `+HERA/+output/`.
* **Plot Crashes, Borda Scaling & Theme Ordering:** Fixed Borda consensus bubble axis scaling (`borda_consensus.m`), ordered theme- and colorblind-aware styles (including an Okabe-Ito Sankey palette) after color overrides in `design.m`, guarded against invalid/empty figure handles and degenerate distributions across `+HERA/+plot/` and `generate_plots.m`, and stabilized quiet report generation.
* **CI/CD Packaging, Docs Admonitions & Simulation Suite:** Fixed `MLM_LICENSE_TOKEN` and `MATLAB_Compiler_SDK` workflow dependencies (`build_release.yml`), `prepare_pypi.py` packaging assets, `run_HERA_Runtime.sh` regex patching in `deploy/build_HERA_matlab.m`, and MkDocs admonition indentation (`deploy_docs.yml`); corrected `simulation/engine.py` repository root resolution, `reporting.py` cohort stratification (regenerating benchmark summary CSVs), Efron's Dice data, and strict cycle assertions in `+HERA/+test/+cases/` and `+HERA/+analysis/+convergence/simulate.m`.

---

## [1.4.10] - 2026-11-14

### Changed

* **Batch Mode, CSV Formatting & Numerical Tolerance:** Suppressed interactive console pauses in batch mode (`setup_environment.m`, `MainConfig.m`, `load_data.m`, `default.m`) with bootstrap configuration fallbacks, standardized remaining convergence and output CSV tables to comma delimiters, and added floating-point zero-check tolerances (`1e-12`) in `relative_difference.m` and `calculate_thresholds.m`.
* **Benchmark Simulation, Reporting & Python 3.13+ Support:** Refactored simulation reporting and plotting helpers (`data/utils/simulation/`) with consistent benchmark reports and symlink-safe `eval_rank_stability.py` outputs, and relaxed PyPI `python_requires` to `>=3.9` so Python 3.13+ works via MATLAB Runtime's Stable ABI (`abi3`) with its built-in compatibility warning (updating `docs/Python_Integration.md`, `docs/Automated_Build.md`, and `mkdocs.yml`).

### Fixed

* **Python Runtime Initialization & `run_ranking` Return Marshaling:** Fixed `hera_matlab.initialize()` calling the non-existent `_pir.get_matlab_instance()` in `.github/scripts/prepare_pypi.py` (using `_pir.initialize_package()` without dangling code) and added `sanitize_for_python` in `deploy/wrappers/run_ranking.m` so 2D/multi-dimensional cell arrays (such as `swap_details.results_metric1/2/3`) marshal cleanly to Python without raising `ValueError`.
* **Workflow Paths, Build Scripts & CI Configuration:** Corrected repository root detection and `deploy/output/matlab` lookup in `data/utils/run_workflow.py`, fixed `build_hera_python()` invocation in `.github/workflows/build_release.yml`, updated `deploy/build_HERA_matlab.m` architecture validation to use `computer('arch')`, and aligned version/header docstrings across `+HERA/get_version.m` and `deploy/build_and_prep_pypi.sh`.

---

## [1.4.9] - 2026-11-07

### Added

* **Dynamic Plot Scaling & Toolbox Branding:** Added automatic figure scaling across plots for large candidate sets or long labels, dark-mode logo support across README and documentation themes, and enriched `.mltbx` toolbox metadata.

### Changed

* **Output Control, Convergence & Startup Flow:** Decoupled console table output (`quiet_mode`) from CSV generation (`create_csvs`), updated table formatting and metric precision (`%.3f ± %.3f`), unified convergence RAM detection, and relocated the startup update check.
* **Benchmark Simulation & Documentation:** Optimized Monte Carlo benchmark simulation and reporting scripts, expanded `data/README.md`, and refined methodological guidelines and ranking mode documentation.

### Fixed

* **NaN Robustness & Non-Interactive Loading:** Refined NaN handling for primary metric tie-breaking and final summary statistics, fixed missing cycle fields for `<3` metrics, and updated `load_data.m` to proceed without interactive prompts when missing values occur.
* **Confidence Intervals, Plot Exports & Packaging:** Fixed hardcoded 95% quantiles in rank stability convergence to respect `config.ci_level`, fixed `exportgraphics` figure handle targets, corrected sensitivity permutation indexing and `+convergence` subset overrides, and implemented isolated temporary staging for `.mltbx` packaging.

---

## [1.4.8] - 2026-11-02

### Added

* **Benchmark Simulation Suite:** Reorganized the `data/` directory and added a modular Python simulation and plotting suite (`data/utils/`) for ground-truth validation.

### Changed

* **Performance Optimization:** Optimized core ranking and BCa bootstrap routines by eliminating redundant calculations and reusing precalculated Jackknife factors.
* **Documentation & Type Hints:** Updated results structure and configuration references, corrected example links, and refined Python type hints.

### Fixed

* **Statistical & Tie-Break Consistency:** Unified Holm-Bonferroni comparisons and floating-point tie-break tolerances across ranking, power analysis, and logs.
* **Convergence Config & Packaging:** Fixed `"auto"` memory config handling in convergence studies, updated toolbox packaging options, and aligned PyPI license file resolution.

---

## [1.4.7] - 2026-09-19

### Added

* **Win Count Reporting:** Pairwise comparison logs in Stage 1 now report win counts.
* **Launcher CLI Passthrough:** Update for macOS standalone deployments to automatically forward command-line arguments to the runtime.

### Fixed

* **Single-Metric CLI Initialization:** Fixed a syntax issue that caused configuration variables to be skipped when analyzing folders with only one metric file.

---

## [1.4.6] - 2026-09-01

### Added

* **Dynamic CLI Prompts:** The interactive CLI now dynamically adjusts the prompt for selecting the number of metrics depending on the available datasets found in the selected folder.
* **Non-Interactive Shell Detection:** Added detection for non-interactive environments in `start_ranking.m` and patched the runtime deployment script to improve argument validation.

### Fixed

* **Reporting & Labels:** Updated comparison labels and refined sorting logic across example ranking logs for better consistency.
* **M3 Significance Output:** Fixed a bug by swapping sort keys for Metric 3 significance output to ensure correct sorting in the detailed pairwise log table.

---

## [1.4.5] - 2026-08-10

*Note: This release encompasses preparations and refinements for the submission of the associated HERA manuscript (available as SSRN Pre-Print DOI: [https://doi.org/10.2139/ssrn.7227474](https://doi.org/10.2139/ssrn.7227474)).*

### Changed

* **Bootstrap Defaults:** Updated the default bootstrap iteration `B_end` parameter.
* **CSV Export Formatting:** Standardized all CSV data exports to use comma delimiters.

### Fixed

* **Example Dataset:** Updated the raw data to the latest corrected version from the official repository. This resolves a score discrepancy that was inadvertently caused by using an outdated version of the dataset containing a known evaluation bug.
* **Log Completeness & Logic:** Refined the internal logging and sorting logic for pairwise comparisons to improve output consistency and fully report omitted neutral Metric 3 comparisons in the detailed log output table.
* **Toolbox Package:** Excluded the deploy folder from the toolbox package and included additional example data.

---

## [1.4.4] - 2026-07-21

### Added

* **LLM Benchmarking Dataset (Example 5):** Added Example 5 featuring evaluation results on the MMLU-Pro dataset to demonstrate HERA's application in evaluating and ranking Large Language Models (LLMs).

### Changed

* **Bootstrap Convergence Defaults:** Updated percentile bootstrap threshold settings to better ensure convergence when evaluating very small effect sizes.

### Fixed

* **Multi-Page Plot Rendering:** (Hopefully) Fixed rendering collapse in multi-page detail comparison plots by increasing figure refresh pause durations during page rendering.

---

## [1.4.3] - 2026-07-05

### Added

* **New Datasets:** Added new clinical and weather benchmarking datasets (Examples 3 and 4) derived from Kaggle Cardiovascular Disease and WeatherAUS datasets to showcase HERA's domain-agnostic versatility.
* **Documentation Enhancements:** Added reproducibility instructions, configuration parameter updates, convergence troubleshooting advice, and refined descriptions for the hierarchical-compensatory logic and Python integration.

### Fixed

* **Bootstrap Configuration Override:** Fixed an issue where manual bootstrap fields (`manual_B_thr`, `manual_B_ci`, `manual_B_rank`) in the dynamic configuration list were overridden by automatic convergence settings.

---

## [1.4.2] - 2026-03-19

### Added

* **Configuration Management:** Enhanced reproducibility display and refactored configuration handling to ensure a consistent state.
* **Legacy Config Support:** Added migration logic for specific fields from old nested configuration structures.
* **Others:** Localized some error messages and added input sanitization for all possible inputs (e.g. json config) not only for CLI inputs.

### Fixed

* **Infinite Loop Prevention:** Fixed a potential infinite loop when providing an invalid path for the output directory.

---

## [1.4.1] - 2026-03-17

### Changed

* **Reduced Package Size:** Significantly reduced the size of both the MATLAB Toolbox (`.mltbx`) and the Python distribution packages.
* **Refined Build Scripts:** Updated deployment scripts to ensure cleaner package generation across all platforms.
* **Documentation Overhaul:** Comprehensive updates to the scientific methodology sections for HERA to provide a better wiki on the GitHub page.

---

## [1.4.0] - 2026-03-16

### Added

* **8th Convergence Scenario**: Introduced a new `Sensitivity` scenario to the convergence analysis suite.
* **JSON Scenario Configuration**: All convergence analysis scenarios are now fully customizable through the JSON configuration file.
* **Automatic Update Checks**: HERA now automatically checks for newer versions on startup for both MATLAB (Toolbox) and Python (PyPI).
* **Min/Max Columns in CSV**: Added `Min` and `Max` columns for Error and Cost metrics in convergence CSV exports.
* **Python Interface Optimization**: Significant performance boost for NumPy and Pandas data via direct buffer access and enhanced recursive type conversion logic.

### Fixed

* **Parallel Scheduling**: Optimized worker saturation by separating strategies for simulation preparation and testing phases.
* **CSV Delimiter**: Switched remaining CSV output to semicolon delimiters for consistent spreadsheet compatibility.
* **Figure Rendering**: Forced layout computation before saving to prevent rendering issues in automated Convergence Analysis reports.

---

## [1.3.1] - 2026-03-09

### Added

* **Citation Request**: Added an automated citation request to the console output.
* **Dynamic Confidence Intervals**: CI levels are now dynamically displayed across plots, logs, and output tables.

### Changed

* **Plot Optimization**: Adjusted x-axis limits with dynamic margins and removed KDE from BCa distribution plots for improved accuracy.
* **Simplified Branding**: Simplified the software's full title across all documentation.

---

## [1.3.0] - 2026-03-03

### Added

* **Convergence Analysis v2.0**: Massive update featuring a JSON-driven configuration engine for automated studies.
* **Resource-Aware Scaling (DRAS)**: Intelligent workload management that calculates simulation density based on available system memory.
* **Bit-Perfect Reproducibility**: Multi-tier seeding architecture ensuring strictly isolated random streams across hardware.
* **Absolute Error Metrics**: Transitioned threshold convergence calculations to absolute deviation for better representation of small errors.

---

## [1.2.1] - 2026-02-01

### Added

* **Deployment Infrastructure**: Included the complete `deploy/` directory (build scripts for MATLAB, Python, and Standalone) in the distributed toolbox.

### Fixed

* **Ranking Robustness**: Added epsilon-based comparisons in `calculate_ranking.m` to prevent instabilities when effect sizes are near zero.

---

## [1.2.0] - 2026-01-30

### Added

* **Scientific Validation Mode**: Introduced a dedicated **Convergence Analysis** mode to validate the stability of robust convergence parameters.
* **Smart Type Conversion**: The Python wrapper now automatically detects and converts **NumPy arrays** and **Pandas DataFrames/Series**.
* **Python Type Stubs**: Added `.pyi` files for better autocompletion and static analysis.

### Changed

* **Documentation Overhaul**: Updated README and guides to match the first official toolbox and Python release structure.

---

## Archived Versions (Deprecated)

### [1.1.2] - 2026-01-26

* Maintenance update for example workflows and installation logic refinements.

### [1.1.1] - 2025-01-18

* MkDocs integration and DOI (Zenodo) metadata sync.

### [1.1.0] - 2026-01-16

* Initial release of the Python Interface and MATLAB Toolbox (`.mltbx`).

### [1.0.0] - 2025-12-17

* **Initial Release of the HERA MATLAB Runtime for MacOS.**

[1.6.0]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.5.0...v1.6.0
[1.5.0]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.4.11...v1.5.0
[1.4.11]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.4.10...v1.4.11
[1.4.10]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.4.9...v1.4.10
[1.4.9]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.4.8...v1.4.9
[1.4.8]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.4.7...v1.4.8
[1.4.7]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.4.6...v1.4.7
[1.4.6]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.4.5...v1.4.6
[1.4.5]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.4.4...v1.4.5
[1.4.4]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.4.3...v1.4.4
[1.4.3]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.4.2...v1.4.3
[1.4.2]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.4.1...v1.4.2
[1.4.1]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.4.0...v1.4.1
[1.4.0]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.3.1...v1.4.0
[1.3.1]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.3.0...v1.3.1
[1.3.0]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.2.1...v1.3.0
[1.2.1]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.2.0...v1.2.1
[1.2.0]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.1.2...v1.2.0
[1.1.2]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.1.1...v1.1.2
[1.1.1]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.1.0...v1.1.1
[1.1.0]: https://github.com/lerdmann1601/HERA-Matlab/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/lerdmann1601/HERA-Matlab/tree/v1.0.0
