
# HERA: Official Documentation

Welcome to the **official documentation** for HERA (Hierarchical-Compensatory, Effect-Size-Driven Ranking Algorithm), a scientific framework for benchmarking methods on instance-paired data.

This site organizes installation guides, input and configuration references, ranking modes, bootstrap validation details, and output specifications for MATLAB, Python, and the Standalone Runtime. The [source code](https://github.com/lerdmann1601/HERA-Matlab) and example datasets are hosted on GitHub.

## Get HERA (v1.6.0)

> [!WARNING]
> **Active Version Support**: Only the latest release is actively supported. Previous versions (including all versions prior to v1.6.0) are considered legacy. Please always ensure you are using the [latest release](https://github.com/lerdmann1601/HERA-Matlab/releases/latest).

You can download the latest version of the toolbox directly:

* **GitHub Releases**: [Download .mltbx, Source, or macOS Runtime App](https://github.com/lerdmann1601/HERA-Matlab/releases/latest)
* **MATLAB File Exchange**: [Download Toolbox](https://de.mathworks.com/matlabcentral/fileexchange/183089-hera)
* **PyPI (Python Interface)**: [Download Python Package](https://pypi.org/project/hera-matlab/)

---

## Choose Your Setup

<div class="grid cards" markdown>

* **Standalone App (macOS)**

    ---

    Guided terminal app for **macOS Apple Silicon (14+)** running on the free MATLAB Runtime (no MATLAB license or manual Java setup required).

    [:octicons-arrow-right-24: Standalone Runtime Guide](Standalone_Runtime.md)

* **Python & Jupyter (`hera-matlab`)**

    ---

    Use NumPy, Pandas, JSON configs, or interactive notebooks via `hera-python` across macOS, Linux, and Windows (free MATLAB Runtime).

    [:octicons-arrow-right-24: Python & Jupyter Guide](Python_Integration.md)

* **MATLAB Toolbox (`.mltbx`)**

    ---

    Interactive CLI wizard, JSON batch execution, or programmatic `HERA.run_ranking` API for MATLAB R2022a+ users.

    [:octicons-arrow-right-24: MATLAB Toolbox & API Guide](Advanced_Usage.md)

</div>

## Simple vs. Detailed Usage at a Glance

The **same `.json` configuration file** works across MATLAB, the Standalone Runtime, and Python. Every interface can generate all PDF reports, high-resolution PNG plots, CSV tables, and machine-readable JSON outputs automatically.

| Goal | Simple (Defaults) | Detailed / Automated |
| :--- | :--- | :--- |
| **Run a ranking** | `HERA.start_ranking()` (guided CLI) or double-click `HERA_Launcher.command` | `configFile` JSON, `HERA.run_ranking(struct)`, or Python `hera.run_ranking(dict)` with NumPy/Pandas |
| **Control outputs** | Full reports by default (`create_reports: true` → 4 PDFs, PNGs, CSVs, `data_*.json`) | Set `create_reports: false` for fast data-only mode, or add `create_csvs: false` + `quiet_mode: true` for minimal pipeline output |
| **Handle > 3 metrics** | Run `HERA.prepare_data()` wizard → Stage 1 (`'M1'`) | Pass a `prepare_config.json` or `custom_data` dict in MATLAB, Standalone, or Python |
| **Aggregate multiple tasks** | Run `HERA.aggregate_tasks()` wizard (Zero-Recompute or End-to-End) | Pass a `multitask_config.json` or `tasks` struct/dict in MATLAB, Standalone, or Python |
| **Customize thresholds** | Automatic data-driven Percentile Bootstrap + SEM floor (default) | Optional fixed or mixed per-metric cutoffs (`fixed_d_thresh`, `fixed_rel_thresh`, `fixed_rel_sem_cap`) |
| **Walkthrough & codebase** | Follow the [Example Analyses](Example_Analysis.md) step by step | Explore [Convergence Validation](Convergence_Analysis.md) & [Repository Structure](Repository_Structure.md) |

## Explore the Documentation

<div class="grid cards" markdown>

* **Theoretical Background**

    Formal statistical specification of HERA's hierarchical-compensatory framework, data-driven thresholds, and bootstrap validation.

    [:octicons-arrow-right-24: Theoretical Foundation](Methodology.md)

* **Ranking Modes Explained**

    Core hierarchical-compensatory logic plus optional classical modes (lexicographic semiorder, pooled Copeland) and when to use each.

    [:octicons-arrow-right-24: Ranking Modes](Ranking_Modes_Explained.md)

* **Multi-Task Aggregation**

    Equal-weight aggregation across $T \ge 2$ independent tasks (`HERA.aggregate_tasks`) with bootstrap confidence intervals, collapse alerts, task resolution diagnostics, and leave-one-task-out stability.

    [:octicons-arrow-right-24: Multi-Task Aggregation](Multi_Task_Aggregation.md)

* **Input Data & Preparation**

    CSV/XLSX format example, polarity rules, and weight-free `HERA.prepare_data` for $M \ge 2$ metrics.

    [:octicons-arrow-right-24: Input Specification](Input_Data_Specification.md)

* **Configuration & Parameters**

    Minimal, full, and fixed-threshold JSON templates plus the output/report control matrix.

    [:octicons-arrow-right-24: Configuration Reference](Configuration_&_Parameters.md)

* **Results, JSON & Reports**

    Output folder guide, all 4 PDF reports, returned struct/dict fields, and reading `data_*.json` in Python/MATLAB.

    [:octicons-arrow-right-24: Results Reference](Results_Structure_Reference.md)

* **Guidelines & Limitations**

    Practical recommendations, sample-size and collinearity caveats, and scope boundaries for applied benchmarking.

    [:octicons-arrow-right-24: Guidelines & Limitations](Methodological_Guidelines_&_Limitations.md)

</div>

---
