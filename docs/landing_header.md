
# HERA: Official Documentation

Welcome to the **official documentation** for HERA (Hierarchical-Compensatory Effect-Size-Driven Ranking Algorithm) — a scientific framework for benchmarking methods on instance-paired data.

This platform serves as the **comprehensive reference guide** for the HERA framework, systematically organizing the repository's documentation into a **centralized, wiki-style knowledge hub**.

While the [source code](https://github.com/lerdmann1601/HERA-Matlab) contains the raw files, this site is optimized to offer a **streamlined reading experience** for the entire framework—including detailed installation guides, parameter configuration, hierarchical-compensatory ranking logic, and bootstrap validation mechanisms.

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

-   **Standalone App (No License)**

    ---

    Guided terminal app for **macOS Apple Silicon (14+)** with zero MATLAB or Java setup required.

    [:octicons-arrow-right-24: Standalone Runtime Guide](Standalone_Runtime.md)

-   **Python & Jupyter (`hera-matlab`)**

    ---

    Use NumPy, Pandas, JSON configs, or interactive notebooks via `hera-python` across macOS, Linux, and Windows (free MATLAB Runtime).

    [:octicons-arrow-right-24: Python & Jupyter Guide](Python_Integration.md)

-   **MATLAB Toolbox (`.mltbx`)**

    ---

    Interactive CLI wizard, JSON batch execution, or programmatic `HERA.run_ranking` API for MATLAB R2022a+ users.

    [:octicons-arrow-right-24: MATLAB Toolbox & API Guide](Advanced_Usage.md)

</div>

## Simple vs. Detailed Usage at a Glance

The **exact same `.json` configuration file** works across MATLAB, the Standalone Runtime, and Python—and every interface can generate the **complete suite of PDF reports, high-resolution PNG plots, CSV tables, and machine-readable JSON outputs** automatically.

| Goal | Simple (Out-of-the-Box) | Detailed / Automated |
| :--- | :--- | :--- |
| **Run a ranking** | `HERA.start_ranking()` (guided CLI) or double-click `HERA_Launcher.command` | `configFile` JSON, `HERA.run_ranking(struct)`, or Python `hera.run_ranking(dict)` with NumPy/Pandas |
| **Get all reports** | Enabled by default (`create_reports: true` → 4 PDFs, PNGs, CSVs, `data_*.json`) | Set `create_reports: false` for fast data-only mode, or `create_csvs: false` + `quiet_mode: true` in memory |
| **Handle > 3 metrics** | Run `HERA.prepare_data()` wizard → Stage 1 (`'M1'`) | Pass a `prepare_config.json` or `custom_data` dict in MATLAB, Standalone, or Python |
| **Customize thresholds** | Automatic data-driven Percentile Bootstrap + SEM floor (default) | Optional fixed or mixed per-metric cutoffs (`fixed_d_thresh`, `fixed_rel_thresh`, `fixed_rel_sem_cap`) |
| **Understand & extend** | Read [Ranking Modes](Ranking_Modes_Explained.md) & [Example Analyses](Example_Analysis.md) | Inspect [Repository & Architecture](Repository_Structure.md) & [Automated Build](Automated_Build.md) |

## Explore the Documentation

<div class="grid cards" markdown>

-   **Input Data & Preparation**

    CSV/XLSX format example, polarity rules, and weight-free `HERA.prepare_data` for $M \ge 2$ metrics.

    [:octicons-arrow-right-24: Input Specification](Input_Data_Specification.md)

-   **Configuration & Parameters**

    Minimal, full, and fixed-threshold JSON templates plus report/output control matrix.

    [:octicons-arrow-right-24: Configuration Reference](Configuration_&_Parameters.md)

-   **Results, JSON & Reports**

    Output folder guide, all 4 PDF reports, returned struct fields, and reading `data_*.json` in Python/MATLAB.

    [:octicons-arrow-right-24: Results Reference](Results_Structure_Reference.md)

-   **Methodology & Modes**

    HERA's core hierarchical-compensatory logic, optional classical modes (lexicographic semiorder, pooled Copeland), and bootstrap validation.

    [:octicons-arrow-right-24: Ranking Modes Explained](Ranking_Modes_Explained.md)

</div>

---
