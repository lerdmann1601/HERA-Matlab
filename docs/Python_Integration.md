# Python Integration

A compiled interface allows HERA to be integrated directly into your Python data science pipelines.
It wraps the underlying MATLAB functions and provides them as native objects.

> [!NOTE]
> **No MATLAB License Required:**
> The Python package runs on the free **MATLAB Runtime** provided by MathWorks and requires no commercial MATLAB installation.

## 1. Installation (For End Users)

The easiest way to install the package is via `pip` from PyPI.

### Step 1: Install Package

```bash
pip3 install hera-matlab
```

### Step 2: Install MATLAB Runtime (Free Download)

HERA uses **MATLAB Runtime R2025b (v25.2)** (requires **macOS 14 Sonoma or newer** on macOS; macOS 13 Ventura and earlier are not supported).
After installing the Python package, run the setup helper to check your system or obtain the official download link:

```bash
python3 -m hera_matlab.install_runtime
```

Follow the on-screen instructions provided by this helper to complete the free runtime setup if it is not already installed on your system.

### Step 3: Running Scripts & Jupyter Notebooks (`hera-python`)

The `hera-matlab` package includes a cross-platform **`hera-python`** launcher that automatically handles platform-specific MATLAB Runtime setup on **macOS, Linux, and Windows** (auto-detecting `mwpython` and enabling JVM-free `-nojvm` mode on macOS Apple Silicon, setting `LD_LIBRARY_PATH` on Linux, and ensuring `PATH` includes the runtime on Windows):

```bash
# Works identically on macOS (Apple Silicon & Intel), Linux, and Windows:
hera-python script.py
hera-python -m my_module
hera-python -c "import hera_matlab; print(hera_matlab.__version__)"
```

#### JupyterLab, Jupyter Notebook, VS Code & PyCharm Notebooks

Register a user-scoped Jupyter kernel once:

```bash
hera-python --install-kernel
```

Then select **`Python (HERA-Matlab)`** in the kernel picker of JupyterLab, Jupyter Notebook, VS Code, or PyCharm. *(Make sure `ipykernel` is installed in the same environment via `pip install ipykernel`.)*

> [!IMPORTANT]
> **macOS Apple Silicon (`maca64`) & Java Runtime (JRE):**
> Unlike Windows, Linux, and Intel macOS, MathWorks does **not** bundle a Java Runtime Environment (JRE) with the MATLAB Runtime on Apple Silicon.
> `hera-python` automatically launches `mwpython` with `-mlstartup -nojvm` so HERA's full statistical, parallel, PNG, and PDF pipeline runs **without installing Java** (even for `-m`, `-c`, and Jupyter kernels).
>
> * **Direct `mwpython` usage (optional):** If you prefer invoking MathWorks' `mwpython` directly instead of `hera-python`, run:
>
>     ```bash
>     /Applications/MATLAB/MATLAB_Runtime/R2025b/bin/mwpython -mlstartup -nojvm script.py
>     ```
>
>     *(On macOS, `hera_matlab.initialize_runtime(['-nojvm'])` is ignored by MATLAB Runtime, and MathWorks' `mwpython` drops `-mlstartup` when combined with `-m` or `-c`; use `hera-python` for modules and notebooks.)*
>
> * **Enabling Java (optional):** Pass `hera-python --with-jvm ...` (or install Amazon Corretto 11; see [MATLAB on Apple Silicon Macs](https://www.mathworks.com/support/requirements/apple-silicon.html)) if you combine HERA with Java-dependent MATLAB packages.
> * **Custom Runtime path:** Pass `--runtime /path/to/R2025b` or set `HERA_MATLAB_RUNTIME=/path/to/R2025b`.

---

> [!NOTE]
> **Python Version Compatibility:**
> HERA (via MATLAB Runtime R2025b) **officially supports Python 3.9, 3.10, 3.11, and 3.12**.
>
> **Python 3.13+** is also usable (via the Python Stable ABI `abi3`), but MATLAB Runtime will emit a `UserWarning` upon import indicating that your Python version is newer than the officially validated 3.9–3.12 range.
> If you prefer a strictly validated environment without compatibility warnings, create and activate a Virtual Environment with Python 3.12:
>
> ```bash
> # Optional: Virtual Environment with officially supported Python 3.12
> brew install python@3.12
> /opt/homebrew/bin/python3.12 -m venv .venv_hera
> source .venv_hera/bin/activate
> pip3 install hera-matlab
> # hera-python automatically preserves this virtual environment (no JRE needed on Apple Silicon)
> hera-python script.py
> ```

## 2. Usage Modes

Choose the workflow that fits your task. Every mode can generate all PDF reports, PNG plots, CSV tables, and `data_*.json` archives automatically:

| Workflow | Best For | How to Call |
| :--- | :--- | :--- |
| **Mode A: JSON Config File** | Reproducible single runs, batch pipelines, reusing configs exported by MATLAB/Standalone | `hera.start_ranking('configFile', 'analysis_config.json', nargout=0)` |
| **Mode A+: Load & Tweak JSON in Python** | Parameter sweeps or adjusting paths/settings dynamically before running | `cfg = json.load(f)` → modify `cfg['userInput']` → `hera.run_ranking(cfg['userInput'])` |
| **Mode B: Direct NumPy / Pandas** | Jupyter Notebooks & ML pipelines with data already in memory | `results = hera.run_ranking(config, nargout=1)` |

### A. File- & Config-Based Analysis (Single Run or Automated Pipeline)

In this mode, HERA runs an analysis from a JSON configuration file (single run, batch script, or server pipeline) and writes all PDF reports, figures, and CSV/JSON tables to disk without interactive prompts.

> [!NOTE]
> The interactive command-line interface (CLI) prompt is **not supported**
> in the Python package. To run an analysis, either provide a JSON configuration
> file via `hera.start_ranking('configFile', '...')` or pass data directly as
> NumPy/Pandas structures via `hera.run_ranking(config)` (Mode B below).

Minimal `analysis_config.json`:

```json
{
  "userInput": {
    "folderPath": "/path/to/data_folder",
    "fileType": ".csv",
    "metric_names": ["Accuracy", "Precision", "Throughput"],
    "ranking_mode": "M1_M2_M3",
    "output_dir": "/path/to/results",
    "create_reports": true
  }
}
```

=== "Run JSON directly"

    ```python
    import hera_matlab

    with hera_matlab.initialize() as hera:
        # Outputs (PDFs, PNGs, CSVs, data_*.json, Ranking_*.txt) are saved to 'output_dir'
        hera.start_ranking('configFile', 'analysis_config.json', nargout=0)
    ```

=== "Load, modify JSON & get Python dict"

    ```python
    import json
    import hera_matlab

    with open('analysis_config.json', 'r', encoding='utf-8') as f:
        cfg = json.load(f)['userInput']

    # Override paths or report options dynamically in Python
    cfg['output_dir'] = 'my_python_results'
    cfg['create_reports'] = True        # Full PDFs + PNGs + CSVs + JSON
    cfg['plot_theme'] = 'colourblind light'

    with hera_matlab.initialize() as hera:
        results = hera.run_ranking(cfg, nargout=1)

    print(results['final_rank'])
    ```

See [Configuration & Parameters](Configuration_&_Parameters.md) for a complete list of available options (including fixed/mixed thresholds).

### B. Direct Data Integration (NumPy/Pandas)

This mode lets you call HERA directly from Python scripts or Jupyter Notebooks. Pass data as NumPy arrays or Pandas DataFrames and receive ranking results as a Python dictionary. Note that higher metric values are assumed to indicate better performance; otherwise, invert metrics prior to input.

#### Automatic Data Conversion (v1.2.0+)

Starting with version 1.2.0, the package includes a wrapper that performs **bidirectional** conversion:

1. **Input:** Automatically converts **NumPy arrays** and **Pandas DataFrames** to the required MATLAB types.
2. **Output:** Automatically converts returned MATLAB data (e.g., `matlab.double`) back into **NumPy arrays** for easy processing in Python.

This eliminates the need for manual conversion in both directions.

> [!IMPORTANT]
> **Performance (v1.4.0+):** Input conversion uses MATLAB's direct buffer protocol for contiguous `float64` NumPy arrays (R2022a+), avoiding Python list conversion overhead.

```python
import hera_matlab
import numpy as np

# Initialize using context manager (automatically terminates package handle on exit)
with hera_matlab.initialize() as hera:
    # Option 1: Using NumPy Arrays
    data_m1 = np.array([[0.1, 0.5], [0.2, 0.4]])
    data_m2 = np.array([[1.0, 3.0], [1.2, 2.9]])

    # (Option 2: Pandas DataFrames are also supported)

    config = {
        'custom_data': [data_m1, data_m2],
        'metric_names': ['Throughput', 'Accuracy'],
        'dataset_names': ['Method A', 'Method B'],
        'ranking_mode': 'M1_M2',
        'output_dir': 'hera_numpy_results'
    }

    # The wrapper automatically converts the data before calling MATLAB
    results = hera.run_ranking(config, nargout=1)

print(f"Final Ranks: {results['final_rank']}")
```

#### Controlling Reports, Plots & Speed

Just like MATLAB and the Standalone App, `hera.run_ranking(...)` and `hera.start_ranking('configFile', ...)` generate **all outputs automatically by default** inside `output_dir/Ranking_<Timestamp>/`:

* **Full Reports (Default)**: `'create_reports': True`. Writes all 4 PDF reports (`Final_Report_*.pdf`, `Ranking_Report_*.pdf`, `Bootstrap_Report_*.pdf`, `Convergence_Report_*.pdf`), 300 DPI PNGs, all CSVs, `data_*.json`, `configuration.json`, and `Ranking_*.txt`. Choose `'plot_theme'` from `'light'`, `'dark'`, `'colourblind light'`, or `'colourblind dark'`.
* **Data-Only (Faster, no PDFs/PNGs)**: `'create_reports': False`. Skips plotting and PDF rendering while returning the full Python `results` dictionary and saving CSVs, `data_*.json`, `configuration.json`, and the log file.
* **Minimal Output / Pipeline Speed Mode**: `'create_reports': False, 'quiet_mode': True, 'create_csvs': False`. Skips intermediate BCa/bootstrap CSVs, PNGs, PDFs, and verbose bootstrap logs while returning the complete Python `results` dictionary. For auditability, `hera.run_ranking` still writes the compact run folder (`results_*.csv`, `log_*.csv`, `data_*.json`, `configuration.json`, `Ranking_*.txt`) into `output_dir`. To keep your working directory completely clean with **zero persistent files on disk**, point `output_dir` to a `tempfile.TemporaryDirectory()`:

    ```python
    import tempfile, hera_matlab

    with tempfile.TemporaryDirectory() as tmp_dir, hera_matlab.initialize() as hera:
        results = hera.run_ranking({
            'custom_data': [data_m1, data_m2],
            'metric_names': ['Throughput', 'Accuracy'],
            'ranking_mode': 'M1_M2',
            'output_dir': tmp_dir,          # Automatically cleaned up on exit
            'create_reports': False,        # No PDFs or PNGs
            'create_csvs': False,           # No intermediate BCa/bootstrap CSVs
            'quiet_mode': True,             # Minimal console output
        }, nargout=1)
    ```

    See the [Output & Report Control Matrix](Configuration_&_Parameters.md#output-report-control-matrix) for the exact file breakdown.

Console output and MATLAB warnings (`stdout`/`stderr`) are automatically streamed into your terminal or Jupyter notebook cell and backfilled into `Ranking_*.txt`.

> [!NOTE]
> **Runtime Lifecycle, Thread Safety & Offline Mode:**
>
> * **Context Manager & Cleanup**: Using `with hera_matlab.initialize() as hera:` (or calling `hera.terminate()`) cleanly releases the package handle; explicit cleanup is recommended in interactive sessions (e.g., Jupyter).
> * **Irreversibility of `terminate_runtime()`**: Calling the global `hera_matlab.terminate_runtime()` shuts down the embedded MATLAB Runtime for the entire Python process; it **cannot** be re-initialized in the same process.
> * **Thread Safety**: The MATLAB Runtime is not thread-safe for concurrent calls from multiple Python threads. Invoke `hera` from a single thread per process, and use Python's `multiprocessing` module if you need parallel process-level execution.
> * **Air-Gapped / HPC Environments**: Set the environment variable `HERA_NO_UPDATE_CHECK=1` (or `check_updates: False` in `config`) to disable automatic startup version checks.

See [Results Structure Reference](https://lerdmann1601.github.io/HERA-Matlab/Results_Structure_Reference) for a complete list of available fields.

## 3. Running the Test Suite

You can execute the built-in MATLAB validation suite (Unit, Statistical, Scientific, and System tests) directly from Python to verify your installation.
For more details on the test suite, see the [Testing](https://lerdmann1601.github.io/HERA-Matlab/overview/#testing) section in the main documentation.

```python
import hera_matlab

# Initialize
hera = hera_matlab.initialize()

# Launch Test Mode
# Arguments: 'runtest', 'true'
# This will execute all tests and print the results to standard output/log files.
hera.start_ranking('runtest', 'true', nargout=0)

hera.terminate()
```

This is useful for verifying deployments on new machines (e.g., CI/CD).

## 4. Running Convergence Analysis

You can also run the Monte Carlo convergence verification study directly from Python. This is identical to the MATLAB `HERA.start_ranking('convergence', 'true')` command. For more details on the analysis and its parameters, see [Convergence Analysis](Convergence_Analysis.md).

```python
import hera_matlab

# Initialize
hera = hera_matlab.initialize()

# Run Convergence Analysis
# Arguments: 'convergence', 'true'
# Optional: 'sims', 50 (for higher precision)
# Optional: 'logPath', '/path/to/log'
hera.start_ranking('convergence', 'true', nargout=0)

# Run with custom JSON configuration (Advanced)
# HERA will automatically load all parameters from the file
hera.start_ranking('convergence', 'analysis_config.json', nargout=0)

hera.terminate()
```

## 5. Multi-Metric Data Preparation (`prepare_data`)

To aggregate $M \ge 2$ metrics (including $M > 3$) into a single weight-free, ratio-calibrated composite matrix ready for HERA Stage 1 (`'M1'`), call `hera.prepare_data(...)` with either NumPy/Pandas arrays or a JSON configuration file:

```python
import hera_matlab
import numpy as np

with hera_matlab.initialize() as hera:
    # Prepare M = 4 metrics (mixed polarities, customizable diagnostic thresholds)
    # Omit 'output_dir' (or set '') for pure in-memory execution with zero files written to disk
    prepared = hera.prepare_data({
        'custom_data': [acc, f1, latency_ms, memory_mb],
        'metric_names': ['Accuracy', 'F1', 'Latency', 'Memory'],
        'dataset_names': ['Model_A', 'Model_B', 'Model_C'],
        'directions': [1, 1, -1, -1],
        'nan_policy': 'strict',
        'collinearity_threshold': 0.85,
        'output_dir': 'hera_prepared_data',  # Optional: omit for pure in-memory mode
    })

    # Pass the prepared composite directly into HERA Stage 1 ('M1')
    results = hera.run_ranking({
        'custom_data': [prepared['composite_matrix']],
        'metric_names': ['Composite_4M'],
        'dataset_names': ['Model_A', 'Model_B', 'Model_C'],
        'ranking_mode': 'M1',
        'output_dir': 'hera_stage1_results',
    })
```

You can also pass a JSON configuration file directly: `prepared = hera.prepare_data('prepare_config.json')` returns the Python dict, while `hera.start_ranking('prepare', 'prepare_config.json', nargout=0)` runs headlessly. When `save_reports` is `True` (default), `<composite_name>_preparation_report.json` and `.txt` are exported alongside the composite table, and all diagnostic messages/warnings stream inline into Jupyter cells.

## 6. Multi-Task Aggregation (`aggregate_tasks`)

To aggregate rankings across $T \ge 2$ independent tasks under the conditional `fixed_tasks` scope (End-to-End with NumPy/Pandas/file inputs, Zero-Recompute on existing `Ranking_*` folders or `data_*.json`, or In-Memory rank dicts), call `hera.aggregate_tasks(...)` or `hera.start_ranking('multitask', 'multitask_config.json', nargout=0)`:

```python
import hera_matlab

with hera_matlab.initialize() as hera:
    # Zero-Recompute on existing HERA runs (or pass folderPath/custom_data per task for End-to-End)
    results = hera.aggregate_tasks({
        'mode': 'soft_veto',
        'B_agg': 10000,
        'output_dir': 'hera_multitask_results',  # Optional in pure in-memory mode
        'plot_theme': 'colourblind light',
        'tasks': [
            {'name': 'Organ_Liver', 'result_path': '/runs/Liver/Ranking_20261230_120000'},
            {'name': 'Organ_Brain', 'result_path': '/runs/Brain/Ranking_20261230_120500'},
        ],
    })

for row in results['summary']:
    print(row['Rank'], row['CLD_Group'], row['Model'], f"{row['Score']:.3f}")
```

Both `hera.aggregate_tasks(...)` and `hera.start_ranking('multitask', 'multitask_config.json', nargout=0)` stream MATLAB console output and warnings (`stdout`/`stderr`) to Python and automatically backfill `MultiTask_*.txt`, while End-to-End per-task ranking logs are isolated directly inside `Tasks/<Safe_Task_ID>/Ranking_<ts>/Ranking_<ts>.txt`. Returned struct arrays (`summary`, `tasks`) marshal as Python `list[dict]`, numeric matrices (`dominance_matrix`, `boot_scores`, `boot_ranks`) convert to NumPy arrays, and exported file paths are available under `results['output_files']`. See [Multi-Task Aggregation](Multi_Task_Aggregation.md) for full details.

## 7. Build & Release Instructions (For Maintainers)

> [!IMPORTANT]
> This section is strictly for **developers and maintainers** who build and publish the Python package. End users do not need to build anything; they can install directly via `pip install hera-matlab`.

### Prerequisites

* **MATLAB** with the **MATLAB Compiler SDK** (which provides `compiler.build.pythonPackage`).
* **Python 3.9+** with `pip` and the `venv` module installed locally (Python 3.9–3.12 officially supported by MATLAB Runtime; Python 3.13+ emits a compatibility warning).
* A clean Git working directory with the appropriate release tag checked out (e.g., `v1.6.0`).

### Step 1: Build Distribution Artifacts

The repository includes an automated build helper script that compiles the MATLAB code, injects metadata, and packages the Python distribution:

```bash
./deploy/build_and_prep_pypi.sh
```

> [!NOTE]
> If the `matlab` command is not in your terminal PATH, open MATLAB, navigate to `deploy/`, and run `build_hera_python()`. Then execute `./deploy/build_and_prep_pypi.sh` from your terminal.

### What this script performs

1. **Compilation**: Calls `build_hera_python.m` to generate the raw Python package files in `deploy/output/python`.
2. **Metadata Injection**: Executes `.github/scripts/prepare_pypi.py` to synchronize version numbers, insert license information, and inject the runtime setup helper (`hera_matlab.install_runtime`) and cross-platform launcher (`hera_matlab.launcher` / `hera-python`).
3. **Packaging**: Creates an isolated virtual environment (`.venv_build`) and executes `python3 -m build` to produce clean distribution artifacts (`.whl` and `.tar.gz`) in `deploy/dist/`.

### Step 2: Release & Automated PyPI Publication

Publishing a full (non-prerelease) GitHub Release containing the `.whl` and `.tar.gz` files from `deploy/dist/` (alongside the `.mltbx` toolbox and standalone runtime archive) automatically triggers **Release Verification & Publish to PyPI** (`publish_pypi.yml`). The workflow runs the MATLAB, Python, and Java-free macOS Apple Silicon verification suites in parallel and uploads the Python artifacts to PyPI via Trusted Publishing only if all three suites pass.

For the full release steps, manual fallback options, and release policy, see [Automated Build (GitHub Actions)](Automated_Build.md#publishing-to-pypi).
