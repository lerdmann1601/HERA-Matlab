# MATLAB Integration & Advanced Usage

This guide covers MATLAB installation (`.mltbx`), standard execution modes, programmatic in-memory usage, and building the toolbox from source.

---

## 1. Installation Guide (MATLAB Users)

### System Requirements

* **MATLAB**: Version R2022a or later (R2025b recommended).
* **Statistics and Machine Learning Toolbox** (Required for non-parametric tests and distributions).
* **Parallel Computing Toolbox** (Required for parallelized bootstrap execution).

### Option A: MATLAB Toolbox (.mltbx, Recommended for Users)

The easiest way to install HERA in MATLAB is via the packaged toolbox:

1. Download the latest `HERA_<version>.mltbx` from the [GitHub Releases](https://github.com/lerdmann1601/HERA-Matlab/releases) page or the [MATLAB File Exchange](https://de.mathworks.com/matlabcentral/fileexchange/183089-hera).
2. In MATLAB, navigate to your download folder and **double-click** the `.mltbx` file (or right-click and select *Install*).
3. MATLAB will automatically install the toolbox to your Add-Ons directory and configure your search path.
4. HERA is now globally available in MATLAB via the `HERA` package namespace.

### Option B: Git Clone & Path Setup (For Developers / Source Code)

If you wish to work with the active source code or contribute to development:

1. Clone the repository:

   ```bash
   git clone https://github.com/lerdmann1601/HERA-Matlab.git
   ```

2. Open MATLAB, navigate to the cloned repository root, and run the setup script:

   ```matlab
   cd HERA-Matlab
   setup_HERA
   ```

   This validates your MATLAB version and permanently adds the required folders to your MATLAB search path.

---

## 2. Standard Execution Modes

### 1. Interactive Mode (Recommended for Beginners)

Start the guided command-line interface:

```matlab
HERA.start_ranking()
```

The interactive prompt guides you through data loading, metric selection, ranking modes, and statistical parameters.

### 2. Config-Driven Mode (Single Run or Automated Pipeline)

For reproducible research or scripted workflows, pass a JSON configuration file:

```matlab
HERA.start_ranking('configFile', 'path/to/analysis_config.json')
```

For parameter specifications and templates, see [Configuration & Parameters](Configuration_&_Parameters.md).

### 3. Verification & Unit Testing

Execute the built-in MATLAB validation suite to verify your installation:

```matlab
HERA.start_ranking('runtest', 'true')
```

### 4. Convergence Analysis

Run the Monte Carlo convergence verification study for the default convergence parameters:

```matlab
HERA.start_ranking('convergence', 'true')
```

For more details, see [Convergence Analysis Documentation](Convergence_Analysis.md).

### 5. Multi-Metric Data Preparation (`M >= 2` -> Stage 1 `'M1'`)

Prepare an arbitrary number of metrics ($M \ge 2$, including $M > 3$) into a single weight-free, ratio-calibrated composite table for Stage 1 `'M1'`:

```matlab
% Interactive CLI wizard (Standard / Manual thresholds / Load JSON config):
HERA.prepare_data()

% Non-interactive JSON batch mode (also callable via start_ranking):
[C, diag, files] = HERA.prepare_data('path/to/prepare_config.json');
HERA.start_ranking('prepare', 'path/to/prepare_config.json')
```

Programmatic in-memory preparation (direct handoff to `HERA.run_ranking`):

```matlab
% Aggregate 5 in-memory metrics (mixed higher/lower polarity) without weights:
[C, diag] = HERA.prepare_data(struct( ...
    'custom_data', {data_5_metrics}, ...
    'metric_names', {{'Acc', 'F1', 'Calib', 'Latency', 'Memory'}}, ...
    'directions', [1, 1, 1, -1, -1], ...
    'collinearity_threshold', 0.85));

% Rank the prepared composite directly with HERA Stage 1 ('M1'):
res = HERA.run_ranking(struct( ...
    'custom_data', {{C}}, 'metric_names', {{'Composite_5M'}}, ...
    'ranking_mode', 'M1', 'output_dir', pwd));
```

See [Input Data Specification](Input_Data_Specification.md#multi-metric-data-preparation-aggregate-then-rank) for all configurable thresholds (defaults centralized in `HERA.default().prepare`).

### 6. Multi-Task Aggregation (`T >= 2` Independent Tasks)

Aggregate model rankings across independent benchmark tasks using equal task weights rather than manually assigned domain weights—in End-to-End (Layer 1 + Layer 2), Zero-Recompute (existing `Ranking_*` folders or `Output/data_*.json`), or In-Memory mode:

```matlab
% Interactive CLI wizard (Zero-Recompute or End-to-End):
HERA.aggregate_tasks()

% Non-interactive JSON batch mode (also callable via start_ranking):
[results, files] = HERA.aggregate_tasks('path/to/multitask_config.json');
HERA.start_ranking('multitask', 'path/to/multitask_config.json')
```

Programmatic Zero-Recompute or End-to-End aggregation:

```matlab
cfg = struct( ...
    'mode', 'additive', ...
    'output_dir', pwd, ...
    'tasks', {{ ...
        struct('name', 'Organ_Liver', 'result_path', '/runs/Liver/Ranking_20261230_120000'), ...
        struct('name', 'Organ_Brain', 'result_path', '/runs/Brain/Ranking_20261230_120500') ...
    }});
[results, files] = HERA.aggregate_tasks(cfg);
```

See [Multi-Task Aggregation](Multi_Task_Aggregation.md) and [Configuration & Parameters](Configuration_&_Parameters.md#multi-task-aggregation-configuration-heraaggregate_tasks) for all options (defaults centralized in `HERA.default().multitask`).

> [!TIP]
> **Controlling Reports & Outputs:** Both `HERA.start_ranking('configFile', ...)` and `HERA.run_ranking(userInput)` generate all 4 PDF reports, PNG figures, CSVs, and `Output/data_*.json` by default (`create_reports = true`). Set `create_reports = false` for faster data-only runs, or add `quiet_mode = true, create_csvs = false` to also skip intermediate BCa/bootstrap CSVs. See the [Output & Report Control Matrix](Configuration_&_Parameters.md#output-report-control-matrix).

---

## 3. Programmatic Developer API (`HERA.run_ranking`)

Call `HERA.run_ranking` directly with in-memory matrices to bypass file I/O in simulation pipelines or data processing workflows.

### Syntax

```matlab
results = HERA.run_ranking(userInput);
```

### Input Structure (`userInput`)

Instead of providing a `folderPath` to CSV or Excel files, pass data matrices directly via `custom_data`. Higher metric values indicate better performance; invert error, loss, or latency metrics prior to input:

```matlab
% 1. Prepare data (cell array of [n_Subjects x n_Methods] matrices)
data_m1 = randn(50, 5); % Metric 1 (e.g., Accuracy)
data_m2 = randn(50, 5); % Metric 2 (e.g., Inverted Runtime)
custom_data = {data_m1, data_m2};

% 2. Configure Parameters
userInput = struct();
userInput.custom_data   = custom_data;
userInput.metric_names  = {'Accuracy', 'Runtime'};
userInput.dataset_names = {'Method A', 'Method B', 'Method C', 'Method D', 'Method E'};
userInput.ranking_mode  = 'M1_M2';
userInput.output_dir    = pwd;

% 3. Execute Analysis
results = HERA.run_ranking(userInput);
```

### Output Structure (`results`)

The returned struct contains all computed statistics and ranking results:

* `.final_rank`: Final ranking vector across all methods.
* `.d_vals_all`: Effect sizes (Cliff's Delta).
* `.all_p_value_matrices`: Cell array of raw p-value matrices from Wilcoxon signed-rank tests.
* `.ci_d_all`: Bootstrap confidence intervals.

For the complete reference of all returned fields, see [Results Structure Reference](Results_Structure_Reference.md).

---

## 4. Packaging the MATLAB Toolbox from Source (For Developers)

> [!IMPORTANT]
> This section is strictly for **developers and maintainers** packaging HERA as a `.mltbx` file for distribution on GitHub Releases or the MATLAB File Exchange.

### Developer Requirements

* **MATLAB** (R2022a or later, R2025b recommended).
* A clean working directory with the appropriate release tag checked out (e.g., `v1.6.0`).

### Packaging Procedure

1. Open MATLAB and navigate to the project root directory.
2. Run the toolbox packaging script:

   ```matlab
   cd deploy
   package_HERA_toolbox
   ```

**What this script performs:**

1. **Pre-Build Cleanup**: Removes OS artifacts (`.DS_Store`) and Python cache directories (`__pycache__`, `*.pyc`) that can cause validation errors during File Exchange uploads.
2. **Metadata Configuration**: Uses `matlab.addons.toolbox.ToolboxOptions` to set the display name, synchronized version number, author, summary, and description.
3. **Selective File Bundling**: Explicitly packages `+HERA`, example datasets (`data/examples/`), documentation, licensing, and setup scripts, while excluding development scripts (`deploy/`), tests, and virtual environments from the packaged toolbox.
4. **Artifact Generation**: Produces the `.mltbx` file in `deploy/output/toolbox/` (e.g., `HERA_v1.6.0.mltbx`).

### Distribution

* **GitHub Releases**: Upload the generated `.mltbx` file from `deploy/output/toolbox/` as a release asset.
