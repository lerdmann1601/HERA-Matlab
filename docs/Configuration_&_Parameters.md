# Configuration Reference

To run HERA with a configuration file (for a single reproducible run, automated scripts, or batch processing), create a `.json` file (e.g., `analysis_config.json`). Below is the complete list of available parameters.

> [!TIP]
> **One JSON File, All Interfaces:** The same `analysis_config.json` works across **MATLAB** (`HERA.start_ranking('configFile', 'analysis_config.json')`), the **Standalone App** (`HERA_Launcher.command configFile "analysis_config.json"`), and **Python / Jupyter** (`hera.start_ranking('configFile', 'analysis_config.json', nargout=0)` or `json.load` → `hera.run_ranking(cfg['userInput'])`).

> [!IMPORTANT]
> **Use Default Parameters:** It is strongly recommended to use the provided
> default parameters to ensure methodological consistency. If different parameters
> are used, they should be scientifically justified and clearly documented in
> your research methodology.

## How Configuration Works (Defaults & Precedence)

* **Minimal vs. Full**: Only 5 fields (`folderPath`, `fileType`, `metric_names`, `ranking_mode`, `output_dir`) are required. All omitted fields inherit centralized defaults from `HERA.default()`.
* **Auto-Convergence vs. Manual Bootstrap (`manual_B_*` Precedence)**: `HERA.default()` initializes `manual_B_thr`, `manual_B_ci`, and `manual_B_rank` as `[]`, enabling the `bootstrap_*` auto-convergence blocks. Setting any `manual_B_*` to a positive integer overrides and skips auto-convergence for that phase.
* **Hardware Heuristics vs. Reproducible `system` Settings**: Hardware-only runtime heuristics under `system` (`target_memory`, `mem_per_gb_ram`, `min_target_memory`, `min_batch_size`, `max_batch_size`, `respect_ram_over_min_batch`, `jack_parfor_thr`, `jack_vec_limit`, `delta_mat_limit`) do not affect numerical results and are stripped from saved `configuration.json` and `results.config.system`. Only `system.rng_chunk_size` is preserved to guarantee bit-identical RNG substreams across hardware profiles.

## Minimal Configuration

```json
{
  "userInput": {
    "folderPath": "/Users/Name/Data",
    "fileType": ".csv",
    "metric_names": ["Accuracy", "Precision", "Throughput"],
    "ranking_mode": "M1_M2_M3",
    "output_dir": "/Users/Name/Results"
  }
}
```

## Full Configuration Example (JSON)

This example lists **all** JSON configuration parameters with their default behavior (`manual_B_*` set to `[]` to run Auto-Convergence via `bootstrap_*`). Parameters inside `system` and `bootstrap_*` must stay nested as shown. For programmatic/in-memory options (`custom_data`, `dataset_names`, `create_csvs`, `quiet_mode`), see the Parameter Dictionary below.

```json
{
  "userInput": {
    "folderPath": "/Path/To/Data",
    "fileType": ".csv",
    "metric_names": ["Metric1", "Metric2", "Metric3"],
    "output_dir": "/Path/To/Results",
    "language": "en",
    "check_updates": true,
    "ranking_mode": "M1_M2_M3",
    "reproducible": true,
    "seed": 123,
    "num_workers": "auto",
    "create_reports": true,
    "plot_theme": "light",
    "ci_level": 0.95,
    "alphas": [0.05, 0.05, 0.05],
    "run_sensitivity_analysis": true,
    "run_power_analysis": true,
    "power_simulations": 10000,
    "min_data_completeness": 0.80,

    "system": {
      "target_memory": "auto",
      "mem_per_gb_ram": 25,
      "min_target_memory": 200,
      "jack_parfor_thr": 300,
      "jack_vec_limit": 150,
      "delta_mat_limit": 30000,
      "min_batch_size": 100,
      "max_batch_size": 50000,
      "rng_chunk_size": 50,
      "respect_ram_over_min_batch": true
    },

    "manual_B_thr": [],
    "manual_B_ci": [],
    "manual_B_rank": [],

    "fixed_d_thresh": [],
    "fixed_rel_thresh": [],
    "fixed_rel_sem_cap": false,

    "bootstrap_seed_offset": 1000,

    "bootstrap_thresholds": {
      "B_start": 100,
      "B_step": 100,
      "B_end": 15000,
      "n_trials": 25,
      "convergence_tolerance": 0.01,
      "smoothing_window": 3,
      "convergence_streak_needed": 3,
      "min_steps_for_convergence_check": 1
    },

    "bootstrap_ci": {
      "B_start": 100,
      "B_step": 200,
      "B_end": 20000,
      "n_trials": 30,
      "convergence_tolerance": 0.03,
      "smoothing_window": 3,
      "convergence_streak_needed": 3,
      "min_steps_for_convergence_check": 1
    },

    "bootstrap_ranks": {
      "B_start": 50,
      "B_step": 25,
      "B_end": 2500,
      "n_trials": 15,
      "convergence_tolerance": 0.005,
      "smoothing_window": 3,
      "convergence_streak_needed": 3,
      "min_steps_for_convergence_check": 1
    },

    "selected_permutations": []
  }
}
```

To skip Auto-Convergence and use fixed iteration counts instead, replace `manual_B_*` with positive integers (recommended manual defaults: `2000`, `10000`, `500`):

```json
{
  "userInput": {
    "manual_B_thr": 2000,
    "manual_B_ci": 10000,
    "manual_B_rank": 500
  }
}
```

## Parameter Dictionary

| Category | Parameter | Type | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| **Input/Output** | `folderPath` | string | - | Absolute path to data folder (File-Based Mode). |
| | `fileType` | string | - | `.csv` or `.xlsx` (File-Based Mode). |
| | `custom_data` | cell / list | - | **(Programmatic/In-Memory Mode)** Cell array (or Python list of arrays/DataFrames) of `[N_Subjects x N_Datasets]` matrices, bypassing file loading. |
| | `dataset_names` | array | `[]` | **(Programmatic/In-Memory Mode)** Optional column/dataset names matching columns in `custom_data` (auto-generates `D1, D2, ...` if omitted). |
| | `metric_names` | array | - | List of metric/file names in hierarchical order. *(Note: Higher values indicate better performance. Otherwise, invert metrics prior to input).* |
| | `output_dir` | string | `pwd` | Path to save results. |
| | `language` | string | `"en"` | Output language code. |
| **Logic** | `ranking_mode` | string | `"M1_M2_M3"` | Logic mode (`M1`, `M1_M2`, `M1_M3A`, `M1_M3B`, `M1_M2_M3`, `M1_M3B_M3B`, `M1_POOLED`). |
| | `run_sensitivity_analysis` | bool | `true` | Run ranking for all metric permutations. |
| | `selected_permutations` | array | `[]` | List of custom permutations to test (empty = all). |
| | `run_power_analysis` | bool | `true` | Run resampling-based empirical power analysis. |
| | `min_data_completeness` | double | `0.80` | Min fraction of valid pairs required (0.8 = 80%). |
| **Statistics** | `ci_level` | double | `0.95` | Confidence interval level (e.g., 0.95 for 95%). |
| | `alphas` | array | `[0.05, ...]` | Significance level for each metric. |
| | `fixed_d_thresh` | double/array/[] | `[]` | Optional fixed Cliff's Delta threshold(s) in `[0, 1]` (scalar or `[1 x M]` array; `[]`/`null`/`NaN` entries use dynamic Percentile-Bootstrap). |
| | `fixed_rel_thresh` | double/array/[] | `[]` | Optional fixed Relative Difference threshold(s) `>= 0` (scalar or `[1 x M]` array; `[]`/`null`/`NaN` entries use dynamic Percentile-Bootstrap). |
| | `fixed_rel_sem_cap` | bool | `false` | If `true`, enforces the data-driven SEM minimum floor (`max(fixed_rel_thresh, min_rel_thresh)`) on fixed relative thresholds; if `false`, fixed values are used verbatim. |
| | `power_simulations` | int | `10000` | Number of simulations for power analysis. |
| **System** | `check_updates` | bool | `true` | Check GitHub Releases for newer HERA versions on startup. |
| | `reproducible` | bool | `true` | Use fixed RNG seed. |
| | `seed` | int | `123` | RNG seed value. |
| | `bootstrap_seed_offset` | int | `1000` | Base random seed offset for parallel bootstrap operations. Prevents RNG substream collisions. |
| | `num_workers` | int/str | `"auto"` | Number of parallel workers. `"auto"` uses `parcluster('local').NumWorkers`. |
| | `system.target_memory` | int/str | `[]` / `"auto"` | Target memory per batch slot (MB). Computed from RAM/cgroup limit when empty or `"auto"` (`RAM_GB * mem_per_gb_ram`, floored at `min_target_memory`). Stripped from saved configs; does not affect numerical outputs. |
| | `system.mem_per_gb_ram` | double | `25` | Auto-memory scaling heuristic (MB allocated per GB of detected system/container RAM). Stripped from saved configs. |
| | `system.min_target_memory` | double | `200` | Safety floor for automatic `target_memory` calculation (MB). Stripped from saved configs. |
| | `system.jack_parfor_thr` | int | `300` | Min $n$ to trigger parallel Jackknife execution. Stripped from saved configs. |
| | `system.jack_vec_limit` | int | `150` | Max $n$ for vectorized Jackknife calculations. Stripped from saved configs. |
| | `system.delta_mat_limit` | int | `30000` | Max $n_x \cdot n_y$ product for matrix-based Cliff's Delta. Stripped from saved configs. |
| | `system.min_batch_size` | int | `100` | Preferred minimum physical batch size for `parfor` efficiency. Stripped from saved configs. |
| | `system.max_batch_size` | int | `50000` | Hard upper cap on physical batch size per worker. Stripped from saved configs. |
| | `system.respect_ram_over_min_batch` | bool | `true` | Allow physical `batch_size` to shrink below `min_batch_size` when required to stay within `target_memory` (OOM guard). Stripped from saved configs. |
| | `system.rng_chunk_size` | int | `50` | Fixed logical RNG chunk size decoupling random substreams from hardware RAM batching and worker count, guaranteeing bit-identical results across hardware profiles. Preserved in saved `configuration.json` and `results.config.system`. |
| **Output & Graphics** | `create_reports` | bool | `true` | Generate PDF reports and high-res plots (including convergence plots). If `false`, no plots are saved. |
| | `plot_theme` | string | `"light"` | `"light"`, `"dark"`, `"colourblind light"`, or `"colourblind dark"`. |
| | `create_csvs` | bool | `~quiet_mode` | Write intermediate BCa/Bootstrap CSV tables in `calculate_bca_ci` and `bootstrap_ranking` (defaults to `true` unless `quiet_mode` is `true`). |
| | `quiet_mode` | bool | `false` | Suppress verbose bootstrap console output and interactive pauses/prompts during batch or programmatic runs. |
| **Bootstrap (Manual)** | `manual_B_thr` | int/[] | `[]` (`2000` manual) | Iterations for Thresholds (`[]` = Auto-Convergence default; `2000` recommended for manual mode). |
| | `manual_B_ci` | int/[] | `[]` (`10000` manual) | Iterations for CIs (`[]` = Auto-Convergence default; `10000` recommended for manual mode). |
| | `manual_B_rank` | int/[] | `[]` (`500` manual) | Iterations for Rank Stability (`[]` = Auto-Convergence default; `500` recommended for manual mode). |
| **Bootstrap (Auto)** | `bootstrap_thresholds` | struct | (See Below) | Config for Threshold convergence. |
| | `bootstrap_ci` | struct | (See Below) | Config for CI convergence. |
| | `bootstrap_ranks` | struct | (See Below) | Config for Rank Stability convergence. |

👉 [Bootstrap Configuration (Auto-Convergence)](https://lerdmann1601.github.io/HERA-Matlab/Bootstrap_Configuration)

---

## Fixed & Mixed Effect-Size Thresholds (JSON Examples)

Use `fixed_d_thresh` and/or `fixed_rel_thresh` whenever domain-specific minimum effect sizes are established a priori. Leaving an entry as `null` (or `[]` / `NaN` in MATLAB/Python) keeps that specific metric or effect size data-driven via Percentile Bootstrap:

=== "All Fixed (Skips Threshold Bootstrap)"

    ```json
    {
      "userInput": {
        "folderPath": "/Path/To/Data",
        "fileType": ".csv",
        "metric_names": ["Accuracy", "Sensitivity", "Precision"],
        "ranking_mode": "M1_M2_M3",
        "output_dir": "/Path/To/Results",
        "fixed_d_thresh": [0.33, 0.33, 0.25],
        "fixed_rel_thresh": [0.05, 0.05, 0.03],
        "fixed_rel_sem_cap": false
      }
    }
    ```

=== "Mixed Fixed + Dynamic (With SEM Floor)"

    ```json
    {
      "userInput": {
        "folderPath": "/Path/To/Data",
        "fileType": ".csv",
        "metric_names": ["Accuracy", "Sensitivity"],
        "ranking_mode": "M1_M2",
        "output_dir": "/Path/To/Results",
        "fixed_d_thresh": [0.33, null],
        "fixed_rel_thresh": [0.05, null],
        "fixed_rel_sem_cap": true
      }
    }
    ```

## Output & Report Control Matrix

| Preset | `create_reports` | `create_csvs` | `quiet_mode` | Generated Files in `Ranking_<Timestamp>/` |
| :--- | :---: | :---: | :---: | :--- |
| **Full Suite (Default)** | `true` | `true` *(auto)* | `false` | All **4 PDF reports**, high-res **PNGs**, all **CSVs**, `Output/data_*.json`, `configuration.json`, `Ranking_*.txt` |
| **Data-Only (Fast)** | `false` | `true` *(auto)* | `false` | All **CSVs**, `Output/data_*.json`, `configuration.json`, `Ranking_*.txt` (no PDFs/PNGs) |
| **Minimal Pipeline Output** | `false` | `false` | `true` | `Output/results_*.csv`, `Output/log_*.csv`, `Output/sensitivity_details_*.csv` (if active), `Output/data_*.json`, `configuration.json`, `Ranking_*.txt`. Omits intermediate BCa/bootstrap CSVs, PNGs, and PDFs (returned struct/dict stays complete; point `output_dir` to a temporary directory if you want zero persistent files). |

*(Additional toggles: `run_sensitivity_analysis: false` skips permutation sensitivity & `Borda_Plot.png`; `run_power_analysis: false` skips empirical power resampling.)*

---

## Multi-Metric Data Preparation Configuration (`HERA.prepare_data`)

When aggregating $M \ge 2$ metrics (including $M > 3$) prior to Stage 1 (`'M1'`) via `HERA.prepare_data` or `HERA.start_ranking('prepare', 'prepare_config.json')`, all thresholds and I/O defaults are centrally defined in `HERA.default().prepare` and customizable via JSON (top-level keys or wrapped under `"prepareConfig"` / `"prepare"`), MATLAB structs, or the interactive Manual CLI:

| Parameter | Type | Default | Valid Range / Values | Description |
| :--- | :--- | :--- | :--- | :--- |
| `folderPath` | string | `""` | Existing path | Folder containing input `.csv`/`.xlsx` metric files (File Mode). |
| `fileType` | string | `".csv"` | `".csv"`, `".xlsx"` | Input table extension (File Mode). |
| `metric_names` | array | `[]` | $M \ge 2$ stems | Metric filenames (without extension) to aggregate. |
| `custom_data` | cell / list | - | $M \ge 2$ matrices | **(In-Memory Mode)** Cell array / Python list of `[n x N]` matrices bypassing file loading. |
| `dataset_names` | array | `[]` | Length $N$ | **(In-Memory Mode)** Optional candidate headers (auto-generates `D1..DN`). |
| `subject_ids` | array | `[]` | Length $n$ | **(In-Memory Mode)** Optional subject IDs for column 1 (auto-generates `S1..Sn`). |
| `directions` | array / `[]` | `[]` | `+1`/`-1` or `"higher"`/`"lower"` | Per-metric polarity (`[]` = all higher-is-better; `-1`/`"lower"` inverts metric before ECDF). |
| `composite_name` | string | `"Composite_Metric"` | Safe filename stem | Output metric name / filename stem (path separators rejected). |
| `output_dir` | string | `""` | Writable path | Destination folder for HERA-ready table and reports (required for `start_ranking('prepare', json)` batch mode). |
| `output_file_type` | string | `""` | `""`, `".csv"`, `".xlsx"` | Output format (`""` inherits `fileType`, or `".csv"` in-memory). |
| `nan_policy` | string | `"strict"` | `"strict"`, `"omitnan"` | `"strict"` ranks all metrics on the common-complete cell support; `"omitnan"` allows partial aggregation. |
| `min_valid_metrics` | int / `[]` | `[]` | `[]` (auto) or `1..M` | Minimum finite metrics per cell under `"omitnan"` (`[]` = `max(2, ceil(M/2))`). |
| `collinearity_threshold` | double | `0.85` | `(0, 1]` | Pairwise Spearman $|\rho|$ threshold triggering a redundancy warning. |
| `min_data_completeness` | double | `0.80` | `[0, 1]` | Minimum valid pairwise subject fraction before emitting a low-completeness warning. |
| `min_pairwise_subjects` | int | `2` | Integer $\ge 1$ | Minimum valid paired subjects per candidate pair before emitting a low-sample warning (`0` always aborts). |
| `constant_tol` | double | `1e-12` | $\ge 0$ | Spread tolerance (`max - min <= constant_tol`) mapping near-constant metrics to neutral $u = 0.5$. |
| `save_reports` | bool | `true` | `true` / `false` | Export `<composite_name>_preparation_report.json` and `.txt` alongside the composite table. |
| `quiet` | bool | `false` | `true` / `false` | Suppress non-fatal console output and advisory warnings. |

👉 [Input Data Specification & Preparation JSON Example](Input_Data_Specification.md#multi-metric-data-preparation-aggregate-then-rank)

---

## Multi-Task Aggregation Configuration (`HERA.aggregate_tasks`)

When aggregating rankings across $T \ge 2$ independent tasks via `HERA.aggregate_tasks` or `HERA.start_ranking('multitask', 'multitask_config.json')`, all defaults are centrally defined in `HERA.default().multitask` (including `task_defaults` for End-to-End Layer 1 runs) and accept flat JSON objects or payloads wrapped under `"multitaskConfig"` / `"multitask"`:

| Parameter | Type | Default | Valid Range / Values | Description |
| :--- | :--- | :--- | :--- | :--- |
| `tasks` | cell / array | - | Length $T \ge 2$ | Task specifications: End-to-End (`folderPath`/`fileType` or `custom_data` + `metric_names`), Zero-Recompute (`result_path` to `Ranking_*` or `data_*.json`), or In-Memory rank structs. |
| `mode` | string | `"additive"` | `"additive"`, `"soft_veto"` | Primary aggregation rule (the opposite shadow rule is always computed in parallel). |
| `rank_source` | string | `"auto"` | `"auto"`, `"weak"`, `"raw"` | `"auto"` uses symmetric weak-order mid-ranks (`weak_rank`) and falls back consistently to `"raw"` on legacy `data_*.json` files without weak ranks. |
| `B_agg` | int | `10000` | Integer $\ge 100$ | Stratified recombination bootstrap draws in Layer 2. |
| `ci_level` | double | `0.95` | $(0, 1)$ | Confidence level for Mid-$p$ BC Score-CIs, empirical Rank-CIs, and CLD separation threshold ($1 - \alpha/2$). |
| `missing_models` | string | `"strict"` | `"strict"`, `"common_subset"` | `"strict"` aborts on model mismatches across tasks; `"common_subset"` intersects models, re-ranks on $[1, N_{\text{common}}]$, slices `all_sig_matrices`, and emits an IIA warning. |
| `collapse_rank_drop` | int | `2` | Integer $\ge 1$ | Minimum rank drop (`rank_sv - rank_add`) triggering `Collapse_Flag`. |
| `low_resolution_threshold` | double | `0.15` | $[0, 1]$ | Threshold on HERA win-resolution rate $\rho_t^{\text{win}}$ flagging low-resolution tasks. |
| `min_task_B_warning` | int | `500` | Integer $\ge 1$ | Warning threshold for tasks with fewer than `min_task_B_warning` bootstrap draws ($B_t$). |
| `large_T_notice_threshold` | int | `20` | Integer $\ge 2$ | Task count at which HERA prints the conditional `fixed_tasks` scope notice. |
| `reproducible` | bool | `true` | `true` / `false` | Deterministic RNG seeding across Layer 1 and Layer 2. |
| `seed` | int | `123` | $[0, 2^{32} - 1]$ | Base RNG seed. |
| `task_seed_stride` | int | `1000` | Integer $\ge 1$ | Deterministic per-task seed offset in Layer 1 ($\text{seed}_t = \text{mod}(\text{seed} + (t - 1) \cdot \text{stride}, 2^{32})$). |
| `rng_chunk_size` | int | `500` | Integer $\ge 1$ | Logical chunk size for hardware-independent Layer-2 recombination RNG substreams. |
| `num_workers` | int/str | `"auto"` | `"auto"` or integer $\ge 1$ | Parallel workers (`"auto"` preserves active cluster pools and respects `SLURM_CPUS_PER_TASK` / `PBS_NP` / `NSLOTS`). |
| `scheduling_mode` | string | `"auto"` | `"auto"`, `"parallel_tasks"`, `"parallel_within_task"`, `"serial"` | Layer-1 scheduling strategy (Strategy A `parfeval`+LPT vs. Strategy B serial-with-pool vs. serial; all yield bit-identical results). |
| `create_reports` | bool | `true` | `true` / `false` | Generate 4 Layer-2 PNG figures (`MultiTask_Summary`, `MultiTask_Task_Profile`, `MultiTask_Dominance_Matrix`, `MultiTask_Task_Diagnostics`) and `MultiTask_Report_<ts>.pdf`. |
| `plot_theme` | string | `"light"` | `"light"`, `"dark"`, `"colourblind light"`, `"colourblind dark"` | Figure theme applied to Layer-2 plots (and inherited by Layer-1 tasks unless overridden). |
| `quiet_mode` | bool | `false` | `true` / `false` | Suppress formatted console summary and progress lines. |
| `output_dir` | string | `""` | Writable path or `""` | Destination parent folder for `MultiTask_<Timestamp>/` (`""` defaults to `pwd` for file/batch modes; omit in pure in-memory mode to skip disk output). |
| `task_defaults.manual_B_thr` | int | `2000` | Integer $\ge 1$ | Default Layer-1 fixed bootstrap draws for effect-size thresholds. |
| `task_defaults.manual_B_ci` | int | `2000` | Integer $\ge 1$ | Default Layer-1 fixed bootstrap draws for BCa CIs (overridable globally or per task). |
| `task_defaults.manual_B_rank` | int | `1000` | Integer $\ge 1$ | Default Layer-1 fixed bootstrap draws for per-task rank distributions. |
| `task_defaults.create_reports` | bool | `false` | `true` / `false` | Generate per-task plots and PDFs inside `Tasks/<Safe_Task_ID>/Ranking_<ts>/`. |
| `task_defaults.create_csvs` | bool | `true` | `true` / `false` | Export per-task CSV tables inside `Tasks/<Safe_Task_ID>/Ranking_<ts>/`. |
| `task_defaults.quiet_mode` | bool | `false` | `true` / `false` | Run Layer-1 tasks in quiet mode. |
| `task_defaults.run_sensitivity_analysis` | bool | `false` | `true` / `false` | Optional per-task metric-permutation sensitivity analysis. |
| `task_defaults.run_power_analysis` | bool | `false` | `true` / `false` | Optional per-task empirical power analysis. |

👉 [Multi-Task Aggregation Guide & JSON Examples](Multi_Task_Aggregation.md#4-usage-examples)
