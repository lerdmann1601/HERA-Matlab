# Multi-Task Aggregation (`HERA.aggregate_tasks`)

`HERA.aggregate_tasks` aggregates model rankings across $T \ge 2$ **independent benchmark tasks** (e.g., distinct datasets, organs, or cohorts with separate subject pools or sample sizes $n_t$) without assigning arbitrary task weights. It runs as a decoupled second layer on top of HERA's unmodified single-task ranking pipeline (`HERA.run_ranking`), supporting both **End-to-End** execution (Layer 1 per-task ranking + Layer 2 aggregation) and **Zero-Recompute** aggregation from existing `Ranking_*` folders, `Output/data_*.json` archives, or in-memory structs.

---

## 1. Scientific Scope & When to Use It

Choose the HERA workflow that matches your study design:

| Level | Study Design | Entry Point | Core Kernel |
| :--- | :--- | :--- | :--- |
| **Within-Task Preprocessing** | $M > 3$ paired metrics measured on the same subjects | `HERA.prepare_data` | `HERA.stats.aggregate_metrics` |
| **Single-Task Ranking** | 1–3 paired metrics measured on the same subjects | `HERA.run_ranking` | `HERA.calculate_ranking` |
| **Multi-Task Aggregation** | $T \ge 2$ independent tasks (separate test cohorts / sample sizes $n_t$) | `HERA.aggregate_tasks` | `HERA.stats.aggregate_tasks` |

> [!IMPORTANT]
> **Conditional `fixed_tasks` Scope vs. Paired Tasks:**
>
> * **`fixed_tasks` inference:** `HERA.aggregate_tasks` evaluates overall ranking stability over the exact supplied set of $T$ tasks against **within-task subject sampling variance** (propagated from each task's cluster bootstrap distribution). It does not estimate generalization variance across unseen future tasks.
> * **Independent vs. identical subjects across tasks:** Use `HERA.aggregate_tasks` when tasks evaluate models on independent test cohorts. If all tasks share the **exact same paired subjects**, independent task recombination ignores cross-task subject correlation and would produce overly narrow confidence intervals; use `M1_POOLED` (for 2–3 equal-priority tasks) or `HERA.prepare_data` followed by Stage 1 `'M1'` (for $> 3$ tasks) instead.
> * **Large benchmark suites ($T \ge 20$):** Computationally unrestricted, but HERA emits an explicit methodological notice once $T \ge \text{large\_T\_notice\_threshold}$ (default `20`) reminding readers that intervals remain conditional on the fixed task set.

---

## 2. Methodological Specification

### 2.1 Weak-Order Mid-Ranks & Noise Immunity (`HERA.stats.compute_weak_rank`)

HERA's single-task ranking (`HERA.calculate_ranking`) produces strict integer rankings `1..N` (`final_rank`, `final_bootstrap_ranks`) via deterministic tie-breakers even when no pairwise comparisons pass HERA's significance and effect-size criteria. On a pure-noise task, arbitrary tie-breaking into rank $N$ would otherwise trigger false collapse penalties during multi-task aggregation.

To prevent this without modifying single-task ranking behavior, `HERA.stats.compute_weak_rank` derives **symmetric weak-order mid-ranks** identically for both the point estimate (`weak_rank`) and every bootstrap draw (`final_bootstrap_weak_ranks`). The ordering itself (`final_order`) always comes unchanged from the complete Stage 1 $\to$ Stage 2 $\to$ Stage 3 execution of `HERA.calculate_ranking` (so Stage 2 global overrides and Stage 3 refinements remain fully intact); `compute_weak_rank` only collapses contiguous candidates along `final_order` that lack directional HERA-win evidence from any active stage:

* **`M1`:** Mid-ranks (`tiedrank`) of negated Stage 1 HERA win counts (preserving exact symmetry on Condorcet 3-cycles).
* **`M1_POOLED`:** Mid-ranks of negated pooled Copeland net-win scores (`Wins - Losses` summed equally across all metrics).
* **Multi-stage modes (`M1_M2`, `M1_M3A`, `M1_M3B`, `M1_M2_M3`, `M1_M3B_M3B`):** For any ordered pair $(u, v)$ with $u$ ranked ahead of $v$ in `final_order` ($p < q$), $u$ is statistically separated above $v$ iff at least one active stage in `ranking_mode` provides directional HERA-win evidence supporting $u \succ v$ under that mode's exact neutrality and Stage-2 rollback semantics (with $\text{neutral}_{M_k}(u,v) \equiv \neg W_k(u,v) \land \neg W_k(v,u)$ and exact Stage-2 cycle-rollback detection $\text{m2\_rb} \equiv \exists\, q' > p' : W_2(\text{ord}(q'), \text{ord}(p'))$):

  | Ranking Mode | Directional Separation Supporting $u = \text{ord}(p)$ over $v = \text{ord}(q)$ ($p < q$) |
  | :--- | :--- |
  | **`M1_M2`** | $(\text{wins}_1(u) > \text{wins}_1(v)) \;\lor\; (\neg\text{m2\_rb} \land W_2(u, v))$ |
  | **`M1_M3A` / `M1_M3B`** | $(\text{wins}_1(u) > \text{wins}_1(v)) \;\lor\; (\text{neutral}_{M_1}(u, v) \land W_2(u, v))$ |
  | **`M1_M2_M3`** | $(\text{wins}_1(u) > \text{wins}_1(v)) \;\lor\; (\neg\text{m2\_rb} \land W_2(u, v)) \;\lor\; (\text{neutral}_{M_2}(u, v) \land W_3(u, v))$ |
  | **`M1_M3B_M3B`** | $(\text{wins}_1(u) > \text{wins}_1(v)) \;\lor\; (\text{neutral}_{M_1}(u, v) \land W_2(u, v)) \;\lor\; (\text{neutral}_{M_1}(u, v) \land \text{neutral}_{M_2}(u, v) \land W_3(u, v))$ |

  Along `final_order`, `compute_weak_rank` takes the exact average of top-down and bottom-up greedy neutral-block mid-ranks (where each block contains only mutually unseparated candidates). Thus Stage 2 overrides and Stage 3 refinements separate models even when Stage 1 is completely neutral, while blocked secondary metrics, Stage-2 cycle rollbacks, and unexecuted Stage-3A wins cannot create spurious separation.

**Mathematical Guarantees:**

1. **Exact noise immunity:** When a task has zero HERA wins across all metrics ($W_m \equiv \text{false}\;\forall m$), every model receives exact mid-rank $r_{i,t}^{\text{weak}} = (N + 1) / 2$, giving additive score $s_{i,t} = 0$ and an identical constant factor $(N + 1) / (2N)$ in `soft_veto` (zero false collapse flags).
2. **Symmetry & rank-sum preservation:** Exact mirror invariance, column-order invariance, monotonicity along `final_order`, and exact rank sum $\sum_{i=1}^N r_{i,t}^{\text{weak}} = N(N + 1) / 2$.
3. **Backward compatibility:** Single-task `HERA.run_ranking` exports `weak_rank` and `final_bootstrap_weak_ranks` automatically alongside unchanged `final_rank` and `final_bootstrap_ranks`. Older `data_*.json` archives lacking weak ranks automatically fall back consistently to `'raw'` ranks across all tasks when `rank_source = 'auto'` (emitting a notice).

### 2.2 Normalization, Dual Aggregation Rules & Collapse Detection

Given aligned per-task ranks $r_{i,t} \in [1, N]$ for models $i = 1, \dots, N$ across tasks $t = 1, \dots, T$:

1. **Mid-Rank Borda Normalization:**

   $$s_{i,t} = \frac{N + 1 - 2\,r_{i,t}}{N - 1} \in [-1, +1]$$

2. **Weight-Free Aggregation Modes (both always computed in parallel):**
   * **`additive` (Default — Mid-Rank Borda):** Equal-weight mean across tasks:

     $$S_i^{\text{add}} = \frac{1}{T} \sum_{t=1}^{T} s_{i,t} \in [-1, +1]$$

   * **`soft_veto` (Geometric Utility — Single-Task Collapse Penalty):** Maps ranks to strictly positive utilities $u_{i,t} = (N + 1 - r_{i,t}) / N \in [1/N, 1]$ and computes the unweighted geometric mean:

     $$S_i^{\text{sv}} = \exp\!\left(\frac{1}{T} \sum_{t=1}^{T} \ln(u_{i,t})\right) \in \left[\frac{1}{N}, 1\right]$$

3. **Single-Task Collapse Flag (`Collapse_Flag`):** Both rules run in parallel; the non-primary rule is reported as `Shadow_Mode_Score` / `Shadow_Mode_Rank`, and `Rank_Shift_Shadow = rank_sv - rank_add` always uses the same sign convention regardless of the chosen primary `mode` (positive values indicate a rank drop under `soft_veto`). A model is flagged whenever:

   $$\text{Collapse\_Flag}_i = \left(r_i^{\text{sv}} - r_i^{\text{add}} \ge \text{collapse\_rank\_drop}\right)$$

   *(default: `collapse_rank_drop = 2`; console output highlights flagged Top-3 models separately).*

### 2.3 Deterministic Tie-Breaking & Order Invariance

Scores ($S_i$, $S_i^{(b)}$, and $\bar{P}_i$) are rounded to 12 decimal places (`round(x, 12)`) before equality checks, and both task accumulations/RNG draws and model dominance sums execute in canonical alphabetical order (`sort(task_names)` / `sort(method_names)`). This eliminates floating-point summation drift and guarantees exact bit-identity under arbitrary task or column permutations. Point-estimate ties are resolved by:

1. Better **worst-task rank** $\min_i \left(\max_t r_{i,t}\right)$.
2. Higher **mean pairwise bootstrap dominance** $\bar{P}_i = \frac{1}{N-1}\sum_{j \neq i} P_{\text{agg}}(i \succ j)$.
3. Shared mid-rank if an exact tie remains.

Bootstrap replicates and leave-one-task-out runs apply steps 1 and 3.

### 2.4 Recombination Bootstrap, Mid-$p$ BC Intervals & Piepho CLD

* **Stratified Recombination Bootstrap ($B_{\text{agg}} = 10\,000$):** For each replicate $b = 1, \dots, B_{\text{agg}}$, each task $t$ draws one index $k_{t,b} \sim \text{Uniform}\{1, \dots, B_t\}$ independently using chunked hardware-independent `RandStream('mlfg6331_64')` substreams (`rng_chunk_size = 500`).
* **Mid-$p$ Bias-Corrected (BC) Score-CI:** Computes the Mid-$p$ proportion with half-credit for exact ties ($\varepsilon = 10^{-12}$):

  $$\hat{p}_0 = \frac{1}{B_{\text{agg}}} \sum_{b=1}^{B_{\text{agg}}} \left[\mathbb{I}\!\left(S_i^{(b)} < S_i - \varepsilon\right) + \frac{1}{2}\,\mathbb{I}\!\left(\left|S_i^{(b)} - S_i\right| \le \varepsilon\right)\right]$$

  With $z_0 = \Phi^{-1}(\hat{p}_0)$, the adjusted quantiles are $\alpha_1 = \Phi(2 z_0 + z_{\alpha/2})$ and $\alpha_2 = \Phi(2 z_0 + z_{1-\alpha/2})$. For degenerate ($\hat{p}_0 \in \{0, 1\}$, non-finite $z_0$, or $\alpha_1 > \alpha_2$) or constant distributions (spread $\le 10^{-12}\max(1, |S_i|)$), HERA falls back symmetrically to the two-sided percentile interval ($z_0 = 0$), uses conservative `floor`/`ceil` indexing, and clamps bounds strictly to $[-1, +1]$ (`additive`) or $[1/N, 1]$ (`soft_veto`).
* **Percentile Rank-CI:** Empirical $[\alpha/2,\, 1-\alpha/2]$ quantiles of the bootstrap aggregate ranks $r_{\text{agg}, i}^{(b)}$.
* **Pairwise Dominance Matrix & Compact Letter Display (`CLD_Group`):** Pairwise dominance counts bootstrap wins with half-credit for ties:

  $$P_{\text{agg}}(i \succ j) = \frac{1}{B_{\text{agg}}} \sum_{b=1}^{B_{\text{agg}}} \left[\mathbb{I}\!\left(S_i^{(b)} > S_j^{(b)} + \varepsilon\right) + \frac{1}{2}\,\mathbb{I}\!\left(\left|S_i^{(b)} - S_j^{(b)}\right| \le \varepsilon\right)\right]$$

  Pairs with $\max(P_{\text{agg}}(i \succ j),\, P_{\text{agg}}(j \succ i)) \ge 1 - \alpha/2$ (default $97.5\%$) are treated as separated, and the **Piepho (2004) Insert-and-Absorb** algorithm constructs unique letter groups (`a`, `ab`, `b`, ...) over the complete $N \times N$ matrix without adjacent-pair chaining artifacts.

### 2.5 Leave-One-Task-Out Sensitivity & HERA Win-Resolution Diagnostics

* **Leave-One-Task-Out (LOO) Jackknife:** Re-computes the aggregate ranking dropping each task $t$ in turn, recording per-model rank ranges (`LOO_Rank_Min`, `LOO_Rank_Max`) and per-task leverage via `NaN`-safe, tie-corrected Kendall's $\tau_b$:

  $$\text{Leverage}_t = \frac{1 - \tau_b(r_{\text{full}},\, r_{-t})}{2} \in [0, 1], \qquad \text{Stability}_{\text{LOO}} = \frac{1}{T}\sum_{t=1}^{T} \frac{\tau_b(r_{\text{full}},\, r_{-t}) + 1}{2} \cdot 100\%$$

* **HERA Win-Resolution Rate ($\rho_t^{\text{win}}$):** Measures the fraction of active model pairs with at least one conjunctive HERA win (Holm-Bonferroni significant Wilcoxon test **and** both Cliff's Delta and Relative Mean Difference above threshold) across the task's metrics $m = 1, \dots, M_t$:

  $$\rho_t^{\text{win}} = \frac{\left|\left\{(i, j),\; 1 \le i < j \le N :\; \exists\, m \in \{1,\dots,M_t\}\text{ with } W_m(i,j) \lor W_m(j,i)\right\}\right|}{\binom{N}{2}} \in [0, 1]$$

  Tasks below `low_resolution_threshold` (default `0.15`) are flagged as low-resolution tasks. For external minimal structs without `all_sig_matrices`, HERA records the exact fallback used in `Resolution_Source` (`'hera_wins'`, `'weak_ranks'`, or `'boot_dominance'`).

---

## 3. Hybrid Layer-1 Scheduling, Fixed-$B$ Defaults & HPC Safety

When running in **End-to-End** mode (`HERA.aggregate_tasks` executing Layer 1 `HERA.run_ranking` per task), centralized `task_defaults` use fixed bootstrap counts (`manual_B_thr = 2000`, `manual_B_ci = 2000`, `manual_B_rank = 1000`, `create_csvs = true`, `create_reports = false`) so Layer 1 scales cleanly across tasks while storing full per-task CSVs and `data_*.json` inside `Tasks/<Safe_Task_ID>/Ranking_<ts>/` (because `execute_analysis.m` isolates per-stage RNG streams, `manual_B_ci` has zero effect on Layer 2 and can be overridden globally or per task to e.g. `5000`).

`scheduling_mode` defaults to `'auto'` and selects between two parallel strategies while guaranteeing **bit-identical results** across `'parallel_tasks'`, `'parallel_within_task'`, and `'serial'` via canonical deterministic task seeds ($\text{seed}_t = \text{mod}(\text{seed} + (t - 1) \cdot \text{task\_seed\_stride},\, 2^{32})$):

* **Strategy A (`parallel_tasks` — Coarse-Grained):** Selected automatically when $T > W/2$, $T \ge 4$, per-worker RAM fits, and per-task plot export does not saturate workers. Schedules tasks via Longest Processing Time (LPT) first into a sliding window of at most $W$ `parfeval` futures (`fetchNext`), partitions the DRAS memory budget ($\max(\text{min\_target\_memory}, \lfloor M_{\text{total}} / \min(T, W) \rfloor)$) across concurrent workers, and runs each worker with `num_workers = 1` (preventing nested `parpool` calls).
* **Strategy B (`parallel_within_task` — Fine-Grained):** Runs tasks sequentially on the client while each task uses all $W$ pool workers for its internal bootstrap stages. Automatically suspends and restores `MultiTask_<ts>.txt` around each task call via RAII `onCleanup` so the outer console log stays complete.
* **Cluster & HPC Awareness:** Under `num_workers = 'auto'`, an already active cluster pool (`gcp('nocreate')`) is preserved without restarting (and explicit numeric `num_workers <= pool.NumWorkers` likewise preserves the pool without teardown). Automatic local pool startup respects scheduler CPU environment variables (`SLURM_CPUS_PER_TASK`, `PBS_NP`, `NSLOTS`).

---

## 4. Usage Examples

### 4.1 JSON Configuration Schemas

Flat JSON objects and payloads wrapped under `"multitaskConfig"` or `"multitask"` are supported interchangeably across MATLAB, Python, and the Standalone Runtime:

=== "End-to-End (Layer 1 + Layer 2)"

    ```json
    {
      "multitaskConfig": {
        "mode": "additive",
        "B_agg": 10000,
        "ci_level": 0.95,
        "missing_models": "strict",
        "reproducible": true,
        "seed": 123,
        "num_workers": "auto",
        "scheduling_mode": "auto",
        "output_dir": "/path/to/multitask_results",
        "create_reports": true,
        "plot_theme": "colourblind light",
        "task_defaults": {
          "manual_B_thr": 2000,
          "manual_B_ci": 2000,
          "manual_B_rank": 1000,
          "create_reports": false,
          "create_csvs": true,
          "quiet_mode": false
        },
        "tasks": [
          {
            "name": "Organ_Liver",
            "folderPath": "/data/liver",
            "fileType": ".csv",
            "metric_names": ["Dice", "HD95_inv"],
            "ranking_mode": "M1_M2"
          },
          {
            "name": "Organ_Brain",
            "folderPath": "/data/brain",
            "fileType": ".csv",
            "metric_names": ["Dice", "NSD", "Runtime_inv"],
            "ranking_mode": "M1_M2_M3",
            "create_reports": true
          }
        ]
      }
    }
    ```

=== "Zero-Recompute (Existing Results)"

    ```json
    {
      "multitaskConfig": {
        "mode": "soft_veto",
        "output_dir": "/path/to/multitask_results",
        "tasks": [
          { "name": "Organ_Liver", "result_path": "/runs/Liver/Ranking_20261230_120000" },
          { "name": "Organ_Brain", "result_path": "/runs/Brain/Ranking_20261230_120500/Output/data_20261230_120500.json" }
        ]
      }
    }
    ```

### 4.2 Running Across Interfaces

=== "MATLAB"

    ```matlab
    % 1. Interactive CLI Wizard (Standard / Manual / Load JSON)
    HERA.aggregate_tasks()
    % Equivalent via start_ranking:
    HERA.start_ranking('multitask', 'true')

    % 2. JSON Batch Mode (End-to-End or Zero-Recompute)
    [results, files] = HERA.aggregate_tasks('path/to/multitask_config.json');
    % Equivalent via start_ranking:
    HERA.start_ranking('multitask', 'path/to/multitask_config.json')

    % 3. Programmatic Zero-Recompute Mode (on existing Ranking_* outputs)
    cfg = struct( ...
        'mode', 'soft_veto', ...
        'output_dir', '/path/to/multitask_results', ...
        'tasks', {{ ...
            struct('name', 'Organ_Liver', 'result_path', '/runs/Liver/Ranking_20261230_120000'), ...
            struct('name', 'Organ_Brain', 'result_path', '/runs/Brain/Ranking_20261230_120500') ...
        }});
    [results, files] = HERA.aggregate_tasks(cfg);

    % 4. Programmatic End-to-End Mode (runs Layer 1 + Layer 2)
    cfg_e2e = struct( ...
        'mode', 'additive', ...
        'output_dir', '/path/to/multitask_results', ...
        'plot_theme', 'colourblind light', ...
        'tasks', {{ ...
            struct('name', 'Organ_Liver', 'folderPath', '/data/liver', 'fileType', '.csv', ...
                   'metric_names', {{'Dice', 'HD95_inv'}}, 'ranking_mode', 'M1_M2'), ...
            struct('name', 'Organ_Brain', 'folderPath', '/data/brain', 'fileType', '.csv', ...
                   'metric_names', {{'Dice', 'NSD', 'Runtime_inv'}}, 'ranking_mode', 'M1_M2_M3') ...
        }});
    [results, files] = HERA.aggregate_tasks(cfg_e2e);
    ```

=== "Python"

    ```python
    import hera_matlab

    with hera_matlab.initialize() as hera:
        # 1. Run directly from a JSON config file (End-to-End or Zero-Recompute)
        hera.start_ranking('multitask', 'path/to/multitask_config.json', nargout=0)

        # 2. Programmatic Zero-Recompute or End-to-End returning a Python dict
        results = hera.aggregate_tasks({
            'mode': 'additive',
            'output_dir': 'multitask_results',
            'tasks': [
                {'name': 'Organ_Liver', 'result_path': '/runs/Liver/Ranking_20261230_120000'},
                {'name': 'Organ_Brain', 'result_path': '/runs/Brain/Ranking_20261230_120500'},
            ],
        })

    for row in results['summary']:
        print(row['Rank'], row['CLD_Group'], row['Model'], f"{row['Score']:.3f}")
    ```

=== "Standalone Runtime"

    ```bash
    # macOS (interactive wizard via launcher):
    /path/to/HERA_Launcher.command multitask true

    # macOS (non-interactive JSON config):
    /path/to/HERA_Launcher.command multitask "/absolute/path/to/multitask_config.json"

    # Linux:
    ./run_HERA_Runtime.sh /usr/local/MATLAB/MATLAB_Runtime/R2025b multitask "/absolute/path/to/multitask_config.json"

    # Windows:
    HERA_Runtime.exe multitask "C:\absolute\path\to\multitask_config.json"
    ```

---

## 5. Generated Outputs & Visual Reports (`MultiTask_<Timestamp>/`)

Every disk-backed run creates a unique timestamped directory `MultiTask_<Timestamp>/`:

```text
MultiTask_<Timestamp>/
├── Tasks/                                   % Created only in End-to-End mode (Layer 1)
│   ├── <Safe_Task_1>/Ranking_<ts>/          % Per-task CSVs, data_*.json (+ optional Graphics/PDF)
│   └── <Safe_Task_T>/Ranking_<ts>/
├── Output/
│   ├── multitask_summary_<ts>.csv           % 18-column final ranking & diagnostic table
│   ├── multitask_tasks_<ts>.csv             % 13-column per-task diagnostics (n_t, rho_t^win, Leverage)
│   ├── multitask_dominance_<ts>.csv         % Rank-ordered N x N pairwise dominance matrix
│   └── multitask_data_<ts>.json             % Machine-readable archive (summary, tasks, dominance, rank_distribution, task_ranks/scores)
├── Graphics/                                % Created when create_reports = true (300 DPI PNG)
│   ├── MultiTask_Summary_<ts>.png
│   ├── MultiTask_Task_Profile_<ts>.png
│   ├── MultiTask_Dominance_Matrix_<ts>.png
│   └── MultiTask_Task_Diagnostics_<ts>.png
├── MultiTask_Summary_<ts>.png               % Top-level copy of the main ranking overview
├── MultiTask_Report_<ts>.pdf                % 4-page vector PDF consolidating all four figures
├── multitask_configuration.json             % Reproducible configuration snapshot
└── MultiTask_<ts>.txt                       % Full console diary log (backfilled in Python SDK)
```

### The Four Multi-Task Figures

1. **`MultiTask_Summary_<ts>.png`:** Final ranking table (`Rank`, `Group`, `Model`, `Score (CI)`, `Worst Rank`, `Leave-1-Out`), aggregate score confidence intervals with collapse alerts, and bootstrap rank frequency distributions with Rank-CIs and worst single-task ranks.
2. **`MultiTask_Task_Profile_<ts>.png`:** Model-by-task heatmap of normalized per-task scores ($s_{i,t} \in [-1, +1]$) and per-task ranks, outlining standout worst-task drops below each model's median rank.
3. **`MultiTask_Dominance_Matrix_<ts>.png`:** Rank-ordered $N \times N$ matrix of empirical pairwise bootstrap outranking frequencies with confidence bounds ($1 - \alpha/2$ and $\alpha/2$) and cell percentages for $N \le 15$.
4. **`MultiTask_Task_Diagnostics_<ts>.png`:** Per-task discriminative power ($\rho_t^{\text{win}}$, percentage of model pairs separated by HERA criteria, with low-resolution threshold) and leave-one-task-out rank leverage.

#### Practical Figure Scaling Limits

All figures scale dynamically in physical inches (`HERA.plot.set_figure_size`, capped at 48 in / 14,400 px at 300 DPI) and automatically suppress dense text annotations above fixed readability thresholds. All exact numerical results remain available in `Output/multitask_*.csv` and `Output/multitask_data_*.json` regardless of benchmark size.

| Figure | Automatic Density Thresholds | Publication-Ready (Main Text) | Readable Overview (Supplement) |
| :--- | :--- | :--- | :--- |
| **`MultiTask_Summary`** | Explicit ticks `1:N` for $N \le 20$ (auto-ticks above); independent of $T$. | $N \le 20\text{--}25$ | up to $N \approx 40\text{--}45$ |
| **`MultiTask_Task_Profile`** | Cell rank labels shown for $N \le 15$ and $T \le 20$ (color heatmap + outlines above); $30^\circ$ task labels for $T > 6$. | With numbers: $N \le 15 \times T \le 20$<br>Color-only: $N \le 25 \times T \le 30$ | up to $N \approx 35 \times T \approx 40$ |
| **`MultiTask_Dominance_Matrix`** | Cell percentages shown for $N \le 15$ (3-color matrix above); independent of $T$. | With numbers: $N \le 15$<br>Color-only: $N \le 25\text{--}30$ | up to $N \approx 40$ |
| **`MultiTask_Task_Diagnostics`** | Integer percentages for $T > 12$; bar value labels suppressed for $T > 30$; independent of $N$. | $T \le 20\text{--}25$ | up to $T \approx 35\text{--}40$ |

---

## See Also

* [Configuration & Parameters — Multi-Task Aggregation](Configuration_&_Parameters.md#multi-task-aggregation-configuration-heraaggregate_tasks)
* [Results Structure Reference — Multi-Task Aggregation](Results_Structure_Reference.md#multi-task-aggregation-return-structure-heraaggregate_tasks)
* [Methodological Guidelines & Limitations — Multi-Task Scope](Methodological_Guidelines_&_Limitations.md#multi-task-aggregation-fixed_tasks-scope)
