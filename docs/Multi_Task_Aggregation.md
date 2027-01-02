# Multi-Task Aggregation

Multi-task aggregation combines model rankings across $T \ge 2$ **independent benchmark tasks** (e.g., distinct datasets, organs, or cohorts with separate test subjects or sample sizes $n_t$) without assigning arbitrary task weights. Exposed through `HERA.aggregate_tasks` (and `HERA.start_ranking('multitask', ...)`), it runs as a decoupled layer on top of HERA's single-task ranking pipeline and supports both **End-to-End** execution (running single-task rankings and aggregating them) and **Zero-Recompute** aggregation from existing HERA outputs or in-memory results.

---

## 1. Scientific Scope & When to Use It

Choose the HERA workflow that matches your study design:

| Level | Study Design | Entry Point |
| :--- | :--- | :--- |
| **Within-Task Preprocessing** | $M > 3$ paired metrics measured on the same subjects | `HERA.prepare_data` |
| **Single-Task Ranking** | 1–3 paired metrics measured on the same subjects | `HERA.run_ranking` |
| **Multi-Task Aggregation** | $T \ge 2$ independent tasks (separate test cohorts / sample sizes $n_t$) | `HERA.aggregate_tasks` |

> [!IMPORTANT]
> **Conditional Fixed-Task Scope vs. Paired Tasks:**
>
> * **Fixed-task inference (`fixed_tasks`):** Multi-task aggregation evaluates overall ranking stability over the exact supplied set of $T$ tasks against **within-task subject sampling variance** (propagated from each task's cluster bootstrap distribution). It does not estimate generalization variance across unseen future tasks.
> * **Independent vs. identical subjects across tasks:** Use multi-task aggregation when tasks evaluate models on independent test cohorts. If all tasks share the **exact same paired subjects**, independent task recombination ignores cross-task subject correlation and would produce overly narrow confidence intervals; use `M1_POOLED` (for 2–3 equal-priority tasks) or `HERA.prepare_data` followed by Stage 1 `'M1'` (for $> 3$ tasks) instead.
> * **Large benchmark suites ($T \ge 20$):** Computationally unrestricted, but HERA emits an explicit methodological notice once $T \ge 20$ (configurable via `large_T_notice_threshold`) reminding readers that intervals remain conditional on the fixed task set.

> [!TIP]
> **Quick Start:** Run `HERA.aggregate_tasks()` for the interactive wizard, or jump directly to [Usage Examples & JSON Templates](#4-usage-examples) for MATLAB, Python, and Standalone batch calls.

---

## 2. Methodological Specification

### 2.1 Weak-Order Mid-Ranks & Noise Immunity

HERA's single-task ranking produces strict integer ranks `1..N` via deterministic tie-breakers even when no pairwise comparisons pass HERA's significance and effect-size criteria. On a pure-noise task, arbitrary tie-breaking into last place would otherwise trigger false collapse penalties during multi-task aggregation.

To prevent this without modifying single-task rankings, HERA derives **symmetric weak-order mid-ranks** identically for both the point estimate and every bootstrap draw. The ordering itself always comes unchanged from the complete Stage 1 $\to$ Stage 2 $\to$ Stage 3 single-task ranking (so Stage 2 global overrides and Stage 3 refinements remain fully intact); only contiguous candidates lacking directional HERA-win evidence from any active stage collapse into shared mid-ranks:

* **`M1`:** Mid-ranks of negated Stage 1 HERA win counts (preserving exact symmetry on Condorcet 3-cycles).
* **`M1_POOLED`:** Mid-ranks of negated pooled Copeland net-win scores (`Wins - Losses` summed equally across all metrics).
* **Multi-stage modes (`M1_M2`, `M1_M3A`, `M1_M3B`, `M1_M2_M3`, `M1_M3B_M3B`):** For any ordered pair $(u, v)$ with $u$ ranked ahead of $v$ in the single-task order ($p < q$), $u$ is separated above $v$ iff at least one active stage provides directional HERA-win evidence supporting $u \succ v$ under that mode's exact neutrality and cycle rules:

| Ranking Mode | Directional Separation Supporting $u$ Ahead of $v$ ($p < q$) |
| :--- | :--- |
| **`M1_M2`** | $(\text{wins}_1(u) > \text{wins}_1(v)) \;\lor\; (\neg\text{rollback}_2 \land W_2(u, v))$ |
| **`M1_M3A` / `M1_M3B`** | $(\text{wins}_1(u) > \text{wins}_1(v)) \;\lor\; \text{acyclic}(\text{neutral}_{M_1} \land W_2)(u, v)$ |
| **`M1_M2_M3`** | $(\text{wins}_1(u) > \text{wins}_1(v)) \;\lor\; (\neg\text{rollback}_2 \land W_2(u, v)) \;\lor\; \text{acyclic}(\text{neutral}_{M_2} \land W_3)(u, v)$ |
| **`M1_M3B_M3B`** | $(\text{wins}_1(u) > \text{wins}_1(v)) \;\lor\; \text{acyclic}(\text{neutral}_{M_1} \land W_2)(u, v) \;\lor\; \text{acyclic}(\text{neutral}_{M_1} \land \text{neutral}_{M_2} \land W_3)(u, v)$ |

Here $\text{neutral}_{M_k}(u,v)$ holds when metric $k$ records no HERA win in either direction. Cycle handling mirrors the single-task ranking stages directly:

* **Stage 2 rollback (`M1_M2`, `M1_M2_M3`):** If Stage 2 global swaps hit a cycle and roll back to Stage 1 (detectable iff any backward $W_2$ edge remains in the final order), $W_2$ does not separate models.
* **Stage 3 Condorcet cycles (`M1_M3A`, `M1_M3B`, `M1_M2_M3`, `M1_M3B_M3B`):** Because Stage 3B swaps only adjacent pairs, it strictly reduces inversions and never enters an infinite loop; however, an active neutrality subgraph can still contain a Condorcet cycle (e.g., $A \succ B \succ C \succ A$). The $\text{acyclic}(\cdot)$ filter strips only edges inside directed cycles while leaving all acyclic wins and blocked non-adjacent comparisons intact.

Along the final single-task order, HERA averages the top-down and bottom-up greedy neutral-block mid-ranks (where each block contains only mutually unseparated candidates). Stage 2 overrides and Stage 3 refinements separate models even when Stage 1 is completely neutral, while blocked secondary metrics, Stage 2 rollbacks, Stage 3 Condorcet cycles, and unexecuted Stage 3A wins cannot create spurious separation.

**Mathematical Guarantees:**

1. **Exact noise immunity:** When a task has zero HERA wins across all metrics ($W_m \equiv \text{false}\;\forall m$), every model receives exact mid-rank $r_{i,t}^{\text{weak}} = (N + 1) / 2$, giving additive score $s_{i,t} = 0$ and an identical constant factor $(N + 1) / (2N)$ in `soft_veto` (zero false collapse flags).
2. **Symmetry & rank-sum preservation:** Exact mirror invariance, column-order invariance, monotonicity along the single-task order, and exact rank sum $\sum_{i=1}^N r_{i,t}^{\text{weak}} = N(N + 1) / 2$.
3. **Backward compatibility:** Single-task runs export weak-order mid-ranks (`weak_rank` and `final_bootstrap_weak_ranks`) alongside unchanged strict ranks. Older `data_*.json` archives lacking weak ranks automatically fall back consistently to `'raw'` ranks across all tasks when `rank_source = 'auto'` (emitting a notice).

### 2.2 Normalization, Dual Aggregation Rules & Collapse Detection

Given aligned per-task ranks $r_{i,t} \in [1, N]$ for models $i = 1, \dots, N$ across tasks $t = 1, \dots, T$:

1. **Mid-Rank Borda Normalization:**

   $$s_{i,t} = \frac{N + 1 - 2\,r_{i,t}}{N - 1} \in [-1, +1]$$

2. **Weight-Free Aggregation Modes (both always computed in parallel):**
   * **`additive` (Default — Mid-Rank Borda):** Equal-weight mean across tasks:

     $$S_i^{\text{add}} = \frac{1}{T} \sum_{t=1}^{T} s_{i,t} \in [-1, +1]$$

   * **`soft_veto` (Geometric Utility — Single-Task Collapse Penalty):** Maps ranks to strictly positive utilities $u_{i,t} = (N + 1 - r_{i,t}) / N \in [1/N, 1]$ and computes the unweighted geometric mean:

     $$S_i^{\text{sv}} = \exp\!\left(\frac{1}{T} \sum_{t=1}^{T} \ln(u_{i,t})\right) \in \left[\frac{1}{N}, 1\right]$$

3. **Single-Task Collapse Flag (`Collapse_Flag`):** Both rules run in parallel; the non-primary rule is reported as `Shadow_Mode_Score` / `Shadow_Mode_Rank`, and `Rank_Shift_Shadow = rank_sv - rank_add` uses a fixed sign convention regardless of the chosen primary `mode` (e.g., `+2` always indicates a 2-rank drop under `soft_veto`). A model is flagged whenever:

   $$\text{Collapse\_Flag}_i = \left(r_i^{\text{sv}} - r_i^{\text{add}} \ge \text{collapse\_rank\_drop}\right)$$

   *(default: `collapse_rank_drop = 2`; console output highlights flagged Top-3 models separately).*

### 2.3 Deterministic Tie-Breaking & Order Invariance

Scores ($S_i$, $S_i^{(b)}$, and $\bar{P}_i$) are rounded to 12 decimal places before equality checks, and both task accumulations/random draws and model dominance sums execute in canonical alphabetical order. This eliminates floating-point summation drift and guarantees bit-identical results under arbitrary task or column permutations. Point-estimate ties are resolved by:

1. Better **worst-task rank** $\min_i \left(\max_t r_{i,t}\right)$.
2. Higher **mean pairwise bootstrap dominance** $\bar{P}_i = \frac{1}{N-1}\sum_{j \neq i} P_{\text{agg}}(i \succ j)$.
3. Shared mid-rank if an exact tie remains.

Bootstrap replicates and leave-one-task-out runs apply steps 1 and 3.

### 2.4 Recombination Bootstrap, Mid-$p$ BC Intervals & Piepho CLD

* **Stratified Recombination Bootstrap ($B_{\text{agg}} = 10\,000$):** For each replicate $b = 1, \dots, B_{\text{agg}}$, each task $t$ draws one index $k_{t,b} \sim \text{Uniform}\{1, \dots, B_t\}$ independently using chunked, hardware-independent pseudorandom substreams (default chunk size `500`).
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

  Tasks below `low_resolution_threshold` (default `0.15`) are flagged as low-resolution tasks. For external minimal inputs without win matrices, HERA records the exact fallback used in `Resolution_Source` (`'hera_wins'`, `'weak_ranks'`, or `'boot_dominance'`).

---

## 3. Parallel Execution, Bootstrap Defaults & Cluster Support

In **End-to-End** mode, per-task rankings use fixed bootstrap defaults (`manual_B_thr = 2000`, `manual_B_ci = 2000`, `manual_B_rank = 1000`, `create_csvs = true`, `create_reports = false`) so runtime scales predictably while storing complete per-task CSVs and `data_*.json` archives inside `Tasks/<Safe_Task_ID>/Ranking_<ts>/`. Because per-stage random streams are isolated, changing `manual_B_ci` (e.g., to `5000` globally or per task) has zero effect on the multi-task aggregation results.

`scheduling_mode` defaults to `'auto'` and selects automatically between two parallel strategies while guaranteeing **bit-identical results** across `'parallel_tasks'`, `'parallel_within_task'`, and `'serial'` via deterministic per-task seeds ($\text{seed}_t = \text{mod}(\text{seed} + (t - 1) \cdot \text{task\_seed\_stride},\, 2^{32})$):

* **Across-Task Parallelism (`parallel_tasks`, Strategy A):** Selected automatically when many tasks ($T > W/2$ and $T \ge 4$) fit comfortably in available per-worker RAM. Schedules the heaviest tasks first (Longest Processing Time) across up to $W$ concurrent workers, divides the memory budget evenly across active workers, and runs each task serially inside its worker.
* **Within-Task Parallelism (`parallel_within_task`, Strategy B):** Runs tasks sequentially while dedicating all $W$ pool workers to each task's internal bootstrap stages, automatically preserving the outer `MultiTask_<ts>.txt` session log across per-task runs.
* **Cluster & HPC Awareness:** Under `num_workers = 'auto'` (or any explicit `num_workers` within the current pool size), an already active parallel pool is reused without restarting. Automatic local pool startup respects cluster scheduler CPU limits (`SLURM_CPUS_PER_TASK`, `PBS_NP`, `NSLOTS`).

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

## 5. Generated Outputs & Visual Reports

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
* [Methodological Guidelines & Limitations — Multi-Task Scope](Methodological_Guidelines_&_Limitations.md#multi-task-aggregation-fixed-task-scope)
