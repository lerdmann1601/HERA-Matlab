# Multi-Task Aggregation

Multi-task aggregation combines model rankings across $T \ge 2$ **independent benchmark tasks** (such as distinct datasets, organs, or test cohorts with separate subjects and sample sizes $n_t$) using equal task weights rather than manually assigned domain weights. It operates as a separate second layer on top of HERA's single-task rankings—either running the single-task analyses and aggregation together (**End-to-End** via `HERA.aggregate_tasks` or `HERA.start_ranking('multitask', ...)`) or combining already completed single-task results directly (**Zero-Recompute**).

---

## 1. Scientific Scope & When to Use It

Choose the HERA workflow that matches your study design:

| Level | Study Design | Entry Point |
| :--- | :--- | :--- |
| **Within-Task Preprocessing** | $M > 3$ paired metrics measured on the same subjects | `HERA.prepare_data` |
| **Single-Task Ranking** | 1–3 paired metrics measured on the same subjects | `HERA.run_ranking` |
| **Multi-Task Aggregation** | $T \ge 2$ independent tasks (separate test cohorts / sample sizes $n_t$) | `HERA.aggregate_tasks` |

> [!IMPORTANT]
> **Key Scope Boundaries (see [Section 7](#7-methodological-limitations-and-scope-boundaries) for all limitations):**
>
> * **Fixed-task inference:** Multi-task aggregation evaluates ranking stability over the exact supplied set of $T$ tasks against **within-task subject sampling variance** (propagated from each task's bootstrap rank distribution). It does **not** estimate generalization variance across unseen future tasks.
> * **Independent vs. shared subjects across tasks:** Use multi-task aggregation only when tasks evaluate models on independent test cohorts. If all tasks share the **exact same paired subjects**, independent task recombination ignores cross-task subject correlation and yields overly narrow confidence intervals; use `M1_POOLED` (for 2–3 equal-priority tasks) or `HERA.prepare_data` followed by Stage 1 `'M1'` (for $> 3$ tasks) instead.
> * **Large benchmark suites ($T \ge 20$):** Computationally unrestricted, but HERA logs an explicit scope notice once $T \ge 20$ (configurable via `large_T_notice_threshold`) to remind readers that intervals remain conditional on the fixed task set.

> [!TIP]
> **Quick Start:** Run `HERA.aggregate_tasks()` for the interactive wizard, jump to [Usage Examples & JSON Templates](#4-usage-examples) for MATLAB, Python, and Standalone batch calls, or inspect the [10-Model, 10-Task Example Walkthrough](#6-example-walkthrough-10-models-10-tasks).

---

## 2. Methodological Specification

### 2.1 Weak-Order Mid-Ranks & Noise Immunity

HERA's single-task pipeline always returns strict integer ranks `1..N` via deterministic tie-breakers, even when no pairwise comparisons pass HERA's significance and effect-size criteria. On an uninformative or pure-noise task, arbitrary tie-breaking into last place would otherwise cause misleading penalties and false collapse alerts during multi-task aggregation.

To prevent tie-breaking artifacts without altering single-task rankings, HERA derives **symmetric weak-order mid-ranks** identically for both the point estimate and every within-task bootstrap draw. The candidate order always comes unchanged from the complete single-task ranking (Stage 1 $\to$ Stage 2 $\to$ Stage 3), so Stage 2 global overrides and Stage 3 refinements remain intact; only contiguous candidates lacking directional HERA-win evidence from any active stage are grouped into shared mid-ranks:

* **`M1`:** Mid-ranks based on Stage 1 HERA win counts (preserving exact symmetry on Condorcet 3-cycles).
* **`M1_POOLED`:** Mid-ranks based on pooled net-win scores (`Wins - Losses` summed equally across all metrics).
* **Multi-stage modes (`M1_M2`, `M1_M3A`, `M1_M3B`, `M1_M2_M3`, `M1_M3B_M3B`):** For any ordered pair $(u, v)$ where $u$ finishes ahead of $v$ in the single-task order ($p < q$), $u$ is separated above $v$ if and only if at least one active stage provides directional HERA-win evidence supporting $u \succ v$ under that mode's neutrality and cycle rules:

| Ranking Mode | Directional Separation Supporting $u$ Ahead of $v$ ($p < q$) |
| :--- | :--- |
| **`M1_M2`** | $(\text{wins}_1(u) > \text{wins}_1(v)) \;\lor\; (\neg\text{rollback}_2 \land W_2(u, v))$ |
| **`M1_M3A` / `M1_M3B`** | $(\text{wins}_1(u) > \text{wins}_1(v)) \;\lor\; \text{acyclic}(\text{neutral}_{M_1} \land W_2)(u, v)$ |
| **`M1_M2_M3`** | $(\text{wins}_1(u) > \text{wins}_1(v)) \;\lor\; (\neg\text{rollback}_2 \land W_2(u, v)) \;\lor\; \text{acyclic}(\text{neutral}_{M_2} \land W_3)(u, v)$ |
| **`M1_M3B_M3B`** | $(\text{wins}_1(u) > \text{wins}_1(v)) \;\lor\; \text{acyclic}(\text{neutral}_{M_1} \land W_2)(u, v) \;\lor\; \text{acyclic}(\text{neutral}_{M_1} \land \text{neutral}_{M_2} \land W_3)(u, v)$ |

Here $\text{neutral}_{M_k}(u,v)$ holds when metric $k$ records no HERA win in either direction. Cycle handling mirrors the single-task stages directly:

* **Stage 2 rollback (`M1_M2`, `M1_M2_M3`):** If Stage 2 global swaps encounter a cycle and roll back to Stage 1 (detectable whenever any backward $W_2$ edge remains in the final order), $W_2$ does not separate models.
* **Stage 3 Condorcet cycles (`M1_M3A`, `M1_M3B`, `M1_M2_M3`, `M1_M3B_M3B`):** Because Stage 3B swaps only adjacent pairs, it always terminates, but an active neutrality subgraph can still contain a directed cycle (e.g., $A \succ B \succ C \succ A$). The $\text{acyclic}(\cdot)$ filter removes only edges inside directed cycles while retaining acyclic wins and blocked non-adjacent comparisons.

Along the single-task order, HERA averages the top-down and bottom-up greedy neutral-block mid-ranks (each block containing only mutually unseparated candidates). As a result, valid Stage 2 overrides and Stage 3 refinements still separate models even when Stage 1 is neutral, whereas blocked secondary metrics, rolled-back Stage 2 swaps, and Stage 3 cycles cannot introduce spurious separation.

**Key Properties & Compatibility:**

1. **Zero-win neutrality:** When a task produces zero HERA wins across all metrics, every model receives the exact neutral mid-rank $r_{i,t}^{\text{weak}} = (N + 1) / 2$, yielding an additive score of $0$ and an identical constant factor $(N + 1) / (2N)$ under the soft-veto rule (preventing false collapse flags). Note that on partially resolved low-resolution tasks ($0 < \rho_t^{\text{win}} < 15\%$), the few surviving wins still produce coarse rank blocks rather than full neutrality.
2. **Symmetry & rank-sum preservation:** Weak-order mid-ranks are invariant to model order and rank reversal, monotone along the single-task order, and preserve the exact rank sum $\sum_{i=1}^N r_{i,t}^{\text{weak}} = N(N + 1) / 2$.
3. **Backward compatibility:** Single-task runs export weak-order mid-ranks (`weak_rank` and `final_bootstrap_weak_ranks`) alongside unchanged strict ranks. When aggregating older `data_*.json` archives that lack weak ranks under `rank_source = 'auto'`, HERA falls back consistently to strict `'raw'` ranks across all tasks and emits a notice (noise immunity does not apply in `'raw'` mode).

### 2.2 Normalization, Dual Aggregation Rules & Collapse Detection

Given aligned per-task ranks $r_{i,t} \in [1, N]$ for models $i = 1, \dots, N$ across tasks $t = 1, \dots, T$:

1. **Mid-Rank Borda Normalization:**

   $$s_{i,t} = \frac{N + 1 - 2\,r_{i,t}}{N - 1} \in [-1, +1]$$

2. **Equal-Weight Aggregation Rules (both always computed in parallel):**
   * **Additive Mid-Rank Borda (`additive`, default):** Equal-weight linear mean across tasks. Strong performance on most tasks can compensate for a poor result on a single task:

     $$S_i^{\text{add}} = \frac{1}{T} \sum_{t=1}^{T} s_{i,t} \in [-1, +1]$$

   * **Soft-Veto Geometric Utility (`soft_veto`):** Maps ranks to strictly positive utilities $u_{i,t} = (N + 1 - r_{i,t}) / N \in [1/N, 1]$ and computes their unweighted geometric mean. Because $\ln(u_{i,t})$ drops steeply near last place ($u = 1/N$), severe single-task failures are penalized nonlinearly without requiring manual penalty weights:

     $$S_i^{\text{sv}} = \exp\!\left(\frac{1}{T} \sum_{t=1}^{T} \ln(u_{i,t})\right) \in \left[\frac{1}{N}, 1\right]$$

3. **Single-Task Collapse Detection (`Collapse_Flag`):** Both rules are always evaluated side by side; the non-primary rule is reported as the shadow score and shadow rank. The rank shift $r_i^{\text{sv}} - r_i^{\text{add}}$ (`Rank_Shift_Shadow`) always uses the same sign convention regardless of the selected primary rule (a positive shift always indicates a drop under `soft_veto`). A model is flagged whenever:

   $$\text{Collapse\_Flag}_i = \left(r_i^{\text{sv}} - r_i^{\text{add}} \ge \text{collapse\_rank\_drop}\right)$$

   *(default threshold: `collapse_rank_drop = 2`; flagged Top-3 models are highlighted separately in the console summary).*

### 2.3 Deterministic Tie-Breaking & Order Invariance

Scores ($S_i$, $S_i^{(b)}$, and $\bar{P}_i$) are rounded to 12 decimal places before equality checks, and both per-task accumulations/random draws and pairwise dominance sums are processed in canonical alphabetical order. This prevents floating-point rounding drift from altering tie-breaks when task or model order changes. Point-estimate ties are broken sequentially by:

1. Better **worst-task rank** $\min_i \left(\max_t r_{i,t}\right)$.
2. Higher **mean pairwise bootstrap dominance** $\bar{P}_i = \frac{1}{N-1}\sum_{j \neq i} P_{\text{agg}}(i \succ j)$.
3. Shared mid-rank if an exact tie remains.

Bootstrap replicates and leave-one-task-out runs apply steps 1 and 3.

### 2.4 Recombination Bootstrap, Confidence Intervals & Group Letters

* **Stratified Recombination Bootstrap ($B_{\text{agg}} = 10\,000$):** Each task $t$ supplies $B_t$ within-task bootstrap rank vectors (default $B_t = 1\,000$ in End-to-End mode). Under task independence, the joint plug-in distribution across $T$ tasks is the product space of size $\prod_{t=1}^{T} B_t$ ($10^6$ combinations already for $T = 2$ and $10^{30}$ for $T = 10$). Because exact enumeration is intractable, HERA draws $B_{\text{agg}} = 10\,000$ independent index tuples $k_{t,b} \sim \text{Uniform}\{1, \dots, B_t\}$ using chunked pseudorandom substreams (chunk size `500`), keeping results independent of hardware and worker count (see [Section 3.1](#31-fixed-bootstrap-counts-and-recombination-size) for why $B_{\text{agg}} = 10\,000$ is fixed rather than adaptively converged).
* **Mid-$p$ Bias-Corrected (BC) Score Confidence Intervals:** Computes the Mid-$p$ proportion with half-credit for exact ties ($\varepsilon = 10^{-12}$):

  $$\hat{p}_0 = \frac{1}{B_{\text{agg}}} \sum_{b=1}^{B_{\text{agg}}} \left[\mathbb{I}\!\left(S_i^{(b)} < S_i - \varepsilon\right) + \frac{1}{2}\,\mathbb{I}\!\left(\left|S_i^{(b)} - S_i\right| \le \varepsilon\right)\right]$$

  With $z_0 = \Phi^{-1}(\hat{p}_0)$, the bias-corrected quantile levels are $\alpha_1 = \Phi(2 z_0 + z_{\alpha/2})$ and $\alpha_2 = \Phi(2 z_0 + z_{1-\alpha/2})$. When the bootstrap distribution is constant or degenerate ($\hat{p}_0 \in \{0, 1\}$, non-finite $z_0$, or $\alpha_1 > \alpha_2$), HERA falls back symmetrically to the standard two-sided percentile interval ($z_0 = 0$) with conservative discrete quantile bounds and clamps all intervals to the valid score domain ($[-1, +1]$ for `additive`, $[1/N, 1]$ for `soft_veto`).
* **Empirical Rank Confidence Intervals:** Empirical $[\alpha/2,\, 1-\alpha/2]$ quantiles of the bootstrap aggregate ranks $r_{\text{agg}, i}^{(b)}$.
* **Pairwise Dominance Matrix & Compact Letter Display (`CLD_Group`):** Pairwise dominance records how often model $i$ scores strictly above model $j$ across bootstrap draws, giving half-credit for ties:

  $$P_{\text{agg}}(i \succ j) = \frac{1}{B_{\text{agg}}} \sum_{b=1}^{B_{\text{agg}}} \left[\mathbb{I}\!\left(S_i^{(b)} > S_j^{(b)} + \varepsilon\right) + \frac{1}{2}\,\mathbb{I}\!\left(\left|S_i^{(b)} - S_j^{(b)}\right| \le \varepsilon\right)\right]$$

  Pairs with $\max(P_{\text{agg}}(i \succ j),\, P_{\text{agg}}(j \succ i)) \ge 1 - \alpha/2$ (default $97.5\%$) are treated as separated at the chosen confidence level. The **Piepho (2004) Insert-and-Absorb** algorithm translates the complete $N \times N$ separation matrix into non-redundant group letters (`a`, `ab`, `b`, ...) without adjacent-pair chaining artifacts.

### 2.5 Leave-One-Task-Out Sensitivity & Task Resolution Diagnostics

* **Leave-One-Task-Out (LOO) Sensitivity:** Re-computes the aggregate ranking while omitting each task $t$ in turn, recording each model's rank range (`LOO_Rank_Min` to `LOO_Rank_Max`) and each task's influence (leverage) via tie-corrected Kendall's $\tau_b$:

  $$\text{Leverage}_t = \frac{1 - \tau_b(r_{\text{full}},\, r_{-t})}{2} \in [0, 1], \qquad \text{Stability}_{\text{LOO}} = \frac{1}{T}\sum_{t=1}^{T} \frac{\tau_b(r_{\text{full}},\, r_{-t}) + 1}{2} \cdot 100\%$$

* **HERA Win-Resolution Rate ($\rho_t^{\text{win}}$):** Measures the fraction of model pairs within task $t$ that achieved at least one valid HERA win (Holm-Bonferroni significant Wilcoxon test together with both Cliff's Delta and Relative Mean Difference above threshold) across the task's metrics $m = 1, \dots, M_t$:

  $$\rho_t^{\text{win}} = \frac{\left|\left\{(i, j),\; 1 \le i < j \le N :\; \exists\, m \in \{1,\dots,M_t\}\text{ with } W_m(i,j) \lor W_m(j,i)\right\}\right|}{\binom{N}{2}} \in [0, 1]$$

  Tasks below `low_resolution_threshold` (default `0.15`) are flagged so underpowered or noisy tasks remain transparent rather than hidden inside an average. For minimal external inputs lacking win matrices, HERA records the fallback used in `Resolution_Source` (`'hera_wins'`, `'weak_ranks'`, or `'boot_dominance'`).

---

## 3. Bootstrap Design & Parallel Execution

### 3.1 Fixed Bootstrap Counts and Recombination Size

Unlike HERA's standalone single-task workflow—which uses an iterative adaptive convergence algorithm by default (see [Convergence Modes](Convergence_Modes.md))—multi-task aggregation intentionally uses **fixed bootstrap iteration counts** in both Layer 2 (`B_agg = 10000`) and End-to-End Layer 1 defaults (`manual_B_thr = 2000`, `manual_B_ci = 2000`, `manual_B_rank = 1000`). This design rests on three methodological considerations:

1. **Why Layer 2 uses fixed $B_{\text{agg}} = 10\,000$ without an auto-convergence check:**
   Layer-2 recombination does not re-run paired statistical tests on raw subject matrices; it only samples random index combinations across the precomputed $[N \times B_t]$ task rank matrices and averages across $T$ tasks. Running $10\,000$ recombinations directly takes a fraction of a second—faster and simpler than executing repeated multi-trial convergence steps—and avoids stopping-heuristic sensitivity to discrete rank ties. Because Layer-2 decisions hinge on the 2.5% and 97.5% tails (score intervals, rank intervals, and the 97.5% pairwise separation bound for group letters), $B_{\text{agg}} = 10\,000$ keeps the binomial Monte Carlo standard error small: $\sqrt{0.975 \times 0.025 / 10\,000} \approx 0.16$ percentage points at the separation boundary (and at most $0.50$ percentage points at 50%).
2. **Why $B_{\text{agg}} = 10\,000$ is paired with $B_{\text{rank}} = 1\,000$ per task:**
   With $B_t = 1\,000$ bootstrap draws per task, the exact cross-task product distribution contains $1\,000^T$ independent combinations ($10^6$ for $T = 2$, $10^{30}$ for $T = 10$). Drawing $10\,000$ combinations samples only a small fraction of that joint space, keeping Layer-2 Monte Carlo error low in the tails without duplicating full cross-task realizations. **Important caveat:** raising $B_{\text{agg}}$ reduces only *Layer-2 recombination error* relative to the supplied task distributions; it **cannot add statistical information beyond each task's stored $B_t$ replicates or underlying sample size $n_t$**. For this reason, Layer 1 defaults to $B_{\text{rank}} = 1\,000$ and HERA issues an explicit warning (`LowBootstrapCount`) whenever any input task provides fewer than $B_t < 500$ replicates (`min_task_B_warning`).
3. **Why End-to-End Layer 1 uses fixed defaults (`2000 / 2000 / 1000`) instead of per-task auto-convergence:**
   Running adaptive convergence separately on each task would cause different tasks to terminate at heterogeneous iteration counts $B_t$, occasionally trigger the heuristic Elbow fallback on noisy cohorts, and multiply runtime across $T$ tasks. In HERA's convergence validation study ([Convergence Analysis](Convergence_Analysis.md)), median-based effect-size thresholds and discrete rank distributions typically stabilized well within these fixed counts. Note also that `manual_B_ci = 2000` affects only the per-task descriptive BCa tables; because per-stage random streams are isolated, changing `manual_B_ci` has no effect on multi-task aggregation outputs.
   * **Trade-off & override options:** Because per-task convergence is not verified automatically under these defaults, unusually noisy or small-sample tasks may require larger bootstrap counts. Users can either raise `manual_B_thr` / `manual_B_rank`, explicitly set them to `[]` (MATLAB) or `null` (JSON) globally or per task to re-enable adaptive convergence, or run single-task analyses individually with full convergence plots beforehand and combine them in Zero-Recompute mode.

### 3.2 Parallel Scheduling & Cluster Support

In End-to-End mode, per-task CSVs and `data_*.json` archives are stored under `Tasks/<Safe_Task_ID>/Ranking_<ts>/` (`create_csvs = true`, `create_reports = false` by default). `scheduling_mode` defaults to `'auto'` and selects between two parallel strategies while producing identical numerical results across `'parallel_tasks'`, `'parallel_within_task'`, and `'serial'` via deterministic per-task seeds ($\text{seed}_t = \text{mod}(\text{seed} + (t - 1) \cdot \text{task\_seed\_stride},\, 2^{32})$):

* **Across-Task Parallelism (`parallel_tasks`, Strategy A):** Selected automatically when many tasks ($T > W/2$ and $T \ge 4$) fit within available per-worker memory. Schedules heavier tasks first (Longest Processing Time) across up to $W$ concurrent workers, divides the memory budget across active workers, and runs each task serially inside its worker.
* **Within-Task Parallelism (`parallel_within_task`, Strategy B):** Runs tasks sequentially while dedicating all $W$ pool workers to each task's internal bootstrap stages. Across all scheduling strategies and interfaces (MATLAB, Standalone, Python SDK), per-task ranking logs are isolated inside each task's `Tasks/<Safe_Task_ID>/Ranking_<ts>/Ranking_<ts>.txt` (or `Ranking_Error_<ts>.txt` on early setup failure) rather than duplicated in `MultiTask_<ts>.txt`, while any Layer-1 or Layer-2 errors are recorded in full in `MultiTask_<ts>.txt`.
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
│   ├── <Safe_Task_1>/Ranking_<ts>/          % Per-task CSVs, data_*.json, isolated Ranking_<ts>.txt (+ optional Graphics/PDF)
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
└── MultiTask_<ts>.txt                       % Outer multi-task summary, warnings & error log (excludes verbose per-task logs)
```

### The Four Multi-Task Figures

1. **`MultiTask_Summary_<ts>.png`:** Final ranking table (`Rank`, `Group`, `Model`, `Score (CI)`, `Worst Rank`, `Leave-1-Out`), aggregate score confidence intervals with collapse alerts, and bootstrap rank frequency distributions with Rank-CIs and worst single-task ranks.
2. **`MultiTask_Task_Profile_<ts>.png`:** Model-by-task heatmap of normalized per-task scores ($s_{i,t} \in [-1, +1]$) and per-task ranks, outlining standout worst-task drops below each model's median rank.
3. **`MultiTask_Dominance_Matrix_<ts>.png`:** Rank-ordered $N \times N$ matrix of empirical pairwise bootstrap outranking frequencies with confidence bounds ($1 - \alpha/2$ and $\alpha/2$) and cell percentages for $N \le 15$.
4. **`MultiTask_Task_Diagnostics_<ts>.png`:** Per-task discriminative power ($\rho_t^{\text{win}}$, percentage of model pairs separated by HERA criteria, with low-resolution threshold) and leave-one-task-out rank leverage.

#### Practical Figure Scaling Limits

All figures scale dynamically in physical inches (`HERA.plot.set_figure_size`, capped at 48 in / 14,400 px at 300 DPI) and automatically suppress dense text annotations above fixed readability thresholds. Exact numerical results remain available in `Output/multitask_*.csv` and `Output/multitask_data_*.json` regardless of benchmark size.

| Figure | Automatic Density Thresholds | Typical Main-Text Range | Extended Overview (Supplement) |
| :--- | :--- | :--- | :--- |
| **`MultiTask_Summary`** | Explicit ticks `1:N` for $N \le 20$ (auto-ticks above); independent of $T$. | $N \le 20\text{--}25$ | up to $N \approx 40\text{--}45$ |
| **`MultiTask_Task_Profile`** | Cell rank labels shown for $N \le 15$ and $T \le 20$ (color heatmap + outlines above); $30^\circ$ task labels for $T > 6$. | With numbers: $N \le 15 \times T \le 20$<br>Color-only: $N \le 25 \times T \le 30$ | up to $N \approx 35 \times T \approx 40$ |
| **`MultiTask_Dominance_Matrix`** | Cell percentages shown for $N \le 15$ (3-color matrix above); independent of $T$. | With numbers: $N \le 15$<br>Color-only: $N \le 25\text{--}30$ | up to $N \approx 40$ |
| **`MultiTask_Task_Diagnostics`** | Integer percentages for $T > 12$; bar value labels suppressed for $T > 30$; independent of $N$. | $T \le 20\text{--}25$ | up to $T \approx 35\text{--}40$ |

---

## 6. Example Walkthrough (10 Models, 10 Tasks)

To illustrate how multi-task aggregation works in practice—including common edge cases—we evaluate 10 synthetic candidate models (Model A through Model J) across 10 independent benchmark tasks (Task 1 through Task 10). The tasks represent separate test cohorts with different sample sizes (22 to 60 subjects) and one to three evaluation metrics per task. All tasks are combined without manual task weights using HERA's default additive ranking rule at the 95% confidence level.

### Interpreting the Results

Across all 10 tasks, **Model D** ranks first with a strong aggregate score (+0.64) and consistent top performance across every informative task. **Model B** finishes second overall (+0.57), closely matching Model D on most tasks, yet it triggers a **single-task collapse alert (!)**: on Task 7, Model B drops to last place (rank 10). Under the alternative soft-veto rule—which penalizes severe failures on individual tasks—Model B falls two places to rank 4, behind the steadier generalists **Model G** (soft-veto rank 2) and **Model A** (soft-veto rank 3). For a practical deployment decision where a severe failure on any task is unacceptable, Model D and Model G would therefore be preferred over Model B despite Model B's high average standing.

Resampling across within-task subject variation reveals which differences are statistically reliable and where adjacent models remain indistinguishable at 95% confidence. Model D outperforms every candidate except Model B in 100% of bootstrap resamples, while Model D vs. Model B (96%) and Model B vs. Model G (87%) fall just below the 97.5% separation bound. In the middle tier, **Model F** shows pronounced task dependence—performing strongly on Task 7 (rank 2.5) and Task 4 (rank 4.5) while falling back on Task 8 (rank 8.5)—leaving it unseparated from Model I (90%), Model J (85%), and Model C (88%). At the bottom of the benchmark, Model H and Model E are clearly separated from all higher-ranked models, though not from each other (97%).

Finally, the task diagnostics highlight two challenging benchmark edge cases. **Task 9** separates only 13.3% of model pairs by HERA's significance and effect-size criteria, and **Task 10** is pure random noise with 0.0% separated pairs—both are flagged below the 15% low-resolution threshold (marked with an asterisk in the plots). Because HERA assigns shared mid-ranks whenever models are not statistically separated within a task, Task 9 reduces to two coarse performance groups (3.5 vs. 8.5) and Task 10 assigns every model the exact neutral mid-rank of 5.5. Neither low-resolution task distorts the overall ranking (both show 0.00 leave-one-task-out influence) or creates false collapse alerts. Overall leave-one-task-out stability is 99.1%, with **Task 7** exerting the largest influence (0.04) because removing it allows Model B to move ahead of Model D.

### Example Visual Outputs

Below are the four diagnostic figures generated from this 10-model × 10-task benchmark.

#### Final Multi-Task Ranking

Overview of the final ranking combining the summary table, aggregate scores with 95% confidence intervals, and bootstrap rank distributions across all 10 tasks. Shared group letters mark models that are not separated at 95% confidence, orange diamonds show each model's worst single-task rank, and the highlighted alert on **Model B (!)** marks its drop from rank 2 to rank 4 (hollow square) under the collapse-sensitive soft-veto rule.

![Final Multi-Task Ranking](https://raw.githubusercontent.com/lerdmann1601/HERA-Matlab/main/assets/examples/MultiTask_Summary_Example.png#gh-light-mode-only)
![Final Multi-Task Ranking](https://raw.githubusercontent.com/lerdmann1601/HERA-Matlab/main/assets/examples/MultiTask_Summary_Example_dark.png#gh-dark-mode-only)

#### Per-Task Model Performance Profile

Heatmap of normalized performance scores (color) and per-task ranks (numbers) for every model across all 10 tasks, with standout worst-task drops outlined. The grid pinpoints **Model B**'s isolated collapse on Task 7 (rank 10) and **Model F**'s variable task profile, while illustrating how low-resolution **Task 9** compresses models into two tied tiers (3.5 and 8.5) and pure-noise **Task 10** assigns neutral mid-ranks (5.5) uniformly to all models.

![Per-Task Model Performance Profile](https://raw.githubusercontent.com/lerdmann1601/HERA-Matlab/main/assets/examples/MultiTask_Task_Profile_Example.png#gh-light-mode-only)
![Per-Task Model Performance Profile](https://raw.githubusercontent.com/lerdmann1601/HERA-Matlab/main/assets/examples/MultiTask_Task_Profile_Example_dark.png#gh-dark-mode-only)

#### Pairwise Bootstrap Dominance Matrix

Pairwise frequency with which each row model outranks each column model across bootstrap resamples, ordered from rank 1 to rank 10. Blue indicates a clear advantage ($\ge 97.5\%$), orange a clear disadvantage ($\le 2.5\%$), and gray no clear separation at 95% confidence—directly explaining overlapping group letters such as Model D vs. Model B (96%), Model B vs. Model G (87%), and Model H vs. Model E (97%).

![Pairwise Bootstrap Dominance Matrix](https://raw.githubusercontent.com/lerdmann1601/HERA-Matlab/main/assets/examples/MultiTask_Dominance_Matrix_Example.png#gh-light-mode-only)
![Pairwise Bootstrap Dominance Matrix](https://raw.githubusercontent.com/lerdmann1601/HERA-Matlab/main/assets/examples/MultiTask_Dominance_Matrix_Example_dark.png#gh-dark-mode-only)

#### Task-Level Discriminative Power and Ranking Influence

Top: percentage of model pairs separated by HERA's statistical and effect-size criteria in each task, flagging underpowered **Task 9** (13.3%) and pure-noise **Task 10** (0.0%) below the 15% threshold. Bottom: leave-one-task-out rank leverage, showing that the polarizing collapse task (**Task 7**, 0.04) has the strongest effect on the overall order while both low-resolution tasks introduce zero distortion (0.00).

![Task-Level Discriminative Power and Ranking Influence](https://raw.githubusercontent.com/lerdmann1601/HERA-Matlab/main/assets/examples/MultiTask_Task_Diagnostics_Example.png#gh-light-mode-only)
![Task-Level Discriminative Power and Ranking Influence](https://raw.githubusercontent.com/lerdmann1601/HERA-Matlab/main/assets/examples/MultiTask_Task_Diagnostics_Example_dark.png#gh-dark-mode-only)

---

## 7. Methodological Limitations and Scope Boundaries

Multi-task aggregation is a structured decision-support framework rather than a proof of real-world optimality. Keep the following limitations in mind when designing a study or interpreting results:

1. **Conditional Fixed-Task Inference (No Generalization to Unseen Tasks):** Confidence intervals, pairwise dominance frequencies, and group letters reflect only **within-task subject sampling variance** over the exact supplied set of $T$ tasks. They do not estimate variance across unseen future tasks. Especially for large benchmark suites ($T \ge 20$), narrow intervals can coexist with strong disagreement across tasks; always inspect leave-one-task-out leverage and the per-task performance profile alongside aggregate intervals.
2. **Task Independence Assumption (Not for Shared Subjects):** Recombining task bootstrap draws independently requires separate test cohorts across tasks. If multiple tasks evaluate models on the same paired subjects (or substantially overlapping cohorts), cross-task subject correlation violates independence and produces overly narrow confidence intervals. For fully paired tasks on identical subjects, use `M1_POOLED` (2–3 tasks) or `HERA.prepare_data` $\to$ Stage 1 `'M1'` ($> 3$ tasks) instead.
3. **Implicit Equal Weighting of Tasks:** Avoiding manual weights assigns equal weight ($1/T$) to every task regardless of sample size $n_t$, clinical or domain importance, or overlap with other tasks. A small cohort ($n_t = 22$) therefore carries the same nominal weight as a large cohort ($n_t = 500$), and including multiple near-duplicate tasks effectively up-weights that domain. If explicit domain weights are needed, multi-criteria decision analysis (MCDA) methods such as TOPSIS, PROMETHEE, or AHP/MAUT are more appropriate; if random-effects generalization across unseen tasks is required, Bayesian hierarchical models are better suited.
4. **Ordinal Rank Compression (Loss of Raw Metric Magnitudes):** Aggregating per-task ranks makes heterogeneous metrics and scales directly comparable without arbitrary rescaling, but discards the size of raw performance gaps. A decisive win by +0.30 and a narrow valid win by +0.02 yield the same adjacent rank difference. Always verify practical effect magnitudes in the underlying single-task outputs before making deployment decisions.
5. **Fixed Bootstrap Counts & Upstream Precision Ceiling:** Because multi-task aggregation omits adaptive convergence loops by default (see [Section 3.1](#31-fixed-bootstrap-counts-and-recombination-size)), unusually noisy or small-sample tasks are not automatically checked for bootstrap convergence in End-to-End mode. Moreover, increasing $B_{\text{agg}}$ only reduces Layer-2 recombination Monte Carlo error; it cannot compensate for coarse per-task bootstrap distributions ($B_t < 500$) or underpowered cohorts (small $n_t$).
6. **Low-Resolution Tasks & Legacy Strict-Rank Fallback:** Exact neutrality ($r = (N+1)/2$, zero collapse distortion) holds strictly when a task produces **zero** HERA wins. On low-resolution tasks with a few surviving wins ($0 < \rho_t^{\text{win}} < 15\%$), those wins still produce coarse rank blocks and remain in the equal-weight mean unless excluded explicitly. In addition, older single-task JSON archives without stored weak ranks fall back to strict `1..N` ranks (`'raw'`), where noise immunity does not apply and low-resolution tasks can trigger spurious collapse flags.
7. **Candidate-Set Dependence & Threshold Sensitivity:** As with all rank-based aggregations, scores and rankings depend on the evaluated set of models (Independence of Irrelevant Alternatives). Adding, removing, or subsetting candidates via `missing_models = 'common_subset'` changes the rank scale $[1, N]$ and can shift relative spacing, pairwise dominance, and collapse flags (which also depend on the chosen `collapse_rank_drop` threshold, default `2`).

---

## See Also

* [Configuration & Parameters — Multi-Task Aggregation](Configuration_&_Parameters.md#multi-task-aggregation-configuration-heraaggregate_tasks)
* [Results Structure Reference — Multi-Task Aggregation](Results_Structure_Reference.md#multi-task-aggregation-return-structure-heraaggregate_tasks)
* [Methodological Guidelines & Limitations — Multi-Task Scope](Methodological_Guidelines_&_Limitations.md#multi-task-aggregation-fixed-task-scope)
