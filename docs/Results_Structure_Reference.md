# Results Structure Reference

## Definitions & Glossary

| Term | Full Name | Description |
| --- | --- | --- |
| `p_val` | p-value | Probability of observing the results by chance (Wilcoxon Signed-Rank Test). |
| `d_val` | Cliff's Delta | Non-parametric effect size measuring the probability of one dataset outperforming another. Range: [-1, 1]. |
| `r_val` | RelDiff | Percentage-based relative difference of the means between two datasets. |
| `sig` | Significant | Logical `true` if `p_val <= alpha` (Holm-Bonferroni corrected). |
| `rel` | Relevant | Logical `true` if `abs(d_val) > 1e-12`, `abs(d_val) >= d_thresh - 1e-9`, AND `r_val >= rel_thresh - 1e-9` (excludes floating-point noise around zero and includes a `1e-9` boundary tolerance on both effect-size thresholds). |

## Ranking Logic & Hierarchy

The final ranking follows a multi-stage sequential process:

1. **Primary Baseline Ranking (Metric 1)**: Datasets are sorted in descending order of:
    * **Step 1: Win Count**: Number of statistically significant and practically relevant wins.
    * **Step 2: Cliff's Delta (d)**: Pairwise stochastic dominance (`d_val`) between adjacent tied datasets (requires `abs(d_val) > 1e-9`).
    * **Step 3: Mean Value**: Raw mean of Metric 1 when `d_val` is neutral (within tolerance $\epsilon = 10^{-9}$).
2. **Compensatory Correction (Metric 2)**: The Stage 1 order is iteratively adjusted via global pairwise comparisons. Whenever a lower-ranked dataset achieves a statistically significant and practically relevant win over a higher-ranked one in Metric 2, their positions are swapped, regardless of the Metric 1 margin.
3. **Local Adjustment and Refinement (Metric 3)**: Metric 3 resolves local indifferences where preceding stages remained neutral, using two sublogics:
    * **Sublogic 1 (Logic 3A: Constrained Local Correction)**: One-time swap of adjacent datasets ($\pm 1$ step max per candidate) if the preceding metric was neutral (Metric 2 in `M1_M2_M3`, or Metric 1 in `M1_M3A`) and the active tie-breaker shows a statistically significant and practically relevant win.
    * **Sublogic 2 (Logic 3B: Indifference / Cluster Resolution)**: Iterative swaps of adjacent datasets within neutral clusters where all higher-priority metrics were neutral (`M1` in `M1_M3B` and Stage 2 of `M1_M3B_M3B`; `M1` AND `M2` in `M1_M2_M3` and Stage 3 of `M1_M3B_M3B`). All higher-priority wins remain invariants.
4. **Non-Hierarchical Pooled Stage 1 (`M1_POOLED`)**: Pools statistically significant and practically relevant wins and losses equally across all loaded metrics into a Copeland net-win score (`Wins - Losses`), breaking ties via scale-invariant mean pairwise Cliff's Delta and mean pairwise signed RelDiff without imposing a metric hierarchy.
5. **Intransitivity Safeguard**: Iterative stages (Stage 2 and Stage 3B) enforce an iteration cap ($I_{\max} = N^2$, with a safety margin). If cyclic rank shifts prevent convergence, the loop aborts (`cycle_m2` / `cycle_m3b` set to `true`) and reverts to the validated ordering of the preceding stage.

For more details on the possible ranking logics, see [Ranking Modes Explained](https://lerdmann1601.github.io/HERA-Matlab/Ranking_Modes_Explained).

## Output Structure and Definitions

When running `results = HERA.run_ranking(...)`, the returned structure contains the following fields.

> [!IMPORTANT]
> **In-Memory `results` vs. Exported `Output/data_*.json`**:
> All fields listed below sit directly at the top level of the MATLAB `results` struct (and Python dictionary) returned by `HERA.run_ranking(...)`. In `Output/data_*.json`, the same fields are organized into 7 top-level keys: `dataset_names`, `config`, `meta`, `stats`, and `thresholds` remain at top level, while `d_vals_all` through `all_p_value_matrices` are grouped under `.stats_calcs`, and `final_rank` through `selected_permutations` are grouped under `.results`.

### Structure Map (`results` Struct vs. `Output/data_*.json`)

```text
In-Memory results (MATLAB / Python)         Exported Output/data_<ts>.json
├── dataset_names                           ├── dataset_names
├── config (heuristics stripped;            ├── config (same cleaned struct)
│           rng_chunk_size kept)            ├── meta
├── meta                                    │   ├── timestamp, version, n_datasets, n_subjects
│   ├── stability_analysis.{thresholds,     │   ├── pair_indices, metric_list
│   │                       ci, ranks}      │   ├── stability_analysis.{thresholds, ci, ranks}
│   └── bootstrap_B.{thresholds, ci, ranks} │   └── bootstrap_B.{thresholds, ci, ranks}
├── stats.{mean, std}                       ├── stats.{mean, std}
├── thresholds.{d_thresh, rel_thresh, ...}  ├── thresholds.{d_thresh, rel_thresh, ...}
├── d_vals_all .. all_p_value_matrices  ──► ├── stats_calcs.{d_vals_all .. all_p_value_matrices}
└── final_rank .. selected_permutations ──► └── results.{final_rank .. selected_permutations}
```

| Field | Dimensions | Description |
| --- | --- | --- |
| **Final Results** | | |
| `final_rank` | `[N x 1]` | Final rank for each dataset (1 = Best). |
| `final_order` | `[1 x N]` | Indices of datasets sorted by rank. |
| `final_bootstrap_ranks` | `[N x B]` | Bootstrapped rank distribution for stability analysis. |
| `ci_lower_rank` | `[N x 1]` | Lower bound of Rank Confidence Interval. |
| `ci_upper_rank` | `[N x 1]` | Upper bound of Rank Confidence Interval. |
| `thresholds.d_thresh` | `[1 x M]` | Final determined thresholds for Cliff's Delta (bootstrap or user-defined fixed). |
| `thresholds.rel_thresh` | `[1 x M]` | Final determined thresholds for Relative Difference (effective cutoff applied in ranking & power). |
| `thresholds.rel_thresh_b` | `[1 x M]` | Raw bootstrap thresholds for Relative Difference before SEM-cap (`NaN` for user-defined fixed metrics). |
| `thresholds.min_rel_thresh` | `[1 x M]` | Data-driven minimum thresholds for Relative Difference (SEM-cap; informational only for fixed metrics when `fixed_rel_sem_cap = false`). |
| `thresholds.is_fixed_d` | `[1 x M]` | Logical mask indicating which metrics used a user-defined fixed Cliff's Delta threshold. |
| `thresholds.is_fixed_rel` | `[1 x M]` | Logical mask indicating which metrics used a user-defined fixed Relative Difference threshold. |
| `thresholds.fixed_rel_sem_cap` | bool | Indicates whether the SEM minimum floor was enforced on fixed relative thresholds. |
| **Statistics** | | |
| `stats.mean` | `[N x M]` | Matrix of mean values per dataset (rows) and metric (columns). |
| `stats.std` | `[N x M]` | Matrix of standard deviations per dataset (rows) and metric (columns). |
| `d_vals_all` | `[Pairs x M]` | Cliff's Delta effect sizes for all pairs/metrics. |
| `rel_vals_all` | `[Pairs x M]` | Relative Mean Differences. |
| `ci_d_all` | `[Pairs x 2 x M]` | BCa Confidence Intervals for Delta. |
| `ci_r_all` | `[Pairs x 2 x M]` | BCa Confidence Intervals for RelDiff. |
| `z0_d_all` | `[Pairs x M]` | BCa bias-correction factors (z0) for Cliff's Delta. |
| `a_d_all` | `[Pairs x M]` | BCa acceleration factors (a) for Cliff's Delta. |
| `z0_r_all` | `[Pairs x M]` | BCa bias-correction factors (z0) for RelDiff. |
| `a_r_all` | `[Pairs x M]` | BCa acceleration factors (a) for RelDiff. |
| `all_p_value_matrices` | `{1 x M}` | Cell array of raw p-values (Wilcoxon). |
| `all_alpha_matrices` | `{1 x M}` | Cell array of Holm-Bonferroni corrected alphas. |
| `all_sig_matrices` | `{1 x M}` | Logical matrices indicating statistically significant and practically relevant wins. |
| **Diagnostics** | | |
| `swap_details.metric1_wins` | `[N x 1]` | Counts of how many statistically significant and practically relevant wins each dataset had on metric 1. (Initial sorting basis). |
| `swap_details.pooled_wins` | `[N x 1]` | Total statistically significant and practically relevant wins summed across all metrics in `M1_POOLED` mode (empty otherwise). |
| `swap_details.pooled_losses` | `[N x 1]` | Total statistically significant and practically relevant losses summed across all metrics in `M1_POOLED` mode (empty otherwise). |
| `swap_details.pooled_net_scores` | `[N x 1]` | Pooled Copeland net-win scores (`pooled_wins - pooled_losses`) in `M1_POOLED` mode (empty otherwise). |
| `swap_details.wins_per_metric` | `[N x M]` | Matrix of significant and practically relevant win counts per dataset and metric in `M1_POOLED` mode (empty otherwise). |
| `swap_details.losses_per_metric` | `[N x M]` | Matrix of significant and practically relevant loss counts per dataset and metric in `M1_POOLED` mode (empty otherwise). |
| `swap_details.pairwise_swaps_metric1` | `[Pairs x 5]` | Statistically significant and practically relevant wins for Metric 1: [Winner_Idx, Loser_Idx, p_val, d_val, r_val]. |
| `swap_details.pairwise_swaps_metric2` | `[Pairs x 5]` | Statistically significant and practically relevant wins for Metric 2: [Winner_Idx, Loser_Idx, p_val, d_val, r_val]. |
| `swap_details.pairwise_swaps_metric3` | `[Pairs x 5]` | Statistically significant and practically relevant wins for Metric 3: [Winner_Idx, Loser_Idx, p_val, d_val, r_val]. |
| `swap_details.results_metric1` | `{Pairs x 7}` | Raw comparison data for Metric 1: [Winner_Name, Loser_Name, p_val, d_val, r_val, Winner_Idx, Loser_Idx]. |
| `swap_details.results_metric2` | `{Pairs x 7}` | Raw comparison data for Metric 2: [Winner_Name, Loser_Name, p_val, d_val, r_val, Winner_Idx, Loser_Idx]. |
| `swap_details.results_metric3` | `{Pairs x 7}` | Raw comparison data for Metric 3: [Winner_Name, Loser_Name, p_val, d_val, r_val, Winner_Idx, Loser_Idx]. |
| `swap_details.metric2_global_swaps` | `[Swaps x 2]` | Indices [Winner, Loser] of datasets swapped during iterative global Metric 2 correction (`M1_M2`, `M1_M2_M3`). |
| `swap_details.metric2_swaps_b` | `[Swaps x 2]` | Indices [Winner, Loser] of datasets swapped during lexicographic Stage 3B Metric 2 cluster resolution (`M1_M3B_M3B`; empty otherwise). |
| `swap_details.cycle_m2` | bool | True if a cyclic rank shift was detected and resolved during iterative Metric 2 correction (`M1_M2`, `M1_M2_M3`, or `M1_M3B_M3B`). |
| `swap_details.metric3_swaps_a` | `[Swaps x 2]` | Swaps performed via Logic 3A (one-time tie-break if Metric 1 or 2 was neutral). |
| `swap_details.metric3_swaps_b` | `[Swaps x 2]` | Swaps performed via Logic 3B (iterative cluster resolution under higher-priority neutrality in `M1_M3B`, `M1_M2_M3`, and `M1_M3B_M3B`). |
| `swap_details.cycle_m3b` | bool | True if a cyclic rank shift was detected and resolved during iterative Logic 3B refinement (`M1_M3B`, `M1_M2_M3`, or `M1_M3B_M3B`). |
| `intermediate_orders.after_metric1` | `[1 x N]` | Ranking order determined after processing Metric 1. |
| `intermediate_orders.after_metric2` | `[1 x N]` | Ranking order determined after processing Metric 2. |
| `intermediate_orders.after_metric3` | `[1 x N]` | Ranking order determined after processing Metric 3. |
| `borda_results.rank` | `[N x 1]` | Global Borda count consensus rank (1 = Best). |
| `borda_results.score` | `[N x 1]` | Normalized Borda consensus score (0-100%). |
| `borda_results.rank_distribution` | `{N x 1}` | Cell array containing rank frequency matrices `[Rank, Count]` per dataset. |
| `borda_results.dataset_names` | `{1 x N}` | Dataset names in the same order as provided in the analysis. |
| `borda_results.has_ties` | bool | True if two or more datasets share an identical Borda consensus score. |
| `borda_results.tied_mask` | `[N x 1]` | Logical mask marking datasets involved in an exact Borda score tie. |
| `power_results.power_matrices` | `{1 x M}` | Cell array containing `[Pairs x 1]` vectors of two-sided empirical win probabilities (relative frequency of Holm-Bonferroni significant and practically relevant wins under cluster bootstrap resampling; unexecuted `NaN` pairs are excluded from the Holm-Bonferroni family size `m`) for each metric. |
| `all_permutation_ranks` | `[N x Perms]` | Ranks for every metric permutation tested. |
| `selected_permutations` | `[Perms x M]` | Indices of metrics for each permutation. |
| **Metadata & Configuration** | | |
| `dataset_names` | `{1 x N}` | Cell array of dataset names. |
| `config` | struct | Cleaned configuration used for the analysis (hardware-only `system` heuristics stripped; `config.system.rng_chunk_size` preserved for exact cross-hardware RNG reproducibility). |
| `meta.timestamp` | string | Global timestamp and unique run-ID. |
| `meta.version` | string | HERA algorithmic version. |
| `meta.n_datasets` | int | Number of datasets / algorithms (`N`). |
| `meta.n_subjects` | int | Total number of data points per dataset (`Clusters`/`Subjects`). |
| `meta.pair_indices` | `[Pairs x 2]` | Exact index comparisons generated matching all data tables. |
| `meta.metric_list` | `{1 x M}` | Names of the evaluated metrics in hierarchical order. |
| `meta.stability_analysis.thresholds.B_vector` | `[1 x Steps]` | Bootstrap sample sizes tested for threshold convergence. |
| `meta.stability_analysis.thresholds.global_stability` | `[1 x Steps]` | Aggregated IQR/Median stability measure per step. |
| `meta.stability_analysis.thresholds.detailed_stability` | `[2 x M x Steps]` | Per-metric stability (IQR/Median) for Cliff's Delta and RelDiff. |
| `meta.stability_analysis.thresholds.converged` | bool | True if threshold estimates safely stabilized. |
| `meta.stability_analysis.thresholds.elbow_indices` | `[1 x Curves]` | Elbow-point indices (fallback if convergence not reached). |
| `meta.stability_analysis.ci.B_vector` | `[1 x Steps]` | Bootstrap sample sizes tested for CI convergence. |
| `meta.stability_analysis.ci.global_stability` | `[1 x Steps]` | Aggregated IQR/Median stability measure per step. |
| `meta.stability_analysis.ci.detailed_stability` | `[2 x M x Steps]` | Per-metric CI width stability for each effect type. |
| `meta.stability_analysis.ci.converged` | bool | True if BCa CI widths safely stabilized. |
| `meta.stability_analysis.ci.elbow_indices` | `[1 x Curves]` | Elbow-point indices (fallback if convergence not reached). |
| `meta.stability_analysis.ranks.B_vector` | `[1 x Steps]` | Bootstrap sample sizes tested for rank convergence. |
| `meta.stability_analysis.ranks.global_stability` | `[1 x Steps]` | Max IQR of rank CI widths per step. |
| `meta.stability_analysis.ranks.detailed_stability` | `[]` | Empty (rank stability is only assessed globally). |
| `meta.stability_analysis.ranks.converged` | bool | True if rank outputs safely stabilized. |
| `meta.stability_analysis.ranks.elbow_indices` | `[1 x Curves]` | Elbow-point indices (fallback if convergence not reached). |
| `meta.bootstrap_B.thresholds` | int | Final determined B used for Thresholds computation (`0` when all thresholds are user-defined fixed). |
| `meta.bootstrap_B.ci` | int | Final determined B used for BCa CI computation. |
| `meta.bootstrap_B.ranks` | int | Final determined B used for Rank computation. |

---

## Generated Output Folder & Reports Guide

Every run creates a timestamped directory `Ranking_<Timestamp>/` inside `output_dir` (enabled across MATLAB, Standalone Runtime, and Python):

| File / Report | Created When | Contents |
| :--- | :--- | :--- |
| `Final_Report_<ts>.pdf` | `create_reports: true` | Consolidated executive PDF: Final Ranking summary, Borda sensitivity (if active), Win-Loss matrix, Sankey diagram (multi-stage modes), and Rank distribution histogram. |
| `PDF/Ranking_Report_<ts>.pdf` | `create_reports: true` | Step-by-step intermediate ranking barplots (or pooled Net-Win barplot in `M1_POOLED`) and all detailed pairwise comparison panels (p-value, Cliff's Delta, RelDiff). |
| `PDF/Bootstrap_Report_<ts>.pdf` | `create_reports: true` | Distributions of bootstrapped thresholds, raw effect sizes, BCa bias ($z_0$), acceleration ($a$), and CI widths. |
| `PDF/Convergence_Report_<ts>.pdf` | `create_reports: true` | Global and per-metric convergence trajectories (and elbow markers if triggered) for Thresholds, BCa CIs, and Rank Stability. |
| `Final_Ranking_<ts>.png` & `Graphics/` | `create_reports: true` | Individual 300 DPI PNG exports organized by category (`Ranking/`, `Detail_Comparison/`, `CI_Histograms/`, `Threshold_Analysis/`). |
| `Output/results_<ts>.csv` | Always | Final ranking table with Rank CI bounds and `Mean ± SD` per metric. |
| `Output/log_<ts>.csv` | Always | Full pairwise comparison audit log (`p`, Holm threshold, `d`, `RelDiff`, BCa CIs, `Win`, `Power`, `Swap`, `Reason`). |
| `Output/sensitivity_details_<ts>.csv` | Sensitivity active | Borda consensus ranks, normalized scores, and ranks across all tested hierarchy permutations. |
| `Output/BCa_Correction_Factors_<ts>.csv` & `bootstrap_rank_<ts>.csv` | `create_csvs: true` *(default unless `quiet_mode: true`)* | Detailed BCa ($z_0$, $a$) factors and empirical bootstrap rank frequencies. |
| `Output/data_<ts>.json` | Always | Complete machine-readable archive (inputs metadata, config, thresholds, `stats_calcs`, `results`). |
| `configuration.json` | Always | Reusable config file to reproduce the exact run across MATLAB, Standalone, and Python. |
| `Ranking_<ts>.txt` | Always | Complete console diary transcript (automatically backfilled in Python SDK runs). |

### Reading `Output/data_*.json` for Downstream Analysis

Minimal layout preview (representative 3-dataset, 2-metric `data_<ts>.json` skeleton showing the exact key hierarchy):

```json
{
  "dataset_names": ["Method_A", "Method_B", "Method_C"],
  "config": {
    "ranking_mode": "M1_M2",
    "metric_names": ["Accuracy", "Latency_inv"],
    "alphas": [0.05, 0.05],
    "ci_level": 0.95,
    "system": { "rng_chunk_size": 50 }
  },
  "meta": {
    "version": "1.6.0",
    "timestamp": "20261227_120000",
    "n_datasets": 3,
    "n_subjects": 50,
    "pair_indices": [[1, 2], [1, 3], [2, 3]],
    "metric_list": ["Accuracy", "Latency_inv"],
    "stability_analysis": { "thresholds": {}, "ci": {}, "ranks": {} },
    "bootstrap_B": { "thresholds": 1800, "ci": 4100, "ranks": 350 }
  },
  "stats": {
    "mean": [[0.85, 1.2], [0.80, 1.0], [0.75, 0.9]],
    "std":  [[0.03, 0.1], [0.04, 0.1], [0.05, 0.1]]
  },
  "thresholds": {
    "d_thresh": [0.22, 0.18],
    "rel_thresh": [0.04, 0.05],
    "rel_thresh_b": [0.03, 0.05],
    "min_rel_thresh": [0.04, 0.02],
    "is_fixed_d": [false, false],
    "is_fixed_rel": [false, false],
    "fixed_rel_sem_cap": false
  },
  "stats_calcs": {
    "d_vals_all": [[0.45, 0.30], [0.78, 0.62], [0.35, 0.25]],
    "rel_vals_all": [[0.06, 0.18], [0.13, 0.29], [0.06, 0.11]],
    "ci_d_all": [],
    "ci_r_all": [],
    "z0_d_all": [],
    "a_d_all": [],
    "z0_r_all": [],
    "a_r_all": [],
    "all_sig_matrices": [],
    "all_alpha_matrices": [],
    "all_p_value_matrices": []
  },
  "results": {
    "final_rank": [1, 2, 3],
    "ci_lower_rank": [1, 1, 2],
    "ci_upper_rank": [2, 3, 3],
    "final_order": [1, 2, 3],
    "intermediate_orders": { "after_metric1": [1, 2, 3], "after_metric2": [1, 2, 3], "after_metric3": [1, 2, 3] },
    "swap_details": {},
    "final_bootstrap_ranks": [],
    "borda_results": {},
    "power_results": {},
    "all_permutation_ranks": [],
    "selected_permutations": []
  }
}
```

=== "Python"

    ```python
    import json

    with open("Ranking_20261227_120000/Output/data_20261227_120000.json", "r", encoding="utf-8") as f:
        data = json.load(f)

    names = data["dataset_names"]
    ranks = data["results"]["final_rank"]
    cliffs_d = data["stats_calcs"]["d_vals_all"]
    d_thresh = data["thresholds"]["d_thresh"]
    ```

=== "MATLAB"

    ```matlab
    data = jsondecode(fileread('Ranking_20261227_120000/Output/data_20261227_120000.json'));

    names    = data.dataset_names;
    ranks    = data.results.final_rank;
    cliffs_d = data.stats_calcs.d_vals_all;
    d_thresh = data.thresholds.d_thresh;
    ```

---

## Data Preparation Return Structure (`HERA.prepare_data`)

Calling `[C, diag, files] = HERA.prepare_data(...)` in MATLAB (or `prepared = hera.prepare_data(...)` in Python) returns:

| Field | Type / Shape | Description |
| :--- | :--- | :--- |
| `composite_matrix` | `[n x N]` double / NumPy | Prepared Stage 1 (`'M1'`) composite scores in $(e^{-0.5}, e^{0.5}) \approx (0.6065, 1.6487)$. |
| `diagnostics.spearman_corr` | `[M x M]` double / NumPy | Pairwise Spearman correlation matrix on the polarity-aligned active cell support. |
| `diagnostics.high_collinearity_pairs` | `[K x 3]` double / NumPy | Redundant metric pairs `[m1, m2, rho]` where $\|\rho\| \ge \text{collinearity\_threshold}$. |
| `diagnostics.constant_metrics` | `[1 x M]` logical | Flags metrics with spread `<= constant_tol` (mapped to neutral $u = 0.5$). |
| `diagnostics.all_nan_metrics` | `[1 x M]` logical | Flags all-`NaN` metrics excluded under `omitnan`. |
| `diagnostics.valid_cell_fraction` | double | Fraction of non-`NaN` cells in `composite_matrix`. |
| `diagnostics.min_pairwise_valid_count` / `min_pairwise_completeness` | int / double | Lowest valid paired subject count (and fraction) across all candidate pairs. |
| `diagnostics.partial_cell_count` | int | Number of cells aggregated with fewer than $M$ metrics under `omitnan`. |
| `output_files` | struct / dict | Paths to exported `.csv`/`.xlsx` (`data_file`), `_preparation_report.json` (`report_json`), and `.txt` (`report_txt`). |

When `save_reports` is `true`, `<composite_name>_preparation_report.json` stores three top-level keys (key `diagnostics` fields shown; additional metadata fields such as `method`, `formula`, `metric_names`, `value_range`, `pairwise_valid_counts`, `timestamp`, and `methodological_note` are included alongside them):

```json
{
  "hera_version": "1.6.0",
  "diagnostics": {
    "spearman_corr": [],
    "high_collinearity_pairs": [],
    "constant_metrics": [],
    "all_nan_metrics": [],
    "valid_cell_fraction": 1.0,
    "min_pairwise_valid_count": 50,
    "min_pairwise_completeness": 1.0,
    "partial_cell_count": 0
  },
  "config": {}
}
```
