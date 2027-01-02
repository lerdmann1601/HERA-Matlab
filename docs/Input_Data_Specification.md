# Input Data Specification

* **Format**: CSV or Excel (`.xlsx`).
* **Organization**: One file per metric.
* **Filename**: The filename (excluding extension) must strictly match the
    corresponding entry in `metric_names` (e.g., `Accuracy.csv` for metric
    `Accuracy`).
* **Dimensions**: Rows = Observations (*n*, e.g., Subjects; minimum $n \ge 2$), Columns =
    Datasets (*N*, e.g., Methods; minimum $N \ge 2$). In file-based mode, column 1 holds
    the subject identifier and columns `2..end` hold the numeric dataset scores.
* **Consistency**: All metric files must have identical dimensions, matching dataset
    headers, and identically ordered subject IDs in column 1. Uneven sample sizes
    (missing data) are handled by automatic `NaN` padding (empty cells) to
    ensure a uniform matrix size, and pairwise deletion is applied during
    analysis.
* **Metric Polarity**: Higher metric values are assumed to indicate better
    performance. Metrics where lower values represent better performance (e.g.,
    error rates, loss, or latency/runtime) must be inverted prior to input.

### Example Input Table (`Accuracy.csv`)

Every metric file follows the exact same tabular structure (column 1 = subject identifier, columns `2..end` = candidate/method scores, empty cells or `NA`/`NaN` for missing values):

```csv
Subject_ID,Method_A,Method_B,Method_C
S01,0.842,0.815,0.790
S02,0.871,0.829,
S03,0.855,NA,0.804
S04,0.863,0.838,0.812
```

All other metric files in the same folder (e.g., `Precision.csv`, `SNR.csv`) must use the **exact same `Subject_ID` row order** and **identical candidate column headers**.

---

## Multi-Metric Data Preparation (Aggregate-then-Rank)

When benchmarking across more than 3 metrics ($M \ge 2$, or when an **Aggregate-then-Rank**
single-stage `'M1'` evaluation is preferred over HERA's per-metric modes), use
the standalone preparation utility **`HERA.prepare_data`** (backed by
`HERA.stats.aggregate_metrics`). It combines an arbitrary number of paired
metrics ($M \ge 2$) into a single HERA-ready `.csv`/`.xlsx` table or in-memory
matrix without subjective weights or tuning parameters:

1. **Polarity Alignment**: Lower-is-better metrics (`directions = -1` / `'lower'`) are sign-inverted (`-X`).
2. **Global Pooled ECDF (Mid-Ranks)**: Each metric $m$ is mapped onto $(0, 1)$ via $u_{ij}^{(m)} = (\operatorname{tiedrank}_{\text{global}}(X_{ij}^{(m)}) - 0.5) / n_{\text{valid}}^{(m)}$ (under `nan_policy = "strict"`, all metrics are ranked on the exact same common-complete cell support).
3. **Unweighted Geometric Mean (Log-Space)**: $g_{ij} = \exp\!\left(\frac{1}{M}\sum_{m=1}^{M} \ln u_{ij}^{(m)}\right) \in (0, 1)$ provides idempotent, strictly monotone *soft-veto* protection against single-metric collapse without underflow at large $M$.
4. **Exponential Ratio Calibration**: $C_{ij} = \exp(g_{ij} - 0.5) \in (e^{-0.5}, e^{0.5}) \approx (0.6065, 1.6487)$ gives exact top-vs-bottom `RelDiff` symmetry at the individual score level (since $C_a / C_b = \exp(g_a - g_b)$). At the group-mean level, symmetry is near-exact due to Jensen's inequality under wide or skewed distributions, across both small ($N = 3$) and large ($N \ge 5$) candidate sets. The transform strictly preserves Cliff's Delta and paired Wilcoxon signs, without implying invariance of the nonlinearly transformed absolute Wilcoxon difference ranks.

All diagnostic thresholds are centralized in `HERA.default().prepare` and can be
customized via JSON (top-level or wrapped under `"prepareConfig"`), MATLAB
structs, or the interactive Manual CLI (`HERA.prepare_data()`):

```json
{
  "prepareConfig": {
    "folderPath": "/path/to/raw_metrics",
    "fileType": ".csv",
    "metric_names": ["Accuracy", "F1_Score", "Calibration", "Latency_ms", "Memory_MB"],
    "directions": [1, 1, 1, -1, -1],
    "composite_name": "Composite_5M",
    "output_dir": "/path/to/prepared_output",
    "output_file_type": "",
    "nan_policy": "strict",
    "min_valid_metrics": [],
    "collinearity_threshold": 0.85,
    "min_data_completeness": 0.80,
    "min_pairwise_subjects": 2,
    "constant_tol": 1e-12,
    "save_reports": true
  }
}
```

The exported `<composite_name>.csv`/`.xlsx` preserves all original subject IDs
and candidate column headers and can be passed directly into HERA Stage 1
(`ranking_mode = 'M1'`), accompanied by `<composite_name>_preparation_report.json`
and `.txt` containing the pairwise Spearman collinearity matrix and data-quality diagnostics.

> [!TIP]
> **Paired Metrics vs. Independent Tasks:** Use `HERA.prepare_data` when aggregating
> $M \ge 2$ metrics measured on the **same paired subjects**. When aggregating model
> rankings across $T \ge 2$ **independent benchmark tasks** (separate subject cohorts
> or sample sizes $n_t$), use [Multi-Task Aggregation (`HERA.aggregate_tasks`)](Multi_Task_Aggregation.md) instead.
