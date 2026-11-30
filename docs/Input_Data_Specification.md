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
