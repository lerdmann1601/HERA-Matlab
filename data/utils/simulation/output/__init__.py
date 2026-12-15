"""
HERA Simulation Reporting, Statistical Aggregation & Artifact Export Sub-package.

Provides modular output, statistical summary, persistence, and FAIR publication
configuration table exporters (mirroring +HERA/+output):
- stats: Wilson score binomial CIs, ordinal quantiles/PI95, and group metric helpers
- summaries: Scenario aggregate, executive benchmark, detailed pooled, and grand pooled tables
- io: Crash-safe streaming CSV append, atomic summary/checkpoint writers, and CSV export bundles
- save_scenarios: Experimental scenario grid CSV and 300 DPI configuration table graphic
- save_methods: Method parameter specifications CSV and color-coded 300 DPI table graphic
- save_candidates: Ground-truth candidate profile CSV, profile curves, and taxonomy table graphic

Author: Lukas von Erdmannsdorff
"""

from .stats import (
    _compute_binary_rate_stats,
    _compute_ordinal_stats,
    _resolve_available_methods,
    _populate_group_metrics,
)
from .summaries import (
    compute_aggregate_summary,
    compute_benchmark_summary,
    compute_superordinate_summary,
    compute_detailed_pooled_statistics,
    compute_pooled_summary,
)
from .io import (
    append_results_to_csv,
    export_summary_csvs,
    export_superordinate_csvs,
    update_global_summary_file,
    save_checkpoint,
)
from .save_scenarios import save_scenario_configuration
from .save_methods import save_method_configuration
from .save_candidates import save_candidate_configuration

__all__ = [
    "append_results_to_csv",
    "compute_aggregate_summary",
    "compute_benchmark_summary",
    "compute_superordinate_summary",
    "compute_detailed_pooled_statistics",
    "compute_pooled_summary",
    "export_summary_csvs",
    "export_superordinate_csvs",
    "update_global_summary_file",
    "save_checkpoint",
    "save_scenario_configuration",
    "save_method_configuration",
    "save_candidate_configuration",
]
