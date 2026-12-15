"""
Reporting, Statistical Aggregation & FAIR Publication Graphics Facade.

Delegates streaming CSV export, checkpointing, statistical aggregation
(matching calc_pooled_csv.m), and 300 DPI configuration table rendering to the
modular `simulation.output` sub-package (mirroring `+HERA/generate_output.m`
and `+HERA/+output`) while preserving 100% backwards compatibility for all
existing callers and unit tests.

Author: Lukas von Erdmannsdorff
"""

import sys
from pathlib import Path

# Import modular output components cleanly for both package and direct script execution
if __package__:
    from .output import (
        append_results_to_csv,
        compute_aggregate_summary,
        compute_benchmark_summary,
        compute_superordinate_summary,
        compute_detailed_pooled_statistics,
        compute_pooled_summary,
        export_summary_csvs,
        export_superordinate_csvs,
        update_global_summary_file,
        save_checkpoint,
        save_scenario_configuration,
        save_method_configuration,
        save_candidate_configuration,
    )
    from .output.stats import (
        _compute_binary_rate_stats,
        _compute_ordinal_stats,
        _resolve_available_methods,
        _populate_group_metrics,
    )
else:
    _PACKAGE_DIR = Path(__file__).parent.resolve()
    _UTILS_DIR = _PACKAGE_DIR.parent.resolve()
    if str(_UTILS_DIR) not in sys.path:
        sys.path.insert(0, str(_UTILS_DIR))
    try:
        from simulation.output import (
            append_results_to_csv,
            compute_aggregate_summary,
            compute_benchmark_summary,
            compute_superordinate_summary,
            compute_detailed_pooled_statistics,
            compute_pooled_summary,
            export_summary_csvs,
            export_superordinate_csvs,
            update_global_summary_file,
            save_checkpoint,
            save_scenario_configuration,
            save_method_configuration,
            save_candidate_configuration,
        )
        from simulation.output.stats import (
            _compute_binary_rate_stats,
            _compute_ordinal_stats,
            _resolve_available_methods,
            _populate_group_metrics,
        )
    except ModuleNotFoundError as exc:
        if exc.name not in ("simulation", "simulation.output", "simulation.output.stats"):
            raise
        from output import (
            append_results_to_csv,
            compute_aggregate_summary,
            compute_benchmark_summary,
            compute_superordinate_summary,
            compute_detailed_pooled_statistics,
            compute_pooled_summary,
            export_summary_csvs,
            export_superordinate_csvs,
            update_global_summary_file,
            save_checkpoint,
            save_scenario_configuration,
            save_method_configuration,
            save_candidate_configuration,
        )
        from output.stats import (
            _compute_binary_rate_stats,
            _compute_ordinal_stats,
            _resolve_available_methods,
            _populate_group_metrics,
        )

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
