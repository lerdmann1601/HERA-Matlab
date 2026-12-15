"""
HERA Simulation Publication Plotting Sub-package.

Provides modular, publication-grade visualizations and multi-page PDF reporting
for HERA methodological ground-truth validation (mirroring +HERA/+plot):
- config: Baseline constants fallback and canonical directory paths
- styles: Publication theme, Okabe-Ito colorblind palette, and method styling specs
- io: Dataset ingestion, candidate rank CSV discovery, and 300 DPI PNG export
- primitives: Reusable lineplot curves, external legends, and candidate-level panels
- overview: Master 8-panel benchmark validation overview (Figure 1)
- faceted: Faceted noise-sweep and sample-size sweep curves (Figures 2–6)
- sensitivity: Effect magnitude and inter-metric collinearity analyses (Figures 7–8)
- stress: Non-compensatory diagnostic stress test (Figure 9)
- stability: Candidate-level middle-field rank stability across scales (Figure 10)
- pooled: Pooled cross-condition distributions and marginal summaries (Figure 11)
- tables: Executive superordinate benchmark summary table graphic
- reports: Consolidated multi-page Global and Executive Summary PDF compilation

Author: Lukas von Erdmannsdorff
"""

from .config import (
    BASE_DIR,
    UTILS_DIR,
    DATA_DIR,
    RESULTS_FILE,
    SUMMARY_FILE,
    OUTPUT_DIR,
    DEFAULT_CANDIDATES,
    DEFAULT_SAMPLE_SIZE,
    DEFAULT_NOISE,
    DEFAULT_EFFECT,
    DEFAULT_CORRELATION,
    NUM_CANDIDATES_LIST,
    SUITE_CORE,
    SUITE_SAMPLE_SIZE,
    SUITE_EFFECT,
    SUITE_CORRELATION,
)
from .styles import (
    COLORS,
    METHOD_SPECS,
    TARGET_METHODS,
    TARGET_METHODS_WITH_ALIAS,
    DODGE_OFFSETS,
    BOXPLOT_STYLE,
    apply_publication_style,
)
from .io import (
    get_runs_per_point,
    save_figure,
    save_figure_dual,
    find_candidate_ranks_csv,
    load_data,
)
from .primitives import (
    plot_method_lines,
    add_external_legend,
    annotate_percentage_bars,
    plot_candidate_iqr_panel,
    plot_assigned_vs_true_rank_panel,
)
from .overview import plot_master_overview
from .faceted import (
    _filter_noise_sweep_baseline,
    plot_faceted_top_choice,
    plot_faceted_complete_rank,
    plot_faceted_rank_displacement,
    plot_faceted_regret,
    plot_faceted_false_superiority,
    plot_faceted_rank_correlation,
)
from .sensitivity import (
    plot_effect_sensitivity,
    plot_correlation_sensitivity,
)
from .stress import plot_compensatory_failure
from .stability import plot_candidate_rank_stability
from .pooled import (
    plot_pooled_core_distributions,
    plot_pooled_core_marginal_scales,
    plot_pooled_compensatory_stress,
    plot_pooled_sensitivity_summary,
)
from .tables import plot_superordinate_table_figure
from .reports import (
    generate_consolidated_pdf_reports,
    generate_global_summary_pdf,
)

__all__ = [
    "BASE_DIR",
    "UTILS_DIR",
    "DATA_DIR",
    "RESULTS_FILE",
    "SUMMARY_FILE",
    "OUTPUT_DIR",
    "DEFAULT_CANDIDATES",
    "DEFAULT_SAMPLE_SIZE",
    "DEFAULT_NOISE",
    "DEFAULT_EFFECT",
    "DEFAULT_CORRELATION",
    "NUM_CANDIDATES_LIST",
    "SUITE_CORE",
    "SUITE_SAMPLE_SIZE",
    "SUITE_EFFECT",
    "SUITE_CORRELATION",
    "COLORS",
    "METHOD_SPECS",
    "TARGET_METHODS",
    "TARGET_METHODS_WITH_ALIAS",
    "DODGE_OFFSETS",
    "BOXPLOT_STYLE",
    "apply_publication_style",
    "get_runs_per_point",
    "save_figure",
    "save_figure_dual",
    "find_candidate_ranks_csv",
    "load_data",
    "plot_method_lines",
    "add_external_legend",
    "annotate_percentage_bars",
    "plot_candidate_iqr_panel",
    "plot_assigned_vs_true_rank_panel",
    "plot_master_overview",
    "plot_faceted_top_choice",
    "plot_faceted_complete_rank",
    "plot_faceted_rank_displacement",
    "plot_faceted_regret",
    "plot_faceted_false_superiority",
    "plot_faceted_rank_correlation",
    "plot_effect_sensitivity",
    "plot_correlation_sensitivity",
    "plot_compensatory_failure",
    "plot_candidate_rank_stability",
    "plot_pooled_core_distributions",
    "plot_pooled_core_marginal_scales",
    "plot_pooled_compensatory_stress",
    "plot_pooled_sensitivity_summary",
    "plot_superordinate_table_figure",
    "generate_consolidated_pdf_reports",
    "generate_global_summary_pdf",
]
