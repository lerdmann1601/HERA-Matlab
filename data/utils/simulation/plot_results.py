"""
Plotting Suite Orchestrator for HERA Methodological Ground-Truth Validation.

Reads Monte Carlo benchmark results and orchestrates the modular publication
visualization sub-package (`simulation.plot`, mirroring `+HERA/+plot` and
`+HERA/generate_plots.m`) to generate color-blind compliant visualizations
comparing HERA against standard Multi-Criteria Decision Making (MCDM) baselines
(TOPSIS, Borda Count, Wilcoxon-Copeland).

Visualizations generated in <data_folder>/Simulation_Output_<timestamp>/Graphics/:
1. validation_overview_<timestamp>.png      : Master 8-panel publication overview.
2. top_choice_recovery_vs_noise_<ts>.png    : Top-choice recovery rates faceted across candidate scale (N=10, 12, 14).
3. complete_rank_recovery_vs_noise_<ts>.png : Complete-rank recovery rates faceted across candidate scale.
4. rank_displacement_vs_noise_<ts>.png      : Mean rank displacement across noise levels.
5. false_superiority_vs_noise_<ts>.png      : Pairwise false superiority rates across noise levels and candidate scales.
6. rank_correlation_vs_sample_<ts>.png      : Kendall's Tau and Spearman's Rho rank correlation vs sample size.
7. effect_magnitude_sensitivity_<ts>.png    : Assigned Rank vs Ground Truth across Small, Medium, and Large effects.
8. correlation_sensitivity_<ts>.png         : Robustness under inter-metric collinearity (rho = 0.0 vs rho = 0.5).
9. compensatory_failure_vs_noise_<ts>.png   : Non-compensatory diagnostic stress test failure rates.
10. candidate_rank_stability_<ts>.png       : Candidate-level middle-field rank stability across scales.
11. pooled_core_distributions_<ts>.png      : Pooled non-parametric distributions across core conditions.

All plots are rendered at 300 DPI using the Wong/Okabe-Ito colorblind palette
with distinct marker shapes and linestyles to ensure accessibility in print and digital media.

Usage:
    python3 plot_results.py [target] [-o GRAPHICS_DIR] [-r REPORTS_DIR]

Author: Lukas von Erdmannsdorff
"""

import argparse
import os
import re
import sys
from datetime import datetime
from pathlib import Path
from typing import Optional, Tuple

import pandas as pd

# Import modular plotting components cleanly for both package and direct script execution
if __package__:
    from .plot import (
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
        COLORS,
        METHOD_SPECS,
        get_runs_per_point,
        save_figure,
        save_figure_dual,
        load_data,
        plot_method_lines,
        add_external_legend,
        plot_master_overview,
        plot_faceted_top_choice,
        plot_faceted_complete_rank,
        plot_faceted_rank_displacement,
        plot_faceted_regret,
        plot_faceted_false_superiority,
        plot_faceted_rank_correlation,
        plot_effect_sensitivity,
        plot_correlation_sensitivity,
        plot_compensatory_failure,
        plot_candidate_rank_stability,
        plot_pooled_core_distributions,
        plot_pooled_core_marginal_scales,
        plot_pooled_compensatory_stress,
        plot_pooled_sensitivity_summary,
        plot_superordinate_table_figure,
        generate_consolidated_pdf_reports,
        generate_global_summary_pdf,
    )
    from .plot.faceted import _filter_noise_sweep_baseline
else:
    _PACKAGE_DIR = Path(__file__).parent.resolve()
    _UTILS_DIR = _PACKAGE_DIR.parent.resolve()
    if str(_UTILS_DIR) not in sys.path:
        sys.path.insert(0, str(_UTILS_DIR))
    try:
        from simulation.plot import (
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
            COLORS,
            METHOD_SPECS,
            get_runs_per_point,
            save_figure,
            save_figure_dual,
            load_data,
            plot_method_lines,
            add_external_legend,
            plot_master_overview,
            plot_faceted_top_choice,
            plot_faceted_complete_rank,
            plot_faceted_rank_displacement,
            plot_faceted_regret,
            plot_faceted_false_superiority,
            plot_faceted_rank_correlation,
            plot_effect_sensitivity,
            plot_correlation_sensitivity,
            plot_compensatory_failure,
            plot_candidate_rank_stability,
            plot_pooled_core_distributions,
            plot_pooled_core_marginal_scales,
            plot_pooled_compensatory_stress,
            plot_pooled_sensitivity_summary,
            plot_superordinate_table_figure,
            generate_consolidated_pdf_reports,
            generate_global_summary_pdf,
        )
        from simulation.plot.faceted import _filter_noise_sweep_baseline
    except ModuleNotFoundError as exc:
        if exc.name not in ("simulation", "simulation.plot", "simulation.plot.faceted"):
            raise
        from plot import (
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
            COLORS,
            METHOD_SPECS,
            get_runs_per_point,
            save_figure,
            save_figure_dual,
            load_data,
            plot_method_lines,
            add_external_legend,
            plot_master_overview,
            plot_faceted_top_choice,
            plot_faceted_complete_rank,
            plot_faceted_rank_displacement,
            plot_faceted_regret,
            plot_faceted_false_superiority,
            plot_faceted_rank_correlation,
            plot_effect_sensitivity,
            plot_correlation_sensitivity,
            plot_compensatory_failure,
            plot_candidate_rank_stability,
            plot_pooled_core_distributions,
            plot_pooled_core_marginal_scales,
            plot_pooled_compensatory_stress,
            plot_pooled_sensitivity_summary,
            plot_superordinate_table_figure,
            generate_consolidated_pdf_reports,
            generate_global_summary_pdf,
        )
        from plot.faceted import _filter_noise_sweep_baseline

# Re-export public plotting API for 100% backwards compatibility
__all__ = [
    "COLORS",
    "METHOD_SPECS",
    "get_runs_per_point",
    "plot_method_lines",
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
    "generate_global_summary_pdf",
    "generate_all_plots",
    "main"
]


def generate_all_plots(
    results_file: Optional[Path] = None,
    summary_file: Optional[Path] = None,
    graphics_dir: Optional[Path] = None,
    reports_dir: Optional[Path] = None,
    output_dir: Optional[Path] = None,
    timestamp: Optional[str] = None
) -> Tuple[Path, Path]:
    """
    Generates all publication figures and compiles consolidated PDF reports.

    Syntax:
        graphics_dir, reports_dir = generate_all_plots(results_file, summary_file, graphics_dir, reports_dir, output_dir, timestamp)

    Description:
        Coordinates the complete visualization and reporting pipeline:
          - Ingests raw simulation and rank distribution records.
          - Generates publication graphics (PNG, 300 DPI) with timestamp suffixes.
          - Compiles multi-page Master Global Summary and Executive Summary PDF reports.
          - Mirrors the Master PDF report to the root run directory for rapid access.

    Parameters:
        results_file (Optional[Path]): Path to simulation_results.csv.
        summary_file (Optional[Path]): Path to global_summary.csv.
        graphics_dir (Optional[Path]): Output directory for PNG figures.
        reports_dir (Optional[Path]): Output directory for consolidated PDF reports.
        output_dir (Optional[Path]): Legacy alias for graphics directory.
        timestamp (Optional[str]): Optional custom timestamp identifier.

    Returns:
        Tuple[Path, Path]: Tuple of (graphics_dir, reports_dir).

    Author:
        Lukas von Erdmannsdorff
    """
    print("[Visualization] Commencing generation of publication plots...")
    df_raw, _ = load_data(results_file, summary_file)
    res_path = Path(results_file) if results_file is not None else RESULTS_FILE
    if not res_path.exists():
        candidates = sorted(DATA_DIR.glob("Simulation_Output_*/CSVs/simulation_results*.csv"))
        if not candidates:
            candidates = sorted(DATA_DIR.glob("Simulation_Output_*/simulation_results*.csv"))
        if candidates:
            res_path = candidates[-1]

    # Resolve root run_dir
    if res_path.exists():
        run_dir = res_path.parent.parent if res_path.parent.name == "CSVs" else res_path.parent
    elif output_dir is not None:
        run_dir = output_dir.parent
    else:
        run_dir = DATA_DIR

    # Detect or extract timestamp BEFORE resolving candidate_ranks so matched timestamps stay paired.
    if timestamp is None:
        ts_match = re.search(r"(\d{8}_\d{6})", res_path.name)
        if not ts_match and hasattr(run_dir, "name"):
            ts_match = re.search(r"(\d{8}_\d{6})", run_dir.name)
        timestamp = ts_match.group(1) if ts_match else datetime.now().strftime("%Y%m%d_%H%M%S")

    # Resolve candidate_ranks once using consistent priority (timestamp-matched first, then latest non-empty).
    cand_csv = None
    for s_dir in [res_path.parent, run_dir / "CSVs", res_path.parent.parent / "CSVs", run_dir]:
        if not s_dir.exists():
            continue
        ts_cand = s_dir / f"candidate_ranks_{timestamp}.csv"
        if ts_cand.exists() and os.path.getsize(ts_cand) > 0:
            cand_csv = ts_cand
            break
        for c in reversed(sorted(s_dir.glob("candidate_ranks*.csv"))):
            if c.exists() and os.path.getsize(c) > 0:
                cand_csv = c
                break
        if cand_csv is not None:
            break

    df_ranks = None
    if cand_csv is not None:
        try:
            df_ranks = pd.read_csv(cand_csv)
        except Exception:
            df_ranks = None

    # Resolve graphics_dir (default: run_dir / "Graphics")
    if graphics_dir is None:
        if output_dir is not None:
            graphics_dir = output_dir
        else:
            graphics_dir = run_dir / "Graphics"
    graphics_dir.mkdir(parents=True, exist_ok=True)

    # Resolve reports_dir (default: run_dir / "Reports")
    if reports_dir is None:
        reports_dir = run_dir / "Reports"
    reports_dir.mkdir(parents=True, exist_ok=True)

    # --- Generate Publication Figures (PNG only, 300 DPI, with timestamp suffix) ---
    print(" -> Generating: Validation Overview 8-Panel Benchmark...")
    f1_path = graphics_dir / f"validation_overview_{timestamp}.png"
    plot_master_overview(df_raw, f1_path, df_ranks=df_ranks)

    print(" -> Generating: Faceted Top-Choice Recovery Across Candidate Scales...")
    f2_path = graphics_dir / f"top_choice_recovery_vs_noise_{timestamp}.png"
    plot_faceted_top_choice(df_raw, f2_path)

    print(" -> Generating: Faceted Complete-Rank Recovery Across Candidate Scales...")
    f3_path = graphics_dir / f"complete_rank_recovery_vs_noise_{timestamp}.png"
    plot_faceted_complete_rank(df_raw, f3_path)

    print(" -> Generating: Faceted Rank Displacement Across Candidate Scales...")
    f4_path = graphics_dir / f"rank_displacement_vs_noise_{timestamp}.png"
    plot_faceted_rank_displacement(df_raw, f4_path)

    print(" -> Generating: Faceted False Superiority Rate Across Candidate Scales...")
    f5_path = graphics_dir / f"false_superiority_vs_noise_{timestamp}.png"
    plot_faceted_false_superiority(df_raw, f5_path)

    print(" -> Generating: Faceted Rank Correlation vs. Cohort Sample Size...")
    f6_path = graphics_dir / f"rank_correlation_vs_sample_{timestamp}.png"
    plot_faceted_rank_correlation(df_raw, f6_path)

    print(" -> Generating: Effect Size Sensitivity Benchmark...")
    f7_path = graphics_dir / f"effect_magnitude_sensitivity_{timestamp}.png"
    plot_effect_sensitivity(df_raw, f7_path, rank_data_path=cand_csv)

    print(" -> Generating: Inter-Metric Collinearity Sensitivity Benchmark...")
    f8_path = graphics_dir / f"correlation_sensitivity_{timestamp}.png"
    plot_correlation_sensitivity(df_raw, f8_path, rank_data_path=cand_csv)

    # Compensatory Diagnostic Stress Test (only if Compensatory suite present in dataset)
    if "Suite" in df_raw.columns and any(df_raw["Suite"].astype(str).str.contains("Compensatory", case=False)):
        print(" -> Generating: Compensatory Diagnostic Stress Test...")
        f9_path = graphics_dir / f"compensatory_failure_vs_noise_{timestamp}.png"
        plot_compensatory_failure(df_raw, f9_path)

    print(" -> Generating: Candidate-Level Rank Stability Across Scales...")
    f10_path = graphics_dir / f"candidate_rank_stability_{timestamp}.png"
    plot_candidate_rank_stability(f10_path, cand_csv)

    print(" -> Generating: Pooled Distribution...")
    f11_path = graphics_dir / f"pooled_core_distributions_{timestamp}.png"
    plot_pooled_core_distributions(df_raw, f11_path, df_ranks=df_ranks)

    # --- Compile Consolidated Multi-Page PDF Reports ---
    pdf_master: Optional[Path] = None
    pdf_ok = False
    try:
        pdf_master, _ = generate_consolidated_pdf_reports(
            run_dir=run_dir,
            graphics_dir=graphics_dir,
            reports_dir=reports_dir,
            timestamp=timestamp
        )
        pdf_ok = True
    except Exception as e:
        print(f"    [Warning] Could not compile consolidated summary PDF: {e}")

    print(f"[Success] All publication figures generated in: {graphics_dir}")
    if pdf_ok and pdf_master is not None:
        print(f"[Success] Master global summary PDF generated in: {pdf_master}")
        print(f"[Success] Focused executive summary PDF generated in: {reports_dir}")
    return graphics_dir, reports_dir


def main() -> None:
    """
    CLI entry point for publication visualization and report generation.

    Syntax:
        main()

    Description:
        Parses command-line arguments, locates the target simulation run,
        and invokes generate_all_plots with custom or default output directories.

    Author:
        Lukas von Erdmannsdorff
    """
    parser = argparse.ArgumentParser(
        description="Generate publication plots and multi-page PDF reports from simulation results."
    )
    parser.add_argument(
        "target",
        nargs="?",
        default=None,
        help="Optional path to a simulation directory (e.g. Simulation_Output_*) or a simulation_results_*.csv file."
    )
    parser.add_argument(
        "-o", "--output", "--graphics-dir",
        dest="graphics_dir",
        default=None,
        help="Custom output directory for generated graphics (default: Graphics/ inside simulation folder)"
    )
    parser.add_argument(
        "-r", "--reports-dir",
        dest="reports_dir",
        default=None,
        help="Custom output directory for consolidated PDF reports (default: Reports/ inside simulation folder)"
    )
    args = parser.parse_args()

    latest_res = None
    run_dir = None

    if args.target:
        target_path = Path(args.target).expanduser().resolve()
        if target_path.is_dir():
            run_dir = target_path
            res_candidates = sorted(run_dir.glob("CSVs/simulation_results*.csv")) or sorted(run_dir.glob("simulation_results*.csv"))
            if res_candidates:
                latest_res = res_candidates[-1]
        elif target_path.is_file():
            latest_res = target_path
            run_dir = latest_res.parent.parent if latest_res.parent.name == "CSVs" else latest_res.parent
        # Fail fast when an explicit target was provided but contains no results CSV (never silently plot an unrelated run).
        if not latest_res:
            raise FileNotFoundError(f"No simulation_results*.csv found for explicit target: {args.target}")

    # Auto-discover latest Simulation_Output_* directory only when no explicit target was supplied
    if not latest_res:
        candidates = sorted(DATA_DIR.glob("Simulation_Output_*/CSVs/simulation_results*.csv"))
        if not candidates:
            candidates = sorted(DATA_DIR.glob("Simulation_Output_*/simulation_results*.csv"))
        if candidates:
            latest_res = candidates[-1]
            run_dir = latest_res.parent.parent if latest_res.parent.name == "CSVs" else latest_res.parent

    if latest_res and run_dir:
        # Detect timestamp
        ts_match = re.search(r"(\d{8}_\d{6})", latest_res.name)
        if not ts_match and hasattr(run_dir, "name"):
            ts_match = re.search(r"(\d{8}_\d{6})", run_dir.name)
        timestamp = ts_match.group(1) if ts_match else None

        latest_sum = None
        for s_dir in [run_dir / "CSVs", run_dir]:
            if s_dir.exists():
                if timestamp:
                    ts_sum = s_dir / f"global_summary_{timestamp}.csv"
                    if ts_sum.exists():
                        latest_sum = ts_sum
                        break
                sums = sorted(s_dir.glob("global_summary*.csv"))
                if sums:
                    latest_sum = sums[-1]
                    break

        graphics_dir = Path(args.graphics_dir).expanduser().resolve() if args.graphics_dir else run_dir / "Graphics"
        reports_dir = Path(args.reports_dir).expanduser().resolve() if args.reports_dir else run_dir / "Reports"

        generate_all_plots(
            results_file=latest_res,
            summary_file=latest_sum,
            graphics_dir=graphics_dir,
            reports_dir=reports_dir,
            timestamp=timestamp
        )
    else:
        graphics_dir = Path(args.graphics_dir).expanduser().resolve() if args.graphics_dir else None
        reports_dir = Path(args.reports_dir).expanduser().resolve() if args.reports_dir else None
        generate_all_plots(graphics_dir=graphics_dir, reports_dir=reports_dir)


if __name__ == "__main__":
    main()
