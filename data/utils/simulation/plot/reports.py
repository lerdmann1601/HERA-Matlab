"""
Consolidated Multi-Page Publication PDF Report Compilation.

Assembles generated 300 DPI publication PNG figures into structured multi-page
PDF reports (Global_Summary_<timestamp>.pdf and Executive_Summary_<timestamp>.pdf).

Author: Lukas von Erdmannsdorff
"""

import os
from pathlib import Path
from typing import Optional, Tuple

from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import pandas as pd


def _append_image_to_pdf(pdf: PdfPages, img_path: Path) -> None:
    """Loads a PNG figure, calculates aspect-ratio scaling, and appends it to a PDF report.

    Syntax:
        _append_image_to_pdf(pdf, img_path)

    Description:
        Reads a non-empty PNG graphic from disk, scales the canvas height proportionally
        to the image aspect ratio at a fixed 12-inch width (clamped to [5, 14] inches),
        and writes the page to the open PdfPages stream at 300 DPI.

    Parameters:
        pdf (PdfPages): Active Matplotlib PdfPages destination object.
        img_path (Path): Filesystem path to the PNG graphic to append.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    if not img_path.exists() or os.path.getsize(img_path) == 0:
        return
    fig: Optional[plt.Figure] = None
    try:
        img = mpimg.imread(str(img_path))
        h, w = img.shape[0], img.shape[1]
        aspect = w / max(1, h)
        fig_w = 12.0
        fig_h = max(5.0, min(14.0, fig_w / aspect))
        fig, ax = plt.subplots(figsize=(fig_w, fig_h))
        ax.imshow(img)
        ax.axis("off")
        plt.tight_layout(pad=0.15)
        pdf.savefig(fig, dpi=300, bbox_inches="tight")
    except Exception as e:
        print(f"    [Warning] Could not append image {img_path.name} to PDF: {e}")
    finally:
        if fig is not None:
            plt.close(fig)


def _find_figure_image(
    name_pattern: str,
    graphics_dir: Path,
    run_dir: Path,
    timestamp: str
) -> Optional[Path]:
    """Discovers the active figure image path across candidate directories by timestamp or glob pattern.

    Syntax:
        img_path = _find_figure_image(name_pattern, graphics_dir, run_dir, timestamp)

    Description:
        Searches graphics_dir, run_dir, and run_dir/CSVs in priority order for an exact
        timestamped PNG match, falling back to the latest wildcard-timestamped match or
        an untimestamped PNG file.

    Parameters:
        name_pattern (str): Base filename prefix (e.g., 'validation_overview').
        graphics_dir (Path): Primary Graphics output directory.
        run_dir (Path): Root directory of the simulation run.
        timestamp (str): Execution timestamp string (YYYYMMDD_HHMMSS).

    Returns:
        Optional[Path]: Resolved path to the matching non-empty PNG, or None.

    Author:
        Lukas von Erdmannsdorff
    """
    for search_folder in [graphics_dir, run_dir, run_dir / "CSVs"]:
        if search_folder.exists():
            direct = search_folder / f"{name_pattern}_{timestamp}.png"
            if direct.exists() and os.path.getsize(direct) > 0:
                return direct
            # Only fall back to untimestamped PNGs when timestamp is provided (avoid pulling stale figures from other runs).
            if not timestamp:
                for cand in reversed(sorted(search_folder.glob(f"{name_pattern}_*.png"))):
                    if cand.exists() and os.path.getsize(cand) > 0:
                        return cand
            simple = search_folder / f"{name_pattern}.png"
            if simple.exists() and os.path.getsize(simple) > 0:
                return simple
    return None


def generate_consolidated_pdf_reports(
    run_dir: Path,
    graphics_dir: Path,
    reports_dir: Path,
    timestamp: str
) -> Tuple[Path, Path]:
    """
    Compiles publication-grade multi-page PDF reports.

    Syntax:
        pdf_master, pdf_executive = generate_consolidated_pdf_reports(run_dir, graphics_dir, reports_dir, timestamp)

    Description:
        Assembles high-resolution publication PNG graphics into consolidated multi-page PDF reports:
          1. Global_Summary_<timestamp>.pdf:
             Master publication report bundling all primary figures in logical sequence.
             Mirrored to root run_dir for immediate top-level access.
          2. Executive_Summary_<timestamp>.pdf:
             Focused briefing report bundling key executive findings.

    Parameters:
        run_dir (Path): Root directory of the simulation run.
        graphics_dir (Path): Directory containing generated publication PNG figures.
        reports_dir (Path): Output directory for consolidated PDF reports.
        timestamp (str): Execution timestamp string (YYYYMMDD_HHMMSS).

    Returns:
        Tuple[Path, Path]: Tuple containing (master_pdf_path, executive_pdf_path).

    Author:
        Lukas von Erdmannsdorff
    """
    reports_dir.mkdir(parents=True, exist_ok=True)
    # Mirror Global_Summary into run_dir only for the default Reports/ layout; respect custom -r/--reports-dir without mutating run_dir.
    is_default_reports = reports_dir.resolve() == (run_dir / "Reports").resolve()
    pdf_master = (run_dir if is_default_reports else reports_dir) / f"Global_Summary_{timestamp}.pdf"
    pdf_executive = reports_dir / f"Executive_Summary_{timestamp}.pdf"

    # Remove any stale redundant duplicate in reports_dir if present
    stale_reports_pdf = reports_dir / f"Global_Summary_{timestamp}.pdf"
    if is_default_reports and stale_reports_pdf.exists() and stale_reports_pdf != pdf_master:
        try:
            stale_reports_pdf.unlink()
        except Exception:
            pass

    def find_fig(pattern: str) -> Optional[Path]:
        return _find_figure_image(pattern, graphics_dir, run_dir, timestamp)

    # Ordered list of publication graphics for master report
    master_figure_sequence = [
        find_fig("method_parameters"),
        find_fig("scenario_configuration"),
        find_fig("candidate_table"),
        find_fig("candidate_profiles"),
        find_fig("validation_overview"),
        find_fig("pooled_core_distributions"),
        find_fig("top_choice_recovery_vs_noise"),
        find_fig("complete_rank_recovery_vs_noise"),
        find_fig("rank_displacement_vs_noise"),
        find_fig("false_superiority_vs_noise"),
        find_fig("rank_correlation_vs_sample"),
        find_fig("effect_magnitude_sensitivity"),
        find_fig("correlation_sensitivity"),
    ]
    comp_img = find_fig("compensatory_failure_vs_noise")
    if comp_img:
        master_figure_sequence.append(comp_img)
    master_figure_sequence.extend([
        find_fig("candidate_rank_stability"),
    ])

    # --- 1. Compile Master Global Summary Report (skip empty 0-page PDFs) ---
    master_imgs = [Path(p) for p in master_figure_sequence if p and Path(p).exists()]
    if master_imgs:
        print(f" -> Compiling Master Global Summary PDF: {pdf_master.name}...")
        with PdfPages(pdf_master) as pdf_m:
            for img_path in master_imgs:
                _append_image_to_pdf(pdf_m, img_path)

    # --- 2. Compile Focused Executive Summary Report in reports_dir (skip empty 0-page PDFs) ---
    executive_sequence = [
        find_fig("validation_overview"),
        find_fig("pooled_core_distributions"),
        find_fig("candidate_rank_stability"),
        find_fig("effect_magnitude_sensitivity"),
        find_fig("correlation_sensitivity")
    ]
    if comp_img:
        executive_sequence.insert(3, comp_img)
    exec_imgs = [Path(p) for p in executive_sequence if p and Path(p).exists()]
    if exec_imgs:
        print(f" -> Compiling Focused Executive Summary PDF: {pdf_executive.name}...")
        with PdfPages(pdf_executive) as pdf_e:
            for img_path in exec_imgs:
                _append_image_to_pdf(pdf_e, img_path)

    return pdf_master, pdf_executive


def generate_global_summary_pdf(
    run_dir: Path,
    plots_dir: Path,
    df_raw: pd.DataFrame,
    timestamp: str,
    output_pdf: Optional[Path] = None
) -> Tuple[Path, Path]:
    """
    Backwards-compatibility wrapper routing to generate_consolidated_pdf_reports.

    Syntax:
        pdf_master, pdf_exec = generate_global_summary_pdf(run_dir, plots_dir, df_raw, timestamp, output_pdf)

    Description:
        Provides backwards-compatible interface for multi-page global summary PDF compilation,
        delegating directly to `generate_consolidated_pdf_reports`.

    Parameters:
        run_dir (Path): Root directory of the simulation run.
        plots_dir (Path): Directory containing generated graphics.
        df_raw (pd.DataFrame): Simulation raw results DataFrame.
        timestamp (str): Execution timestamp string.
        output_pdf (Optional[Path]): Optional explicit output PDF path (unused).

    Returns:
        Tuple[Path, Path]: Tuple of (master_pdf_path, executive_pdf_path).

    Author:
        Lukas von Erdmannsdorff
    """
    reports_dir = run_dir / "Reports" if (run_dir / "Reports").exists() else plots_dir
    return generate_consolidated_pdf_reports(
        run_dir=run_dir,
        graphics_dir=plots_dir,
        reports_dir=reports_dir,
        timestamp=timestamp
    )


__all__ = [
    "generate_consolidated_pdf_reports",
    "generate_global_summary_pdf",
]
