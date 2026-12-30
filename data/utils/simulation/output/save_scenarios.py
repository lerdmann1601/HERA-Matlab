"""
Scenario Grid CSV & 300 DPI Publication Configuration Table Export.

Exports the complete orthogonal experimental grid to CSV and renders an
executive 300 DPI publication table summarizing each benchmark suite's sweeps.

Author: Lukas von Erdmannsdorff
"""

from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from ..config import EFFECT_CALIBRATION


def save_scenario_configuration(
    scenarios: List[Dict[str, Any]],
    out_dir: Path,
    timestamp: str,
    graphics_dir: Optional[Path] = None
) -> Tuple[Path, Path]:
    """
    Saves experimental scenario definitions to CSV and renders a 300 DPI publication graphic.

    Syntax:
        csv_path, png_path = save_scenario_configuration(scenarios, out_dir, timestamp, graphics_dir=graphics_dir)

    Description:
        Exports the complete experimental grid to CSV and renders an executive 300 DPI
        publication table summarizing each benchmark suite's parameter sweeps.

    Parameters:
        scenarios (List[Dict[str, Any]]): List of scenario configuration dictionaries.
        out_dir (Path): Output directory for CSV table.
        timestamp (str): Execution timestamp string.
        graphics_dir (Optional[Path]): Directory for rendered publication graphic.

    Returns:
        Tuple[Path, Path]: Tuple of (csv_path, png_path).

    Author:
        Lukas von Erdmannsdorff
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / f"scenarios_{timestamp}.csv"
    df_sc = pd.DataFrame(scenarios)
    df_sc.to_csv(csv_path, index=False)

    # Generate Publication Figure of Scenario Grid in graphics_dir
    target_graphics_dir = Path(graphics_dir) if graphics_dir is not None else out_dir
    target_graphics_dir.mkdir(parents=True, exist_ok=True)
    png_path = target_graphics_dir / f"scenario_configuration_{timestamp}.png"

    if df_sc.empty or "Suite" not in df_sc.columns:
        fig, ax = plt.subplots(figsize=(10.0, 3.0), dpi=300)
        ax.axis("off")
        ax.text(0.5, 0.5, "No Experimental Scenarios Configured", ha="center", va="center", fontsize=12)
        fig.savefig(png_path, dpi=300, bbox_inches="tight")
        plt.close(fig)
        return csv_path, png_path

    suite_summary = []
    for suite_name, group in df_sc.groupby("Suite", sort=False):
        cands = sorted(group["Candidates"].unique().tolist())
        samples = sorted(group["SampleSize"].unique().tolist())
        noises = sorted(group["Noise"].unique().tolist())
        deltas = sorted(group["Delta"].unique().tolist())
        rhos = sorted(group["Correlation"].unique().tolist())

        cliffs_parts = []
        for d in deltas:
            calib = None
            for _, c_info in EFFECT_CALIBRATION.items():
                if abs(c_info["delta"] - d) < 1e-4:
                    calib = c_info
                    break
            if calib:
                cliffs_parts.append(f"d ≈ {calib['median_cliffs_d']:.2f} [{calib['cliffs_d_range']}]")
            else:
                cliffs_parts.append("N/A")

        # Format benchmark suite label with proper word spacing
        display_suite = str(suite_name).replace("Sensitivity", " Sensitivity").replace("  ", " ").strip()
        suite_summary.append({
            "Benchmark Suite": display_suite,
            "N Conditions": len(group),
            "Candidates (N)": ", ".join(map(str, cands)),
            "Sample Size (n)": ", ".join(map(str, samples)),
            r"Noise ($\sigma$, %)": ", ".join([f"{x:g}%" for x in noises]),
            r"Effect Size (Cliff's $d$ [Range])": ", ".join(cliffs_parts),
            r"Correlation ($\rho$)": ", ".join([f"{x:g}" for x in rhos])
        })
    df_summary = pd.DataFrame(suite_summary)

    fig, ax = plt.subplots(figsize=(16.5, 4.8), dpi=300)
    ax.axis("off")

    col_widths = [0.18, 0.08, 0.12, 0.12, 0.16, 0.24, 0.10]

    table = ax.table(
        cellText=df_summary.values,
        colLabels=df_summary.columns,
        colWidths=col_widths,
        cellLoc="center",
        loc="center"
    )
    table.auto_set_font_size(False)
    table.set_fontsize(9.5)
    table.scale(1.0, 2.0)

    # Style table header and cells
    for (row, col), cell in table.get_celld().items():
        cell.set_edgecolor("#CCCCCC")
        cell.set_linewidth(0.7)
        if row == 0:
            cell.set_facecolor("#2B3E50")  # Standard slate navy header
            cell.set_text_props(color="white", weight="bold")
        else:
            if row % 2 == 1:
                cell.set_facecolor("#F8F9FA")
            else:
                cell.set_facecolor("#FFFFFF")

    fig.suptitle(
        f"Experimental Benchmark Scenarios ({len(scenarios)} Conditions)",
        fontsize=13.0,
        fontweight="bold",
        y=0.92
    )
    plt.tight_layout()
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    plt.close(fig)

    return csv_path, png_path


__all__ = ["save_scenario_configuration"]
