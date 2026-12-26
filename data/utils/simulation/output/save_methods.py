"""
Method Parameters CSV & 300 DPI Publication Specification Table Export.

Exports the active algorithmic parameter specifications for HERA, TOPSIS,
Borda Count, and Wilcoxon-Copeland to CSV and renders a color-coded 300 DPI
publication table graphic.

Author: Lukas von Erdmannsdorff
"""

from pathlib import Path
from typing import Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from .. import config as _sim_config


def save_method_configuration(
    out_dir: Path,
    timestamp: str,
    graphics_dir: Optional[Path] = None
) -> Tuple[Path, Path]:
    """
    Saves streamlined method parameters to CSV and renders a 300 DPI publication graphic.

    Syntax:
        csv_path, png_path = save_method_configuration(out_dir, timestamp, graphics_dir=graphics_dir)

    Description:
        Provides an essential summary of algorithmic specifications and calibration parameters
        for HERA, TOPSIS, Borda Count, and Wilcoxon-Copeland, exporting both CSV and high-res graphic.

    Parameters:
        out_dir (Path): Output directory for CSV table.
        timestamp (str): Execution timestamp string.
        graphics_dir (Optional[Path]): Directory for rendered publication graphic.

    Returns:
        Tuple[Path, Path]: Tuple of (csv_path, png_path).

    Author:
        Lukas von Erdmannsdorff
    """
    active_hera_cfg = _sim_config.HERA_CONFIG
    b_thr = int(active_hera_cfg.get("manual_B_thr", 2000))
    raw_mode = str(active_hera_cfg.get("ranking_mode", "M1_M2_M3"))
    if raw_mode == "M1_POOLED":
        hera_spec = "Non-Hierarchical Pooled Net-Wins (M1_POOLED)"
    else:
        mode_arrow = raw_mode.replace("_", " -> ")
        hera_spec = f"Sequential Hierarchical ({mode_arrow})"
    alpha_hera = float(active_hera_cfg.get("alpha", 0.05))
    w_str = ", ".join(f"{float(w):.2f}" for w in _sim_config.TOPSIS_WEIGHTS)

    records = [
        {
            "Framework": "HERA",
            "Core Parameters": f"Threshold Bootstrap\n(B = {b_thr})",
            "Specification / Baseline Setup": f"{hera_spec};\nHolm-Bonferroni FWER control (alpha = {alpha_hera:g})"
        },
        {
            "Framework": "TOPSIS",
            "Core Parameters": f"Criteria Weights:\nw = [{w_str}]",
            "Specification / Baseline Setup": "Vector Normalization; Euclidean distance to\nideal solutions; relative closeness ranking"
        },
        {
            "Framework": "Borda Count",
            "Core Parameters": "Positional Rank Sum\n(Equal weights across M1-M3)",
            "Specification / Baseline Setup": "Sum of individual metric ranks;\nconsensus ranking by lowest rank sum"
        },
        {
            "Framework": "Wilcoxon-Copeland",
            "Core Parameters": "Pairwise Tournament\n(Net wins minus losses)",
            "Specification / Baseline Setup": "Paired Wilcoxon test with step-down\nHolm-Bonferroni FWER control (alpha = 0.05)"
        }
    ]
    df_methods = pd.DataFrame(records)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / f"method_parameters_{timestamp}.csv"
    df_methods.to_csv(csv_path, index=False)

    # Render Publication Graphic in target_graphics_dir
    target_graphics_dir = Path(graphics_dir) if graphics_dir is not None else out_dir
    target_graphics_dir.mkdir(parents=True, exist_ok=True)
    png_path = target_graphics_dir / f"method_parameters_{timestamp}.png"

    fig, ax = plt.subplots(figsize=(11.5, 3.8), dpi=300)
    ax.axis("off")

    col_widths = [0.18, 0.32, 0.50]

    table = ax.table(
        cellText=df_methods.values,
        colLabels=df_methods.columns,
        colWidths=col_widths,
        cellLoc="left",
        loc="center"
    )
    table.auto_set_font_size(False)
    table.set_fontsize(9.5)
    table.scale(1.0, 2.1)

    # Color code method frameworks
    framework_colors = {
        "HERA": "#E8F0FE",               # Soft Blue tint
        "TOPSIS": "#FEF3E2",             # Soft Amber tint
        "Borda Count": "#E6F4EA",        # Soft Green tint
        "Wilcoxon-Copeland": "#F3E8FD"   # Soft Purple tint
    }

    for (row, col), cell in table.get_celld().items():
        cell.set_edgecolor("#CCCCCC")
        cell.set_linewidth(0.7)
        if row == 0:
            cell.set_facecolor("#2B3E50")
            cell.set_text_props(color="white", weight="bold", fontsize=9.5)
        else:
            fw = df_methods.iloc[row - 1]["Framework"]
            cell.set_facecolor(framework_colors.get(fw, "#FFFFFF"))

    fig.suptitle(
        "Benchmark Method Specifications",
        fontsize=13.0,
        fontweight="bold",
        y=0.94
    )
    plt.tight_layout()
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    plt.close(fig)

    return csv_path, png_path


__all__ = ["save_method_configuration"]
