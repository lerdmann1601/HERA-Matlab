"""
Executive Superordinate Summary Table Graphic.

Renders the formatted executive benchmark summary table summarizing Grand Pooled
statistics, structural margins, and sensitivity suites as a 300 DPI figure.

Author: Lukas von Erdmannsdorff
"""

from pathlib import Path
from typing import Optional

import matplotlib.pyplot as plt
import pandas as pd

from .io import save_figure_dual


def plot_superordinate_table_figure(
    df_super: pd.DataFrame,
    output_path: Optional[Path] = None,
    pdf_path: Optional[Path] = None
) -> Optional[plt.Figure]:
    """
    Renders the executive superordinate summary table as a publication graphic.

    Syntax:
        fig = plot_superordinate_table_figure(df_super, output_path, pdf_path)

    Description:
        Formats and renders the executive summary table summarizing Grand Pooled
        benchmarks, structural margins, and sensitivity suites as a clean publication figure.

    Parameters:
        df_super (pd.DataFrame): Executive superordinate summary DataFrame.
        output_path (Optional[Path]): Optional destination filesystem path for PNG graphic.
        pdf_path (Optional[Path]): Optional destination path for standalone vector PDF.

    Returns:
        Optional[plt.Figure]: Rendered matplotlib Figure instance (closed before return).

    Author:
        Lukas von Erdmannsdorff
    """
    fig, ax = plt.subplots(figsize=(15.5, 10.5))
    ax.axis("off")
    fig.patch.set_facecolor("white")

    fig.suptitle("Superordinate Benchmark Summary", fontweight="bold", fontsize=13.5, y=0.985)
    fig.text(
        0.5, 0.955,
        "Grand Pooled Statistics, Structural Margins, and Sensitivity Suites (Median [IQR])",
        ha="center", va="top", fontsize=11.5, fontweight="bold", color="#222222"
    )

    if df_super.empty:
        ax.text(0.5, 0.5, "No Superordinate Summary Data Available", ha="center", va="center", fontsize=12)
        if output_path:
            save_figure_dual(fig, output_path, pdf_path)
        plt.close(fig)
        return fig

    # Prepare formatted display table
    display_rows = []
    headers = [
        "Superordinate Scenario", "Method", "N",
        "Top-Choice (%)", "Total Rank (%)", "Kendall τ",
        "False Sup. (%)", "Rank Displ. (Ranks)", "Comp. Error (%)"
    ]

    for _, row in df_super.iterrows():
        # TopChoice: Rate (%) or Median [IQR]
        if "TopChoice_Rate (%)" in row and pd.notna(row["TopChoice_Rate (%)"]):
            tc_str = f"{row['TopChoice_Rate (%)']:.1f}%"
        elif "TopChoice_Median (%)" in row and pd.notna(row["TopChoice_Median (%)"]):
            tc_str = f"{row['TopChoice_Median (%)']:.1f} [{row['TopChoice_IQR (%)']:.1f}]"
        else:
            tc_str = "N/A"

        # CompleteRank: Rate (%) or Median [IQR]
        if "CompleteRank_Rate (%)" in row and pd.notna(row["CompleteRank_Rate (%)"]):
            cr_str = f"{row['CompleteRank_Rate (%)']:.1f}%"
        elif "CompleteRank_Median (%)" in row and pd.notna(row["CompleteRank_Median (%)"]):
            cr_str = f"{row['CompleteRank_Median (%)']:.1f} [{row['CompleteRank_IQR (%)']:.1f}]"
        else:
            cr_str = "N/A"

        tau_str = f"{row['KendallTau_Median']:.3f} [{row['KendallTau_IQR']:.3f}]" if "KendallTau_Median" in row and pd.notna(row["KendallTau_Median"]) else "N/A"
        fsr_str = f"{row['FalseSuperiority_Median (%)']:.2f} [{row['FalseSuperiority_IQR (%)']:.2f}]" if "FalseSuperiority_Median (%)" in row and pd.notna(row["FalseSuperiority_Median (%)"]) else "N/A"
        disp_str = (
            f"{row['RankDisplacement_Median (Ranks)']:.2f} [{row['RankDisplacement_IQR (Ranks)']:.2f}]"
            if "RankDisplacement_Median (Ranks)" in row and pd.notna(row["RankDisplacement_Median (Ranks)"])
            else "N/A"
        )

        # CompensatoryError: Rate (%) or Median [IQR]
        if "CompensatoryError_Rate (%)" in row and pd.notna(row["CompensatoryError_Rate (%)"]):
            cer_str = f"{row['CompensatoryError_Rate (%)']:.1f}%"
        elif "CompensatoryError_Median (%)" in row and pd.notna(row["CompensatoryError_Median (%)"]):
            cer_str = f"{row['CompensatoryError_Median (%)']:.1f} [{row['CompensatoryError_IQR (%)']:.1f}]"
        else:
            cer_str = "N/A"

        scen_name = row.get("Benchmark_Suite", row.get("Superordinate_Scenario", "Grand Pooled"))
        n_trials_val = row.get("N_Trials")
        n_trials_str = f"{int(n_trials_val)}" if pd.notna(n_trials_val) else "N/A"
        display_rows.append([
            str(scen_name),
            str(row.get("Method", "N/A")),
            n_trials_str,
            tc_str,
            cr_str,
            tau_str,
            fsr_str,
            disp_str,
            cer_str
        ])

    table = ax.table(
        cellText=display_rows,
        colLabels=headers,
        cellLoc="center",
        loc="center"
    )
    table.auto_set_font_size(False)
    table.set_fontsize(8.5)
    table.scale(1.0, 1.45)

    # Style header and alternating row colors
    for (r, c), cell in table.get_celld().items():
        if r == 0:
            cell.set_facecolor("#2B3E50")
            cell.set_text_props(color="white", fontweight="bold", fontsize=9.0)
            cell.set_height(0.042)
        else:
            if r % 2 == 1:
                cell.set_facecolor("#F8F9FA")
            else:
                cell.set_facecolor("white")
            cell.set_edgecolor("#E0E0E0")
            cell.set_linewidth(0.6)
            if c == 0:
                cell.set_text_props(ha="left")

    plt.tight_layout(rect=[0.02, 0.02, 0.98, 0.93])
    if output_path:
        save_figure_dual(fig, output_path, pdf_path)
    plt.close(fig)
    return fig


__all__ = ["plot_superordinate_table_figure"]
