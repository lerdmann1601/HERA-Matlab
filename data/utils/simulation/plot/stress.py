"""
Non-Compensatory Diagnostic Stress Test Figure (Figure 9).

Evaluates candidate ranking protection under deliberate gatekeeper metric
defect injection across noise levels.

Author: Lukas von Erdmannsdorff
"""

from pathlib import Path
from typing import Optional

import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, PercentFormatter
import pandas as pd

from .config import (
    DEFAULT_CANDIDATES,
    DEFAULT_CORRELATION,
    DEFAULT_EFFECT,
    DEFAULT_SAMPLE_SIZE,
)
from .io import get_runs_per_point, save_figure_dual
from .primitives import add_external_legend, plot_method_lines


def plot_compensatory_failure(
    df: pd.DataFrame,
    output_path: Path,
    pdf_path: Optional[Path] = None
) -> None:
    """
    Plots Compensatory Pathology Stress Test (Protection vs. MCDM Failure).

    Syntax:
        plot_compensatory_failure(df, output_path, pdf_path)

    Description:
        Evaluates candidate ranking behavior under deliberate metric defect injection
        (non-compensatory stress test). Specifically contrasts safe model recovery
        (C1 as Rank 1), compensatory failure rate (selection of flawed model C_N into
        the upper half despite critical failure on a gatekeeper metric), and rank displacement.

    Parameters:
        df (pd.DataFrame): Simulation trial dataset containing compensatory benchmark records.
        output_path (Path): Destination filesystem path for the output PNG graphic.
        pdf_path (Optional[Path]): Optional destination path for standalone vector PDF.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    if "Suite" not in df.columns or not any(df["Suite"].astype(str).str.contains("Compensatory", case=False)):
        print("    [Notice] No Compensatory suite present in dataset. Skipped Compensatory plot.")
        return

    # Subset to Compensatory suite first so ref_N and EffectMagnitude (e.g., N=11 or "Fixed") are resolved within it.
    df_comp = df[df["Suite"].astype(str).str.contains("Compensatory", case=False)]
    if df_comp.empty or "Candidates" not in df_comp.columns or df_comp["Candidates"].dropna().empty:
        print("    [Notice] Compensatory data subset not present. Skipped Compensatory plot.")
        return

    ref_N = DEFAULT_CANDIDATES if DEFAULT_CANDIDATES in df_comp["Candidates"].values else df_comp["Candidates"].dropna().iloc[0]
    sub = df_comp[
        (df_comp["Candidates"] == ref_N) &
        (df_comp["SampleSize"] == DEFAULT_SAMPLE_SIZE) &
        (df_comp["Correlation"] == DEFAULT_CORRELATION)
    ]
    if DEFAULT_EFFECT in sub["EffectMagnitude"].values:
        sub = sub[sub["EffectMagnitude"] == DEFAULT_EFFECT]
    if sub.empty:
        sub = df_comp[df_comp["Candidates"] == ref_N]
    if sub.empty:
        print("    [Notice] Compensatory data subset not present. Skipped Compensatory plot.")
        return

    ref_N = int(sub["Candidates"].dropna().iloc[0]) if "Candidates" in sub.columns else 11

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.0))

    # Panel 1: Top-Choice Recovery Rate (Recovery of True Safe Model C1)
    ax = axes[0]
    plot_method_lines(ax, sub, "Noise", "TopChoice")
    ax.set_title(r"(A) Safe Model Recovery ($\mathbf{C_1}$ as Rank 1)", fontweight="bold", loc="left")
    ax.set_xlabel(r"Noise Level ($\sigma$, %)")
    ax.set_ylabel("Top-Choice Recovery (Mean [95% CI], %)")
    ax.tick_params(labelleft=True)
    ax.set_ylim(-0.02, 1.05)
    ax.yaxis.set_major_locator(MultipleLocator(0.20))
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    if ax.get_legend():
        ax.get_legend().remove()

    # Panel 2: Compensatory Error Rate (selection of Flawed Model C_N in top half)
    ax = axes[1]
    plot_method_lines(ax, sub, "Noise", "CompensatoryError")
    ax.set_title(r"(B) Compensatory Failure Rate ($\mathbf{C}_{\mathbf{flawed}}$ in Top Half)", fontweight="bold", loc="left")
    ax.set_xlabel(r"Noise Level ($\sigma$, %)")
    ax.set_ylabel("Compensatory Failure (Mean [95% CI], %)")
    ax.tick_params(labelleft=True)
    ax.set_ylim(-0.02, 1.05)
    ax.yaxis.set_major_locator(MultipleLocator(0.20))
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    if ax.get_legend():
        ax.get_legend().remove()

    # Panel 3: Mean Rank Displacement (|Rank - TrueRank|)
    ax = axes[2]
    y_metric = "RankDisplacement" if "RankDisplacement" in sub.columns else "KendallTau"
    y_title = r"(C) Mean Rank Displacement ($\mathbf{|Rank - TrueRank|}$)" if y_metric == "RankDisplacement" else r"(C) Kendall's $\boldsymbol{\tau}$"
    y_label = "Rank Displacement (Mean [95% CI])" if y_metric == "RankDisplacement" else r"Kendall's $\tau$ (Mean [95% CI])"
    plot_method_lines(ax, sub, "Noise", y_metric)
    ax.set_title(y_title, fontweight="bold", loc="left")
    ax.set_xlabel(r"Noise Level ($\sigma$, %)")
    ax.set_ylabel(y_label)
    ax.tick_params(labelleft=True)
    if y_metric == "RankDisplacement":
        ax.set_ylim(-0.05, 3.2)
        ax.yaxis.set_major_locator(MultipleLocator(0.5))
    if ax.get_legend():
        ax.get_legend().remove()

    add_external_legend(fig, axes[0], ncol=4, y_pos=-0.06)
    K = get_runs_per_point(sub)
    fig.suptitle("Non-Compensatory Stress Test", fontweight="bold", fontsize=13.0, y=0.985)
    fig.text(
        0.5, 0.925,
        rf"$\mathbf{{N = {ref_N}}}$, $\mathbf{{n = 50}}$, $\boldsymbol{{\rho = 0.0}}$, $\mathbf{{K = {K}}}$ runs per point",
        ha="center", va="top", fontsize=11.5, fontweight="bold", color="#222222"
    )
    plt.tight_layout(rect=[0, 0.06, 1, 0.86])
    save_figure_dual(fig, output_path, pdf_path)
    plt.close(fig)


__all__ = ["plot_compensatory_failure"]
