"""
Sensitivity Benchmark Figures: Effect Size & Inter-Metric Collinearity (Figures 7–8).

Renders candidate-level rank dispersion (IQR) and observed vs. ground-truth rank
fidelity across standardized effect sizes (Small, Medium, Large) and inter-metric
correlation regimes (rho = 0.0 vs. rho = 0.5), with graceful summary-level barplot
fallbacks when candidate_ranks.csv is unavailable.

Author: Lukas von Erdmannsdorff
"""

from pathlib import Path
from typing import List, Optional

import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, PercentFormatter
import pandas as pd
import seaborn as sns

from .config import (
    DEFAULT_CANDIDATES,
    DEFAULT_CORRELATION,
    DEFAULT_EFFECT,
    DEFAULT_NOISE,
    DEFAULT_SAMPLE_SIZE,
)
from .io import find_candidate_ranks_csv, get_runs_per_point, save_figure_dual
from .primitives import (
    add_external_legend,
    plot_assigned_vs_true_rank_panel,
    plot_candidate_iqr_panel,
)
from .styles import COLORS


def _candidate_rank_search_bases(output_path: Path) -> List[Path]:
    """Returns run-local base directories searched for candidate_ranks CSVs (avoids cross-run DATA_DIR leakage)."""
    return [
        output_path.parent,
        output_path.parent.parent,
        output_path.parent.parent / "CSVs",
        output_path.parent / "CSVs",
    ]


def plot_effect_sensitivity(
    df: pd.DataFrame,
    output_path: Path,
    pdf_path: Optional[Path] = None,
    rank_data_path: Optional[Path] = None
) -> None:
    """Plots method robustness under Small, Medium, and Large Effect Magnitudes.

    Syntax:
        plot_effect_sensitivity(df, output_path, pdf_path=None, rank_data_path=None)

    Description:
        Generates a 6-panel publication figure (2 rows x 3 columns) visualizing:
          - Top Row (A1-A3): Candidate-Level Rank Dispersion (IQR = Q75 - Q25) across methods.
          - Bottom Row (B1-B3): Observed Assigned Rank (Median ± IQR) vs. Ground Truth along y = x.
        Panels evaluate performance across three standardized effect magnitude tiers:
          (1) Small Effect (Delta = 2.5%, Cliff's d ≈ 0.25 [0.20 – 0.30])
          (2) Medium Effect (Delta = 5.0%, Cliff's d ≈ 0.50 [0.45 – 0.60])
          (3) Large Effect (Delta = 8.0%, Cliff's d ≈ 0.80 [0.75 – 0.90])

    Parameters:
        df (pd.DataFrame): Raw Monte Carlo simulation results dataset.
        output_path (Path): Target file path for the 300 DPI PNG figure.
        pdf_path (Optional[Path]): Optional target path for vector PDF export.
        rank_data_path (Optional[Path]): Optional direct path to candidate_ranks.csv.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    if df.empty or "Candidates" not in df.columns or df["Candidates"].dropna().empty:
        print("    [Notice] Empty dataset or missing 'Candidates' column. Skipped Effect Sensitivity plot.")
        return
    df_noncomp = (
        df[~df["Suite"].astype(str).str.contains("Compensatory", case=False)]
        if "Suite" in df.columns else df
    )
    if df_noncomp.empty:
        print("    [Notice] No non-Compensatory data for Effect Sensitivity. Skipped.")
        return
    ref_N = DEFAULT_CANDIDATES if DEFAULT_CANDIDATES in df_noncomp["Candidates"].values else df_noncomp["Candidates"].dropna().iloc[0]

    # Search for latest candidate_ranks.csv / candidate_ranks_<timestamp>.csv within run directories only
    target_csv = find_candidate_ranks_csv(
        explicit_candidates=[rank_data_path] if rank_data_path else None,
        search_bases=_candidate_rank_search_bases(output_path),
        glob_patterns=("CSVs/candidate_ranks*.csv", "candidate_ranks*.csv"),
        reverse=True,
    )

    if target_csv:
        df_ranks = pd.read_csv(target_csv)
        if "Suite" in df_ranks.columns:
            df_ranks = df_ranks[~df_ranks["Suite"].astype(str).str.contains("Compensatory", case=False)]
        sub = df_ranks[
            (df_ranks["Candidates"] == ref_N) &
            (df_ranks["SampleSize"] == DEFAULT_SAMPLE_SIZE) &
            (df_ranks["Noise"] == DEFAULT_NOISE) &
            (df_ranks["Correlation"] == DEFAULT_CORRELATION)
        ]
        # Require > 1 distinct effect magnitude tier (mirrors plot_correlation_sensitivity) to avoid blank panels.
        if not sub.empty and len(sub["EffectMagnitude"].dropna().unique()) > 1:
            effects = [
                ("Small", "Small", "2.5", "0.25"),
                ("Medium", "Medium", "5.0", "0.50"),
                ("Large", "Large", "8.0", "0.80")
            ]

            fig, axes = plt.subplots(2, 3, figsize=(16.5, 9.6), squeeze=False)
            N = int(ref_N)

            for col_idx, (eff_key, eff_name, delta, d_val) in enumerate(effects):
                sub_eff = sub[sub["EffectMagnitude"] == eff_key]

                # --- Top Row: Non-Parametric Rank Dispersion (IQR = Q75 - Q25) ---
                plot_candidate_iqr_panel(
                    ax=axes[0, col_idx],
                    sub_ranks=sub_eff,
                    num_candidates=N,
                    title=f"(A{col_idx+1}) Rank Dispersion: {eff_name} (Δ = {delta}%, d ≈ {d_val})",
                    title_fontsize=10.5,
                    label_fontsize=10.5,
                )

                # --- Bottom Row: Observed Assigned Rank (Median ± IQR) vs Ground Truth ---
                plot_assigned_vs_true_rank_panel(
                    ax=axes[1, col_idx],
                    sub_ranks=sub_eff,
                    num_candidates=N,
                    title=f"(B{col_idx+1}) Assigned vs. True Rank: {eff_name} (Δ = {delta}%, d ≈ {d_val})",
                    title_fontsize=10.5,
                    label_fontsize=10.5,
                )

            add_external_legend(fig, axes[0, 0], ncol=4, y_pos=-0.04)
            K = get_runs_per_point(sub)
            fig.suptitle("Effect Size Sensitivity: Candidate-Level Rank Dispersion & Fidelity", fontweight="bold", fontsize=13.5, y=0.985)
            fig.text(
                0.5, 0.950,
                rf"$\mathbf{{N = {N}}}$, $\mathbf{{n = 50}}$, $\boldsymbol{{\sigma = 4\%}}$, $\boldsymbol{{\rho = 0.0}}$, $\mathbf{{K = {K}}}$ runs per condition",
                ha="center", va="top", fontsize=11.5, fontweight="bold", color="#222222"
            )
            plt.tight_layout(rect=[0, 0.05, 1, 0.91])
            save_figure_dual(fig, output_path, pdf_path)
            plt.close(fig)
            return

    # Fallback: TopChoice and RankDisplacement barplots if candidate_ranks.csv unavailable
    sub_df = df_noncomp[
        (df_noncomp["Candidates"] == ref_N) &
        (df_noncomp["SampleSize"] == DEFAULT_SAMPLE_SIZE) &
        (df_noncomp["Noise"] == DEFAULT_NOISE) &
        (df_noncomp["Correlation"] == DEFAULT_CORRELATION)
    ]
    if sub_df.empty:
        print(f"    [Notice] Dataset subset for Effect Sensitivity (N={ref_N}, n={DEFAULT_SAMPLE_SIZE}, sigma={DEFAULT_NOISE}) not present. Skipped.")
        return

    effect_labels = {
        "Small": "Small\n(d ≈ 0.25 [0.20 - 0.30])",
        "Medium": "Medium\n(d ≈ 0.50 [0.45 - 0.60])",
        "Large": "Large\n(d ≈ 0.80 [0.75 - 0.90])"
    }
    sub_df = sub_df.copy()
    sub_df["EffectDisplay"] = sub_df["EffectMagnitude"].map(effect_labels)
    order_display = [effect_labels[k] for k in ["Small", "Medium", "Large"] if k in effect_labels]

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.0))

    # Panel 1: Top-Choice Recovery
    sns.barplot(
        data=sub_df, x="EffectDisplay", y="TopChoice", hue="Method",
        palette=COLORS, order=order_display, ax=axes[0], errorbar=("ci", 95), capsize=0.08
    )
    axes[0].set_title(r"(A) Top-Choice Recovery Rate", fontweight="bold", loc="left")
    axes[0].set_xlabel("Effect Size (Median Cliff's d [Range])", fontsize=10.5)
    axes[0].set_ylabel("Top-Choice Recovery (Mean [95% CI], %)")
    axes[0].tick_params(labelleft=True)
    axes[0].set_ylim(0, 1.05)
    axes[0].yaxis.set_major_locator(MultipleLocator(0.20))
    axes[0].yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    if axes[0].get_legend():
        axes[0].get_legend().remove()

    # Panel 2: Rank Displacement
    y_metric = "RankDisplacement" if "RankDisplacement" in sub_df.columns else "KendallTau"
    y_label = "Rank Displacement (Mean [95% CI])" if y_metric == "RankDisplacement" else r"Kendall's $\tau$ (Mean [95% CI])"
    y_title = r"(B) Mean Rank Displacement (|Rank - TrueRank|)" if y_metric == "RankDisplacement" else r"(B) Rank Fidelity (Kendall's $\tau$)"
    sns.barplot(
        data=sub_df, x="EffectDisplay", y=y_metric, hue="Method",
        palette=COLORS, order=order_display, ax=axes[1], errorbar=("ci", 95), capsize=0.08
    )
    axes[1].set_title(y_title, fontweight="bold", loc="left")
    axes[1].set_xlabel("Effect Size (Median Cliff's d [Range])", fontsize=10.5)
    axes[1].set_ylabel(y_label)
    axes[1].tick_params(labelleft=True)
    if y_metric == "RankDisplacement":
        axes[1].set_ylim(0, 2.5)
        axes[1].yaxis.set_major_locator(MultipleLocator(0.5))
    if axes[1].get_legend():
        axes[1].get_legend().remove()

    add_external_legend(fig, axes[0], ncol=4, y_pos=-0.07)
    K = get_runs_per_point(sub_df)
    fig.suptitle("Effect Size Sensitivity", fontweight="bold", fontsize=13.0, y=0.985)
    fig.text(
        0.5, 0.925,
        rf"$\mathbf{{N = {ref_N}}}$, $\mathbf{{n = 50}}$, $\boldsymbol{{\sigma = 4\%}}$, $\boldsymbol{{\rho = 0.0}}$, $\mathbf{{K = {K}}}$ runs per point",
        ha="center", va="top", fontsize=11.5, fontweight="bold", color="#222222"
    )
    plt.tight_layout(rect=[0, 0.08, 1, 0.86])
    save_figure_dual(fig, output_path, pdf_path)
    plt.close(fig)


def plot_correlation_sensitivity(
    df: pd.DataFrame,
    output_path: Path,
    pdf_path: Optional[Path] = None,
    rank_data_path: Optional[Path] = None
) -> None:
    """Plots method robustness under Inter-Metric Collinearity (rho = 0.0 vs. 0.5).

    Syntax:
        plot_correlation_sensitivity(df, output_path, pdf_path=None, rank_data_path=None)

    Description:
        Generates a 4-panel publication figure (2 rows x 2 columns) visualizing:
          - Top Row (A1-A2): Candidate-Level Rank Dispersion (IQR = Q75 - Q25) across methods.
          - Bottom Row (B1-B2): Observed Assigned Rank (Median ± IQR) vs. Ground Truth along y = x.
        Panels evaluate performance under two correlation structures:
          (1) Independent Criteria (rho = 0.0, Orthogonal Multi-Criteria Benchmark)
          (2) Correlated Criteria (rho = 0.5, Moderate Collinearity)

    Parameters:
        df (pd.DataFrame): Raw Monte Carlo simulation results dataset.
        output_path (Path): Target file path for the 300 DPI PNG figure.
        pdf_path (Optional[Path]): Optional target path for vector PDF export.
        rank_data_path (Optional[Path]): Optional direct path to candidate_ranks.csv.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    if df.empty or "Candidates" not in df.columns or df["Candidates"].dropna().empty:
        print("    [Notice] Empty dataset or missing 'Candidates' column. Skipped Correlation Sensitivity plot.")
        return
    df_noncomp = (
        df[~df["Suite"].astype(str).str.contains("Compensatory", case=False)]
        if "Suite" in df.columns else df
    )
    if df_noncomp.empty:
        print("    [Notice] No non-Compensatory data for Correlation Sensitivity. Skipped.")
        return
    ref_N = DEFAULT_CANDIDATES if DEFAULT_CANDIDATES in df_noncomp["Candidates"].values else df_noncomp["Candidates"].dropna().iloc[0]

    # Search for latest candidate_ranks.csv / candidate_ranks_<timestamp>.csv within run directories only
    target_csv = find_candidate_ranks_csv(
        explicit_candidates=[rank_data_path] if rank_data_path else None,
        search_bases=_candidate_rank_search_bases(output_path),
        glob_patterns=("CSVs/candidate_ranks*.csv", "candidate_ranks*.csv"),
        reverse=True,
    )

    if target_csv:
        df_ranks = pd.read_csv(target_csv)
        if "Suite" in df_ranks.columns:
            df_ranks = df_ranks[~df_ranks["Suite"].astype(str).str.contains("Compensatory", case=False)]
        sub = df_ranks[
            (df_ranks["Candidates"] == ref_N) &
            (df_ranks["SampleSize"] == DEFAULT_SAMPLE_SIZE) &
            (df_ranks["Noise"] == DEFAULT_NOISE) &
            (df_ranks["EffectMagnitude"] == DEFAULT_EFFECT)
        ]
        if not sub.empty and len(sub["Correlation"].dropna().unique()) > 1:
            corr_conditions = [
                (0.0, r"Independent Criteria ($\boldsymbol{\rho = 0.0}$)"),
                (0.5, r"Correlated Criteria ($\boldsymbol{\rho = 0.5}$)")
            ]

            fig, axes = plt.subplots(2, 2, figsize=(11.8, 9.6), squeeze=False)
            N = int(ref_N)

            for col_idx, (rho_val, title_condition) in enumerate(corr_conditions):
                sub_corr = sub[sub["Correlation"] == rho_val]

                # --- Top Row: Non-Parametric Rank Dispersion (IQR = Q75 - Q25) ---
                plot_candidate_iqr_panel(
                    ax=axes[0, col_idx],
                    sub_ranks=sub_corr,
                    num_candidates=N,
                    title=f"(A{col_idx+1}) Rank Dispersion: {title_condition}",
                    title_fontsize=11.0,
                    label_fontsize=10.5,
                )

                # --- Bottom Row: Observed Assigned Rank (Median ± IQR) vs Ground Truth ---
                plot_assigned_vs_true_rank_panel(
                    ax=axes[1, col_idx],
                    sub_ranks=sub_corr,
                    num_candidates=N,
                    title=f"(B{col_idx+1}) Assigned Rank vs. Ground Truth: {title_condition}",
                    title_fontsize=11.0,
                    label_fontsize=10.5,
                )

            add_external_legend(fig, axes[0, 0], ncol=4, y_pos=-0.04)
            K = get_runs_per_point(sub)
            fig.suptitle("Inter-Metric Collinearity Sensitivity: Rank Dispersion & Fidelity", fontweight="bold", fontsize=13.5, y=0.985)
            fig.text(
                0.5, 0.950,
                rf"$\mathbf{{N = {N}}}$, $\mathbf{{n = 50}}$, $\boldsymbol{{\sigma = 4\%}}$, Cliff's $\mathbf{{d \approx 0.50}}$, $\mathbf{{K = {K}}}$ runs per condition",
                ha="center", va="top", fontsize=11.5, fontweight="bold", color="#222222"
            )
            plt.tight_layout(rect=[0, 0.05, 1, 0.91])
            save_figure_dual(fig, output_path, pdf_path)
            plt.close(fig)
            return

    # Fallback: TopChoice barplot if candidate_ranks.csv unavailable
    sub = df_noncomp[
        (df_noncomp["Candidates"] == ref_N) &
        (df_noncomp["SampleSize"] == DEFAULT_SAMPLE_SIZE) &
        (df_noncomp["Noise"] == DEFAULT_NOISE) &
        (df_noncomp["EffectMagnitude"] == DEFAULT_EFFECT)
    ]
    if sub.empty or "Correlation" not in sub.columns:
        print(f"    [Notice] Dataset subset for Correlation Sensitivity (N={ref_N}, n={DEFAULT_SAMPLE_SIZE}, sigma={DEFAULT_NOISE}) not present. Skipped.")
        return

    sub = sub.copy()
    label_map = {0.0: r"Independent ($\rho = 0.0$)", 0.5: r"Correlated ($\rho = 0.5$)"}
    sub["CorrelationLabel"] = sub["Correlation"].map(label_map)
    order = [r"Independent ($\rho = 0.0$)", r"Correlated ($\rho = 0.5$)"]

    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    sns.barplot(
        data=sub, x="CorrelationLabel", y="TopChoice", hue="Method",
        order=order, palette=COLORS, ax=ax, errorbar=("ci", 95), capsize=0.08
    )
    ax.set_xlabel("Inter-Metric Correlation Condition")
    ax.set_ylabel("Top-Choice Recovery (Mean [95% CI], %)")
    ax.tick_params(labelleft=True)
    ax.set_ylim(0, 1.05)
    ax.yaxis.set_major_locator(MultipleLocator(0.20))
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    if ax.get_legend():
        ax.get_legend().remove()

    add_external_legend(fig, ax, ncol=4, y_pos=-0.08)
    K = get_runs_per_point(sub)
    fig.suptitle("Inter-Metric Collinearity Sensitivity", fontweight="bold", fontsize=13.0, y=0.985)
    fig.text(
        0.5, 0.925,
        rf"$\mathbf{{N = {ref_N}}}$, $\mathbf{{n = 50}}$, $\boldsymbol{{\sigma = 4\%}}$, $\mathbf{{K = {K}}}$ runs per condition",
        ha="center", va="top", fontsize=11.5, fontweight="bold", color="#222222"
    )
    plt.tight_layout(rect=[0, 0.08, 1, 0.86])
    save_figure_dual(fig, output_path, pdf_path)
    plt.close(fig)


__all__ = [
    "plot_effect_sensitivity",
    "plot_correlation_sensitivity",
]
