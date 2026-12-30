"""
Faceted Benchmark Sweep Figures Across Candidate Scales (Figures 2–6).

Renders 1xN faceted figures evaluating Top-Choice Recovery, Complete-Rank
Recovery, Mean Rank Displacement, False Superiority Rate vs. Noise Level,
and Kendall's Tau Rank Correlation vs. Cohort Sample Size.

Author: Lukas von Erdmannsdorff
"""

from pathlib import Path
from typing import Any, Optional, Tuple

import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, PercentFormatter
import numpy as np
import pandas as pd

from .config import (
    DEFAULT_CORRELATION,
    DEFAULT_EFFECT,
    DEFAULT_NOISE,
    DEFAULT_SAMPLE_SIZE,
    NUM_CANDIDATES_LIST,
)
from .io import get_runs_per_point, save_figure_dual
from .primitives import add_external_legend, plot_method_lines


def _filter_noise_sweep_baseline(df: pd.DataFrame) -> pd.DataFrame:
    """Filters simulation results to the baseline noise-sweep condition (n = 50, Medium effect, rho = 0.0).

    Syntax:
        df_sub = _filter_noise_sweep_baseline(df)

    Description:
        Restricts the simulation DataFrame to the standardized baseline condition
        (SampleSize == DEFAULT_SAMPLE_SIZE, EffectMagnitude == DEFAULT_EFFECT,
        Correlation == DEFAULT_CORRELATION) so that SampleSizeSensitivity trials at
        sigma = 4.0% (n in {25, 100}) are excluded from noise-sweep plots. Falls back
        to filtering only by EffectMagnitude and Correlation if SampleSize is absent or
        the baseline sample size is not present in partial datasets.

    Parameters:
        df (pd.DataFrame): Raw Monte Carlo simulation results dataset.

    Returns:
        pd.DataFrame: Filtered subset matching the baseline noise-sweep condition.

    Author:
        Lukas von Erdmannsdorff
    """
    df_noncomp = (
        df[~df["Suite"].astype(str).str.contains("Compensatory", case=False)]
        if "Suite" in df.columns else df
    )
    base_mask = (df_noncomp["EffectMagnitude"] == DEFAULT_EFFECT) & (df_noncomp["Correlation"] == DEFAULT_CORRELATION)
    if "SampleSize" in df_noncomp.columns:
        sub = df_noncomp[(df_noncomp["SampleSize"] == DEFAULT_SAMPLE_SIZE) & base_mask]
        if not sub.empty:
            return sub
    return df_noncomp[base_mask]


def _plot_faceted_noise_sweep(
    df: pd.DataFrame,
    output_path: Path,
    pdf_path: Optional[Path],
    y_col: str,
    y_label: str,
    suptitle: str,
    ylim: Optional[Tuple[float, float]] = None,
    y_locator_step: Optional[float] = None,
    percent_axis: bool = False,
    estimator: Any = "mean",
    errorbar: Any = ("ci", 95),
    fallback_y_col: Optional[str] = None,
    fallback_y_label: Optional[str] = None
) -> None:
    """Shared renderer for 1xN candidate-scale faceted noise-sweep figures.

    Syntax:
        _plot_faceted_noise_sweep(df, output_path, pdf_path, y_col, y_label, suptitle, ...)

    Description:
        Filters the dataset to the baseline noise-sweep condition, constructs a 1xN
        subplot grid across available candidate scales, plots method curves with
        consistent publication styling, attaches a consolidated external legend,
        and exports the figure at 300 DPI.

    Parameters:
        df (pd.DataFrame): Raw Monte Carlo simulation results dataset.
        output_path (Path): Target file path for the 300 DPI PNG figure.
        pdf_path (Optional[Path]): Optional target path for vector PDF export.
        y_col (str): Primary dependent metric column name.
        y_label (str): Primary Y-axis label string.
        suptitle (str): Main figure super-title string.
        ylim (Optional[Tuple[float, float]]): Optional Y-axis limits applied for primary metric.
        y_locator_step (Optional[float]): Optional major tick interval applied for primary metric.
        percent_axis (bool): Whether to format Y-axis ticks as percentages.
        estimator (Any): Aggregation estimator forwarded to plot_method_lines.
        errorbar (Any): Error band specification forwarded to plot_method_lines.
        fallback_y_col (Optional[str]): Optional fallback metric column if y_col is absent.
        fallback_y_label (Optional[str]): Optional fallback Y-axis label when fallback_y_col is used.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    df_core = _filter_noise_sweep_baseline(df)
    if df_core.empty:
        print(f"    [Notice] No baseline noise-sweep data present for '{suptitle}'. Skipped.")
        return
    candidates = sorted(int(c) for c in df_core["Candidates"].dropna().unique())
    if not candidates:
        return

    num_cols = len(candidates)
    fig, axes = plt.subplots(1, num_cols, figsize=(4.8 * num_cols, 5.0), sharey=False)
    if num_cols == 1:
        axes = [axes]

    for idx, N in enumerate(candidates):
        ax = axes[idx]
        sub = df_core[df_core["Candidates"] == N]
        if fallback_y_col is not None and y_col not in sub.columns:
            active_metric = fallback_y_col
            active_label = fallback_y_label if fallback_y_label is not None else y_label
        else:
            active_metric = y_col
            active_label = y_label

        plot_method_lines(ax, sub, "Noise", active_metric, estimator=estimator, errorbar=errorbar)
        ax.set_title(f"N = {N} Candidates", fontweight="bold", fontsize=11.5)
        ax.set_xlabel(r"Noise Level ($\sigma$, %)", fontsize=11)
        ax.set_ylabel(active_label, fontsize=11)
        ax.tick_params(labelleft=True)
        if active_metric == y_col:
            if ylim is not None:
                ax.set_ylim(*ylim)
            if y_locator_step is not None:
                ax.yaxis.set_major_locator(MultipleLocator(y_locator_step))
            if percent_axis:
                ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
        if ax.get_legend():
            ax.get_legend().remove()

    add_external_legend(fig, axes[0], ncol=4, y_pos=-0.06)
    cand_str = ", ".join(map(str, candidates))
    K = get_runs_per_point(df_core)
    sample_vals = sorted(int(v) for v in df_core["SampleSize"].dropna().unique()) if "SampleSize" in df_core.columns else [DEFAULT_SAMPLE_SIZE]
    n_str = rf"\mathbf{{n = {sample_vals[0]}}}" if len(sample_vals) == 1 else rf"\mathbf{{n \in \{{{', '.join(map(str, sample_vals))}\}}}}"
    fig.suptitle(suptitle, fontweight="bold", fontsize=13.0, y=0.985)
    fig.text(
        0.5, 0.925,
        rf"$\mathbf{{N \in \{{{cand_str}\}}}}$, ${n_str}$, $\boldsymbol{{\rho = 0.0}}$, $\mathbf{{K = {K}}}$ runs per point",
        ha="center", va="top", fontsize=11.5, fontweight="bold", color="#222222"
    )
    plt.tight_layout(rect=[0, 0.06, 1, 0.86])
    save_figure_dual(fig, output_path, pdf_path)
    plt.close(fig)


def plot_faceted_top_choice(
    df: pd.DataFrame,
    output_path: Path,
    pdf_path: Optional[Path] = None
) -> None:
    """Plots Top-Choice Recovery Rate faceted across candidate scales (N = 10, 12, 14) vs. Noise.

    Syntax:
        plot_faceted_top_choice(df, output_path, pdf_path=None)

    Description:
        Generates a 3-panel publication figure displaying Top-Choice Recovery Rate
        as a function of measurement noise (sigma in {2, 4, 6, 8, 10}%), faceted
        across candidate scales (N=10, 12, 14). Evaluates the frequency with which
        the true global optimum (C1) is correctly placed in rank 1.

    Parameters:
        df (pd.DataFrame): Raw Monte Carlo simulation results dataset.
        output_path (Path): Target file path for the 300 DPI PNG figure.
        pdf_path (Optional[Path]): Optional target path for vector PDF export.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    _plot_faceted_noise_sweep(
        df=df,
        output_path=output_path,
        pdf_path=pdf_path,
        y_col="TopChoice",
        y_label="Top-Choice Recovery (Mean [95% CI], %)",
        suptitle="Top-Choice Recovery Rate vs. Noise Level",
        ylim=(-0.02, 1.05),
        y_locator_step=0.20,
        percent_axis=True,
    )


def plot_faceted_complete_rank(
    df: pd.DataFrame,
    output_path: Path,
    pdf_path: Optional[Path] = None
) -> None:
    """Plots Complete-Rank Recovery Rate faceted across candidate scales (N = 10, 12, 14) vs. Noise.

    Syntax:
        plot_faceted_complete_rank(df, output_path, pdf_path=None)

    Description:
        Generates a 3-panel publication figure displaying Complete-Rank Recovery Rate
        (exact permutation match with ground truth across all N positions) as a function
        of noise level (sigma), faceted across candidate scales (N=10, 12, 14).

    Parameters:
        df (pd.DataFrame): Raw Monte Carlo simulation results dataset.
        output_path (Path): Target file path for the 300 DPI PNG figure.
        pdf_path (Optional[Path]): Optional target path for vector PDF export.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    _plot_faceted_noise_sweep(
        df=df,
        output_path=output_path,
        pdf_path=pdf_path,
        y_col="CompleteRank",
        y_label="Total Rank Recovery (Mean [95% CI], %)",
        suptitle="Total Rank Recovery vs. Noise Level",
        ylim=(-0.02, 1.05),
        y_locator_step=0.20,
        percent_axis=True,
    )


def plot_faceted_rank_displacement(
    df: pd.DataFrame,
    output_path: Path,
    pdf_path: Optional[Path] = None
) -> None:
    """Plots Mean Absolute Rank Displacement (|Rank - TrueRank|) faceted across candidate scales vs. Noise.

    Syntax:
        plot_faceted_rank_displacement(df, output_path, pdf_path=None)

    Description:
        Generates a 3-panel publication figure displaying the Mean Absolute Rank
        Displacement across all candidate positions from their true ground-truth ranks
        as a function of measurement noise (sigma), faceted across candidate scales (N=10, 12, 14).

    Parameters:
        df (pd.DataFrame): Raw Monte Carlo simulation results dataset.
        output_path (Path): Target file path for the 300 DPI PNG figure.
        pdf_path (Optional[Path]): Optional target path for vector PDF export.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    _plot_faceted_noise_sweep(
        df=df,
        output_path=output_path,
        pdf_path=pdf_path,
        y_col="RankDisplacement",
        y_label="Rank Displacement (Mean [95% CI])",
        suptitle="Mean Rank Displacement vs. Noise Level",
        ylim=(-0.05, 3.2),
        y_locator_step=0.5,
        percent_axis=False,
        fallback_y_col="KendallTau",
        fallback_y_label=r"Kendall's $\tau$ (Mean [95% CI])",
    )


def plot_faceted_regret(
    df: pd.DataFrame,
    output_path: Path,
    pdf_path: Optional[Path] = None
) -> None:
    """
    Backwards-compatibility routing to plot_faceted_rank_displacement.

    Syntax:
        plot_faceted_regret(df, output_path, pdf_path=None)

    Description:
        Provides backwards compatibility for legacy callers requesting regret plots
        by forwarding execution to `plot_faceted_rank_displacement`.

    Parameters:
        df (pd.DataFrame): Simulation results dataset.
        output_path (Path): Destination PNG file path.
        pdf_path (Optional[Path]): Optional destination vector PDF file path.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    plot_faceted_rank_displacement(df, output_path, pdf_path)


def plot_faceted_false_superiority(
    df: pd.DataFrame,
    output_path: Path,
    pdf_path: Optional[Path] = None
) -> None:
    """Plots False Superiority Rate (Pairwise Inversions) faceted across candidate scales vs. Noise.

    Syntax:
        plot_faceted_false_superiority(df, output_path, pdf_path=None)

    Description:
        Generates a 3-panel publication figure displaying False Superiority Rate
        (the proportion of pairwise order inversions: Inversions / [N*(N-1)/2]) as a function
        of measurement noise (sigma), faceted across candidate scales (N=10, 12, 14).

    Parameters:
        df (pd.DataFrame): Raw Monte Carlo simulation results dataset.
        output_path (Path): Target file path for the 300 DPI PNG figure.
        pdf_path (Optional[Path]): Optional target path for vector PDF export.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    _plot_faceted_noise_sweep(
        df=df,
        output_path=output_path,
        pdf_path=pdf_path,
        y_col="FalseSuperiority",
        y_label="False Superiority (Median [IQR], %)",
        suptitle="Pairwise Inversion Rate (FSR) vs. Noise Level",
        ylim=(-0.005, 0.32),
        y_locator_step=0.05,
        percent_axis=True,
        estimator=np.median,
        errorbar=("pi", 50),
    )


def plot_faceted_rank_correlation(
    df: pd.DataFrame,
    output_path: Path,
    pdf_path: Optional[Path] = None
) -> None:
    """Plots Kendall's Tau rank correlation faceted across candidate scales vs. Sample Size.

    Syntax:
        plot_faceted_rank_correlation(df, output_path, pdf_path=None)

    Description:
        Generates a 3-panel publication figure displaying Kendall's Tau rank correlation
        as a function of sample size (n in {25, 50, 100}), faceted across
        candidate scales (N=10, 12, 14) at fixed baseline noise (sigma = 4.0%).

    Parameters:
        df (pd.DataFrame): Raw Monte Carlo simulation results dataset.
        output_path (Path): Target file path for the 300 DPI PNG figure.
        pdf_path (Optional[Path]): Optional target path for vector PDF export.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    df_noncomp = (
        df[~df["Suite"].astype(str).str.contains("Compensatory", case=False)]
        if "Suite" in df.columns else df
    )
    df_sample = df_noncomp[
        (df_noncomp["Noise"] == DEFAULT_NOISE) &
        (df_noncomp["EffectMagnitude"] == DEFAULT_EFFECT) &
        (df_noncomp["Correlation"] == DEFAULT_CORRELATION)
    ]
    if df_sample.empty:
        print("    [Notice] No sample-size sweep data at baseline noise/effect/correlation. Skipped Figure 6.")
        return
    candidates = sorted(int(c) for c in df_sample["Candidates"].dropna().unique())
    if not candidates:
        return

    num_cols = len(candidates)
    fig, axes = plt.subplots(1, num_cols, figsize=(4.8 * num_cols, 5.0), sharey=False)
    if num_cols == 1:
        axes = [axes]

    for idx, N in enumerate(candidates):
        ax = axes[idx]
        sub = df_sample[df_sample["Candidates"] == N]
        plot_method_lines(ax, sub, "SampleSize", "KendallTau", estimator=np.median, errorbar=("pi", 50))
        ax.set_title(f"N = {N} Candidates", fontweight="bold", fontsize=11.5)
        ax.set_xlabel("Sample Size ($n$)", fontsize=11)
        ax.set_ylabel(r"Kendall's $\tau$ (Median [IQR])", fontsize=11)
        ax.tick_params(labelleft=True)
        sample_ticks = sorted(sub["SampleSize"].dropna().unique())
        if sample_ticks:
            ax.set_xticks(sample_ticks)
        if ax.get_legend():
            ax.get_legend().remove()
        ax.set_ylim(-0.05, 1.05)
        ax.yaxis.set_major_locator(MultipleLocator(0.20))

    add_external_legend(fig, axes[0], ncol=4, y_pos=-0.06)
    cand_str = ", ".join(map(str, candidates))
    K = get_runs_per_point(df_sample)
    fig.suptitle(r"Rank Correlation (Kendall's $\boldsymbol{\tau}$) vs. Sample Size", fontweight="bold", fontsize=13.0, y=0.985)
    fig.text(
        0.5, 0.925,
        rf"$\mathbf{{N \in \{{{cand_str}\}}}}$, $\boldsymbol{{\sigma = 4\%}}$, $\boldsymbol{{\rho = 0.0}}$, $\mathbf{{K = {K}}}$ runs per point",
        ha="center", va="top", fontsize=11.5, fontweight="bold", color="#222222"
    )
    plt.tight_layout(rect=[0, 0.06, 1, 0.86])
    save_figure_dual(fig, output_path, pdf_path)
    plt.close(fig)


__all__ = [
    "_filter_noise_sweep_baseline",
    "plot_faceted_top_choice",
    "plot_faceted_complete_rank",
    "plot_faceted_rank_displacement",
    "plot_faceted_regret",
    "plot_faceted_false_superiority",
    "plot_faceted_rank_correlation",
]
