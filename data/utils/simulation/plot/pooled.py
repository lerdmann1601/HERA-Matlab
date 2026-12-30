"""
Pooled Cross-Condition Distribution & Summary Figures (Figure 11 & Marginals).

Generates pooled non-parametric benchmark distributions across Core conditions,
marginal scalability curves across Candidate Scales N and Sample Sizes n,
pooled non-compensatory diagnostic stress summaries, and pooled sensitivity panels.

Author: Lukas von Erdmannsdorff
"""

from pathlib import Path
from typing import Optional

import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, PercentFormatter
import numpy as np
import pandas as pd
import seaborn as sns

from .config import (
    DEFAULT_CANDIDATES,
    DEFAULT_CORRELATION,
    DEFAULT_EFFECT,
    DEFAULT_NOISE,
    DEFAULT_SAMPLE_SIZE,
    SUITE_CORE,
    SUITE_CORRELATION,
    SUITE_EFFECT,
    SUITE_SAMPLE_SIZE,
)
from .io import find_candidate_ranks_csv, get_runs_per_point, save_figure_dual
from .primitives import add_external_legend, annotate_percentage_bars, plot_method_lines
from .styles import BOXPLOT_STYLE, COLORS, TARGET_METHODS_WITH_ALIAS


def plot_pooled_core_distributions(
    df: pd.DataFrame,
    output_path: Path,
    pdf_path: Optional[Path] = None,
    df_ranks: Optional[pd.DataFrame] = None
) -> Optional[plt.Figure]:
    """
    Plots master non-parametric pooled distributions across the Core benchmark conditions.

    Syntax:
        fig = plot_pooled_core_distributions(df, output_path, pdf_path, df_ranks)

    Description:
        Constructs a comprehensive 2x3 panel layout summarizing overall performance across
        all core benchmark conditions:
          (A) Top-Choice Recovery Rate (%) [Barplot with 95% CI]
          (B) Complete-Rank Recovery Rate (%) [Barplot with 95% CI]
          (C) Pairwise Inversion Rate / False Superiority Rate (%) [Boxplot]
          (D) Rank Fidelity (Kendall's tau) [Boxplot]
          (E) Empirical Rank Stability across Repeated Runs (Candidate-IQR) [Boxplot]
          (F) Monotonic Rank Alignment (Spearman's rho) [Boxplot]

    Parameters:
        df (pd.DataFrame): Simulation results dataset.
        output_path (Path): Destination filesystem path for the output PNG graphic.
        pdf_path (Optional[Path]): Optional destination path for standalone vector PDF.
        df_ranks (Optional[pd.DataFrame]): Optional candidate ranks DataFrame for Panel E.

    Returns:
        Optional[plt.Figure]: Rendered matplotlib Figure instance (closed before return).

    Author:
        Lukas von Erdmannsdorff
    """
    df_core = df[df["Suite"].isin(["Core", SUITE_CORE])]
    if df_core.empty:
        df_core = df[df["Suite"].astype(str).str.lower() == "core"]
    if df_core.empty:
        df_core = df

    methods = [m for m in TARGET_METHODS_WITH_ALIAS if m in df_core["Method"].unique()]

    # Resolve candidate ranks within run-local directories only (newest first; avoids cross-run DATA_DIR leakage).
    if df_ranks is None or df_ranks.empty:
        target_csv = find_candidate_ranks_csv(
            explicit_candidates=None,
            search_bases=[
                output_path.parent,
                output_path.parent.parent,
                output_path.parent.parent / "CSVs",
                output_path.parent / "CSVs",
            ],
            glob_patterns=("candidate_ranks*.csv", "CSVs/candidate_ranks*.csv"),
            reverse=True,
        )
        if target_csv is not None:
            try:
                df_ranks = pd.read_csv(target_csv)
            except Exception:
                df_ranks = None

    df_iqr = None
    if df_ranks is not None and not df_ranks.empty and "PredictedRank" in df_ranks.columns:
        sub_ranks = df_ranks[df_ranks["Suite"].isin(["Core", SUITE_CORE])] if "Suite" in df_ranks.columns else df_ranks
        if sub_ranks.empty:
            sub_ranks = df_ranks
        group_cols = [c for c in ["ScenarioID", "Scenario", "Candidates", "Noise", "Method", "Candidate"] if c in sub_ranks.columns]
        if "Method" in group_cols and "Candidate" in group_cols:
            def _safe_iqr(series: pd.Series) -> float:
                vals = series.dropna().values
                return float(np.percentile(vals, 75) - np.percentile(vals, 25)) if len(vals) > 0 else np.nan
            df_iqr = sub_ranks.groupby(group_cols)["PredictedRank"].apply(_safe_iqr).reset_index(name="CandidateIQR")

    cands = sorted(int(c) for c in df_core["Candidates"].dropna().unique())
    cand_str = ", ".join(map(str, cands)) if cands else "10, 12, 14"
    noises = sorted(df_core["Noise"].dropna().unique())
    noise_str = ", ".join([f"{int(x) if x == int(x) else x}\\%" for x in noises]) if noises else r"2\%, 4\%, 6\%, 8\%, 10\%"

    fig, axes = plt.subplots(2, 3, figsize=(16, 9.6))
    fig.suptitle("Pooled Distribution across Core Conditions", fontweight="bold", fontsize=13.5, y=0.985)
    m0 = methods[0] if methods else "HERA"
    runs_per_method = len(df_core[df_core["Method"] == m0]) if m0 in df_core["Method"].values else len(df_core)
    fig.text(
        0.5, 0.950,
        rf"$\mathbf{{N \in \{{{cand_str}\}}}}$, $\boldsymbol{{\sigma}} \mathbf{{\in \{{{noise_str}\}}}}$, $\mathbf{{n = 50}}$, $\boldsymbol{{\rho = 0.0}}$; $\mathbf{{K = {runs_per_method}}}$ runs per method",
        ha="center", va="top", fontsize=11.5, fontweight="bold", color="#222222"
    )

    # (A) Top-Choice Recovery Rate (Binary Success Rate: Mean with 95% CI)
    # Use dodge=False + manual legend removal instead of Seaborn 0.13-only legend=False (keeps seaborn>=0.12.0 compat).
    ax = axes[0, 0]
    sns.barplot(
        data=df_core, x="Method", y="TopChoice", order=methods, palette=COLORS, hue="Method", dodge=False,
        ax=ax, errorbar=("ci", 95), capsize=0.08, edgecolor="#333333", linewidth=1.1
    )
    if ax.get_legend():
        ax.get_legend().remove()
    annotate_percentage_bars(ax)
    ax.set_title("(A) Top-Choice Recovery Rate", fontweight="bold", loc="left")
    ax.set_xlabel("")
    ax.set_ylabel("Top-Choice Recovery (Mean [95% CI], %)")
    ax.set_ylim(0, 1.18)
    ax.yaxis.set_major_locator(MultipleLocator(0.20))
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    ax.tick_params(labelleft=True)

    # (B) Complete-Rank Recovery Rate (Binary Success Rate: Mean with 95% CI)
    ax = axes[0, 1]
    sns.barplot(
        data=df_core, x="Method", y="CompleteRank", order=methods, palette=COLORS, hue="Method", dodge=False,
        ax=ax, errorbar=("ci", 95), capsize=0.08, edgecolor="#333333", linewidth=1.1
    )
    if ax.get_legend():
        ax.get_legend().remove()
    annotate_percentage_bars(ax)
    ax.set_title("(B) Total Rank Recovery", fontweight="bold", loc="left")
    ax.set_xlabel("")
    ax.set_ylabel("Total Rank Recovery (Mean [95% CI], %)")
    cr_max = df_core.groupby("Method")["CompleteRank"].mean().max() if not df_core.empty else 0.3
    y_top_limit = max(0.48, min(1.15, cr_max * 1.65))
    ax.set_ylim(0, y_top_limit)
    ax.yaxis.set_major_locator(MultipleLocator(0.10 if y_top_limit <= 0.60 else 0.20))
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    ax.tick_params(labelleft=True)

    # (C) Pairwise Inversion Rate (False Superiority Rate, %)
    ax = axes[0, 2]
    sns.boxplot(
        data=df_core, x="Method", y="FalseSuperiority", order=methods, palette=COLORS, hue="Method", dodge=False,
        ax=ax, **BOXPLOT_STYLE
    )
    if ax.get_legend():
        ax.get_legend().remove()
    ax.set_title("(C) Pairwise Inversion Rate (False Superiority)", fontweight="bold", loc="left")
    ax.set_xlabel("")
    ax.set_ylabel("False Superiority (Median [IQR], %)")

    # Dynamic upper bound ensuring upper whiskers and outlier fliers are not clipped
    fsr_vals = df_core["FalseSuperiority"].dropna()
    fsr_max_val = float(fsr_vals.max()) if not fsr_vals.empty else 0.35
    upper_whiskers = []
    for _, g in df_core.groupby("Method"):
        v = g["FalseSuperiority"].dropna()
        if len(v) > 0:
            q1, q3 = np.percentile(v, 25), np.percentile(v, 75)
            upper_whiskers.append(min(float(v.max()), float(q3 + 1.5 * (q3 - q1))))
    max_whisker = max(upper_whiskers) if upper_whiskers else fsr_max_val
    y_top_target = max(0.40, max_whisker + 0.03, fsr_max_val + 0.02)
    y_top_fsr = float(np.ceil(y_top_target * 20.0) / 20.0)
    ax.set_ylim(-0.005, y_top_fsr)
    ax.yaxis.set_major_locator(MultipleLocator(0.05 if y_top_fsr <= 0.45 else 0.10))
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    ax.tick_params(labelleft=True)

    # (D) Kendall's Tau
    ax = axes[1, 0]
    sns.boxplot(
        data=df_core, x="Method", y="KendallTau", order=methods, palette=COLORS, hue="Method", dodge=False,
        ax=ax, **BOXPLOT_STYLE
    )
    if ax.get_legend():
        ax.get_legend().remove()
    ax.set_title(r"(D) Rank Correlation Fidelity (Kendall's $\boldsymbol{\tau}$)", fontweight="bold", loc="left")
    ax.set_xlabel("")
    ax.set_ylabel(r"Kendall's $\tau$ (Median [IQR])")
    ax.set_ylim(-0.05, 1.05)
    ax.yaxis.set_major_locator(MultipleLocator(0.20))
    ax.tick_params(labelleft=True)

    # (E) Empirical Rank Stability across Repeated Runs (Candidate-IQR)
    ax = axes[1, 1]
    if df_iqr is not None and not df_iqr.empty and "CandidateIQR" in df_iqr.columns and not df_iqr["CandidateIQR"].dropna().empty:
        sns.boxplot(
            data=df_iqr, x="Method", y="CandidateIQR", order=methods, palette=COLORS, hue="Method", dodge=False,
            ax=ax, **BOXPLOT_STYLE
        )
        if ax.get_legend():
            ax.get_legend().remove()
        ax.set_title(r"(E) Empirical Rank Stability (Candidate-IQR)", fontweight="bold", loc="left")
        ax.set_xlabel("")
        ax.set_ylabel("Rank Dispersion (IQR)")
        max_iqr = float(df_iqr["CandidateIQR"].dropna().max())
        ax.set_ylim(-0.2, max(4.0, max_iqr + 0.5))
        ax.yaxis.set_major_locator(MultipleLocator(1.0))
        ax.tick_params(labelleft=True)
    else:
        sns.boxplot(
            data=df_core, x="Method", y="RankDisplacement", order=methods, palette=COLORS, hue="Method", dodge=False,
            ax=ax, **BOXPLOT_STYLE
        )
        if ax.get_legend():
            ax.get_legend().remove()
        ax.set_title(r"(E) Mean Rank Displacement ($\mathbf{|Rank - TrueRank|}$)", fontweight="bold", loc="left")
        ax.set_xlabel("")
        ax.set_ylabel("Rank Displacement (Median [IQR])")
        ax.set_ylim(-0.05, 3.2)
        ax.yaxis.set_major_locator(MultipleLocator(0.5))
        ax.tick_params(labelleft=True)

    # (F) Spearman's Rho (with accurate title/ylabel when falling back to KendallTau on legacy CSVs)
    ax = axes[1, 2]
    has_spearman = "SpearmanRho" in df_core.columns
    rho_col = "SpearmanRho" if has_spearman else "KendallTau"
    sns.boxplot(
        data=df_core, x="Method", y=rho_col, order=methods, palette=COLORS, hue="Method", dodge=False,
        ax=ax, **BOXPLOT_STYLE
    )
    if ax.get_legend():
        ax.get_legend().remove()
    if has_spearman:
        ax.set_title(r"(F) Monotonic Alignment (Spearman's $\boldsymbol{\rho}$)", fontweight="bold", loc="left")
        ax.set_ylabel(r"Spearman's $\rho$ (Median [IQR])")
    else:
        ax.set_title(r"(F) Rank Correlation Fidelity (Kendall's $\boldsymbol{\tau}$)", fontweight="bold", loc="left")
        ax.set_ylabel(r"Kendall's $\tau$ (Median [IQR])")
    ax.set_xlabel("")
    ax.set_ylim(-0.05, 1.05)
    ax.yaxis.set_major_locator(MultipleLocator(0.20))
    ax.tick_params(labelleft=True)

    plt.tight_layout(rect=[0, 0.03, 1, 0.91])
    save_figure_dual(fig, output_path, pdf_path)
    plt.close(fig)
    return fig


def plot_pooled_core_marginal_scales(
    df: pd.DataFrame,
    output_path: Path,
    pdf_path: Optional[Path] = None
) -> Optional[plt.Figure]:
    """
    Plots marginal pooled performance across Candidate Scales N and Cohort Sample Sizes n.

    Syntax:
        fig = plot_pooled_core_marginal_scales(df, output_path, pdf_path)

    Description:
        Evaluates marginal performance scaling across the two primary structural axes:
        (A1) Top-choice recovery vs. candidate scale N.
        (A2) Kendall's tau vs. candidate scale N.
        (B1) Top-choice recovery vs. cohort sample size n.
        (B2) Kendall's tau vs. cohort sample size n.

    Parameters:
        df (pd.DataFrame): Simulation results dataset.
        output_path (Path): Destination filesystem path for the output PNG graphic.
        pdf_path (Optional[Path]): Optional destination path for standalone vector PDF.

    Returns:
        Optional[plt.Figure]: Rendered matplotlib Figure instance (closed before return).

    Author:
        Lukas von Erdmannsdorff
    """
    df_core = df[df["Suite"] == SUITE_CORE]
    if df_core.empty:
        df_core = df

    df_sample = df[
        df["Suite"].isin(["SampleSizeSensitivity", SUITE_SAMPLE_SIZE]) |
        ((df["Suite"] == SUITE_CORE) & (df["Noise"] == DEFAULT_NOISE))
    ]
    if df_sample.empty:
        df_sample = df_core

    fig, axes = plt.subplots(2, 2, figsize=(13, 9.6))
    fig.suptitle("Candidate Scalability and Sample Size Margins", fontweight="bold", fontsize=13.5, y=0.985)
    K = get_runs_per_point(df_core)
    n_noises = len(df_core["Noise"].dropna().unique()) if "Noise" in df_core.columns else 5
    n_cands_sample = len(df_sample["Candidates"].dropna().unique()) if "Candidates" in df_sample.columns else 3
    K_top = K * max(1, n_noises)
    K_bot = get_runs_per_point(df_sample) * max(1, n_cands_sample)
    if K_top == K_bot:
        subtitle_txt = rf"$\mathbf{{K = {K_top}}}$ runs per point"
    else:
        subtitle_txt = rf"$\mathbf{{K = {K_top}}}$ runs/point (A1–A2, pooled $\sigma$); $\mathbf{{K = {K_bot}}}$ runs/point (B1–B2, pooled $N$ at $\sigma = {DEFAULT_NOISE:g}\%$)"
    fig.text(
        0.5, 0.950,
        subtitle_txt,
        ha="center", va="top", fontsize=11.0, fontweight="bold", color="#222222"
    )

    # (A1) TopChoice vs Candidates N
    ax = axes[0, 0]
    plot_method_lines(ax, df_core, "Candidates", "TopChoice")
    ax.set_title(r"(A1) Top-Choice Recovery vs. Candidate Scale ($\mathbf{N}$)", fontweight="bold", loc="left")
    ax.set_xlabel(r"Number of Candidates ($N$)")
    ax.set_ylabel("Top-Choice Recovery (Mean [95% CI], %)")
    ax.set_ylim(-0.02, 1.05)
    ax.yaxis.set_major_locator(MultipleLocator(0.20))
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    cands = sorted(df_core["Candidates"].dropna().unique())
    if cands:
        ax.set_xticks(cands)
    if ax.get_legend():
        ax.get_legend().remove()

    # (A2) Kendall Tau vs Candidates N
    ax = axes[0, 1]
    plot_method_lines(ax, df_core, "Candidates", "KendallTau", estimator=np.median, errorbar=("pi", 50))
    ax.set_title(r"(A2) Rank Correlation vs. Candidate Scale ($\mathbf{N}$)", fontweight="bold", loc="left")
    ax.set_xlabel(r"Number of Candidates ($N$)")
    ax.set_ylabel(r"Kendall's $\tau$ (Median [IQR])")
    ax.set_ylim(-0.05, 1.05)
    ax.yaxis.set_major_locator(MultipleLocator(0.20))
    if cands:
        ax.set_xticks(cands)
    if ax.get_legend():
        ax.get_legend().remove()

    # (B1) TopChoice vs Sample Size n
    ax = axes[1, 0]
    plot_method_lines(ax, df_sample, "SampleSize", "TopChoice")
    ax.set_title(r"(B1) Top-Choice Recovery vs. Sample Size ($\mathbf{n}$)", fontweight="bold", loc="left")
    ax.set_xlabel(r"Sample Size ($n$)")
    ax.set_ylabel("Top-Choice Recovery (Mean [95% CI], %)")
    ax.set_ylim(-0.02, 1.05)
    ax.yaxis.set_major_locator(MultipleLocator(0.20))
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    samples = sorted(df_sample["SampleSize"].dropna().unique())
    if samples:
        ax.set_xticks(samples)
    if ax.get_legend():
        ax.get_legend().remove()

    # (B2) Kendall Tau vs Sample Size n
    ax = axes[1, 1]
    plot_method_lines(ax, df_sample, "SampleSize", "KendallTau", estimator=np.median, errorbar=("pi", 50))
    ax.set_title(r"(B2) Rank Correlation vs. Sample Size ($\mathbf{n}$)", fontweight="bold", loc="left")
    ax.set_xlabel(r"Sample Size ($n$)")
    ax.set_ylabel(r"Kendall's $\tau$ (Median [IQR])")
    ax.set_ylim(-0.05, 1.05)
    ax.yaxis.set_major_locator(MultipleLocator(0.20))
    if samples:
        ax.set_xticks(samples)
    if ax.get_legend():
        ax.get_legend().remove()

    add_external_legend(fig, axes[0, 0], ncol=4, y_pos=0.015)
    plt.tight_layout(rect=[0, 0.05, 1, 0.91])
    save_figure_dual(fig, output_path, pdf_path)
    plt.close(fig)
    return fig


def plot_pooled_compensatory_stress(
    df: pd.DataFrame,
    output_path: Path,
    pdf_path: Optional[Path] = None
) -> Optional[plt.Figure]:
    """
    Plots pooled non-compensatory diagnostic stress test evaluating flawed model protection.

    Syntax:
        fig = plot_pooled_compensatory_stress(df, output_path, pdf_path)

    Description:
        Displays pooled diagnostic metrics evaluating resistance against compensatory error:
        (A) Safe Model Recovery Rate (C1 as Rank 1)
        (B) Compensatory Failure Rate (C_flawed ranked in top half)
        (C) Mean Rank Displacement (|Rank - TrueRank|)

    Parameters:
        df (pd.DataFrame): Simulation results dataset.
        output_path (Path): Destination filesystem path for the output PNG graphic.
        pdf_path (Optional[Path]): Optional destination path for standalone vector PDF.

    Returns:
        Optional[plt.Figure]: Rendered matplotlib Figure instance (closed before return).

    Author:
        Lukas von Erdmannsdorff
    """
    if "Suite" not in df.columns:
        return None
    sub = df[df["Suite"] == "Compensatory"]
    if sub.empty:
        return None

    methods = [m for m in TARGET_METHODS_WITH_ALIAS if m in sub["Method"].unique()]

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.0))
    fig.suptitle("Non-Compensatory Diagnostic Stress Test", fontweight="bold", fontsize=13.0, y=0.985)
    K = get_runs_per_point(sub)
    fig.text(
        0.5, 0.925,
        rf"$\mathbf{{K = {K}}}$ runs per condition",
        ha="center", va="top", fontsize=11.5, fontweight="bold", color="#222222"
    )

    # (A) Safe Model Recovery Rate (Binary Rate: Mean with 95% CI)
    ax = axes[0]
    sns.barplot(
        data=sub, x="Method", y="TopChoice", order=methods, palette=COLORS, hue="Method", dodge=False,
        ax=ax, errorbar=("ci", 95), capsize=0.08, edgecolor="#333333", linewidth=1.1
    )
    if ax.get_legend():
        ax.get_legend().remove()
    annotate_percentage_bars(ax)
    ax.set_title(r"(A) Safe Model Recovery ($\mathbf{C_1}$ as Rank 1)", fontweight="bold", loc="left")
    ax.set_xlabel("")
    ax.set_ylabel("Safe Model Recovery (Mean [95% CI], %)")
    ax.set_ylim(0, 1.18)
    ax.yaxis.set_major_locator(MultipleLocator(0.20))
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    ax.tick_params(labelleft=True)

    # (B) Compensatory Failure Rate (Binary Rate: Mean with 95% CI)
    ax = axes[1]
    sns.barplot(
        data=sub, x="Method", y="CompensatoryError", order=methods, palette=COLORS, hue="Method", dodge=False,
        ax=ax, errorbar=("ci", 95), capsize=0.08, edgecolor="#333333", linewidth=1.1
    )
    if ax.get_legend():
        ax.get_legend().remove()
    annotate_percentage_bars(ax)
    ax.set_title(r"(B) Compensatory Failure Rate ($\mathbf{C}_{\mathbf{flawed}}$ in Top Ranks)", fontweight="bold", loc="left")
    ax.set_xlabel("")
    ax.set_ylabel("Compensatory Failure (Mean [95% CI], %)")
    ax.set_ylim(0, 1.18)
    ax.yaxis.set_major_locator(MultipleLocator(0.20))
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    ax.tick_params(labelleft=True)

    # (C) Mean Rank Displacement
    ax = axes[2]
    sns.boxplot(
        data=sub, x="Method", y="RankDisplacement", order=methods, palette=COLORS, hue="Method", dodge=False,
        ax=ax, **BOXPLOT_STYLE
    )
    if ax.get_legend():
        ax.get_legend().remove()
    ax.set_title(r"(C) Mean Rank Displacement ($\mathbf{|Rank - TrueRank|}$)", fontweight="bold", loc="left")
    ax.set_xlabel("")
    ax.set_ylabel("Rank Displacement (Median [IQR])")
    ax.set_ylim(-0.05, 3.2)
    ax.yaxis.set_major_locator(MultipleLocator(0.5))
    ax.tick_params(labelleft=True)

    plt.tight_layout(rect=[0, 0.04, 1, 0.86])
    save_figure_dual(fig, output_path, pdf_path)
    plt.close(fig)
    return fig


def plot_pooled_sensitivity_summary(
    df: pd.DataFrame,
    output_path: Path,
    pdf_path: Optional[Path] = None
) -> Optional[plt.Figure]:
    """
    Plots pooled summary across Effect Magnitude and Metric Correlation sensitivity suites.

    Syntax:
        fig = plot_pooled_sensitivity_summary(df, output_path, pdf_path)

    Description:
        Displays side-by-side sensitivity comparisons across experimental suites:
        (A) Effect Magnitude Sensitivity (Small, Medium, Large separation).
        (B) Collinearity Robustness (Independent rho = 0.0 vs. Correlated rho = 0.5).

    Parameters:
        df (pd.DataFrame): Simulation results dataset.
        output_path (Path): Destination filesystem path for the output PNG graphic.
        pdf_path (Optional[Path]): Optional destination path for standalone vector PDF.

    Returns:
        Optional[plt.Figure]: Rendered matplotlib Figure instance (closed before return).

    Author:
        Lukas von Erdmannsdorff
    """
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.0))
    fig.suptitle("Sensitivity Benchmarks: Effect Size and Collinearity", fontweight="bold", fontsize=13.0, y=0.985)
    K = get_runs_per_point(df)
    fig.text(
        0.5, 0.925,
        rf"$\mathbf{{K = {K}}}$ runs per point",
        ha="center", va="top", fontsize=11.5, fontweight="bold", color="#222222"
    )

    has_cands = "Candidates" in df.columns and not df["Candidates"].dropna().empty
    ref_N = (
        DEFAULT_CANDIDATES if (has_cands and DEFAULT_CANDIDATES in df["Candidates"].values)
        else (df["Candidates"].dropna().iloc[0] if has_cands else DEFAULT_CANDIDATES)
    )
    cand_mask = (df["Candidates"] == ref_N) if has_cands else True
    # Match summaries.py core-baseline stratification so non-baseline Core rows never leak into sensitivity panels.
    core_baseline_mask = (
        (df["Suite"] == SUITE_CORE)
        & cand_mask
        & (df["SampleSize"] == DEFAULT_SAMPLE_SIZE)
        & (df["Noise"] == DEFAULT_NOISE)
        & ((df["EffectMagnitude"] == DEFAULT_EFFECT) if "EffectMagnitude" in df.columns else True)
        & ((df["Correlation"] == DEFAULT_CORRELATION) if "Correlation" in df.columns else True)
    )

    # Panel 1: Effect Magnitude (Small, Medium, Large)
    order_eff = ["Small", "Medium", "Large"]
    sub_eff = df[
        (df["Suite"].isin(["EffectSensitivity", SUITE_EFFECT]) & (df["EffectMagnitude"].isin(order_eff))) |
        core_baseline_mask
    ]
    if not sub_eff.empty:
        sns.barplot(
            data=sub_eff, x="EffectMagnitude", y="TopChoice", hue="Method",
            order=order_eff, palette=COLORS, ax=axes[0], errorbar=("ci", 95), capsize=0.08
        )
        axes[0].set_title(r"(A) Effect Size Sensitivity", fontweight="bold", loc="left")
        axes[0].set_xlabel("Effect Size (Median Cliff's d [Range])")
        axes[0].set_ylabel("Top-Choice Recovery (Mean [95% CI], %)")
        axes[0].set_ylim(0, 1.05)
        axes[0].yaxis.set_major_locator(MultipleLocator(0.20))
        axes[0].yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
        if axes[0].get_legend():
            axes[0].get_legend().remove()

    # Panel 2: Correlation Sensitivity (rho = 0.0 vs rho = 0.5)
    sub_corr = df[
        (df["Suite"].isin(["CorrelationSensitivity", SUITE_CORRELATION]) & (df["Correlation"].isin([0.0, 0.5]))) |
        core_baseline_mask
    ].copy()
    if not sub_corr.empty:
        sub_corr["CorrelationLabel"] = sub_corr["Correlation"].map({0.0: r"Independent ($\rho = 0.0$)", 0.5: r"Correlated ($\rho = 0.5$)"})
        order_corr = [r"Independent ($\rho = 0.0$)", r"Correlated ($\rho = 0.5$)"]
        sns.barplot(
            data=sub_corr, x="CorrelationLabel", y="TopChoice", hue="Method",
            order=order_corr, palette=COLORS, ax=axes[1], errorbar=("ci", 95), capsize=0.08
        )
        axes[1].set_title(r"(B) Collinearity Robustness ($\boldsymbol{\rho} = \mathbf{0.0}$ vs. $\boldsymbol{\rho} = \mathbf{0.5}$)", fontweight="bold", loc="left")
        axes[1].set_xlabel("Inter-Metric Correlation Condition")
        axes[1].set_ylabel("Top-Choice Recovery (Mean [95% CI], %)")
        axes[1].set_ylim(0, 1.05)
        axes[1].yaxis.set_major_locator(MultipleLocator(0.20))
        axes[1].yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
        if axes[1].get_legend():
            axes[1].get_legend().remove()

    add_external_legend(fig, axes[0], ncol=4, y_pos=-0.06)
    plt.tight_layout(rect=[0, 0.06, 1, 0.86])
    save_figure_dual(fig, output_path, pdf_path)
    plt.close(fig)
    return fig


__all__ = [
    "plot_pooled_core_distributions",
    "plot_pooled_core_marginal_scales",
    "plot_pooled_compensatory_stress",
    "plot_pooled_sensitivity_summary",
]
