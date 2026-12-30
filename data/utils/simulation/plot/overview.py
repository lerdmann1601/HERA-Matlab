"""
Master 8-Panel Publication Benchmark Validation Overview (Figure 1).

Renders the comprehensive 2x4 multi-dimensional validation overview comparing
HERA against TOPSIS, Borda Count, and Wilcoxon-Copeland across noise sweeps
and structural robustness dimensions.

Author: Lukas von Erdmannsdorff
"""

from pathlib import Path
from typing import Optional

import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, PercentFormatter
import numpy as np
import pandas as pd

from .config import (
    DEFAULT_CANDIDATES,
    DEFAULT_CORRELATION,
    DEFAULT_EFFECT,
    DEFAULT_NOISE,
    DEFAULT_SAMPLE_SIZE,
)
from .io import get_runs_per_point, save_figure_dual
from .primitives import add_external_legend, plot_method_lines
from .styles import METHOD_SPECS, TARGET_METHODS_WITH_ALIAS


def plot_master_overview(
    df: pd.DataFrame,
    output_path: Path,
    pdf_path: Optional[Path] = None,
    df_ranks: Optional[pd.DataFrame] = None
) -> None:
    r"""Generates the comprehensive 8-panel Master Overview figure directly addressing Reviewer Point 6.

    Syntax:
        plot_master_overview(df, output_path, pdf_path=None, df_ranks=None)

    Description:
        Creates an 8-panel multi-dimensional validation figure summarizing core
        performance metrics across noise levels and sensitivity sweeps.

        Layout (2 rows x 4 columns):
          Top Row (Core Decision Metrics vs. Noise Level sigma):
            (A) Top-Choice Recovery Rate vs. Noise (sigma)
            (B) Complete-Rank Recovery Rate vs. Noise (sigma)
            (C) Pairwise Inversion Rate (False Superiority Rate / Kendall Distance) vs. Noise (sigma)
            (D) Monotonic Rank Alignment (Spearman's \rho) vs. Noise (\sigma)
          Bottom Row (Multi-Dimensional Robustness Dimensions):
            (E) Rank Fidelity vs. Sample Size (n = 25, 50, 100)
            (F) Scalability across Candidate Scale (N = 10, 12, 14)
            (G) Rank Fidelity vs. Effect Size Magnitude (Cliff's d \approx 0.25, 0.50, 0.80)
            (H) Robustness under Inter-Metric Collinearity (\rho = 0.0 vs. 0.5)

    Parameters:
        df (pd.DataFrame): Raw Monte Carlo simulation results dataset.
        output_path (Path): Target file path for the 300 DPI PNG figure.
        pdf_path (Optional[Path]): Optional target path for vector PDF export.
        df_ranks (Optional[pd.DataFrame]): Optional candidate ranks dataframe for rank fidelity.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    if df.empty or "Candidates" not in df.columns or df["Candidates"].dropna().empty:
        print("    [Notice] Empty dataset or missing 'Candidates' column. Skipped Master Overview plot.")
        return

    # Exclude Compensatory stress-test rows from Core/sensitivity overview panels to prevent trial contamination.
    df_noncomp = (
        df[~df["Suite"].astype(str).str.contains("Compensatory", case=False)]
        if "Suite" in df.columns else df
    )
    if df_noncomp.empty:
        df_noncomp = df
    ref_N = DEFAULT_CANDIDATES if DEFAULT_CANDIDATES in df_noncomp["Candidates"].values else df_noncomp["Candidates"].dropna().iloc[0]

    # Filter to reference condition for panels A, B, C, D (varying noise at standard n=50, d=0.50, rho=0.0)
    df_core = df_noncomp[
        (df_noncomp["Candidates"] == ref_N) &
        (df_noncomp["SampleSize"] == DEFAULT_SAMPLE_SIZE) &
        (df_noncomp["EffectMagnitude"] == DEFAULT_EFFECT) &
        (df_noncomp["Correlation"] == DEFAULT_CORRELATION)
    ]
    if df_core.empty:
        df_core = df_noncomp[
            (df_noncomp["Candidates"] == ref_N) &
            (df_noncomp["EffectMagnitude"] == DEFAULT_EFFECT) &
            (df_noncomp["Correlation"] == DEFAULT_CORRELATION)
        ]

    fig, axes = plt.subplots(2, 4, figsize=(18.5, 9.6))
    title_fontsize = 13.5
    subplot_title_fontsize = 11.5
    fig.suptitle("Benchmark Validation Overview", fontweight="bold", fontsize=title_fontsize, y=0.985)
    K_overview = get_runs_per_point(df_noncomp)
    core_n_vals = sorted(df_core["SampleSize"].dropna().unique()) if not df_core.empty and "SampleSize" in df_core.columns else [DEFAULT_SAMPLE_SIZE]
    if len(core_n_vals) == 1:
        n_label = rf"\mathbf{{n = {int(core_n_vals[0])}}}"
    else:
        n_label = rf"\mathbf{{n \in \{{{', '.join(str(int(v)) for v in core_n_vals)}\}}}}"
    fig.text(
        0.5, 0.948,
        rf"Default parameters (unless otherwise specified): $\mathbf{{N = {int(ref_N)}}}$, ${n_label}$, Cliff's $\mathbf{{d \approx 0.50}}$, $\boldsymbol{{\rho = 0.0}}$, $\mathbf{{K = {K_overview}}}$ runs per point",
        ha="center", va="top", fontsize=subplot_title_fontsize, fontweight="bold", color="#222222"
    )

    # (A) Top-Choice Recovery vs Noise
    ax = axes[0, 0]
    plot_method_lines(ax, df_core, "Noise", "TopChoice")
    ax.set_title("(A) Top-Choice Recovery vs. Noise", fontweight="bold", loc="left")
    ax.set_xlabel(r"Noise Level ($\sigma$, %)")
    ax.set_ylabel("Top-Choice Recovery (Mean [95% CI], %)")
    ax.tick_params(labelleft=True)
    ax.set_ylim(-0.02, 1.05)
    ax.yaxis.set_major_locator(MultipleLocator(0.20))
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))

    # (B) Total Rank Recovery vs Noise
    ax = axes[0, 1]
    plot_method_lines(ax, df_core, "Noise", "CompleteRank")
    ax.set_title("(B) Total Rank Recovery vs. Noise", fontweight="bold", loc="left")
    ax.set_xlabel(r"Noise Level ($\sigma$, %)")
    ax.set_ylabel("Total Rank Recovery (Mean [95% CI], %)")
    ax.tick_params(labelleft=True)
    ax.set_ylim(-0.02, 1.05)
    ax.yaxis.set_major_locator(MultipleLocator(0.20))
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))

    # (C) False Superiority vs Noise
    ax = axes[0, 2]
    plot_method_lines(ax, df_core, "Noise", "FalseSuperiority", estimator=np.median, errorbar=("pi", 50))
    ax.set_title("(C) Pairwise Inversion Rate (FSR) vs. Noise", fontweight="bold", loc="left")
    ax.set_xlabel(r"Noise Level ($\sigma$, %)")
    ax.set_ylabel("False Superiority (Median [IQR], %)")
    ax.tick_params(labelleft=True)
    ax.set_ylim(-0.005, 0.32)
    ax.yaxis.set_major_locator(MultipleLocator(0.05))
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))

    # (D) Monotonic Alignment (Spearman's rho) vs Noise
    ax = axes[0, 3]
    plot_method_lines(ax, df_core, "Noise", "SpearmanRho", estimator=np.median, errorbar=("pi", 50))
    ax.set_title(r"(D) Monotonic Alignment (Spearman's $\boldsymbol{\rho}$) vs. Noise", fontweight="bold", loc="left")
    ax.set_xlabel(r"Noise Level ($\sigma$, %)")
    ax.set_ylabel(r"Spearman's $\rho$ (Median [IQR])")
    ax.tick_params(labelleft=True)
    ax.set_ylim(0.65, 1.02)
    ax.yaxis.set_major_locator(MultipleLocator(0.10))

    # (E) Kendall Tau vs Sample Size (n = 25, 50, 100)
    ax = axes[1, 0]
    df_sample = df_noncomp[
        (df_noncomp["Candidates"] == ref_N) &
        (df_noncomp["Noise"] == DEFAULT_NOISE) &
        (df_noncomp["EffectMagnitude"] == DEFAULT_EFFECT) &
        (df_noncomp["Correlation"] == DEFAULT_CORRELATION)
    ]
    if df_sample.empty:
        df_sample = df_core
    plot_method_lines(ax, df_sample, "SampleSize", "KendallTau", estimator=np.median, errorbar=("pi", 50))
    ax.set_title("(E) Rank Fidelity vs. Sample Size", fontweight="bold", loc="left")
    ax.set_xlabel(r"Cohort Sample Size ($n$)")
    ax.set_ylabel(r"Kendall's $\tau$ (Median [IQR])")
    ax.tick_params(labelleft=True)
    ax.set_ylim(0.45, 1.02)
    ax.yaxis.set_major_locator(MultipleLocator(0.10))
    sample_ticks = sorted(df_sample["SampleSize"].dropna().unique())
    if sample_ticks:
        ax.set_xticks(sample_ticks)

    # (F) Candidate Scalability across Candidates N (N = 10, 12, 14)
    ax = axes[1, 1]
    df_cands = df_noncomp[
        (df_noncomp["SampleSize"] == DEFAULT_SAMPLE_SIZE) &
        (df_noncomp["Noise"] == DEFAULT_NOISE) &
        (df_noncomp["EffectMagnitude"] == DEFAULT_EFFECT) &
        (df_noncomp["Correlation"] == DEFAULT_CORRELATION)
    ]
    if df_cands.empty:
        df_cands = df_noncomp[
            (df_noncomp["Noise"] == DEFAULT_NOISE) &
            (df_noncomp["EffectMagnitude"] == DEFAULT_EFFECT) &
            (df_noncomp["Correlation"] == DEFAULT_CORRELATION)
        ]
    if df_cands.empty:
        df_cands = df_core
    plot_method_lines(ax, df_cands, "Candidates", "KendallTau", estimator=np.median, errorbar=("pi", 50))
    ax.set_title(r"(F) Scalability across Candidate Scale ($\mathbf{N}$)", fontweight="bold", loc="left")
    ax.set_xlabel(r"Number of Candidates ($N$)")
    ax.set_ylabel(r"Kendall's $\tau$ (Median [IQR])")
    ax.tick_params(labelleft=True)
    ax.set_ylim(0.45, 1.02)
    ax.yaxis.set_major_locator(MultipleLocator(0.10))
    cand_ticks = sorted(df_cands["Candidates"].dropna().unique())
    if cand_ticks:
        ax.set_xticks(cand_ticks)

    # (G) Effect Magnitude Sensitivity (Small, Medium, Large)
    ax = axes[1, 2]
    df_eff = df_noncomp[
        (df_noncomp["Candidates"] == ref_N) &
        (df_noncomp["SampleSize"] == DEFAULT_SAMPLE_SIZE) &
        (df_noncomp["Noise"] == DEFAULT_NOISE) &
        (df_noncomp["Correlation"] == DEFAULT_CORRELATION)
    ].copy()
    eff_labels = {
        "Small": "Small\n(d ≈ 0.25)",
        "Medium": "Medium\n(d ≈ 0.50)",
        "Large": "Large\n(d ≈ 0.80)"
    }
    df_eff["EffDisp"] = df_eff["EffectMagnitude"].map(eff_labels)
    eff_order = [eff_labels["Small"], eff_labels["Medium"], eff_labels["Large"]]
    for m in TARGET_METHODS_WITH_ALIAS:
        sub_m = df_eff[df_eff["Method"] == m]
        if sub_m.empty:
            continue
        spec = METHOD_SPECS[m]
        meds = [sub_m[sub_m["EffDisp"] == el]["KendallTau"].median() for el in eff_order]
        ax.plot(
            eff_order, meds, label=m, color=spec["color"], linestyle=spec["linestyle"],
            linewidth=spec["linewidth"], marker=spec["marker"], markersize=spec["markersize"],
            markerfacecolor=spec["markerfacecolor"], markeredgecolor=spec["markeredgecolor"],
            markeredgewidth=spec["markeredgewidth"], zorder=spec["zorder"]
        )
    ax.set_title("(G) Rank Fidelity vs. Effect Size Magnitude", fontweight="bold", loc="left")
    ax.set_xlabel(r"Effect Size (Cliff's $d$)")
    ax.set_ylabel(r"Kendall's $\tau$ (Median)")
    ax.tick_params(labelleft=True)
    ax.set_ylim(0.45, 1.02)
    ax.yaxis.set_major_locator(MultipleLocator(0.10))

    # (H) Correlation Sensitivity (rho = 0.0 vs 0.5)
    ax = axes[1, 3]
    df_corr = df_noncomp[
        (df_noncomp["Candidates"] == ref_N) &
        (df_noncomp["SampleSize"] == DEFAULT_SAMPLE_SIZE) &
        (df_noncomp["Noise"] == DEFAULT_NOISE) &
        (df_noncomp["EffectMagnitude"] == DEFAULT_EFFECT)
    ].copy()
    corr_labels = {0.0: "Independent\n(" + r"$\rho = 0.0$" + ")", 0.5: "Correlated\n(" + r"$\rho = 0.5$" + ")"}
    df_corr["CorrDisp"] = df_corr["Correlation"].map(corr_labels)
    corr_order = [corr_labels[0.0], corr_labels[0.5]]
    for m in TARGET_METHODS_WITH_ALIAS:
        sub_m = df_corr[df_corr["Method"] == m]
        if sub_m.empty:
            continue
        spec = METHOD_SPECS[m]
        meds = [sub_m[sub_m["CorrDisp"] == cl]["KendallTau"].median() for cl in corr_order]
        ax.plot(
            corr_order, meds, label=m, color=spec["color"], linestyle=spec["linestyle"],
            linewidth=spec["linewidth"], marker=spec["marker"], markersize=spec["markersize"],
            markerfacecolor=spec["markerfacecolor"], markeredgecolor=spec["markeredgecolor"],
            markeredgewidth=spec["markeredgewidth"], zorder=spec["zorder"]
        )
    ax.set_title(r"(H) Robustness under Metric Collinearity", fontweight="bold", loc="left")
    ax.set_xlabel(r"Inter-Metric Correlation ($\rho$)")
    ax.set_ylabel(r"Kendall's $\tau$ (Median)")
    ax.tick_params(labelleft=True)
    ax.set_ylim(0.45, 1.02)
    ax.yaxis.set_major_locator(MultipleLocator(0.10))

    # Strip internal subplot legends to prevent occluding data
    for a in axes.flat:
        if a.get_legend():
            a.get_legend().remove()

    # Unified external legend at bottom
    add_external_legend(fig, axes[0, 0], ncol=4, y_pos=-0.04)

    plt.tight_layout(rect=[0, 0.05, 1, 0.91])
    save_figure_dual(fig, output_path, pdf_path)
    plt.close(fig)


__all__ = ["plot_master_overview"]
