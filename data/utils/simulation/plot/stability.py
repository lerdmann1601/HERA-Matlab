"""
Candidate-Level Middle-Field Rank Stability Figure (Figure 10).

Renders non-parametric rank dispersion (IQR) and observed assigned rank
fidelity (Median +/- IQR vs. y = x) across candidate scales (N in {10, 12, 14}),
supporting both baseline-filtered and pooled-noise evaluation modes.

Author: Lukas von Erdmannsdorff
"""

from pathlib import Path
from typing import Optional

import matplotlib.pyplot as plt
import pandas as pd

from .config import (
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
from .styles import TARGET_METHODS_WITH_ALIAS


def plot_candidate_rank_stability(
    output_path: Path,
    rank_data_path: Optional[Path] = None,
    pdf_path: Optional[Path] = None,
    noise_filter: Optional[float] = DEFAULT_NOISE
) -> None:
    """
    Plots Middle-Field Rank Stability across candidate scales using Non-Parametric Median and IQR.

    Syntax:
        plot_candidate_rank_stability(output_path, rank_data_path, pdf_path)

    Description:
        Renders candidate-level rank dispersion and assigned rank fidelity across candidate
        scales (N in {10, 12, 14}).
        Row 1 shows rank dispersion as Interquartile Range (IQR = Q75 - Q25), exposing
        rank volatility in the crowded middle field.
        Row 2 shows observed assigned ranks (Median +/- IQR error bars) against the ground-truth
        diagonal (y = x).

    Parameters:
        output_path (Path): Destination filesystem path for the output PNG graphic.
        rank_data_path (Optional[Path]): Path to candidate_ranks.csv recording trial-level rankings.
        pdf_path (Optional[Path]): Optional destination path for standalone vector PDF.
        noise_filter (Optional[float]): Noise level filter (default: DEFAULT_NOISE); None pools all noise levels.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    # Search only explicit path and run-local directories (never pull unrelated DATA_DIR/Simulation_Output runs).
    explicit_candidates = [
        rank_data_path,
        output_path.parent / "candidate_ranks.csv",
        output_path.parent / "CSVs" / "candidate_ranks.csv",
        output_path.parent.parent / "CSVs" / "candidate_ranks.csv",
        output_path.parent.parent / "candidate_ranks.csv",
        output_path.parent / "candidate_rank_stability.csv",
        output_path.parent.parent / "candidate_rank_stability.csv",
    ]
    target_csv = find_candidate_ranks_csv(
        explicit_candidates=explicit_candidates,
        search_bases=[output_path.parent, output_path.parent.parent],
        glob_patterns=("CSVs/candidate_ranks*.csv", "candidate_ranks*.csv"),
        reverse=True,
    )

    if not target_csv:
        print("    [Notice] candidate_ranks.csv / candidate_rank_stability.csv not found. Skipped Figure 10.")
        return

    df_ranks = pd.read_csv(target_csv)
    if df_ranks.empty or "TrueRank" not in df_ranks.columns or df_ranks["TrueRank"].dropna().empty:
        print("    [Notice] candidate_ranks.csv contains no valid rank data. Skipped Figure 10.")
        return

    if "Suite" in df_ranks.columns:
        df_noncomp = df_ranks[~df_ranks["Suite"].astype(str).str.contains("Compensatory", case=False)]
        if not df_noncomp.empty:
            df_ranks = df_noncomp

    df_ranks = df_ranks[df_ranks["Method"].isin(TARGET_METHODS_WITH_ALIAS)]
    if df_ranks.empty:
        print("    [Notice] candidate_ranks.csv contains none of the target methods. Skipped Figure 10.")
        return

    # Restrict to the baseline condition when noise_filter is specified (or pool across all noise levels if None)
    req_cols = {"SampleSize", "Noise", "EffectMagnitude", "Correlation"}
    if req_cols.issubset(df_ranks.columns):
        mask = (
            (df_ranks["SampleSize"] == DEFAULT_SAMPLE_SIZE)
            & (df_ranks["EffectMagnitude"] == DEFAULT_EFFECT)
            & (df_ranks["Correlation"] == DEFAULT_CORRELATION)
        )
        if noise_filter is not None:
            mask = mask & (df_ranks["Noise"] == noise_filter)
        df_base = df_ranks[mask]
        if not df_base.empty:
            df_ranks = df_base

    # Detect candidate scales present in dataset (cast cleanly to int so float64 NaN columns never break range())
    scales = (
        sorted(int(c) for c in df_ranks["Candidates"].dropna().unique())
        if "Candidates" in df_ranks.columns else []
    )
    if not scales:
        max_rank = int(df_ranks["TrueRank"].dropna().max())
        scales = [max_rank]

    # Display target scales (10, 12, 14 if available, otherwise existing scales)
    desired_scales = [s for s in [10, 12, 14] if s in scales]
    if not desired_scales:
        desired_scales = scales[:3] if len(scales) >= 3 else scales

    num_cols = len(desired_scales)
    fig, axes = plt.subplots(2, num_cols, figsize=(5.5 * num_cols, 9.6), squeeze=False)

    for col_idx, N in enumerate(desired_scales):
        sub_scale = df_ranks[df_ranks["Candidates"] == N] if "Candidates" in df_ranks.columns else df_ranks

        # --- Top Row: Non-Parametric Rank Dispersion (IQR = Q75 - Q25) ---
        plot_candidate_iqr_panel(
            ax=axes[0, col_idx],
            sub_ranks=sub_scale,
            num_candidates=N,
            title=f"(A{col_idx+1}) Rank Dispersion (IQR, N = {N})",
            title_fontsize=11.5,
            label_fontsize=11,
        )

        # --- Bottom Row: Observed Assigned Rank (Median ± IQR Error Bars) vs Ground Truth ---
        plot_assigned_vs_true_rank_panel(
            ax=axes[1, col_idx],
            sub_ranks=sub_scale,
            num_candidates=N,
            title=f"(B{col_idx+1}) Assigned Rank vs. Ground Truth (N = {N})",
            title_fontsize=11.5,
            label_fontsize=11,
            diagonal_label="Ground Truth Rank ($y = x$)",
        )

    add_external_legend(fig, axes[0, 0], ncol=4, y_pos=-0.04)
    cand_str = ", ".join(map(str, desired_scales))
    # Compute exact pooled trials per candidate point and accurate noise label for both filtered and pooled modes
    if {"Candidates", "Method", "Candidate"}.issubset(df_ranks.columns) and not df_ranks.empty:
        K = int(round(float(df_ranks.groupby(["Candidates", "Method", "Candidate"]).size().median())))
    else:
        K = get_runs_per_point(df_ranks)
    # Derive subtitle metadata from the actually plotted df_ranks so fallback subsets (e.g., HERA_SMOKE_TEST) are labeled accurately.
    if "SampleSize" in df_ranks.columns and not df_ranks["SampleSize"].dropna().empty:
        u_n = sorted(int(v) for v in df_ranks["SampleSize"].dropna().unique())
        n_str = rf"\mathbf{{n = {u_n[0]}}}" if len(u_n) == 1 else rf"\mathbf{{n \in \{{{', '.join(map(str, u_n))}\}}}}"
    else:
        n_str = r"\mathbf{n = 50}"
    if "Noise" in df_ranks.columns and not df_ranks["Noise"].dropna().empty:
        unique_noises = sorted(df_ranks["Noise"].dropna().unique())
        if len(unique_noises) == 1:
            sigma_str = rf"\boldsymbol{{\sigma = {unique_noises[0]:g}\%}}"
        else:
            noise_vals = ", ".join(f"{n:g}" for n in unique_noises)
            sigma_str = rf"\boldsymbol{{\sigma \in \{{{noise_vals}\}}\%}}"
    elif noise_filter is not None:
        sigma_str = rf"\boldsymbol{{\sigma = {noise_filter:g}\%}}"
    else:
        sigma_str = r"\boldsymbol{\sigma = \mathrm{pooled}}"
    if "Correlation" in df_ranks.columns and not df_ranks["Correlation"].dropna().empty:
        u_rho = sorted(df_ranks["Correlation"].dropna().unique())
        rho_str = rf"\boldsymbol{{\rho = {u_rho[0]:g}}}" if len(u_rho) == 1 else rf"\boldsymbol{{\rho \in \{{{', '.join(f'{r:g}' for r in u_rho)}\}}}}"
    else:
        rho_str = r"\boldsymbol{\rho = 0.0}"
    fig.suptitle("Candidate-Level Rank Stability Across Scales", fontweight="bold", fontsize=13.5, y=0.985)
    fig.text(
        0.5, 0.950,
        rf"$\mathbf{{N \in \{{{cand_str}\}}}}$, ${n_str}$, ${sigma_str}$, ${rho_str}$, $\mathbf{{K = {K}}}$ runs per point",
        ha="center", va="top", fontsize=11.5, fontweight="bold", color="#222222"
    )
    plt.tight_layout(rect=[0, 0.05, 1, 0.91])
    save_figure_dual(fig, output_path, pdf_path)
    plt.close(fig)


__all__ = ["plot_candidate_rank_stability"]
