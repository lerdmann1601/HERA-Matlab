"""
Candidate Ground-Truth Profiles CSV & 300 DPI Publication Graphics Export.

Simulates empirical ground-truth distributions across candidate scales
(N in {10, 12, 14}), exports candidate_profiles_<timestamp>.csv, and renders
both candidate_profiles_<timestamp>.png and candidate_table_<timestamp>.png.

Author: Lukas von Erdmannsdorff
"""

from pathlib import Path
from typing import Callable, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def _simulate_candidate_profiles(
    candidate_scales: List[int],
    get_ground_truth_means: Callable,
    delta: float,
    noise: float,
    sample_size: int,
    n_sims: int,
    seed: int
) -> pd.DataFrame:
    """Simulates deterministic ground-truth candidate profiles across candidate scales."""
    records = []
    for N in candidate_scales:
        means, order = get_ground_truth_means("Core", N, delta)
        rng = np.random.default_rng(seed + N)

        for rank_idx, cand in enumerate(order, 1):
            mu = means[cand]
            # Pool unclipped synthetic observation samples to match synthesis.py data generation
            trials = rng.normal(loc=mu, scale=noise, size=(n_sims, sample_size, 3))
            all_obs = trials.reshape(-1, 3)

            # Benchmark Ground-Truth Role Rationale (strings retained verbatim for bit-identity with archived CSVs)
            if cand == "C1":
                role = "True Rank 1: Multi-Criteria Leader (M2 margin over C2 by +7.0%)"
            elif cand == "C2":
                role = "True Rank 2: Primary Metric Leader (Highest M1=80.0%, baseline M2/M3)"
            elif cand == "C3":
                role = "True Rank 3: Secondary Criterion Margin (M2 margin over C4/C5 by Delta)"
            elif cand == "C4":
                role = "True Rank 4: Tertiary Criterion Margin (M3 margin over C5 by Delta)"
            elif cand == "C5":
                role = "True Rank 5: Multi-Criteria Baseline (Baseline M1-M3)"
            elif rank_idx == N:
                role = f"True Rank {N}: Asymmetric Multi-Criteria Profile (M2 deficit: 60.0%, elevated M3: 99.0%)"
            else:
                role = f"True Rank {rank_idx}: Monotonic Baseline Step (Descending M1 gradient, baseline M2/M3)"

            records.append({
                "Candidates_N": N,
                "Candidate": cand,
                "True_Rank": rank_idx,
                "Ranking_Role": role,
                "M1_True_Mean": round(float(mu[0]), 2),
                "M1_Simulated_Median": round(float(np.median(all_obs[:, 0])), 2),
                "M1_Simulated_IQR": round(float(np.percentile(all_obs[:, 0], 75) - np.percentile(all_obs[:, 0], 25)), 2),
                "M1_Simulated_Q1": round(float(np.percentile(all_obs[:, 0], 25)), 2),
                "M1_Simulated_Q3": round(float(np.percentile(all_obs[:, 0], 75)), 2),
                "M2_True_Mean": round(float(mu[1]), 2),
                "M2_Simulated_Median": round(float(np.median(all_obs[:, 1])), 2),
                "M2_Simulated_IQR": round(float(np.percentile(all_obs[:, 1], 75) - np.percentile(all_obs[:, 1], 25)), 2),
                "M2_Simulated_Q1": round(float(np.percentile(all_obs[:, 1], 25)), 2),
                "M2_Simulated_Q3": round(float(np.percentile(all_obs[:, 1], 75)), 2),
                "M3_True_Mean": round(float(mu[2]), 2),
                "M3_Simulated_Median": round(float(np.median(all_obs[:, 2])), 2),
                "M3_Simulated_IQR": round(float(np.percentile(all_obs[:, 2], 75) - np.percentile(all_obs[:, 2], 25)), 2),
                "M3_Simulated_Q1": round(float(np.percentile(all_obs[:, 2], 25)), 2),
                "M3_Simulated_Q3": round(float(np.percentile(all_obs[:, 2], 75)), 2),
            })

    return pd.DataFrame(records)


def _render_candidate_profiles_figure(
    df_cands: pd.DataFrame,
    candidate_scales: List[int],
    png_path: Path
) -> None:
    """Renders 3-panel ground-truth candidate profile curves (Median [IQR]) across scales."""
    fig, axes = plt.subplots(1, 3, figsize=(19, 6.8), dpi=300, sharey=False)

    # Colorblind-safe palette (Wong / Okabe-Ito compliant)
    # M1: Accessible Blue (#0173b2), Circle, Solid
    # M2: High-contrast Amber (#de8f05), Square, Dashed
    # M3: Soft Purple (#cc78bc), Triangle, Dash-dot
    # Guarantees complete accessibility across protanopia, deuteranopia, tritanopia, and monochrome print
    metric_colors = {
        "M1": "#0173b2",  # Accessible Blue
        "M2": "#de8f05",  # High-contrast Amber
        "M3": "#cc78bc",  # Soft Purple
    }
    metric_labels = {
        "M1": "M1 (Primary Metric)",
        "M2": "M2 (Secondary Metric)",
        "M3": "M3 (Tertiary Metric)",
    }
    metric_styles = {
        "M1": {"marker": "o", "linestyle": "-", "linewidth": 2.4, "markersize": 7.0},
        "M2": {"marker": "s", "linestyle": "--", "linewidth": 2.0, "markersize": 6.5},
        "M3": {"marker": "^", "linestyle": "-.", "linewidth": 2.0, "markersize": 6.5},
    }

    for ax_idx, N in enumerate(candidate_scales):
        ax = axes[ax_idx]
        df_sub = df_cands[df_cands["Candidates_N"] == N]
        order = df_sub["Candidate"].tolist()
        x_indices = np.arange(len(order))

        for m_key in ["M1", "M2", "M3"]:
            col = metric_colors[m_key]
            lbl = metric_labels[m_key] if ax_idx == 0 else None
            meds = df_sub[f"{m_key}_Simulated_Median"].values
            q1s = df_sub[f"{m_key}_Simulated_Q1"].values
            q3s = df_sub[f"{m_key}_Simulated_Q3"].values
            yerr = [meds - q1s, q3s - meds]
            m_style = metric_styles[m_key]

            ax.errorbar(
                x_indices, meds, yerr=yerr,
                fmt=m_style["marker"],
                color=col,
                linestyle=m_style["linestyle"],
                label=lbl,
                linewidth=m_style["linewidth"],
                markersize=m_style["markersize"],
                capsize=3.5,
                capthick=1.1,
                elinewidth=1.1,
                alpha=0.92,
                zorder=3
            )
            ax.fill_between(x_indices, q1s, q3s, color=col, alpha=0.12, zorder=2)

        ax.set_title(f"Candidate Profiles (N = {N})", fontsize=11.5, fontweight="bold", pad=10)
        ax.set_xticks(x_indices)
        x_tick_labels = df_sub["Candidate"].tolist()
        ax.set_xticklabels(x_tick_labels, fontsize=9.5)
        ax.set_xlabel("Candidates in Ground-Truth Order (Rank 1 to N)", fontsize=11.0, labelpad=8)
        ax.set_ylabel("Metric Level (Median [IQR], %)", fontsize=11.0, labelpad=8)
        ax.tick_params(labelleft=True)

        ax.set_ylim(52, 105)
        ax.grid(True, linestyle="--", alpha=0.45, zorder=1)
        ax.set_facecolor("#FAFAFA")

    fig.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, -0.04),
        ncol=3,
        frameon=True,
        facecolor="white",
        edgecolor="#CCCCCC",
        fontsize=10.5
    )
    fig.suptitle(
        "Ground-Truth Candidate Profiles",
        fontsize=13.5,
        fontweight="bold",
        y=0.985
    )
    fig.text(
        0.5, 0.945,
        "Candidate input presentation order was randomly permuted across trials to eliminate positional bias",
        ha="center", va="top", fontsize=11.5, fontweight="bold", color="#222222"
    )
    plt.tight_layout()
    fig.subplots_adjust(bottom=0.15, top=0.845)
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def _render_candidate_table_figure(
    candidate_scales: List[int],
    get_ground_truth_means: Callable,
    delta: float,
    table_png_path: Path
) -> None:
    """Renders 3-panel ground-truth candidate taxonomy table graphic across scales."""
    fig_tab, axes_tab = plt.subplots(1, 3, figsize=(20, 7.2), dpi=300)

    for ax_idx, N in enumerate(candidate_scales):
        ax_t = axes_tab[ax_idx]
        ax_t.axis("off")
        means_t, order_t = get_ground_truth_means("Core", N, delta)

        table_data = []
        for rank_idx, c in enumerate(order_t, 1):
            mu_t = means_t[c]
            if c == "C1":
                role_short = "Multi-Criteria Leader (M2 Margin)"
            elif c == "C2":
                role_short = "Primary Metric Leader (Highest M1)"
            elif c == "C3":
                role_short = "Secondary Metric Margin (M2 Step)"
            elif c == "C4":
                role_short = "Tertiary Metric Margin (M3 Step)"
            elif c == "C5":
                role_short = "Multi-Criteria Baseline (M1–M3)"
            elif rank_idx == N:
                role_short = "Asymmetric Profile (Low M2, High M3)"
            else:
                role_short = "Monotonic Baseline Step"

            table_data.append([
                f"{c} (Rank {rank_idx})",
                f"{mu_t[0]:.1f}%",
                f"{mu_t[1]:.1f}%",
                f"{mu_t[2]:.1f}%",
                role_short
            ])

        df_t = pd.DataFrame(
            table_data,
            columns=["Candidate", "Metric M1", "Metric M2", "Metric M3", "Benchmarking Role"]
        )

        col_widths_t = [0.18, 0.16, 0.16, 0.16, 0.34]
        row_height = 0.82 / 15.0
        t_height = (len(df_t) + 1) * row_height
        t_bottom = 0.88 - t_height

        table_t = ax_t.table(
            cellText=df_t.values,
            colLabels=df_t.columns,
            colWidths=col_widths_t,
            cellLoc="center",
            bbox=[0.0, t_bottom, 1.0, t_height]
        )
        table_t.auto_set_font_size(False)
        table_t.set_fontsize(8.5)

        for (row, col), cell in table_t.get_celld().items():
            cell.set_edgecolor("#CCCCCC")
            cell.set_linewidth(0.7)
            if row == 0:
                cell.set_facecolor("#2B3E50")
                cell.set_text_props(color="white", weight="bold", fontsize=9.0)
            else:
                cand = order_t[row - 1]
                if cand == "C1":
                    cell.set_facecolor("#E8F0FE")
                elif cand == "C2":
                    cell.set_facecolor("#E6F4EA")
                elif cand == "C4":
                    cell.set_facecolor("#FEF3E2")
                elif row == len(order_t):
                    cell.set_facecolor("#F3E8FD")
                elif row % 2 == 1:
                    cell.set_facecolor("#F8F9FA")
                else:
                    cell.set_facecolor("#FFFFFF")

        ax_t.set_title(
            f"Candidate Hierarchy (N = {N})",
            fontsize=11.5,
            fontweight="bold",
            pad=8
        )

    fig_tab.suptitle(
        "Ground-Truth Benchmark Calibration",
        fontsize=13.5,
        fontweight="bold",
        y=0.98
    )
    plt.tight_layout()
    fig_tab.subplots_adjust(top=0.88, bottom=0.04)
    fig_tab.savefig(table_png_path, dpi=300, bbox_inches="tight")
    plt.close(fig_tab)


def save_candidate_configuration(
    out_dir: Path,
    timestamp: str,
    graphics_dir: Optional[Path] = None,
    delta: float = 5.0,
    noise: float = 4.0,
    sample_size: int = 50,
    n_sims: int = 1000,
    seed: int = 123
) -> Tuple[Path, Path]:
    """
    Exports ground-truth candidate benchmark profiles to CSV and renders 300 DPI publication graphics.

    Syntax:
        csv_path, png_path = save_candidate_configuration(out_dir, timestamp, graphics_dir, delta, noise, sample_size, n_sims, seed)

    Description:
        Simulates empirical distributions for all candidate models across scales N in {10, 12, 14},
        details individual candidate roles and metrics, and exports both tabular CSVs and high-res
        publication profile curves and taxonomy tables.

    Parameters:
        out_dir (Path): Output directory for CSV table.
        timestamp (str): Execution timestamp string.
        graphics_dir (Optional[Path]): Directory for rendered publication graphics.
        delta (float): Ground-truth effect delta (%) [default: 5.0].
        noise (float): Gaussian noise sigma (%) [default: 4.0].
        sample_size (int): Evaluation sample size n [default: 50].
        n_sims (int): Number of simulated trials for distribution estimation [default: 1000].
        seed (int): PRNG seed for deterministic profile generation [default: 123].

    Returns:
        Tuple[Path, Path]: Tuple of (csv_path, png_path).

    Author:
        Lukas von Erdmannsdorff
    """
    from ..synthesis import get_ground_truth_means

    candidate_scales = [10, 12, 14]
    df_cands = _simulate_candidate_profiles(
        candidate_scales=candidate_scales,
        get_ground_truth_means=get_ground_truth_means,
        delta=delta,
        noise=noise,
        sample_size=sample_size,
        n_sims=n_sims,
        seed=seed,
    )

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / f"candidate_profiles_{timestamp}.csv"
    df_cands.to_csv(csv_path, index=False)

    # Render Publication Graphics (profiles curve & visual taxonomy table across N=10, 12, 14)
    target_graphics_dir = Path(graphics_dir) if graphics_dir is not None else out_dir
    target_graphics_dir.mkdir(parents=True, exist_ok=True)
    png_path = target_graphics_dir / f"candidate_profiles_{timestamp}.png"
    table_png_path = target_graphics_dir / f"candidate_table_{timestamp}.png"

    _render_candidate_profiles_figure(df_cands, candidate_scales, png_path)
    _render_candidate_table_figure(candidate_scales, get_ground_truth_means, delta, table_png_path)

    return csv_path, png_path


__all__ = ["save_candidate_configuration"]
