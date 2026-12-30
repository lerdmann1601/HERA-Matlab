"""
Reusable Publication Plotting Primitives & Shared Panel Renderers.

Provides core visualization building blocks used across individual benchmark
figures: concentric method line curves, consolidated external legends, percentage
bar annotations, and candidate-level rank dispersion / fidelity panels.

Author: Lukas von Erdmannsdorff
"""

from typing import Any, Dict, Optional, Sequence

import matplotlib
import matplotlib.legend
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import numpy as np
import pandas as pd
import seaborn as sns

from .styles import (
    COLORS,
    DODGE_OFFSETS,
    METHOD_SPECS,
    TARGET_METHODS,
    TARGET_METHODS_WITH_ALIAS,
)


def plot_method_lines(
    ax: plt.Axes,
    df_data: pd.DataFrame,
    x_col: str,
    y_col: str,
    show_ci: bool = True,
    estimator: Any = "mean",
    errorbar: Any = ("ci", 95)
) -> None:
    """Plots lines with concentric markers and hierarchical linestyles for all methods.

    Syntax:
        plot_method_lines(ax, df_data, x_col, y_col, show_ci=True, estimator='mean', errorbar=('ci', 95))

    Description:
        Renders method-specific curves across an experimental sweep with publication-grade
        styling. Enforces distinct visual markers, colors, line widths, and z-orders
        calibrated for colorblind accessibility and black-and-white print legibility.

    Parameters:
        ax (plt.Axes): Target matplotlib Axes instance.
        df_data (pd.DataFrame): Dataset containing experimental sweep data.
        x_col (str): Column name for the independent variable (X-axis).
        y_col (str): Column name for the dependent metric (Y-axis).
        show_ci (bool): Whether to calculate and display confidence intervals / error bands.
        estimator (Any): Aggregation function (e.g., 'mean', np.median).
        errorbar (Any): Error band specification for Seaborn (e.g., ('ci', 95), ('pi', 50)).

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    methods = [m for m in TARGET_METHODS_WITH_ALIAS if m in df_data["Method"].unique()]
    for m in methods:
        sub = df_data[df_data["Method"] == m]
        if sub.empty:
            continue
        spec = METHOD_SPECS[m]
        line_kws: Dict[str, Any] = {
            "linestyle": spec["linestyle"],
            "linewidth": spec["linewidth"],
            "marker": spec["marker"],
            "markersize": spec["markersize"],
            "markerfacecolor": spec["markerfacecolor"],
            "markeredgecolor": spec["markeredgecolor"],
            "markeredgewidth": spec["markeredgewidth"],
            "zorder": spec["zorder"],
            "alpha": spec["alpha"]
        }
        if "dashes" in spec and spec["dashes"]:
            line_kws["dashes"] = spec["dashes"]

        sns.lineplot(
            data=sub,
            x=x_col,
            y=y_col,
            ax=ax,
            color=spec["color"],
            label=m,
            estimator=estimator,
            errorbar=errorbar if show_ci else None,
            **line_kws
        )


def add_external_legend(
    fig: plt.Figure,
    ax_source: plt.Axes,
    ncol: int = 4,
    y_pos: float = -0.05,
    title: Optional[str] = None
) -> Optional[matplotlib.legend.Legend]:
    """Attaches a consolidated, single external legend centered below subplots.

    Syntax:
        leg = add_external_legend(fig, ax_source, ncol=4, y_pos=-0.05, title=None)

    Description:
        Extracts method handles and labels from a source subplot axis, de-duplicates
        them while preserving canonical order, and renders an elegant, unified
        legend beneath the figure grid.

    Parameters:
        fig (plt.Figure): Matplotlib Figure canvas.
        ax_source (plt.Axes): Subplot axes containing method line handles.
        ncol (int): Number of horizontal columns in the legend.
        y_pos (float): Vertical Y-coordinate in figure coordinates (typically negative).
        title (Optional[str]): Optional legend title string.

    Returns:
        Optional[matplotlib.legend.Legend]: The created legend instance.

    Author:
        Lukas von Erdmannsdorff
    """
    handles, labels = ax_source.get_legend_handles_labels()
    # Fall back across all figure axes if ax_source is empty (e.g., partial --suite runs where Panel A has no data).
    if not handles:
        for ax in fig.axes:
            h, lbl = ax.get_legend_handles_labels()
            if h:
                handles.extend(h)
                labels.extend(lbl)
    # Filter to unique labels preserving order
    by_label = dict(zip(labels, handles))
    if not by_label:
        return None
    leg = fig.legend(
        by_label.values(),
        by_label.keys(),
        loc="lower center",
        ncol=ncol,
        title=title,
        frameon=True,
        facecolor="white",
        edgecolor="#CCCCCC",
        framealpha=0.95,
        fontsize=10.5,
        title_fontsize=11,
        bbox_to_anchor=(0.5, y_pos)
    )
    return leg


def annotate_percentage_bars(ax: plt.Axes) -> None:
    """Annotates each positive bar patch on an axis with its percentage value above any CI cap.

    Syntax:
        annotate_percentage_bars(ax)

    Description:
        Inspects bar patches and associated errorbar line segments on the given axes
        to position bold percentage labels (e.g., '98.5%') cleanly above the top of
        each bar or its upper confidence interval whisker.

    Parameters:
        ax (plt.Axes): Target matplotlib Axes containing a percentage barplot.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    for p in ax.patches:
        w = p.get_width()
        x = p.get_x() + w / 2.
        h = p.get_height()
        # Check w > 0 and h >= 0 so genuine 0.0% bars (e.g., 0.0% Compensatory Error) still receive labels.
        if w > 0 and pd.notna(h) and h >= 0:
            y_top = h
            for line in ax.lines:
                xs = line.get_xdata()
                if any(abs(xi - x) < 0.1 for xi in xs if not np.isnan(xi)):
                    ys = line.get_ydata()
                    if len(ys) > 0 and not np.all(np.isnan(ys)):
                        y_top = max(y_top, float(np.nanmax(ys)))
            ax.annotate(
                f"{h*100:.1f}%",
                (x, y_top),
                ha="center",
                va="bottom",
                fontsize=9.0,
                xytext=(0, 4),
                textcoords="offset points",
                fontweight="bold",
                color="#222222",
            )


def plot_candidate_iqr_panel(
    ax: plt.Axes,
    sub_ranks: pd.DataFrame,
    num_candidates: int,
    title: str,
    title_fontsize: float = 11.0,
    label_fontsize: float = 10.5,
    methods: Sequence[str] = TARGET_METHODS
) -> None:
    """Renders a candidate-level non-parametric rank dispersion (IQR = Q75 - Q25) barplot panel.

    Syntax:
        plot_candidate_iqr_panel(ax, sub_ranks, num_candidates, title, title_fontsize=11.0, label_fontsize=10.5)

    Description:
        Computes the empirical Interquartile Range (Q75 - Q25) of PredictedRank per
        candidate C1..C_N and MCDM method, and renders a grouped barplot highlighting
        rank volatility across candidate positions.

    Parameters:
        ax (plt.Axes): Target matplotlib Axes instance.
        sub_ranks (pd.DataFrame): Filtered candidate-level rank DataFrame for a single condition.
        num_candidates (int): Number of candidates N (C1..C_N).
        title (str): Left-aligned panel title string.
        title_fontsize (float): Font size for the panel title.
        label_fontsize (float): Font size for x- and y-axis labels.
        methods (Sequence[str]): Ordered sequence of method names to evaluate.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    candidates = [f"C{i}" for i in range(1, num_candidates + 1)]
    present_methods = set(sub_ranks["Method"].dropna().unique()) if "Method" in sub_ranks.columns else set()
    active_methods = [m for m in TARGET_METHODS_WITH_ALIAS if m in present_methods] if methods is TARGET_METHODS else list(methods)
    if not active_methods:
        active_methods = list(methods)
    iqr_records = []
    for m in active_methods:
        sub_m = sub_ranks[sub_ranks["Method"] == m]
        for c_idx, c in enumerate(candidates, start=1):
            c_vals = sub_m[sub_m["Candidate"] == c]["PredictedRank"].dropna().values
            if len(c_vals) > 0:
                q25 = float(np.percentile(c_vals, 25))
                q75 = float(np.percentile(c_vals, 75))
                iqr = q75 - q25
            else:
                iqr = np.nan
            iqr_records.append({
                "Method": m,
                "Candidate": c,
                "TrueRank": c_idx,
                "IQR": iqr
            })

    df_iqr = pd.DataFrame(iqr_records)
    sns.barplot(
        data=df_iqr, x="Candidate", y="IQR", hue="Method",
        palette=COLORS, ax=ax, edgecolor="#333333", linewidth=0.6
    )
    ax.set_title(title, fontweight="bold", fontsize=title_fontsize, loc="left")
    ax.set_xlabel(f"Candidate ($C_1 \\dots C_{{{num_candidates}}}$)", fontsize=label_fontsize)
    ax.set_ylabel("Rank Dispersion (IQR)", fontsize=label_fontsize)
    ax.tick_params(labelleft=True, labelsize=9.5)
    max_iqr = df_iqr["IQR"].max() if not df_iqr.empty else 3.0
    ax.set_ylim(-0.05, max(3.5, max_iqr + 0.5))
    ax.yaxis.set_major_locator(MultipleLocator(1.0))
    if ax.get_legend():
        ax.get_legend().remove()


def plot_assigned_vs_true_rank_panel(
    ax: plt.Axes,
    sub_ranks: pd.DataFrame,
    num_candidates: int,
    title: str,
    title_fontsize: float = 11.0,
    label_fontsize: float = 10.5,
    diagonal_label: Optional[str] = None,
    methods: Sequence[str] = TARGET_METHODS,
    dodge_offsets: Optional[Dict[str, float]] = None
) -> None:
    """Renders observed assigned ranks (Median +/- IQR errorbars) against ground-truth diagonal y = x.

    Syntax:
        plot_assigned_vs_true_rank_panel(ax, sub_ranks, num_candidates, title, title_fontsize=11.0, label_fontsize=10.5)

    Description:
        Plots the ground-truth identity line (y = x) and horizontally dodged method-specific
        median predicted ranks with asymmetric Q25-Q75 interquartile error bars for each
        candidate position 1..N.

    Parameters:
        ax (plt.Axes): Target matplotlib Axes instance.
        sub_ranks (pd.DataFrame): Filtered candidate-level rank DataFrame for a single condition.
        num_candidates (int): Number of candidates N (ranks 1..N).
        title (str): Left-aligned panel title string.
        title_fontsize (float): Font size for the panel title.
        label_fontsize (float): Font size for x- and y-axis labels.
        diagonal_label (Optional[str]): Optional legend label for the y = x reference line.
        methods (Sequence[str]): Ordered sequence of method names to plot.
        dodge_offsets (Optional[Dict[str, float]]): Per-method x-axis dodge offsets.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    dodge = dodge_offsets if dodge_offsets is not None else DODGE_OFFSETS
    diag_kws: Dict[str, Any] = {"ls": "--", "color": "#888888", "lw": 1.3, "zorder": 1}
    if diagonal_label is not None:
        diag_kws["label"] = diagonal_label
    ax.plot([1, num_candidates], [1, num_candidates], **diag_kws)

    present_methods = set(sub_ranks["Method"].dropna().unique()) if "Method" in sub_ranks.columns else set()
    active_methods = [m for m in TARGET_METHODS_WITH_ALIAS if m in present_methods] if methods is TARGET_METHODS else list(methods)
    for m in active_methods:
        sub_m = sub_ranks[sub_ranks["Method"] == m]
        if sub_m.empty:
            continue
        spec = METHOD_SPECS[m]
        x_vals, medians, yerr_l, yerr_u = [], [], [], []
        for c_idx in range(1, num_candidates + 1):
            c = f"C{c_idx}"
            vals = sub_m[sub_m["Candidate"] == c]["PredictedRank"].dropna().values
            if len(vals) > 0:
                med = float(np.median(vals))
                q25 = float(np.percentile(vals, 25))
                q75 = float(np.percentile(vals, 75))
            else:
                med, q25, q75 = np.nan, np.nan, np.nan
            x_vals.append(c_idx + dodge.get(m, 0.23))
            medians.append(med)
            yerr_l.append(med - q25)
            yerr_u.append(q75 - med)

        ax.errorbar(
            x_vals, medians, yerr=[yerr_l, yerr_u],
            fmt=spec["marker"], color=spec["color"], label=m,
            capsize=3.5, capthick=1.0, elinewidth=1.2, markersize=spec["markersize"],
            markeredgecolor=spec["markeredgecolor"], markeredgewidth=1.0,
            markerfacecolor=spec["markerfacecolor"], zorder=spec["zorder"]
        )

    ax.set_title(title, fontweight="bold", fontsize=title_fontsize, loc="left")
    ax.set_xlabel(f"Ground-Truth Rank ($1 \\dots {num_candidates}$)", fontsize=label_fontsize)
    ax.set_ylabel("Assigned Rank (Median, IQR [Q25–Q75])", fontsize=label_fontsize)
    ax.set_xticks(range(1, num_candidates + 1))
    ax.set_yticks(range(1, num_candidates + 1))
    ax.set_xlim(0.4, num_candidates + 0.6)
    ax.set_ylim(0.4, num_candidates + 0.6)
    ax.tick_params(labelleft=True, labelsize=9.5)
    if ax.get_legend():
        ax.get_legend().remove()


__all__ = [
    "plot_method_lines",
    "add_external_legend",
    "annotate_percentage_bars",
    "plot_candidate_iqr_panel",
    "plot_assigned_vs_true_rank_panel",
]
