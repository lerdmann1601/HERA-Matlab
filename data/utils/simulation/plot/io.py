"""
Dataset Loading, Candidate Rank Discovery & High-Resolution Figure Export.

Provides I/O utilities for locating and loading Monte Carlo simulation CSVs,
detecting empirical iteration counts, discovering candidate_ranks artifacts,
and exporting 300 DPI publication PNG graphics.

Author: Lukas von Erdmannsdorff
"""

import os
import re
from pathlib import Path
from typing import Iterable, List, Optional, Tuple

import matplotlib.pyplot as plt
import pandas as pd

from . import config as _plot_config


def get_runs_per_point(df: Optional[pd.DataFrame], default: int = 10) -> int:
    """Detects number of Monte Carlo iterations/runs per condition in dataset.

    Syntax:
        K = get_runs_per_point(df, default=10)

    Description:
        Inspects the 'Iteration' column of the provided results DataFrame to compute
        the exact empirical number of Monte Carlo replications per experimental point.
        Falls back to the provided default if the DataFrame is empty or unindexed.

    Parameters:
        df (Optional[pd.DataFrame]): Input results DataFrame.
        default (int): Fallback number of runs if detection fails.

    Returns:
        int: Number of runs per experimental condition.

    Author:
        Lukas von Erdmannsdorff
    """
    if df is not None and not df.empty and "Iteration" in df.columns:
        valid_iters = df["Iteration"].dropna().unique()
        if len(valid_iters) > 0:
            return int(len(valid_iters))
    return default


def save_figure(fig: plt.Figure, png_path: Path, dpi: int = 300) -> None:
    """Saves a matplotlib figure as high-resolution publication PNG.

    Syntax:
        save_figure(fig, png_path, dpi=300)

    Description:
        Ensures target parent directory exists, applies tight bounding box clipping,
        and saves the figure canvas at 300 DPI.

    Parameters:
        fig (plt.Figure): Matplotlib Figure to export.
        png_path (Path): Destination filesystem path.
        dpi (int): Resolution in dots per inch (default: 300).

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    png_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png_path, dpi=dpi, bbox_inches="tight")


def save_figure_dual(
    fig: plt.Figure,
    png_path: Path,
    pdf_path: Optional[Path] = None,
    dpi: int = 300
) -> None:
    """Saves figure as publication PNG (consolidated PDF reports bundle all figures).

    Syntax:
        save_figure_dual(fig, png_path, pdf_path=None, dpi=300)

    Description:
        Wrapper maintaining the dual-format save API. Saves 300 DPI PNG; loose PDFs
        are superseded by the consolidated multi-page PDF reports in Reports/.

    Parameters:
        fig (plt.Figure): Matplotlib Figure to export.
        png_path (Path): Destination filesystem path for PNG.
        pdf_path (Optional[Path]): Optional target path for loose PDF (ignored).
        dpi (int): Resolution in dots per inch (default: 300).

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    save_figure(fig, png_path, dpi=dpi)


def find_candidate_ranks_csv(
    explicit_candidates: Optional[Iterable[Optional[Path]]] = None,
    search_bases: Optional[Iterable[Path]] = None,
    glob_patterns: Tuple[str, ...] = ("CSVs/candidate_ranks*.csv", "candidate_ranks*.csv"),
    reverse: bool = True
) -> Optional[Path]:
    """Locates the highest-priority non-empty candidate_ranks CSV file.

    Syntax:
        target_csv = find_candidate_ranks_csv(explicit_candidates, search_bases, glob_patterns, reverse=True)

    Description:
        Evaluates explicit candidate file paths first, followed by glob patterns
        across each base directory in priority order, returning the first existing
        non-empty CSV path discovered.

    Parameters:
        explicit_candidates (Optional[Iterable[Optional[Path]]]): Priority explicit file paths to check first.
        search_bases (Optional[Iterable[Path]]): Directories to search using glob_patterns.
        glob_patterns (Tuple[str, ...]): Ordered glob patterns relative to each base directory.
        reverse (bool): Whether to sort glob matches in reverse lexicographical order (latest first).

    Returns:
        Optional[Path]: Resolved path to the first non-empty candidate ranks CSV, or None.

    Author:
        Lukas von Erdmannsdorff
    """
    candidates: List[Optional[Path]] = list(explicit_candidates) if explicit_candidates else []
    if search_bases:
        for base in search_bases:
            if base.exists():
                for pattern in glob_patterns:
                    candidates.extend(sorted(base.glob(pattern), reverse=reverse))

    for p in candidates:
        if p and Path(p).exists() and os.path.getsize(p) > 0:
            return Path(p)
    return None


def load_data(
    results_file: Optional[Path] = None,
    summary_file: Optional[Path] = None
) -> Tuple[pd.DataFrame, Optional[pd.DataFrame]]:
    """Loads and validates the simulation raw results dataset and aggregate summary.

    Syntax:
        df_raw, df_summary = load_data(results_file=None, summary_file=None)

    Description:
        Locates and loads raw simulation CSV results. Automatically searches fallback
        paths and parent directories, augments TopChoiceRankRegret from candidate ranks
        if missing, and pairs the raw dataset with its corresponding global summary.

    Parameters:
        results_file (Optional[Path]): Explicit path to simulation_results_*.csv.
        summary_file (Optional[Path]): Explicit path to global_summary_*.csv.

    Returns:
        Tuple[pd.DataFrame, Optional[pd.DataFrame]]: Loaded raw results and summary DataFrames.

    Author:
        Lukas von Erdmannsdorff
    """
    explicit_results = results_file is not None
    res_path = Path(results_file) if explicit_results else _plot_config.RESULTS_FILE
    sum_path = Path(summary_file) if summary_file is not None else (None if explicit_results else _plot_config.SUMMARY_FILE)

    if not res_path.exists():
        if explicit_results:
            raise FileNotFoundError(f"Explicit results file not found: {res_path}")
        # Auto-discovery fallback only when no explicit results_file was passed
        candidates = sorted(_plot_config.DATA_DIR.glob("Simulation_Output_*/CSVs/simulation_results*.csv"))
        if not candidates:
            candidates = sorted(_plot_config.DATA_DIR.glob("Simulation_Output_*/simulation_results*.csv"))
        if candidates:
            res_path = candidates[-1]
            sum_path = None
        else:
            raise FileNotFoundError(f"Results file not found: {res_path}\nPlease run run_simulation.py first.")

    ts_match = re.search(r"(\d{8}_\d{6})", res_path.name)
    res_ts = ts_match.group(1) if ts_match else None

    # Search for timestamp-matched summary CSV first, then latest non-empty fallback
    if sum_path is None or not sum_path.exists():
        sum_path = None
        for s_dir in [res_path.parent, res_path.parent.parent / "CSVs", res_path.parent / "CSVs"]:
            if not s_dir.exists():
                continue
            if res_ts:
                ts_sum = s_dir / f"global_summary_{res_ts}.csv"
                if ts_sum.exists() and os.path.getsize(ts_sum) > 0:
                    sum_path = ts_sum
                    break
            for cand in reversed(sorted(s_dir.glob("global_summary*.csv"))):
                if cand.exists() and os.path.getsize(cand) > 0:
                    sum_path = cand
                    break
            if sum_path is not None:
                break

    df_raw = pd.read_csv(res_path)
    if "TopChoiceRankRegret" not in df_raw.columns:
        cr_path = None
        search_dirs = [res_path.parent, res_path.parent.parent / "CSVs", res_path.parent / "CSVs", res_path.parent.parent]
        for s_dir in search_dirs:
            if not s_dir.exists():
                continue
            if res_ts:
                ts_cr = s_dir / f"candidate_ranks_{res_ts}.csv"
                if ts_cr.exists() and os.path.getsize(ts_cr) > 0:
                    cr_path = ts_cr
                    break
            for cand in reversed(sorted(s_dir.glob("candidate_ranks*.csv"))):
                if cand.exists() and os.path.getsize(cand) > 0:
                    cr_path = cand
                    break
            if cr_path is not None:
                break
        if cr_path and cr_path.exists():
            df_cr = pd.read_csv(cr_path)
            top_picks = df_cr[df_cr["PredictedRank"] == 1].copy()
            if not top_picks.empty:
                top_picks["TopChoiceRankRegret"] = (top_picks["TrueRank"] - 1).astype(float)
                # Deduplicate per (ScenarioID, Iteration, Method) so tied/multi-noise rank rows never cause 1-to-N row duplication.
                top_picks_agg = (
                    top_picks.groupby(["ScenarioID", "Iteration", "Method"], as_index=False)["TopChoiceRankRegret"]
                    .first()
                )
                df_raw = pd.merge(
                    df_raw,
                    top_picks_agg,
                    on=["ScenarioID", "Iteration", "Method"],
                    how="left",
                    validate="many_to_one",
                )

    df_summary = pd.read_csv(sum_path) if (sum_path and sum_path.exists() and os.path.getsize(sum_path) > 0) else None
    return df_raw, df_summary


__all__ = [
    "get_runs_per_point",
    "save_figure",
    "save_figure_dual",
    "find_candidate_ranks_csv",
    "load_data",
]
