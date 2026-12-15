"""
Streaming CSV Persistence, Summary Export & Atomic Checkpointing.

Handles crash-safe incremental CSV appends, atomic global summary rewrites,
atomic JSON execution checkpoints, and structured multi-CSV summary exports.

Author: Lukas von Erdmannsdorff
"""

import json
import os
from pathlib import Path
from typing import Any, Dict, List, Optional

import pandas as pd

from ..config import RESULT_COLUMNS
from .summaries import (
    compute_aggregate_summary,
    compute_benchmark_summary,
    compute_detailed_pooled_statistics,
    compute_pooled_summary,
)


def append_results_to_csv(
    csv_path: Path,
    records: List[Dict[str, Any]],
    expected_cols: Optional[List[str]] = None
) -> None:
    """
    Appends simulation records directly to CSV and enforces OS disk flush.

    Syntax:
        append_results_to_csv(csv_path, records, expected_cols=expected_cols)

    Description:
        Writes a list of trial result dictionaries to the designated CSV file in append mode.
        Filters columns against expected_cols to maintain strictly consistent tabular schemas.

    Parameters:
        csv_path (Path): Path to the target CSV file.
        records (List[Dict[str, Any]]): List of row dictionaries to write.
        expected_cols (Optional[List[str]]): Optional list of permitted column names.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    if not records:
        return
    csv_path = Path(csv_path)
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    write_header = (not csv_path.exists()) or (csv_path.stat().st_size == 0)
    df_chunk = pd.DataFrame(records)
    cols = expected_cols if expected_cols is not None else (RESULT_COLUMNS if "TopChoice" in df_chunk.columns else list(df_chunk.columns))
    # Preserve full target column order (filling missing fields with NaN) so rows never misalign with CSV headers
    df_chunk = df_chunk.reindex(columns=cols)
    with open(csv_path, mode="a", newline="", encoding="utf-8") as f:
        df_chunk.to_csv(f, header=write_header, index=False)
        f.flush()
        os.fsync(f.fileno())


def export_summary_csvs(
    df_results: pd.DataFrame,
    out_dir: Path,
    timestamp: str,
    root_dir: Optional[Path] = None
) -> Dict[str, Path]:
    """
    Generates and exports executive benchmark suite summary and detailed pooled CSVs.

    Syntax:
        paths = export_summary_csvs(df_results, out_dir, timestamp, root_dir=root_dir)

    Description:
        Exports standardized tabular results:
          1. benchmark_summary_<timestamp>.csv: Executive table with directly readable key metrics
             (stored directly in the main output folder root_dir for immediate top-level inspection).
          2. pooled_results_detailed_<timestamp>.csv: Comprehensive non-parametric breakdown (CSVs/).
          3. pooled_results_<timestamp>.csv: Wide-format grand pooled dataset (CSVs/).

    Parameters:
        df_results (pd.DataFrame): Simulation results DataFrame or path.
        out_dir (Path): Output directory for CSV files (CSVs/).
        timestamp (str): Execution timestamp string.
        root_dir (Optional[Path]): Optional top-level run directory for main output placement.

    Returns:
        Dict[str, Path]: Mapping of export keys to output file Paths.

    Author:
        Lukas von Erdmannsdorff
    """
    out_dir = Path(out_dir)
    if root_dir is not None:
        root_dir = Path(root_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    if root_dir is not None:
        root_dir.mkdir(parents=True, exist_ok=True)
    paths: Dict[str, Path] = {}

    if isinstance(df_results, (str, Path)):
        df_results = pd.read_csv(df_results)

    # 1. Executive Benchmark Suite Summary CSV (Stored solely in main output root_dir if specified)
    df_bench = compute_benchmark_summary(df_results)
    if not df_bench.empty:
        target_bench_dir = root_dir if root_dir is not None else out_dir
        bench_csv = target_bench_dir / f"benchmark_summary_{timestamp}.csv"
        df_bench.to_csv(bench_csv, index=False)
        paths["benchmark_summary"] = bench_csv
        paths["superordinate_summary"] = bench_csv

        # Remove stale duplicate in out_dir if it was previously written there
        if root_dir is not None and root_dir != out_dir:
            stale_csv = out_dir / f"benchmark_summary_{timestamp}.csv"
            if stale_csv.exists() and stale_csv != bench_csv:
                try:
                    stale_csv.unlink()
                except Exception:
                    pass

    # 2. Detailed Pooled Statistics CSV (matching calc_pooled_csv.m)
    df_detailed = compute_detailed_pooled_statistics(df_results)
    if not df_detailed.empty:
        detailed_csv = out_dir / f"pooled_results_detailed_{timestamp}.csv"
        df_detailed.to_csv(detailed_csv, index=False)
        paths["pooled_detailed"] = detailed_csv

    # 3. Grand Pooled Summary CSV
    df_pooled = compute_pooled_summary(df_results)
    if not df_pooled.empty:
        pooled_csv = out_dir / f"pooled_results_{timestamp}.csv"
        df_pooled.to_csv(pooled_csv, index=False)
        paths["pooled_summary"] = pooled_csv

    return paths


# Backwards compatibility alias
export_superordinate_csvs = export_summary_csvs


def update_global_summary_file(summary_csv: Path, df_all_results: pd.DataFrame) -> None:
    """
    Recomputes and overwrites global_summary.csv atomically with all available results.

    Syntax:
        update_global_summary_file(summary_csv, df_all_results)

    Description:
        Aggregates current in-memory results and writes to a temporary file before atomically
        replacing summary_csv, guaranteeing robust file integrity even during parallel execution.

    Parameters:
        summary_csv (Path): Destination CSV path.
        df_all_results (pd.DataFrame): Complete cumulative results DataFrame.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    if df_all_results.empty:
        return
    summary_csv = Path(summary_csv)
    summary_csv.parent.mkdir(parents=True, exist_ok=True)
    df_summary = compute_aggregate_summary(df_all_results)
    temp_summary = summary_csv.with_suffix(".tmp")
    df_summary.to_csv(temp_summary, index=False)
    temp_summary.replace(summary_csv)


def save_checkpoint(checkpoint_file: Path, state_data: Dict[str, Any]) -> None:
    """
    Saves execution checkpoint to JSON atomically.

    Syntax:
        save_checkpoint(checkpoint_file, state_data)

    Description:
        Writes the current run progress state to a temporary file and atomically renames
        it to checkpoint_file, preventing corruption on unexpected interrupts.

    Parameters:
        checkpoint_file (Path): Destination checkpoint JSON file path.
        state_data (Dict[str, Any]): State metadata dictionary.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    checkpoint_file = Path(checkpoint_file)
    checkpoint_file.parent.mkdir(parents=True, exist_ok=True)
    temp_ckpt = checkpoint_file.with_suffix(".tmp")
    with open(temp_ckpt, "w", encoding="utf-8") as f:
        json.dump(state_data, f, indent=2)
        f.flush()
        os.fsync(f.fileno())
    temp_ckpt.replace(checkpoint_file)


__all__ = [
    "append_results_to_csv",
    "export_summary_csvs",
    "export_superordinate_csvs",
    "update_global_summary_file",
    "save_checkpoint",
]
