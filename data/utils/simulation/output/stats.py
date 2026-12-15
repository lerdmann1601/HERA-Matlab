"""
Scale-Appropriate Statistical Primitives for Simulation Reporting.

Provides Wilson score binomial confidence intervals, non-parametric ordinal
summary quantiles (Median, IQR, Q1/Q3, 95% PI, Min/Max), canonical method
resolution, and group metric population matching HERA's +analysis standards.

Author: Lukas von Erdmannsdorff
"""

from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from ..config import BINARY_METRIC_COLS, ORDINAL_METRIC_COLS


def _compute_binary_rate_stats(vals: np.ndarray) -> Tuple[float, float, float, float]:
    """
    Computes mean rate, sample standard deviation, and Wilson score 95% confidence bounds.

    Syntax:
        p, std_val, ci_low, ci_high = _compute_binary_rate_stats(vals)

    Description:
        Uses the Wilson score interval for binomial proportions so confidence intervals
        remain well-calibrated and non-degenerate at boundary rates (0% and 100%).

    Parameters:
        vals (np.ndarray): 1D array of binary trial outcomes (0.0 or 1.0).

    Returns:
        Tuple[float, float, float, float]: (mean_rate, sample_std, ci95_lower, ci95_upper).

    Author:
        Lukas von Erdmannsdorff
    """
    n_obs = len(vals)
    p = float(np.mean(vals))
    std_val = float(np.std(vals, ddof=1)) if n_obs > 1 else 0.0
    z = 1.959963984540054
    z2 = z * z
    denom = 1.0 + (z2 / n_obs)
    center = (p + z2 / (2.0 * n_obs)) / denom
    half_width = (z / denom) * float(np.sqrt((p * (1.0 - p) / n_obs) + (z2 / (4.0 * n_obs * n_obs))))
    ci_low = float(max(0.0, center - half_width))
    ci_high = float(min(1.0, center + half_width))
    return p, std_val, ci_low, ci_high


def _compute_ordinal_stats(vals: np.ndarray) -> Tuple[float, float, float, float, float, float, float, float]:
    """
    Computes Median, IQR, Q1, Q3, empirical 2.5th-97.5th percentile interval, Min, and Max.

    Syntax:
        med, iqr_val, q25, q75, q2_5, q97_5, min_val, max_val = _compute_ordinal_stats(vals)

    Parameters:
        vals (np.ndarray): 1D array of ordinal or continuous rank-metric observations.

    Returns:
        Tuple[float, float, float, float, float, float, float, float]:
            (median, iqr, q25, q75, pi95_lower, pi95_upper, min_val, max_val).

    Author:
        Lukas von Erdmannsdorff
    """
    q2_5, q25, med, q75, q97_5 = np.percentile(vals, [2.5, 25.0, 50.0, 75.0, 97.5])
    return (
        float(med),
        float(q75 - q25),
        float(q25),
        float(q75),
        float(q2_5),
        float(q97_5),
        float(np.min(vals)),
        float(np.max(vals))
    )


def _resolve_available_methods(df_results: pd.DataFrame) -> List[str]:
    """
    Returns benchmark method names present in df_results in canonical comparison order.

    Syntax:
        methods = _resolve_available_methods(df_results)

    Parameters:
        df_results (pd.DataFrame): Simulation results DataFrame containing a 'Method' column.

    Returns:
        List[str]: Ordered list of method names present in the dataset.

    Author:
        Lukas von Erdmannsdorff
    """
    target_methods = ["HERA", "TOPSIS", "Borda", "Wilcoxon-Copeland", "Copeland"]
    present = df_results["Method"].unique()
    available = [m for m in target_methods if m in present]
    return available if available else list(present)


def _populate_group_metrics(
    row: Dict[str, Any],
    group: pd.DataFrame,
    include_scenario_effects: bool = False
) -> None:
    """
    Populates statistically appropriate summary columns for binary and ordinal metrics in-place.

    Syntax:
        _populate_group_metrics(row, group, include_scenario_effects=False)

    Description:
        Enforces scale-appropriate statistical reporting aligned with HERA's +analysis standards:
          - Binary indicator metrics (BINARY_METRIC_COLS): Mean rate, Std, and Wilson score 95% confidence bounds
            (omitting degenerate 0/1 quantile columns).
          - Ordinal & rank metrics (ORDINAL_METRIC_COLS): Non-parametric Median, IQR, Q1, Q3,
            95% empirical percentile interval (2.5th-97.5th, exposed under PI95_Lower/PI95_Upper and
            CI95_Lower/CI95_Upper for schema compatibility), Min, and Max (omitting parametric Mean/Std).
          - Empirical scenario effect checks (optional): Non-parametric Median and IQR of Observed_Median_Cliffs_d
            and pairwise M1/M2 medians for scenario calibration traceability.

    Parameters:
        row (Dict[str, Any]): Target summary row dictionary to populate.
        group (pd.DataFrame): Grouped simulation trials DataFrame.
        include_scenario_effects (bool): Whether to append concise scenario-level empirical effect medians.

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    # 1. Binary Indicator Metrics: Rate (Mean), Std, 95% CI
    for m in BINARY_METRIC_COLS:
        if m not in group.columns:
            continue
        vals = group[m].dropna().values
        if len(vals) == 0:
            continue
        p, std_val, ci_low, ci_high = _compute_binary_rate_stats(vals)
        row[f"{m}_Mean"] = p
        row[f"{m}_Std"] = std_val
        row[f"{m}_CI95_Lower"] = ci_low
        row[f"{m}_CI95_Upper"] = ci_high

    # 2. Ordinal & Continuous Rank Metrics: Non-Parametric Median, IQR, Q1, Q3, 95% PI, Min, Max
    for m in ORDINAL_METRIC_COLS:
        if m not in group.columns:
            continue
        vals = group[m].dropna().values
        if len(vals) == 0:
            continue
        med, iqr_val, q25, q75, q2_5, q97_5, min_val, max_val = _compute_ordinal_stats(vals)
        row[f"{m}_Median"] = med
        row[f"{m}_IQR"] = iqr_val
        row[f"{m}_Q1"] = q25
        row[f"{m}_Q3"] = q75
        row[f"{m}_PI95_Lower"] = q2_5
        row[f"{m}_PI95_Upper"] = q97_5
        row[f"{m}_CI95_Lower"] = q2_5
        row[f"{m}_CI95_Upper"] = q97_5
        row[f"{m}_Min"] = min_val
        row[f"{m}_Max"] = max_val

    # 3. Concise Empirical Effect Calibration Check (Scenario-level property)
    if include_scenario_effects:
        if "Observed_Median_Cliffs_d" in group.columns:
            d_vals = group["Observed_Median_Cliffs_d"].dropna().values
            if len(d_vals) > 0:
                row["Observed_Median_Cliffs_d_Median"] = float(np.median(d_vals))
                row["Observed_Median_Cliffs_d_IQR"] = float(stats.iqr(d_vals))
        for eff_col in ["Observed_Cliffs_d_M1", "Observed_Cliffs_d_M2", "Observed_Delta_M1", "Observed_Delta_M2"]:
            if eff_col in group.columns:
                e_vals = group[eff_col].dropna().values
                if len(e_vals) > 0:
                    row[f"{eff_col}_Median"] = float(np.median(e_vals))


__all__ = [
    "_compute_binary_rate_stats",
    "_compute_ordinal_stats",
    "_resolve_available_methods",
    "_populate_group_metrics",
]
