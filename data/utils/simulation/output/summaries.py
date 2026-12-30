"""
Statistical Aggregations & Stratified Benchmark Summaries.

Computes scenario-level aggregate summaries, executive side-by-side benchmark
tables, long-format detailed pooled statistics (matching calc_pooled_csv.m),
and wide-format grand pooled summaries across experimental suites.

Author: Lukas von Erdmannsdorff
"""

from typing import Tuple

import numpy as np
import pandas as pd
from scipy import stats

from ..config import (
    BINARY_METRIC_COLS,
    DEFAULT_CANDIDATES,
    DEFAULT_CORRELATION,
    DEFAULT_NOISE,
    DEFAULT_SAMPLE_SIZE,
    METRIC_COLS,
    SUITE_CORE,
    SUITE_CORRELATION,
    SUITE_EFFECT,
    SUITE_SAMPLE_SIZE,
)
from .stats import (
    _compute_binary_rate_stats,
    _compute_ordinal_stats,
    _populate_group_metrics,
    _resolve_available_methods,
)


def _mask_sample_size_slice(
    df: pd.DataFrame,
    sample_size: int,
    has_cand_col: bool,
    has_core_baseline_cols: bool
) -> pd.Series:
    """Builds boolean filter mask for cohort sample size stratification at N = DEFAULT_CANDIDATES."""
    return (
        df["Suite"].isin(["SampleSizeSensitivity", SUITE_SAMPLE_SIZE])
        & (df["SampleSize"] == sample_size)
        & ((df["Candidates"] == DEFAULT_CANDIDATES) if has_cand_col else True)
    ) | (
        has_core_baseline_cols
        and (sample_size == DEFAULT_SAMPLE_SIZE)
        & (df["Suite"] == SUITE_CORE)
        & (df["Candidates"] == DEFAULT_CANDIDATES)
        & (df["SampleSize"] == DEFAULT_SAMPLE_SIZE)
        & (df["Noise"] == DEFAULT_NOISE)
    )


def _mask_effect_slice(
    df: pd.DataFrame,
    effect_magnitude: str,
    has_core_baseline_cols: bool
) -> pd.Series:
    """Builds boolean filter mask for effect size sensitivity stratification."""
    has_corr_col = "Correlation" in df.columns
    return (
        df["Suite"].isin(["EffectSensitivity", SUITE_EFFECT])
        & (df["EffectMagnitude"] == effect_magnitude)
    ) | (
        has_core_baseline_cols
        and (effect_magnitude == "Medium")
        & (df["Suite"] == SUITE_CORE)
        & (df["Candidates"] == DEFAULT_CANDIDATES)
        & (df["SampleSize"] == DEFAULT_SAMPLE_SIZE)
        & (df["Noise"] == DEFAULT_NOISE)
        & (df["EffectMagnitude"] == "Medium")
        & ((df["Correlation"] == DEFAULT_CORRELATION) if has_corr_col else True)
    )


def _mask_correlation_slice(
    df: pd.DataFrame,
    correlation: float,
    has_core_baseline_cols: bool
) -> pd.Series:
    """Builds boolean filter mask for inter-metric correlation stratification."""
    has_eff_col = "EffectMagnitude" in df.columns
    return (
        df["Suite"].isin(["CorrelationSensitivity", SUITE_CORRELATION])
        & (df["Correlation"] == correlation)
    ) | (
        has_core_baseline_cols
        and (correlation == 0.0)
        & (df["Suite"] == SUITE_CORE)
        & (df["Candidates"] == DEFAULT_CANDIDATES)
        & (df["SampleSize"] == DEFAULT_SAMPLE_SIZE)
        & (df["Noise"] == DEFAULT_NOISE)
        & (df["Correlation"] == 0.0)
        & ((df["EffectMagnitude"] == "Medium") if has_eff_col else True)
    )


def compute_aggregate_summary(df_results: pd.DataFrame) -> pd.DataFrame:
    """
    Calculates scenario-level descriptive statistics matching HERA's +analysis standard.

    Syntax:
        df_summary = compute_aggregate_summary(df_results)

    Description:
        Aggregates raw Monte Carlo trial results across experimental conditions
        (ScenarioID, Suite, Candidates, SampleSize, Noise, EffectMagnitude, Delta, Correlation, Method).
        Reports scale-appropriate statistics: Mean/Std/95% CI for binary recovery indicators and
        non-parametric Median/IQR/Q1/Q3/95% PI/Min/Max for ordinal ranking metrics, alongside
        concise empirical Cliff's d calibration checks.

    Parameters:
        df_results (pd.DataFrame): Raw trial-level simulation results DataFrame.

    Returns:
        pd.DataFrame: Aggregated summary statistics DataFrame.

    Author:
        Lukas von Erdmannsdorff
    """
    if df_results.empty:
        return pd.DataFrame()

    raw_group_cols = [
        "ScenarioID", "Suite", "Candidates", "SampleSize", "Noise",
        "EffectMagnitude", "Delta", "Calibrated_Median_Cliffs_d", "Correlation", "Method"
    ]
    group_cols = [c for c in raw_group_cols if c in df_results.columns]
    if not group_cols:
        return pd.DataFrame()
    summary_rows = []

    for keys, group in df_results.groupby(group_cols, dropna=False):
        key_tuple = keys if isinstance(keys, tuple) else (keys,)
        row = dict(zip(group_cols, key_tuple))
        row["N_Trials"] = len(group)
        _populate_group_metrics(row, group, include_scenario_effects=True)
        summary_rows.append(row)

    return pd.DataFrame(summary_rows)


def compute_benchmark_summary(df_results: pd.DataFrame) -> pd.DataFrame:
    """
    Calculates an executive benchmark summary table across primary benchmark dimensions.

    Syntax:
        df_bench = compute_benchmark_summary(df_results)

    Description:
        Provides an immediately readable, presentation-grade tabular overview where all
        overarching benchmark suites and MCDM algorithms are directly comparable side-by-side
        without unwieldy horizontal column overflow.

        Benchmark Suites Evaluated:
          1. Core Benchmark (Grand Pooled across standard conditions)
          2. Core Benchmark Scale Margins (Stratified by N in {10, 12, 14})
          3. Cohort Sample Size Margins (Stratified by n in {25, 50, 100})
          4. Effect Magnitude Sensitivity (Small, Medium, Large Effect sizes)
          5. Correlation Sensitivity (Independent vs. Correlated)
          6. Non-Compensatory Diagnostic Stress Test (Pooled across conditions)

    Parameters:
        df_results (pd.DataFrame): Raw or aggregated simulation DataFrame containing Monte Carlo iterations.

    Returns:
        pd.DataFrame: Structured DataFrame with human-readable scenario names, sample sizes, and
            non-parametric performance metrics (Median and IQR).

    Author:
        Lukas von Erdmannsdorff
    """
    if df_results.empty or "Method" not in df_results.columns or "Suite" not in df_results.columns:
        return pd.DataFrame()

    available_methods = _resolve_available_methods(df_results)
    has_core_baseline_cols = all(c in df_results.columns for c in ("Candidates", "SampleSize", "Noise"))

    slices = []

    # 1. Core Grand Pooled (stratification label preserved verbatim for bit-identity with archived benchmark CSVs)
    slices.append((
        "Core Benchmark (Grand Pooled)",
        SUITE_CORE,
        "All Standard Conditions (N: 10-14, n: 25-100, noise: 2-10%)",
        lambda df: df["Suite"] == SUITE_CORE
    ))

    # 2. Core Candidate Scale Margins
    if "Candidates" in df_results.columns:
        core_cands = sorted(df_results[df_results["Suite"] == SUITE_CORE]["Candidates"].dropna().unique())
        for N in core_cands:
            slices.append((
                f"Core Scale (N = {int(N)} Candidates)",
                SUITE_CORE,
                f"Candidate Set N = {int(N)}",
                lambda df, n_val=N: (df["Suite"] == SUITE_CORE) & (df["Candidates"] == n_val)
            ))

    # 3. Core Cohort Sample Size Margins (Evaluated across sample sizes n in {25, 50, 100} at N = DEFAULT_CANDIDATES)
    if "SampleSize" in df_results.columns:
        has_cand_col = "Candidates" in df_results.columns
        for n_val in [25, 50, 100]:
            slices.append((
                f"Cohort Sample Size (n = {n_val})",
                SUITE_SAMPLE_SIZE,
                f"Cohort Size n = {n_val} (at N = {DEFAULT_CANDIDATES})",
                lambda df, sv=n_val, hc=has_cand_col: _mask_sample_size_slice(
                    df, sv, hc, has_core_baseline_cols
                )
            ))

    # 4. Effect Magnitude Sensitivity Suite (Small, Medium, Large)
    if "EffectMagnitude" in df_results.columns:
        for eff, label in [
            ("Small", "Small Effect (Delta = 2.5%, d ~ 0.25)"),
            ("Medium", "Medium Effect (Delta = 5.0%, d ~ 0.50)"),
            ("Large", "Large Effect (Delta = 8.0%, d ~ 0.80)")
        ]:
            slices.append((
                f"Effect Sensitivity ({eff})",
                SUITE_EFFECT,
                label,
                lambda df, e_val=eff: _mask_effect_slice(df, e_val, has_core_baseline_cols)
            ))

    # 5. Correlation Sensitivity Suite (Independent vs Correlated)
    if "Correlation" in df_results.columns:
        for corr, label in [
            (0.0, "Independent Criteria (rho = 0.0)"),
            (0.5, "Correlated Criteria (rho = 0.5)")
        ]:
            slices.append((
                f"Correlation Sensitivity (rho = {corr})",
                SUITE_CORRELATION,
                label,
                lambda df, c_val=corr: _mask_correlation_slice(df, c_val, has_core_baseline_cols)
            ))

    # 6. Non-Compensatory Stress Test (only if Compensatory suite exists in dataset)
    if "Compensatory" in df_results["Suite"].values:
        slices.append((
            "Non-Compensatory Stress Test (Pooled)",
            "Compensatory",
            "Compensatory Model Trap (CN in top half)",
            lambda df: (df["Suite"] == "Compensatory")
        ))

    has_comp_col = "CompensatoryError" in df_results.columns and not df_results["CompensatoryError"].dropna().empty

    rows = []
    for scen_title, suite, cond_label, mask_fn in slices:
        sub = df_results[mask_fn(df_results)]
        if sub.empty:
            continue

        for method in available_methods:
            m_sub = sub[sub["Method"] == method]
            if m_sub.empty:
                continue

            n_trials = len(m_sub)

            def get_stat(col: str, multiplier: float = 1.0, decimals: int = 1) -> Tuple[float, float]:
                """Computes non-parametric (Median, IQR) summary for a given metric column."""
                if col not in m_sub.columns:
                    return np.nan, np.nan
                vals = m_sub[col].dropna().values * multiplier
                if len(vals) == 0:
                    return np.nan, np.nan
                med = round(float(np.median(vals)), decimals)
                iqr_val = round(float(stats.iqr(vals)), decimals)
                return med, iqr_val

            def get_rate(col: str) -> float:
                """Computes percentage success/occurrence rate (mean * 100) for binary indicator column."""
                if col not in m_sub.columns or m_sub[col].dropna().empty:
                    return np.nan
                return round(float(np.mean(m_sub[col].dropna().values)) * 100.0, 1)

            top_rate = get_rate("TopChoice")
            comp_rate = get_rate("CompleteRank")
            tau_med, tau_iqr = get_stat("KendallTau", multiplier=1.0, decimals=3)
            rho_med, rho_iqr = get_stat("SpearmanRho", multiplier=1.0, decimals=3)
            fsr_med, fsr_iqr = get_stat("FalseSuperiority", multiplier=100.0, decimals=2)
            disp_med, disp_iqr = get_stat("RankDisplacement", multiplier=1.0, decimals=2)
            regret_med, regret_iqr = get_stat("TopChoiceRankRegret", multiplier=1.0, decimals=2)

            row = {
                "Benchmark_Suite": scen_title,
                "Suite": suite,
                "Stratification": cond_label,
                "Method": method,
                "N_Trials": n_trials,
                "TopChoice_Rate (%)": top_rate,
                "CompleteRank_Rate (%)": comp_rate,
                "KendallTau_Median": tau_med,
                "KendallTau_IQR": tau_iqr,
                "SpearmanRho_Median": rho_med,
                "SpearmanRho_IQR": rho_iqr,
                "FalseSuperiority_Median (%)": fsr_med,
                "FalseSuperiority_IQR (%)": fsr_iqr,
                "RankDisplacement_Median (Ranks)": disp_med,
                "RankDisplacement_IQR (Ranks)": disp_iqr,
                "TopChoiceRankRegret_Median (Ranks)": regret_med,
                "TopChoiceRankRegret_IQR (Ranks)": regret_iqr
            }
            if has_comp_col:
                row["CompensatoryError_Rate (%)"] = get_rate("CompensatoryError")
            rows.append(row)

    return pd.DataFrame(rows)


# Backwards compatibility alias
compute_superordinate_summary = compute_benchmark_summary


def compute_detailed_pooled_statistics(df_results: pd.DataFrame) -> pd.DataFrame:
    """
    Calculates granular non-parametric and rate pooled statistics matching calc_pooled_csv.m schema.

    Syntax:
        df_detailed = compute_detailed_pooled_statistics(df_results)

    Description:
        Produces a standardized long-format dataset across MCDM evaluation metrics:
          - Binary indicator metrics (TopChoice, CompleteRank, CompensatoryError):
            populated with Mean, Std, CI95_Lower, CI95_Upper.
          - Ordinal rank metrics (KendallTau, SpearmanRho, FalseSuperiority, RankDisplacement, TopChoiceRankRegret):
            populated with non-parametric Median, IQR, Q1, Q3, CI95_Lower, CI95_Upper, Min, Max.

    Parameters:
        df_results (pd.DataFrame): Simulation results dataset.

    Returns:
        pd.DataFrame: Long-format detailed statistics DataFrame.

    Author:
        Lukas von Erdmannsdorff
    """
    if df_results.empty or "Method" not in df_results.columns or "Suite" not in df_results.columns:
        return pd.DataFrame()

    active_metric_cols = [c for c in METRIC_COLS if c in df_results.columns]
    available_methods = _resolve_available_methods(df_results)
    has_core_baseline_cols = all(c in df_results.columns for c in ("Candidates", "SampleSize", "Noise"))

    # Superordinate grouping conditions
    conditions = [
        ("Core_Grand_Pooled", lambda df: df["Suite"] == SUITE_CORE),
        ("Compensatory_Stress_Pooled", lambda df: df["Suite"] == "Compensatory")
    ]
    if "Candidates" in df_results.columns:
        for N in sorted(df_results[df_results["Suite"] == SUITE_CORE]["Candidates"].dropna().unique()):
            conditions.append((
                f"Core_N_{int(N)}",
                lambda df, n_val=N: (df["Suite"] == SUITE_CORE) & (df["Candidates"] == n_val)
            ))
    if "SampleSize" in df_results.columns:
        has_cand_col = "Candidates" in df_results.columns
        for n_val in [25, 50, 100]:
            conditions.append((
                f"Cohort_n_{n_val}",
                lambda df, sv=n_val, hc=has_cand_col: _mask_sample_size_slice(
                    df, sv, hc, has_core_baseline_cols
                )
            ))
    if "EffectMagnitude" in df_results.columns:
        for eff in ["Small", "Medium", "Large"]:
            conditions.append((
                f"Effect_{eff}",
                lambda df, e_val=eff: _mask_effect_slice(df, e_val, has_core_baseline_cols)
            ))
    if "Correlation" in df_results.columns:
        for corr in [0.0, 0.5]:
            c_tag = "Independent" if corr == 0.0 else "Correlated"
            conditions.append((
                f"Correlation_{c_tag}",
                lambda df, c_val=corr: _mask_correlation_slice(df, c_val, has_core_baseline_cols)
            ))

    rows = []
    for scen_name, mask_fn in conditions:
        sub = df_results[mask_fn(df_results)]
        if sub.empty:
            continue

        for method in available_methods:
            m_sub = sub[sub["Method"] == method]
            if m_sub.empty:
                continue

            n_trials = len(m_sub)
            for m in active_metric_cols:
                vals = m_sub[m].dropna().values
                if len(vals) == 0:
                    continue
                if m in BINARY_METRIC_COLS:
                    p, std_val, ci_low, ci_high = _compute_binary_rate_stats(vals)
                    rows.append({
                        "Scenario": scen_name,
                        "Metric": m,
                        "Method": method,
                        "N_Trials": n_trials,
                        "Mean": round(p, 4),
                        "Std": round(std_val, 4),
                        "Median": np.nan,
                        "IQR": np.nan,
                        "Q1": np.nan,
                        "Q3": np.nan,
                        "CI95_Lower": round(ci_low, 4),
                        "CI95_Upper": round(ci_high, 4),
                        "PI95_Lower": np.nan,
                        "PI95_Upper": np.nan,
                        "Min": np.nan,
                        "Max": np.nan
                    })
                else:
                    med, iqr_val, q25, q75, q2_5, q97_5, min_val, max_val = _compute_ordinal_stats(vals)
                    rows.append({
                        "Scenario": scen_name,
                        "Metric": m,
                        "Method": method,
                        "N_Trials": n_trials,
                        "Mean": np.nan,
                        "Std": np.nan,
                        "Median": round(med, 4),
                        "IQR": round(iqr_val, 4),
                        "Q1": round(q25, 4),
                        "Q3": round(q75, 4),
                        "CI95_Lower": round(q2_5, 4),
                        "CI95_Upper": round(q97_5, 4),
                        "PI95_Lower": round(q2_5, 4),
                        "PI95_Upper": round(q97_5, 4),
                        "Min": round(min_val, 4),
                        "Max": round(max_val, 4)
                    })

    return pd.DataFrame(rows)


def compute_pooled_summary(df_results: pd.DataFrame) -> pd.DataFrame:
    """
    Calculates grand pooled convergence statistics matching calc_pooled_csv.m.

    Syntax:
        df_pooled = compute_pooled_summary(df_results)

    Description:
        Aggregates MCDM evaluation metrics both overall (All_Pooled) and per experimental suite
        (Core, Sensitivity suites), reporting Mean/Std/95% CI for binary indicators and
        non-parametric Median/IQR/Q1/Q3/95% PI/Min/Max for ordinal ranking metrics.

    Parameters:
        df_results (pd.DataFrame): Simulation results dataset.

    Returns:
        pd.DataFrame: Pooled summary statistics DataFrame.

    Author:
        Lukas von Erdmannsdorff
    """
    if df_results.empty or "Method" not in df_results.columns:
        return pd.DataFrame()

    summary_rows = []

    # 1. Overall Pooling by Method
    for method, group in df_results.groupby("Method", dropna=False):
        row = {"Suite": "All_Pooled", "Method": method, "N_Trials": len(group)}
        _populate_group_metrics(row, group, include_scenario_effects=False)
        summary_rows.append(row)

    # 2. Granular Pooling by Suite and Method
    if "Suite" in df_results.columns:
        for (suite, method), group in df_results.groupby(["Suite", "Method"], dropna=False):
            row = {"Suite": suite, "Method": method, "N_Trials": len(group)}
            _populate_group_metrics(row, group, include_scenario_effects=False)
            summary_rows.append(row)

    return pd.DataFrame(summary_rows)


__all__ = [
    "compute_aggregate_summary",
    "compute_benchmark_summary",
    "compute_superordinate_summary",
    "compute_detailed_pooled_statistics",
    "compute_pooled_summary",
]
