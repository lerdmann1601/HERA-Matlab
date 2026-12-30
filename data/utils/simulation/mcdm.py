"""
MCDM Baseline Algorithms & Multi-Criteria Ranking Evaluation.

Implements TOPSIS, Borda Count, Wilcoxon-Copeland tournament with Step-Down Holm FWER,
HERA ranking invocation, and quantitative rank evaluation metrics.

Author: Lukas von Erdmannsdorff
"""

import json
import re
import shutil
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple
import numpy as np
from scipy import stats

from . import config as _sim_config
from .engine import HERAExecutor

# Exact metric count required by each HERA ranking mode (None = all detected metrics, >= 2).
_MODE_REQUIRED_METRICS: Dict[str, Optional[int]] = {
    "M1": 1,
    "M1_M2": 2,
    "M1_M3A": 2,
    "M1_M3B": 2,
    "M1_M2_M3": 3,
    "M1_M3B_M3B": 3,
    "M1_POOLED": None,
}


def _metric_sort_key(stem: str) -> Tuple[int, int, str]:
    """Sorts metric stems numerically (M1, M2, ..., M10) with lexicographic fallback."""
    match = re.fullmatch(r"M(\d+)", stem)
    return (0, int(match.group(1)), stem) if match else (1, 0, stem)


def run_hera_ranking(
    executor: HERAExecutor, 
    input_dir: Path, 
    output_dir: Path, 
    seed: Optional[int] = None,
    hera_config: Optional[Dict[str, Any]] = None
) -> Dict[str, int]:
    """
    Executes HERA ranking engine and extracts linear ranking from JSON output.

    Syntax:
        rank_dict = run_hera_ranking(executor, input_dir, output_dir, seed=seed, hera_config=None)

    Description:
        Constructs a temporary HERA execution configuration JSON, runs the HERA
        computational core, and extracts the resulting ordinal ranking dictionary.
        Injects deterministic PRNG seed into HERA configuration to ensure 100% reproducible bootstrap.
        Automatically aligns ``metric_names`` to the metric count required by ``ranking_mode``
        (1 metric for ``M1``; 2 metrics for ``M1_M2``/``M1_M3A``/``M1_M3B``; 3 metrics for
        ``M1_M2_M3``/``M1_M3B_M3B``; all detected metrics for ``M1_POOLED``).

    Parameters:
        executor (HERAExecutor): Active HERA computational backend wrapper.
        input_dir (Path): Directory containing M1.csv, M2.csv, M3.csv.
        output_dir (Path): Output directory for HERA reports and results.
        seed (Optional[int]): Random seed for HERA internal bootstrap reproducibility.
        hera_config (Optional[Dict[str, Any]]): Optional partial or full override mapping merged onto HERA_CONFIG.

    Returns:
        Dict[str, int]: Mapping of candidate name to assigned integer rank (1 = top choice).

    Author:
        Lukas von Erdmannsdorff
    """
    if output_dir.exists():
        shutil.rmtree(output_dir, ignore_errors=True)
    output_dir.mkdir(parents=True, exist_ok=True)

    active_cfg: Dict[str, Any] = dict(_sim_config.HERA_CONFIG)
    if hera_config is not None:
        active_cfg.update(hera_config)

    ranking_mode = str(active_cfg["ranking_mode"])
    detected_metrics = sorted((f.stem for f in input_dir.glob("M*.csv")), key=_metric_sort_key)
    metric_names = detected_metrics if detected_metrics else ["M1", "M2", "M3"]

    # Align metric_names to HERA's fail-fast metric-count contract in setup_environment.m.
    required_count = _MODE_REQUIRED_METRICS.get(ranking_mode)
    if required_count is not None:
        if len(metric_names) < required_count:
            raise ValueError(
                f"HERA ranking_mode '{ranking_mode}' requires {required_count} metric(s), "
                f"but only {len(metric_names)} found in {input_dir}: {metric_names}"
            )
        metric_names = metric_names[:required_count]

    raw_workers = active_cfg.get("num_workers", 1)
    if isinstance(raw_workers, str) and raw_workers.strip().lower() == "auto":
        num_workers_val: Any = "auto"
    else:
        num_workers_val = int(raw_workers)

    config_path = output_dir / "config.json"
    # Forward extra valid HERA keys (e.g., alphas, ci_level, fixed_*_thresh) while pinning core path/mode fields.
    user_input: Dict[str, Any] = {
        k: v for k, v in active_cfg.items()
        if k not in {"folderPath", "metric_names", "output_dir", "fileType"}
    }
    user_input.update({
        "folderPath": str(input_dir.resolve()),
        "metric_names": metric_names,
        "output_dir": str(output_dir.resolve()),
        "fileType": ".csv",
        "ranking_mode": ranking_mode,
        "create_reports": bool(active_cfg["create_reports"]),
        "create_csvs": bool(active_cfg["create_csvs"]),
        "quiet_mode": bool(active_cfg["quiet_mode"]),
        "run_sensitivity_analysis": bool(active_cfg["run_sensitivity_analysis"]),
        "run_power_analysis": bool(active_cfg["run_power_analysis"]),
        "manual_B_thr": active_cfg["manual_B_thr"],
        "manual_B_ci": active_cfg["manual_B_ci"],
        "manual_B_rank": active_cfg["manual_B_rank"],
        "reproducible": bool(active_cfg.get("reproducible", True)),
        "num_workers": num_workers_val,
        "check_updates": bool(active_cfg.get("check_updates", False)),
    })
    if seed is not None:
        user_input["seed"] = int(seed)

    config = {"userInput": user_input}
    with open(config_path, "w", encoding="utf-8") as f:
        json.dump(config, f, indent=2)

    # Run ranking via active executor backend
    executor.run(config_path)

    # Locate generated JSON result
    ranking_dirs = sorted([d for d in output_dir.iterdir() if d.is_dir() and d.name.startswith("Ranking_")])
    if not ranking_dirs:
        ranking_dirs = sorted([d for d in output_dir.iterdir() if d.is_dir()])
    
    if not ranking_dirs:
        raise FileNotFoundError(f"HERA analysis directory not found in {output_dir}")

    latest_dir = ranking_dirs[-1]
    output_folder = latest_dir / "Output"
    json_files = list(output_folder.glob("*.json"))
    if not json_files:
        raise FileNotFoundError(f"HERA result JSON not found in {output_folder}")

    with open(json_files[0], "r", encoding="utf-8") as f:
        res = json.load(f)

    names = res["dataset_names"]
    ranks = res["results"]["final_rank"]
    return {n: int(r) for n, r in zip(names, ranks)}


try:
    from pymcdm.methods import TOPSIS as PyMCDMTopsis
    from pymcdm.normalizations import vector_normalization as pymcdm_vector_norm
    _PYMCDM_AVAILABLE = True
except ImportError:
    _PYMCDM_AVAILABLE = False


def run_topsis_baseline(
    data_dict: Dict[str, np.ndarray],
    weights: Optional[np.ndarray] = None
) -> Dict[str, int]:
    """
    Executes standard TOPSIS with vector normalization and user weights.

    Syntax:
        rank_dict = run_topsis_baseline(data_dict, weights=None)

    Description:
        Implements Technique for Order Preference by Similarity to Ideal Solution (TOPSIS).
        Uses peer-reviewed PyMCDM library (Kizielewicz & Salabun, 2020) when available,
        with seamless mathematical fallback to equivalent vectorized NumPy engine.

    Parameters:
        data_dict (Dict[str, np.ndarray]): Dictionary mapping candidate names to (n_samples, n_metrics) arrays.
        weights (Optional[np.ndarray]): Optional criteria weight vector override (defaults to TOPSIS_WEIGHTS).

    Returns:
        Dict[str, int]: Mapping of candidate name to assigned integer rank (1 = top choice).

    Author:
        Lukas von Erdmannsdorff
    """
    cands = list(data_dict.keys())
    means = np.array([np.mean(data_dict[c], axis=0) for c in cands], dtype=np.float64)
    active_weights = np.asarray(weights, dtype=np.float64) if weights is not None else _sim_config.TOPSIS_WEIGHTS
    # Normalize weights to sum to 1 so pymcdm accepts positive unnormalized overrides without falling back
    # and tiny weights never get distorted by the fallback's +1e-9 denominator guard.
    if active_weights.ndim != 1 or active_weights.size != means.shape[1] or not np.all(np.isfinite(active_weights)) or np.any(active_weights < 0) or float(np.sum(active_weights)) <= 0.0:
        raise ValueError(f"Invalid TOPSIS weights {active_weights.tolist()} for {means.shape[1]} criteria.")
    active_weights = active_weights / float(np.sum(active_weights))

    if _PYMCDM_AVAILABLE:
        try:
            # PyMCDM standard TOPSIS: criteria types = 1 (all benefit metrics)
            topsis_engine = PyMCDMTopsis(normalization_function=pymcdm_vector_norm)
            types = np.ones(means.shape[1], dtype=int)
            pref = topsis_engine(means, active_weights, types)
            # Higher relative closeness is superior -> rank 1 is highest score
            ranks = stats.rankdata(-pref, method="ordinal")
            return {c: int(r) for c, r in zip(cands, ranks)}
        except Exception:
            pass

    # Fallback to vectorized Hwang & Yoon (1981) formulation
    # Vector normalization
    denom = np.sqrt(np.sum(means ** 2, axis=0))
    denom[denom == 0] = 1e-9
    norm_matrix = means / denom

    # Weighted normalized decision matrix
    weighted_matrix = norm_matrix * active_weights

    # Ideal positive and negative solutions
    v_plus = np.max(weighted_matrix, axis=0)
    v_minus = np.min(weighted_matrix, axis=0)

    # Euclidean separation measures
    s_plus = np.sqrt(np.sum((weighted_matrix - v_plus) ** 2, axis=1))
    s_minus = np.sqrt(np.sum((weighted_matrix - v_minus) ** 2, axis=1))

    # Relative closeness to ideal solution
    closeness = s_minus / (s_plus + s_minus + 1e-9)

    # Highest closeness receives Rank 1
    ranks = stats.rankdata(-closeness, method="ordinal")
    return {c: int(r) for c, r in zip(cands, ranks)}


def run_borda_baseline(data_dict: Dict[str, np.ndarray]) -> Dict[str, int]:
    """
    Executes Borda Count consensus ranking by aggregating metric-wise ranks.

    Syntax:
        rank_dict = run_borda_baseline(data_dict)

    Description:
        Computes metric-wise ranks for each candidate across all evaluation criteria,
        sums rank positions, and assigns final ranks (lowest sum = Rank 1).

    Parameters:
        data_dict (Dict[str, np.ndarray]): Dictionary mapping candidate names to (n_samples, n_metrics) arrays.

    Returns:
        Dict[str, int]: Mapping of candidate name to assigned integer rank (1 = top choice).

    Author:
        Lukas von Erdmannsdorff
    """
    cands = list(data_dict.keys())
    means = np.array([np.mean(data_dict[c], axis=0) for c in cands])
    n_metrics = means.shape[1]

    rank_sum = np.zeros(len(cands))
    for m in range(n_metrics):
        # Higher mean is better -> rank 1 for highest mean
        r = stats.rankdata(-means[:, m], method="ordinal")
        rank_sum += r

    # Lowest rank sum receives Rank 1
    final_ranks = stats.rankdata(rank_sum, method="ordinal")
    return {c: int(r) for c, r in zip(cands, final_ranks)}


def run_wilcoxon_copeland_baseline(data_dict: Dict[str, np.ndarray], alpha: float = 0.05) -> Dict[str, int]:
    """
    Executes paired Wilcoxon-Copeland tournament ranking with Step-Down Holm-Bonferroni FWER control.

    Syntax:
        rank_dict = run_wilcoxon_copeland_baseline(data_dict, alpha=0.05)

    Description:
        For each candidate pair (c1, c2) and each metric m in {M1, ..., M_k}:
          - Evaluates H0: median difference == 0 using paired Wilcoxon signed-rank test.
          - P-values p_(1) <= ... <= p_(k) are evaluated using the step-down Holm-Bonferroni procedure:
              Reject H_(k) if p_(k) < alpha / (m_total - k + 1), for k = 1, ..., m_total.
          - If significant:
              mean(diff) > 0 -> c1 receives +1 win, c2 receives -1 loss
              mean(diff) < 0 -> c1 receives -1 loss, c2 receives +1 win
          - At the first non-significant hypothesis, the step-down stops and subsequent hypotheses
            are retained as non-significant (conservative FWER control).
          - If neither candidate dominates significantly, the match is a neutral tie (0 points).
        
        Candidates are ordinally ranked by net tournament score (descending).

    Parameters:
        data_dict (Dict[str, np.ndarray]): Dictionary mapping candidate names to (n_samples, n_metrics) arrays.
        alpha (float): Family-Wise Error Rate significance threshold (default: 0.05).

    Returns:
        Dict[str, int]: Mapping of candidate name to assigned integer rank (1 = top choice).

    Author:
        Lukas von Erdmannsdorff
    """
    cands = list(data_dict.keys())
    scores = np.zeros(len(cands))
    n_metrics = data_dict[cands[0]].shape[1] if cands else 3

    for i, c1 in enumerate(cands):
        for j in range(i + 1, len(cands)):
            c2 = cands[j]
            p_vals = []
            mean_diffs = []
            
            for m in range(n_metrics):
                diff = data_dict[c1][:, m] - data_dict[c2][:, m]
                if np.all(diff == 0):
                    p_vals.append(1.0)
                    mean_diffs.append(0.0)
                    continue
                try:
                    p = float(stats.wilcoxon(diff, alternative="two-sided").pvalue)
                except Exception:
                    p = 1.0
                p_vals.append(p)
                mean_diffs.append(float(np.mean(diff)))
            
            m_total = len(p_vals)
            if m_total == 0:
                continue

            # Step-Down Holm-Bonferroni procedure across the metrics for pair (c1, c2)
            sort_order = np.argsort(p_vals)
            for step_idx, orig_idx in enumerate(sort_order):
                threshold = alpha / (m_total - step_idx)
                if p_vals[orig_idx] < threshold:
                    # Statistically significant difference on metric orig_idx
                    if mean_diffs[orig_idx] > 0:
                        scores[i] += 1
                        scores[j] -= 1
                    elif mean_diffs[orig_idx] < 0:
                        scores[i] -= 1
                        scores[j] += 1
                else:
                    # Step-down ceases at the first non-rejection
                    break

    final_ranks = stats.rankdata(-scores, method="ordinal")
    return {c: int(r) for c, r in zip(cands, final_ranks)}


def evaluate_ranking(
    pred_rank_dict: Dict[str, int], 
    true_order: List[str], 
    true_means: Optional[Dict[str, List[float]]] = None,
    suite: str = "Core"
) -> Dict[str, float]:
    """
    Computes quantitative ranking evaluation metrics against ground truth.

    Syntax:
        metrics = evaluate_ranking(pred_rank_dict, true_order, true_means=None, suite='Core')

    Description:
        Quantifies ranking fidelity, top-choice accuracy, pairwise inversions,
        and resistance against unconstrained compensatory trade-offs:
          - TopChoice: 1.0 if true best candidate (C1) is ranked #1, 0.0 otherwise.
          - CompleteRank: 1.0 if predicted ranks match ground truth ranks perfectly.
          - KendallTau: Kendall's rank correlation coefficient tau.
          - SpearmanRho: Spearman's monotonic rank correlation coefficient rho.
          - FalseSuperiority: Pairwise inversion rate (proportion of pairs ranked backwards).
          - CompensatoryError: 1.0 if the compensatory candidate (C_N) is ranked in top half (<= N/2).
          - RankDisplacement: Mean absolute rank displacement (|predicted - true|).
          - TopChoiceRankRegret: True rank position of selected top model minus 1.

    Parameters:
        pred_rank_dict (Dict[str, int]): Predicted integer ranks per candidate.
        true_order (List[str]): Ground-truth ordered candidate identifiers.
        true_means (Optional[Dict[str, List[float]]]): Ground-truth mean performance vectors
            (unused; retained for API backwards-compatibility).
        suite (str): Active experimental benchmark suite name
            (unused; retained for API backwards-compatibility).

    Returns:
        Dict[str, float]: Dictionary mapping evaluation metric names to calculated scores.

    Author:
        Lukas von Erdmannsdorff
    """
    n_cands = len(true_order)
    pred_ranks = np.array([pred_rank_dict[c] for c in true_order])
    true_ranks = np.arange(1, n_cands + 1)

    # 1. Top-choice recovery
    top_choice = 1.0 if pred_rank_dict[true_order[0]] == 1 else 0.0

    # 2. Complete-rank recovery
    complete_rank = 1.0 if np.array_equal(pred_ranks, true_ranks) else 0.0

    # 3. Kendall Tau
    tau, _ = stats.kendalltau(true_ranks, pred_ranks)
    if np.isnan(tau):
        tau = 0.0

    # 4. Spearman Rho
    rho, _ = stats.spearmanr(true_ranks, pred_ranks)
    if np.isnan(rho):
        rho = 0.0

    # 5. False Superiority Rate (Pairwise Inversions)
    total_pairs = n_cands * (n_cands - 1) // 2
    inversions = int(np.triu(pred_ranks[:, None] > pred_ranks[None, :], k=1).sum())
    false_superiority = inversions / max(1, total_pairs)

    # 6. Compensatory Error Rate (selection of compensatory candidate C_N in top half <= N/2)
    flawed_cand = true_order[-1]
    flawed_rank = pred_rank_dict.get(flawed_cand, n_cands)
    comp_error = 1.0 if flawed_rank <= (n_cands // 2) else 0.0

    # 7. Mean Absolute Rank Displacement (Displacement from ground truth: average |pred_rank - true_rank|)
    rank_displacement = float(np.mean(np.abs(pred_ranks - true_ranks)))

    # 8. Top-Choice Selection Rank Regret: true rank of candidate chosen as #1 minus 1 (0 if true C1 is picked)
    top_cands = [c for c, r in pred_rank_dict.items() if r == 1]
    if not top_cands:
        raise ValueError(
            f"evaluate_ranking expected at least one candidate with rank 1 in pred_rank_dict, got ranks: {sorted(set(pred_rank_dict.values()))}"
        )
    chosen_best_cand = top_cands[0]
    top_choice_rank_regret = float(true_order.index(chosen_best_cand))

    return {
        "TopChoice": top_choice,
        "CompleteRank": complete_rank,
        "KendallTau": tau,
        "SpearmanRho": rho,
        "FalseSuperiority": false_superiority,
        "CompensatoryError": comp_error,
        "RankDisplacement": rank_displacement,
        "TopChoiceRankRegret": top_choice_rank_regret
    }
