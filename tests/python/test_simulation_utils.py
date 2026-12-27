"""
Unit Tests for Core Simulation Utilities (``data/utils/simulation/`` & ``run_workflow.py``).

Covers stream suppression exception safety, sample-size stratification, valid
ranking mode overrides, repo-root resolution, workflow config propagation,
baseline gradient synthesis endpoints, and Wilson CI / ordinal PI95 statistics.

Author: Lukas von Erdmannsdorff
"""

import os
import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))

import _helpers  # noqa: F401  # Configures sys.path for simulation modules


class TestSimulationUtils(unittest.TestCase):
    """Tests core configuration, synthesis, workflow, and statistical helper functions."""

    def test_suppress_stdout_stderr_preserves_exceptions(self) -> None:
        """Verifies ``suppress_stdout_stderr`` propagates exceptions without swallowing them."""
        from simulation.system import suppress_stdout_stderr

        with self.assertRaisesRegex(ValueError, "boom-propagated"):
            with suppress_stdout_stderr():
                raise ValueError("boom-propagated")

    def test_reporting_sample_size_stratification_no_candidate_mixing(self) -> None:
        """Verifies cohort sample-size summaries never mix trials from ``N != 12``."""
        from simulation.reporting import compute_benchmark_summary, compute_detailed_pooled_statistics

        rows = []
        for num_candidates in (10, 12, 14):
            for sample_size in (25, 100):
                for it in range(5):
                    rows.append({
                        "Suite": "Sample Size Sensitivity",
                        "Candidates": num_candidates,
                        "SampleSize": sample_size,
                        "Noise": 4.0,
                        "EffectMagnitude": "Medium",
                        "Correlation": 0.0,
                        "Iteration": it,
                        "Method": "HERA",
                        "TopChoice": 1.0 if num_candidates == 12 else 0.0,
                        "CompleteRank": 1.0 if num_candidates == 12 else 0.0,
                        "KendallTau": 1.0 if num_candidates == 12 else 0.2,
                        "SpearmanRho": 1.0,
                        "FalseSuperiority": 0.0,
                        "CompensatoryError": 0.0,
                        "RankDisplacement": 0.0,
                        "TopChoiceRankRegret": 0.0,
                    })
        df = pd.DataFrame(rows)
        bs = compute_benchmark_summary(df)
        for label in ("Cohort Sample Size (n = 25)", "Cohort Sample Size (n = 100)"):
            sub = bs[bs["Benchmark_Suite"] == label]
            self.assertEqual(int(sub["N_Trials"].iloc[0]), 5, f"{label} mixed N!=12 trials")
            self.assertEqual(float(sub["TopChoice_Rate (%)"].iloc[0]), 100.0)

        det = compute_detailed_pooled_statistics(df)
        for tag in ("Cohort_n_25", "Cohort_n_100"):
            sub = det[(det["Scenario"] == tag) & (det["Metric"] == "TopChoice")]
            self.assertEqual(int(sub["N_Trials"].iloc[0]), 5)

    def test_config_modes_and_engine_repo_root(self) -> None:
        """Verifies ``BASE_DIR`` resolves the repository root and ``apply_method_overrides`` updates config and env."""
        from simulation.config import BASE_DIR, HERA_CONFIG, apply_method_overrides

        # Verify repo root resolved by engine.py contains +HERA
        self.assertTrue((BASE_DIR.parent.parent / "+HERA").is_dir())

        with self.assertRaises(ValueError):
            apply_method_overrides(hera_mode="M1_M3A_M3B")

        orig_mode = HERA_CONFIG["ranking_mode"]
        orig_env = os.environ.get("HERA_SIM_RANKING_MODE")
        try:
            for mode in ("M1_M3A", "M1_M3B", "M1_M3B_M3B", "M1_POOLED", "M1_M2_M3"):
                with self.subTest(mode=mode):
                    apply_method_overrides(hera_mode=mode)
                    self.assertEqual(HERA_CONFIG["ranking_mode"], mode)
                    self.assertEqual(os.environ.get("HERA_SIM_RANKING_MODE"), mode)
        finally:
            HERA_CONFIG["ranking_mode"] = orig_mode
            if orig_env is None:
                os.environ.pop("HERA_SIM_RANKING_MODE", None)
            else:
                os.environ["HERA_SIM_RANKING_MODE"] = orig_env

    def test_run_workflow_includes_ranking_mode(self) -> None:
        """Verifies ``HERAWorkflow.create_hera_config`` includes the configured ``ranking_mode``."""
        import run_workflow

        wf = run_workflow.HERAWorkflow()
        cfg = wf.create_hera_config(Path("/tmp/in"), Path("/tmp/out"))
        self.assertEqual(cfg["userInput"]["ranking_mode"], run_workflow.RANKING_MODE)

    def test_synthesis_baseline_gradient_spans_exact_endpoints(self) -> None:
        """Verifies middle-field baseline gradient spans exact endpoints C6=76.0 to C11=68.0."""
        from simulation.synthesis import get_ground_truth_means

        means, true_order = get_ground_truth_means("Core Benchmark", 12, delta=2.0)
        self.assertEqual(len(true_order), 12)
        self.assertAlmostEqual(means["C6"][0], 76.0, places=6)
        self.assertAlmostEqual(means["C11"][0], 68.0, places=6)
        # Monotonically decreasing M1 across middle baseline gradient C6..C11
        m1_mid = [means[f"C{i}"][0] for i in range(6, 12)]
        self.assertTrue(all(a > b for a, b in zip(m1_mid, m1_mid[1:])))

    def test_reporting_wilson_ci_and_ordinal_pi95_bounds(self) -> None:
        """Verifies non-degenerate Wilson CIs at 0%/100% and explicit ``PI95_*`` bounds for ordinal metrics."""
        from simulation.reporting import _compute_binary_rate_stats, compute_detailed_pooled_statistics

        # Wilson score CI must be non-degenerate at 0% and 100% boundary rates
        p0, _, lo0, hi0 = _compute_binary_rate_stats(np.zeros(20))
        self.assertEqual(p0, 0.0)
        self.assertEqual(lo0, 0.0)
        self.assertGreater(hi0, 0.0)

        p1, _, lo1, hi1 = _compute_binary_rate_stats(np.ones(20))
        self.assertEqual(p1, 1.0)
        self.assertLess(lo1, 1.0)
        self.assertEqual(hi1, 1.0)

        # Ordinal metrics in detailed pooled statistics include explicit PI95 bounds
        rows = [
            {
                "Suite": "Core",
                "Candidates": 12,
                "SampleSize": 50,
                "Noise": 4.0,
                "EffectMagnitude": "Medium",
                "Correlation": 0.0,
                "Iteration": it,
                "Method": "HERA",
                "TopChoice": 1.0,
                "CompleteRank": 1.0,
                "KendallTau": 0.8 + 0.01 * it,
                "SpearmanRho": 0.85 + 0.01 * it,
                "FalseSuperiority": 0.0,
                "CompensatoryError": 0.0,
                "RankDisplacement": 0.1 * it,
                "TopChoiceRankRegret": 0.0,
            }
            for it in range(10)
        ]
        det = compute_detailed_pooled_statistics(pd.DataFrame(rows))
        self.assertIn("PI95_Lower", det.columns)
        self.assertIn("PI95_Upper", det.columns)
        tau_row = det[(det["Scenario"] == "Core_Grand_Pooled") & (det["Metric"] == "KendallTau")].iloc[0]
        self.assertAlmostEqual(float(tau_row["PI95_Lower"]), float(tau_row["CI95_Lower"]), places=6)
        self.assertAlmostEqual(float(tau_row["PI95_Upper"]), float(tau_row["CI95_Upper"]), places=6)


if __name__ == "__main__":
    unittest.main()
