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
        # Add non-baseline Core rows (SampleSize=25, Correlation=0.5, EffectMagnitude='Large') that must never leak into baseline slices
        for it in range(3):
            rows.append({
                "Suite": "Core",
                "Candidates": 12,
                "SampleSize": 25,
                "Noise": 4.0,
                "EffectMagnitude": "Large",
                "Correlation": 0.5,
                "Iteration": it,
                "Method": "HERA",
                "TopChoice": 0.0,
                "CompleteRank": 0.0,
                "KendallTau": 0.1,
                "SpearmanRho": 0.1,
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
        # Non-baseline Core row (n=25, Large, rho=0.5) must not appear in Cohort n=50, Medium effect, or rho=0.0 slices
        self.assertTrue(bs[bs["Benchmark_Suite"] == "Cohort Sample Size (n = 50)"].empty)
        self.assertTrue(bs[bs["Benchmark_Suite"] == "Effect Size: Medium (d ~ 0.50)"].empty)
        self.assertTrue(bs[bs["Benchmark_Suite"] == "Inter-Metric Correlation (rho = 0.0)"].empty)

        det = compute_detailed_pooled_statistics(df)
        for tag in ("Cohort_n_25", "Cohort_n_100"):
            sub = det[(det["Scenario"] == tag) & (det["Metric"] == "TopChoice")]
            self.assertEqual(int(sub["N_Trials"].iloc[0]), 5)

    def test_config_modes_and_engine_repo_root(self) -> None:
        """Verifies ``BASE_DIR``, TOPSIS weight normalization, ``apply_method_overrides``, and HERA metric slicing."""
        from simulation.config import BASE_DIR, HERA_CONFIG, TOPSIS_WEIGHTS, apply_method_overrides
        from simulation.mcdm import run_hera_ranking, run_topsis_baseline

        # Verify repo root resolved by engine.py contains +HERA
        self.assertTrue((BASE_DIR.parent.parent / "+HERA").is_dir())

        with self.assertRaises(ValueError):
            apply_method_overrides(hera_mode="M1_M3A_M3B")
        with self.assertRaises(ValueError):
            apply_method_overrides(topsis_weights=[-0.1, 0.6, 0.5])
        with self.assertRaises(ValueError):
            apply_method_overrides(topsis_weights=[0.5, 0.5])

        orig_mode = HERA_CONFIG["ranking_mode"]
        orig_env = os.environ.get("HERA_SIM_RANKING_MODE")
        orig_weights = TOPSIS_WEIGHTS.copy()
        try:
            apply_method_overrides(topsis_weights=[2.0, 2.0, 1.0])
            np.testing.assert_allclose(TOPSIS_WEIGHTS, [0.4, 0.4, 0.2])

            # run_topsis_baseline normalizes explicit unnormalized weights cleanly (dict maps candidate -> [n_samples x 3])
            topsis_data = {
                "C1": np.array([[10.0, 9.0, 7.0], [11.0, 8.0, 6.0]]),
                "C2": np.array([[5.0, 4.0, 2.0], [6.0, 3.0, 1.0]]),
            }
            self.assertEqual(
                run_topsis_baseline(topsis_data, weights=np.array([2.0, 2.0, 1.0])),
                run_topsis_baseline(topsis_data, weights=np.array([0.4, 0.4, 0.2])),
            )

            # run_hera_ranking must slice metric_names to exact mode count, merge partial config, and forward extra keys
            import json
            import tempfile

            captured_cfgs = []

            class _MockExecutor:
                def run(self, cfg_path: Path) -> None:
                    payload = json.loads(cfg_path.read_text(encoding="utf-8"))
                    captured_cfgs.append(payload["userInput"])
                    out_dir = Path(payload["userInput"]["output_dir"]) / "Ranking_20260101_000000" / "Output"
                    out_dir.mkdir(parents=True, exist_ok=True)
                    (out_dir / "data_20260101_000000.json").write_text(
                        json.dumps({"dataset_names": ["C1", "C2"], "results": {"final_rank": [1, 2]}}),
                        encoding="utf-8",
                    )

            mock_exec = _MockExecutor()
            with tempfile.TemporaryDirectory() as td:
                in_dir = Path(td) / "in"
                in_dir.mkdir()
                for m_stem in ("M1", "M2", "M3"):
                    (in_dir / f"{m_stem}.csv").write_text("Subject_ID,C1,C2\nS1,1,2\n", encoding="utf-8")
                out_dir = Path(td) / "out"
                for mode, exp_metrics in (
                    ("M1", ["M1"]),
                    ("M1_M2", ["M1", "M2"]),
                    ("M1_M3A", ["M1", "M2"]),
                    ("M1_M3B", ["M1", "M2"]),
                    ("M1_M2_M3", ["M1", "M2", "M3"]),
                    ("M1_M3B_M3B", ["M1", "M2", "M3"]),
                    ("M1_POOLED", ["M1", "M2", "M3"]),
                ):
                    with self.subTest(mode=mode):
                        apply_method_overrides(hera_mode=mode)
                        self.assertEqual(HERA_CONFIG["ranking_mode"], mode)
                        self.assertEqual(os.environ.get("HERA_SIM_RANKING_MODE"), mode)
                        captured_cfgs.clear()
                        ranks = run_hera_ranking(
                            mock_exec,
                            in_dir,
                            out_dir,
                            seed=42,
                            hera_config={"ranking_mode": mode, "num_workers": "auto", "alphas": [0.05] * len(exp_metrics)},
                        )
                        self.assertEqual(ranks, {"C1": 1, "C2": 2})
                        sent = captured_cfgs[-1]
                        self.assertEqual(sent["metric_names"], exp_metrics)
                        self.assertEqual(sent["num_workers"], "auto")
                        self.assertEqual(sent["manual_B_thr"], HERA_CONFIG["manual_B_thr"])
                        self.assertEqual(sent["alphas"], [0.05] * len(exp_metrics))
        finally:
            HERA_CONFIG["ranking_mode"] = orig_mode
            apply_method_overrides(topsis_weights=orig_weights)
            if orig_env is None:
                os.environ.pop("HERA_SIM_RANKING_MODE", None)
            else:
                os.environ["HERA_SIM_RANKING_MODE"] = orig_env

    def test_run_workflow_includes_ranking_mode(self) -> None:
        """Verifies ``HERAWorkflow`` propagates ``ranking_mode`` and aborts destructive pruning when G/B are absent."""
        import tempfile
        import run_workflow

        wf = run_workflow.HERAWorkflow()
        cfg = wf.create_hera_config(Path("/tmp/in"), Path("/tmp/out"))
        self.assertEqual(cfg["userInput"]["ranking_mode"], run_workflow.RANKING_MODE)

        # Missing Method G/B must skip folder deletion and not crash plot_curve
        with tempfile.TemporaryDirectory() as td:
            f1 = Path(td) / "alpha_090"
            f2 = Path(td) / "alpha_080"
            f1.mkdir()
            f2.mkdir()
            wf.prune_and_plot([
                {"Alpha": 0.90, "Folder": f1, "Stats": {"Method X": {"rank": 1, "ci_min": 1, "ci_max": 2}}},
                {"Alpha": 0.80, "Folder": f2, "Stats": {"Method X": {"rank": 1, "ci_min": 1, "ci_max": 2}}},
            ])
            self.assertTrue(f1.is_dir() and f2.is_dir(), "Folders must never be deleted when Method G/B are absent")

    def test_synthesis_baseline_gradient_spans_exact_endpoints(self) -> None:
        """Verifies middle-field baseline gradient spans exact endpoints C6=76.0 to C11=68.0 and rejects N < 6."""
        from simulation.synthesis import get_ground_truth_means

        with self.assertRaises(ValueError):
            get_ground_truth_means("Core", 4, delta=5.0)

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
