"""
Unit and Integration Tests for the Modular ``simulation.output`` Reporting Package.

Covers facade parity, direct standalone imports, crash-safe streaming CSV append,
atomic checkpoints, summary CSV export with stale cleanup, and 300-DPI scenario,
method, and candidate configuration table exports.

Author: Lukas von Erdmannsdorff
"""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))

from _helpers import REPO_ROOT


def _build_minimal_output_df() -> pd.DataFrame:
    """Create a minimal deterministic DataFrame for summary CSV export tests."""
    return pd.DataFrame([
        {
            "ScenarioID": "SC_001",
            "Suite": "Core",
            "Candidates": 12,
            "SampleSize": 50,
            "Noise": 4.0,
            "EffectMagnitude": "Medium",
            "Delta": 5.0,
            "Calibrated_Median_Cliffs_d": 0.50,
            "Correlation": 0.0,
            "Iteration": it,
            "Method": "HERA",
            "TopChoice": 1.0,
            "CompleteRank": 1.0,
            "KendallTau": 0.95,
            "SpearmanRho": 0.97,
            "FalseSuperiority": 0.01,
            "CompensatoryError": 0.0,
            "RankDisplacement": 0.1,
            "TopChoiceRankRegret": 0.0,
        }
        for it in range(4)
    ])


class TestSimulationOutputPackage(unittest.TestCase):
    """Tests ``simulation.reporting`` facade parity, I/O atomicity, and config exports."""

    def test_output_package_facade_and_direct_import(self) -> None:
        """Verifies ``simulation.reporting`` facade matches ``simulation.output`` and supports direct import."""
        import simulation
        import simulation.output as sim_out
        import simulation.reporting as rep

        self.assertEqual(rep.__all__, sim_out.__all__)
        for symbol in sim_out.__all__:
            self.assertIs(getattr(rep, symbol), getattr(sim_out, symbol))
            self.assertIs(getattr(simulation, symbol), getattr(sim_out, symbol))

        # Private statistical helpers remain accessible on simulation.reporting
        for helper in (
            "_compute_binary_rate_stats",
            "_compute_ordinal_stats",
            "_resolve_available_methods",
            "_populate_group_metrics",
        ):
            self.assertIs(getattr(rep, helper), getattr(sim_out.stats, helper))

        # Submodule delegation identity
        self.assertIs(rep.compute_benchmark_summary, sim_out.summaries.compute_benchmark_summary)
        self.assertIs(rep.compute_superordinate_summary, rep.compute_benchmark_summary)
        self.assertIs(rep.export_summary_csvs, sim_out.io.export_summary_csvs)
        self.assertIs(rep.export_superordinate_csvs, rep.export_summary_csvs)
        self.assertIs(rep.save_scenario_configuration, sim_out.save_scenarios.save_scenario_configuration)
        self.assertIs(rep.save_method_configuration, sim_out.save_methods.save_method_configuration)
        self.assertIs(rep.save_candidate_configuration, sim_out.save_candidates.save_candidate_configuration)

        # Direct import from data/utils/simulation/ (standalone script pattern)
        sim_dir = REPO_ROOT / "data" / "utils" / "simulation"
        env_direct = os.environ.copy()
        env_direct["PYTHONPATH"] = str(sim_dir)
        p_direct = subprocess.run(
            [sys.executable, "-c", "import reporting; assert hasattr(reporting, 'export_summary_csvs')"],
            cwd=str(sim_dir),
            env=env_direct,
            capture_output=True,
            text=True,
        )
        self.assertEqual(p_direct.returncode, 0, msg=p_direct.stdout + p_direct.stderr)

    def test_streaming_csv_append_and_atomic_checkpoint(self) -> None:
        """Verifies streaming CSV append preserves schema (dropping extra cols) and checkpoint writes atomically."""
        import simulation.reporting as rep

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            stream_csv = root / "CSVs" / "stream.csv"
            rep.append_results_to_csv(stream_csv, [])
            self.assertFalse(stream_csv.exists())
            rep.append_results_to_csv(stream_csv, [{"A": 1, "C": 3}], expected_cols=["A", "B", "C"])
            rep.append_results_to_csv(stream_csv, [{"A": 2, "B": 4, "Extra": 99}], expected_cols=["A", "B", "C"])
            df_stream = pd.read_csv(stream_csv)
            self.assertEqual(list(df_stream.columns), ["A", "B", "C"])
            self.assertEqual(len(df_stream), 2)

            ckpt = root / "checkpoint.json"
            rep.save_checkpoint(ckpt, {"completed": 5, "total": 24})
            self.assertEqual(json.loads(ckpt.read_text(encoding="utf-8")), {"completed": 5, "total": 24})

    def test_export_summary_csvs_and_global_summary_update(self) -> None:
        """Verifies summary CSV exports remove stale duplicates and update ``global_summary`` atomically."""
        import simulation.reporting as rep

        df_min = _build_minimal_output_df()
        ts = "20261215_120000"
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            csv_dir = root / "CSVs"
            csv_dir.mkdir(parents=True)
            stale_bench = csv_dir / f"benchmark_summary_{ts}.csv"
            stale_bench.write_text("stale\n", encoding="utf-8")

            exported = rep.export_summary_csvs(df_min, csv_dir, ts, root_dir=root)
            self.assertTrue((root / f"benchmark_summary_{ts}.csv").is_file())
            self.assertFalse(stale_bench.exists(), "Stale duplicate in CSVs/ must be removed")
            self.assertTrue(exported["pooled_detailed"].is_file())
            self.assertTrue(exported["pooled_summary"].is_file())

            gsum = csv_dir / f"global_summary_{ts}.csv"
            rep.update_global_summary_file(gsum, df_min)
            self.assertTrue(gsum.is_file())

    def test_scenario_method_and_candidate_config_exports(self) -> None:
        """Verifies 300-DPI scenario, method (with dynamic overrides), and candidate table exports."""
        import simulation.config as sim_cfg
        import simulation.reporting as rep

        ts = "20261215_120000"
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            csv_dir = root / "CSVs"
            gfx_dir = root / "Graphics"

            sc_csv, sc_png = rep.save_scenario_configuration(sim_cfg.build_scenarios_grid(), csv_dir, ts, graphics_dir=gfx_dir)
            self.assertTrue(sc_csv.is_file() and sc_png.is_file() and sc_png.stat().st_size > 0)

            orig_mode = sim_cfg.HERA_CONFIG["ranking_mode"]
            orig_b_thr = sim_cfg.HERA_CONFIG["manual_B_thr"]
            orig_w = sim_cfg.TOPSIS_WEIGHTS.copy()
            try:
                sim_cfg.apply_method_overrides(hera_mode="M1_M2", hera_b_thr=500, topsis_weights=[0.5, 0.3, 0.2])
                m_csv, m_png = rep.save_method_configuration(csv_dir, ts, graphics_dir=gfx_dir)
                self.assertTrue(m_csv.is_file() and m_png.is_file() and m_png.stat().st_size > 0)
                m_text = m_csv.read_text(encoding="utf-8")
                self.assertIn("B = 500", m_text)
                self.assertIn("M1 -> M2", m_text)
                self.assertIn("0.50, 0.30, 0.20", m_text)
            finally:
                sim_cfg.apply_method_overrides(hera_mode=orig_mode, hera_b_thr=orig_b_thr, topsis_weights=orig_w)

            c_csv, c_png = rep.save_candidate_configuration(csv_dir, ts, graphics_dir=gfx_dir, n_sims=50)
            self.assertTrue(c_csv.is_file() and c_png.is_file() and c_png.stat().st_size > 0)
            self.assertTrue((gfx_dir / f"candidate_table_{ts}.png").is_file())


if __name__ == "__main__":
    unittest.main()
