"""
Unit and Integration Tests for the Modular ``simulation.plot`` Visualization Package.

Covers facade/wrapper export parity, canonical path resolution, ``load_data``
regret augmentation, full figure/PDF orchestration, standalone fallback plots,
and CLI entry-point compatibility.

Author: Lukas von Erdmannsdorff
"""

import importlib.util
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))

from _helpers import REPO_ROOT, SeabornStubMixin, build_synthetic_simulation_frames


def _write_synthetic_csv_bundle(base_dir: Path, timestamp: str = "20261215_120000") -> tuple[Path, Path, Path]:
    """Write synthetic simulation results and candidate ranks CSVs under ``base_dir``.

    Returns:
        Tuple ``(run_dir, results_csv, ranks_csv)``.
    """
    df_res, df_ranks = build_synthetic_simulation_frames()
    run_dir = base_dir / f"Simulation_Output_{timestamp}"
    csv_dir = run_dir / "CSVs"
    csv_dir.mkdir(parents=True)
    res_csv = csv_dir / f"simulation_results_{timestamp}.csv"
    ranks_csv = csv_dir / f"candidate_ranks_{timestamp}.csv"
    df_res.to_csv(res_csv, index=False)
    df_ranks.to_csv(ranks_csv, index=False)
    return run_dir, res_csv, ranks_csv


class TestSimulationPlotPackage(SeabornStubMixin, unittest.TestCase):
    """Tests ``simulation.plot`` exports, pipeline outputs, fallbacks, and CLI entry points."""

    def test_plot_package_exports_and_path_resolution(self) -> None:
        """Verifies modular ``simulation.plot`` path resolution and 100% backwards-compatible facade exports."""
        import simulation.plot as sim_plot
        import simulation.plot_results as pkg_pr

        # Load the top-level wrapper explicitly by path so sys.path order cannot shadow it
        wrapper_path = REPO_ROOT / "data" / "utils" / "plot_results.py"
        spec = importlib.util.spec_from_file_location("_hera_top_plot_results", wrapper_path)
        self.assertIsNotNone(spec)
        assert spec is not None and spec.loader is not None
        top_pr = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(top_pr)

        expected_data_dir = (REPO_ROOT / "data").resolve()
        self.assertEqual(sim_plot.DATA_DIR, expected_data_dir)
        self.assertEqual(pkg_pr.DATA_DIR, expected_data_dir)
        self.assertEqual(pkg_pr.UTILS_DIR, expected_data_dir / "utils")
        self.assertEqual(pkg_pr.BASE_DIR, expected_data_dir / "utils" / "simulation")
        self.assertEqual(pkg_pr.RESULTS_FILE, expected_data_dir / "simulation_results.csv")

        # Top-level wrapper and package facade share identical __all__ and bound objects
        self.assertEqual(top_pr.__all__, pkg_pr.__all__)
        for symbol in pkg_pr.__all__:
            self.assertIs(getattr(top_pr, symbol), getattr(pkg_pr, symbol))

        for method in ("HERA", "TOPSIS", "Borda", "Wilcoxon-Copeland", "Copeland"):
            self.assertIn(method, pkg_pr.COLORS)
            self.assertIn(method, pkg_pr.METHOD_SPECS)

    def test_load_data_augments_regret_and_filters_baseline(self) -> None:
        """Verifies ``load_data`` augments ``TopChoiceRankRegret``, deduplicates ties, and fails fast on missing files."""
        import simulation.plot_results as pr

        with tempfile.TemporaryDirectory() as td:
            run_dir, res_csv, ranks_csv = _write_synthetic_csv_bundle(Path(td))
            # Missing explicit results file must raise FileNotFoundError (never silently fall back)
            with self.assertRaises(FileNotFoundError):
                pr.load_data(results_file=Path(td) / "does_not_exist.csv")

            # 0-byte summary file must be handled cleanly without EmptyDataError
            empty_sum = run_dir / "CSVs" / "global_summary_20261215_120000.csv"
            empty_sum.write_text("", encoding="utf-8")

            # Duplicate PredictedRank == 1 ties in candidate_ranks must not fan-out duplicate rows on merge
            df_ranks = pd.read_csv(ranks_csv)
            top_row = df_ranks[df_ranks["PredictedRank"] == 1].iloc[[0]].copy()
            top_row["Candidate"] = "C2"
            top_row["TrueRank"] = 2
            pd.concat([df_ranks, top_row], ignore_index=True).to_csv(ranks_csv, index=False)

            orig_len = len(pd.read_csv(res_csv))
            df_loaded, df_sum = pr.load_data(results_file=res_csv)
            self.assertIsNone(df_sum)
            self.assertEqual(len(df_loaded), orig_len, "Tied PredictedRank == 1 must not duplicate rows on regret merge")
            self.assertIn("TopChoiceRankRegret", df_loaded.columns)
            self.assertEqual(pr.get_runs_per_point(df_loaded), 3)
            self.assertFalse(pr._filter_noise_sweep_baseline(df_loaded).empty)

    def test_generate_all_plots_pipeline_outputs(self) -> None:
        """Verifies end-to-end ``generate_all_plots`` produces all 11 PNGs and both consolidated PDFs."""
        import simulation.plot_results as pr

        ts = "20261215_120000"
        with tempfile.TemporaryDirectory() as td:
            run_dir, res_csv, _ = _write_synthetic_csv_bundle(Path(td), timestamp=ts)
            graphics_dir, reports_dir = pr.generate_all_plots(
                results_file=res_csv,
                timestamp=ts,
            )
            expected_pngs = [
                f"validation_overview_{ts}.png",
                f"top_choice_recovery_vs_noise_{ts}.png",
                f"complete_rank_recovery_vs_noise_{ts}.png",
                f"rank_displacement_vs_noise_{ts}.png",
                f"false_superiority_vs_noise_{ts}.png",
                f"rank_correlation_vs_sample_{ts}.png",
                f"effect_magnitude_sensitivity_{ts}.png",
                f"correlation_sensitivity_{ts}.png",
                f"compensatory_failure_vs_noise_{ts}.png",
                f"candidate_rank_stability_{ts}.png",
                f"pooled_core_distributions_{ts}.png",
            ]
            for name in expected_pngs:
                path = graphics_dir / name
                self.assertTrue(path.is_file() and path.stat().st_size > 0, f"Missing or empty PNG: {name}")
            self.assertTrue((run_dir / f"Global_Summary_{ts}.pdf").is_file())
            self.assertTrue((reports_dir / f"Executive_Summary_{ts}.pdf").is_file())

            # Custom reports_dir must receive Global_Summary_{ts}.pdf; empty source dir must skip 0-page PDFs
            custom_rep = Path(td) / "custom_reports"
            pr.generate_consolidated_pdf_reports(run_dir, graphics_dir, custom_rep, ts)
            self.assertTrue((custom_rep / f"Global_Summary_{ts}.pdf").is_file())

            empty_run = Path(td) / "empty_run"
            empty_gfx = empty_run / "Graphics"
            empty_rep = empty_run / "Reports"
            empty_gfx.mkdir(parents=True)
            pr.generate_consolidated_pdf_reports(empty_run, empty_gfx, empty_rep, "20990101_000000")
            self.assertFalse((empty_rep / "Executive_Summary_20990101_000000.pdf").exists())

    def test_standalone_plots_fallbacks_and_superordinate_tables(self) -> None:
        """Verifies standalone figures, pooled helpers, missing-rank fallbacks, and empty/populated tables."""
        import simulation.plot_results as pr

        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            _, res_csv, ranks_csv = _write_synthetic_csv_bundle(base)
            df_loaded, _ = pr.load_data(results_file=res_csv)

            extra_dir = base / "extra" / "sub"
            extra_dir.mkdir(parents=True)
            pr.plot_faceted_regret(df_loaded, extra_dir / "regret.png")
            pr.plot_effect_sensitivity(df_loaded, extra_dir / "eff_fb.png", rank_data_path=None)
            pr.plot_correlation_sensitivity(df_loaded, extra_dir / "corr_fb.png", rank_data_path=None)
            pr.plot_candidate_rank_stability(extra_dir / "stab_pooled.png", rank_data_path=ranks_csv, noise_filter=None)
            self.assertIsNotNone(pr.plot_pooled_core_marginal_scales(df_loaded, extra_dir / "marginal.png"))
            self.assertIsNotNone(pr.plot_pooled_compensatory_stress(df_loaded, extra_dir / "comp_stress.png"))
            self.assertIsNotNone(pr.plot_pooled_sensitivity_summary(df_loaded, extra_dir / "sens_sum.png"))
            self.assertIsNotNone(pr.plot_superordinate_table_figure(pd.DataFrame(), extra_dir / "table_empty.png"))

            df_super = pd.DataFrame([{
                "Benchmark_Suite": "Core",
                "Method": "HERA",
                "N_Trials": 12,
                "TopChoice_Rate (%)": 100.0,
                "CompleteRank_Rate (%)": 95.0,
                "KendallTau_Median": 0.98,
                "KendallTau_IQR": float("nan"),
                "FalseSuperiority_Median (%)": 0.5,
                "FalseSuperiority_IQR (%)": float("nan"),
                "RankDisplacement_Median (Ranks)": 0.1,
                "RankDisplacement_IQR (Ranks)": float("nan"),
                "CompensatoryError_Rate (%)": 0.0,
            }])
            self.assertIsNotNone(pr.plot_superordinate_table_figure(df_super, extra_dir / "table_pop.png"))

            # Edge-case guards: Seaborn 0.12 compat (no legend= kwarg), NaN Noise/PredictedRank, missing SpearmanRho/Candidates,
            # Compensatory with N!=12 & EffectMagnitude='Fixed', float64 Candidates & Copeland alias in rank stability
            import seaborn as sns

            seen_legend_kw = []
            orig_bar, orig_box = sns.barplot, sns.boxplot

            def _guard_bar(*args, **kwargs):
                if "legend" in kwargs:
                    seen_legend_kw.append(("barplot", kwargs["legend"]))
                return orig_bar(*args, **kwargs)

            def _guard_box(*args, **kwargs):
                if "legend" in kwargs:
                    seen_legend_kw.append(("boxplot", kwargs["legend"]))
                return orig_box(*args, **kwargs)

            df_edge = df_loaded.drop(columns=["SpearmanRho"]).copy()
            df_edge.loc[df_edge.index[0], "Noise"] = float("nan")
            df_ranks_edge = pd.read_csv(ranks_csv)
            df_ranks_edge["Candidates"] = df_ranks_edge["Candidates"].astype(float)
            df_ranks_edge.loc[df_ranks_edge.index[0], "PredictedRank"] = float("nan")
            df_ranks_edge["Method"] = df_ranks_edge["Method"].replace({"Wilcoxon-Copeland": "Copeland"})
            ranks_edge_csv = extra_dir / "ranks_edge.csv"
            df_ranks_edge.to_csv(ranks_edge_csv, index=False)

            sns.barplot, sns.boxplot = _guard_bar, _guard_box
            try:
                pr.plot_pooled_core_distributions(df_edge, extra_dir / "pooled_edge.png", df_ranks=df_ranks_edge)
            finally:
                sns.barplot, sns.boxplot = orig_bar, orig_box
            self.assertEqual(seen_legend_kw, [], "pooled plots must stay Seaborn 0.12 compatible without legend= kwarg")
            self.assertTrue((extra_dir / "pooled_edge.png").is_file())

            self.assertIsNotNone(
                pr.plot_pooled_sensitivity_summary(df_loaded.drop(columns=["Candidates"]), extra_dir / "sens_nocand.png")
            )
            df_comp_edge = df_loaded.copy()
            df_comp_edge.loc[df_comp_edge["Suite"] == "Compensatory", "Candidates"] = 11
            df_comp_edge.loc[df_comp_edge["Suite"] == "Compensatory", "EffectMagnitude"] = "Fixed"
            pr.plot_compensatory_failure(df_comp_edge, extra_dir / "comp_edge.png")
            self.assertTrue((extra_dir / "comp_edge.png").is_file())
            pr.plot_candidate_rank_stability(extra_dir / "stab_edge.png", rank_data_path=ranks_edge_csv, noise_filter=4.0)
            self.assertTrue((extra_dir / "stab_edge.png").is_file())

            expected_extra = (
                "regret.png",
                "eff_fb.png",
                "corr_fb.png",
                "stab_pooled.png",
                "marginal.png",
                "comp_stress.png",
                "sens_sum.png",
                "table_empty.png",
                "table_pop.png",
            )
            for fname in expected_extra:
                self.assertTrue((extra_dir / fname).is_file(), f"Missing extra figure: {fname}")

    def test_plot_cli_entrypoints_and_direct_import(self) -> None:
        """Verifies CLI entry points (wrapper, direct script, ``python -m``) and direct import fallback."""
        utils_dir = REPO_ROOT / "data" / "utils"
        sim_dir = utils_dir / "simulation"

        with tempfile.TemporaryDirectory() as td:
            (Path(td) / "seaborn.py").write_text(
                "def set_theme(**kw): pass\ndef lineplot(**kw): pass\ndef barplot(**kw): pass\ndef boxplot(**kw): pass\n",
                encoding="utf-8",
            )
            env = os.environ.copy()
            env["PYTHONPATH"] = td + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")

            for cmd, cwd in (
                ([sys.executable, str(utils_dir / "plot_results.py"), "--help"], str(utils_dir)),
                ([sys.executable, str(sim_dir / "plot_results.py"), "--help"], str(sim_dir)),
                ([sys.executable, "-m", "simulation.plot_results", "--help"], str(utils_dir)),
            ):
                with self.subTest(cmd=cmd):
                    proc = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)
                    self.assertEqual(proc.returncode, 0, msg=proc.stdout + proc.stderr)
                    self.assertIn("Generate publication plots", proc.stdout)

            # Direct script import pattern used by run_simulation.py and eval_rank_stability.py
            env_direct = env.copy()
            env_direct["PYTHONPATH"] = f"{sim_dir}{os.pathsep}{td}"
            p_direct = subprocess.run(
                [sys.executable, "-c", "import plot_results; assert hasattr(plot_results, 'generate_all_plots')"],
                cwd=str(sim_dir),
                env=env_direct,
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_direct.returncode, 0, msg=p_direct.stdout + p_direct.stderr)


if __name__ == "__main__":
    unittest.main()
