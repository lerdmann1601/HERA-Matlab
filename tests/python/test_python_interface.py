"""
Unit Tests for HERA Python Interface, Packaging, and Simulation Utilities.

Runs without requiring MATLAB Runtime (mocks matlab.double where needed).
Execute via:
    python3 -m unittest discover -s tests/python -v
"""

import importlib
import os
import subprocess
import sys
import tempfile
import textwrap
import types
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "deploy" / "python_assets"))
sys.path.insert(0, str(REPO_ROOT / "data" / "utils"))
sys.path.insert(0, str(REPO_ROOT / ".github" / "scripts"))


class _FakeMatlabDouble:
    """Minimal mock of matlab.double preserving values and module metadata."""

    __module__ = "matlab"
    _is_matlab_array = True

    def __init__(self, data):
        if isinstance(data, np.ndarray):
            self._arr = np.array(data, dtype=np.float64, copy=True)
        else:
            self._arr = np.asarray(data, dtype=np.float64)

    def __array__(self, dtype=None, copy=None):
        return np.array(self._arr, dtype=dtype, copy=bool(copy) if copy is not None else False)


class TestRuntimeWrapper(unittest.TestCase):
    def setUp(self):
        fake_matlab = types.ModuleType("matlab")
        fake_matlab.double = _FakeMatlabDouble
        self._orig_matlab = sys.modules.get("matlab")
        sys.modules["matlab"] = fake_matlab
        import runtime_wrapper

        importlib.reload(runtime_wrapper)
        self.rw = runtime_wrapper

    def tearDown(self):
        if self._orig_matlab is None:
            sys.modules.pop("matlab", None)
        else:
            sys.modules["matlab"] = self._orig_matlab

    def test_numeric_lists_paths_none_scalars_and_custom_data(self):
        captured = {}

        class _FakeHera:
            terminated = False

            def run_ranking(self, cfg, **kwargs):
                captured["cfg"] = cfg
                captured["kwargs"] = kwargs
                return {"final_rank": _FakeMatlabDouble([[1.0], [2.0]])}

            def start_ranking(self, *args, **kwargs):
                captured["start_args"] = args
                captured["start_kwargs"] = kwargs

            def terminate(self):
                self.terminated = True

        fake = _FakeHera()
        with self.rw.HeraSmartWrapper(fake) as hera:
            arr_noncontig = np.arange(12, dtype=np.int64).reshape(4, 3)[::2, :].T
            df_nullable = pd.DataFrame({"A": pd.array([1, pd.NA, 3], dtype="Int64"), "B": [4.0, 5.0, 6.0]})
            cfg = {
                "custom_data": [arr_noncontig, df_nullable],
                "metric_names": ["M1", "M2"],
                "alphas": [0.05, 0.01],
                "selected_permutations": [[1, 2], [2, 1]],
                "output_dir": Path("/tmp/hera_test_out"),
                "manual_B_thr": None,
                "seed": np.int64(123),
                "tuple_pair": (1.5, 2.5),
            }
            res = hera.run_ranking(cfg, nargout=1)
            hera.start_ranking("configFile", Path("/tmp/c.json"), nargout=0)

        self.assertTrue(fake.terminated, "Context manager must call terminate()")
        sent = captured["cfg"]
        # custom_data remains a Python list (MATLAB cell array) of matlab.double matrices
        self.assertIsInstance(sent["custom_data"], list)
        self.assertEqual(len(sent["custom_data"]), 2)
        self.assertIsInstance(sent["custom_data"][0], _FakeMatlabDouble)
        self.assertIsInstance(sent["custom_data"][1], _FakeMatlabDouble)
        self.assertTrue(np.isnan(np.array(sent["custom_data"][1])[1, 0]))
        # Numeric lists converted to matlab.double
        self.assertIsInstance(sent["alphas"], _FakeMatlabDouble)
        self.assertIsInstance(sent["selected_permutations"], _FakeMatlabDouble)
        self.assertIsInstance(sent["tuple_pair"], _FakeMatlabDouble)
        # String lists stay list
        self.assertEqual(sent["metric_names"], ["M1", "M2"])
        # Path -> str, None -> empty matlab.double, NumPy scalar -> native int
        self.assertEqual(sent["output_dir"], "/tmp/hera_test_out")
        self.assertIsInstance(sent["manual_B_thr"], _FakeMatlabDouble)
        self.assertEqual(np.array(sent["manual_B_thr"]).size, 0)
        self.assertIs(type(sent["seed"]), int)
        # MATLAB return converted back to NumPy
        self.assertIsInstance(res["final_rank"], np.ndarray)
        self.assertEqual(captured["start_args"], ("configFile", "/tmp/c.json"))

    def test_complex_array_rejected(self):
        class _Dummy:
            def run_ranking(self, cfg, **kwargs):
                return cfg

        hera = self.rw.HeraSmartWrapper(_Dummy())
        with self.assertRaises(TypeError):
            hera.run_ranking({"custom_data": [np.array([[1 + 2j, 3 + 4j]])]})


class TestPreparePyPI(unittest.TestCase):
    def test_cwd_independent_and_full_patching(self):
        import prepare_pypi

        with tempfile.TemporaryDirectory() as td:
            dist = Path(td) / "hera_matlab_dist"
            pkg = dist / "hera_matlab"
            pkg.mkdir(parents=True)

            (dist / "setup.py").write_text(
                textwrap.dedent("""\
                from setuptools import setup
                setup_dict = {
                    'name': 'hera_matlab-R2025b',
                    'version': '25.2',
                    'package_data': {'hera_matlab': ['hera_matlab.ctf']},
                }
                if __name__ == '__main__':
                    setup(**setup_dict)
                """),
                encoding="utf-8",
            )
            (pkg / "__init__.py").write_text(
                textwrap.dedent("""\
                import atexit, os, warnings
                class _PathInitializer:
                    instances_of_this_package = []
                _pir = _PathInitializer()
                _pir.get_paths_from_os()
                _pir.update_paths()
                _pir.import_cppext()
                _pir.import_matlab_pysdk_runtime()
                _pir.import_matlab()

                def initialize():
                    \"\"\"Initialize package.\"\"\"
                    return _pir.initialize_package()

                def initialize_runtime(option_list):
                    _pir.initialize_runtime(option_list)

                def terminate_runtime():
                    _pir.terminate_runtime();

                @atexit.register
                def __exit_packages():
                    for package in _pir.instances_of_this_package:
                        if package() is not None:
                            package().terminate()
                """).replace("\n", "\r\n"),
                encoding="utf-8",
            )

            # Run from an unrelated working directory (/tmp) with non-v tag to test CWD & UnboundLocalError
            env = os.environ.copy()
            env["GITHUB_REF_NAME"] = "v1.4.11"
            env.pop("GITHUB_ACTIONS", None)
            proc = subprocess.run(
                [sys.executable, str(REPO_ROOT / ".github" / "scripts" / "prepare_pypi.py"), str(dist)],
                cwd=td,
                env=env,
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 0, msg=proc.stdout + proc.stderr)
            self.assertTrue((dist / "license.txt").is_file())
            self.assertTrue((dist / "CITATION.cff").is_file())
            self.assertTrue((dist / "MANIFEST.in").is_file())
            self.assertTrue((pkg / "runtime_wrapper.py").is_file())
            self.assertTrue((pkg / "__init__.pyi").is_file())
            self.assertTrue((pkg / "py.typed").is_file())

            setup_txt = (dist / "setup.py").read_text(encoding="utf-8")
            self.assertIn("'version': '1.4.11'", setup_txt)
            self.assertIn("license_files", setup_txt)
            self.assertIn("setup_dict['install_requires'] = []", setup_txt)

            init_txt = (pkg / "__init__.py").read_text(encoding="utf-8")
            self.assertIn('_pir = None', init_txt)
            self.assertIn('__version__ = "1.4.11"', init_txt)
            self.assertIn("if _pir is None:", init_txt)
            self.assertIn("HERA_NO_UPDATE_CHECK", init_txt)

            # Re-run with a different tag updates __version__ cleanly (idempotency check)
            env["GITHUB_REF_NAME"] = "v1.4.12"
            proc2 = subprocess.run(
                [sys.executable, str(REPO_ROOT / ".github" / "scripts" / "prepare_pypi.py"), str(dist)],
                cwd=td,
                env=env,
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc2.returncode, 0, msg=proc2.stdout + proc2.stderr)
            self.assertIn('__version__ = "1.4.12"', (pkg / "__init__.py").read_text(encoding="utf-8"))

            # Verify re-run preserves zero-indent top-level setup(**setup_dict) without IndentationError
            (dist / "setup.py").write_text(
                "from setuptools import setup\nsetup_dict = {'name': 'hera_matlab-R2025b', 'version': '25.2', 'package_data': {'hera_matlab': ['hera_matlab.ctf']}}\nsetup(**setup_dict)\n",
                encoding="utf-8",
            )
            for tag in ("v1.5.0", "v1.5.1"):
                env["GITHUB_REF_NAME"] = tag
                p_top = subprocess.run(
                    [sys.executable, str(REPO_ROOT / ".github" / "scripts" / "prepare_pypi.py"), str(dist)],
                    cwd=td,
                    env=env,
                    capture_output=True,
                    text=True,
                )
                self.assertEqual(p_top.returncode, 0, msg=p_top.stdout + p_top.stderr)
                compile((dist / "setup.py").read_text(encoding="utf-8"), "setup.py", "exec")


class TestSimulationUtils(unittest.TestCase):
    def test_suppress_stdout_stderr_preserves_exceptions(self):
        from simulation.system import suppress_stdout_stderr

        with self.assertRaisesRegex(ValueError, "boom-propagated"):
            with suppress_stdout_stderr():
                raise ValueError("boom-propagated")

    def test_reporting_sample_size_stratification_no_candidate_mixing(self):
        from simulation.reporting import compute_benchmark_summary, compute_detailed_pooled_statistics

        rows = []
        for N in (10, 12, 14):
            for n in (25, 100):
                for it in range(5):
                    rows.append({
                        "Suite": "Sample Size Sensitivity",
                        "Candidates": N,
                        "SampleSize": n,
                        "Noise": 4.0,
                        "EffectMagnitude": "Medium",
                        "Correlation": 0.0,
                        "Iteration": it,
                        "Method": "HERA",
                        "TopChoice": 1.0 if N == 12 else 0.0,
                        "CompleteRank": 1.0 if N == 12 else 0.0,
                        "KendallTau": 1.0 if N == 12 else 0.2,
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

    def test_config_modes_and_engine_repo_root(self):
        from simulation.config import BASE_DIR, apply_method_overrides

        # Verify repo root resolved by engine.py contains +HERA
        self.assertTrue((BASE_DIR.parent.parent / "+HERA").is_dir())

        with self.assertRaises(ValueError):
            apply_method_overrides(hera_mode="M1_M3A_M3B")
        apply_method_overrides(hera_mode="M1_M3A")
        apply_method_overrides(hera_mode="M1_M2_M3")

    def test_run_workflow_includes_ranking_mode(self):
        import run_workflow

        wf = run_workflow.HERAWorkflow()
        cfg = wf.create_hera_config(Path("/tmp/in"), Path("/tmp/out"))
        self.assertEqual(cfg["userInput"]["ranking_mode"], run_workflow.RANKING_MODE)

    def test_synthesis_baseline_gradient_spans_exact_endpoints(self):
        from simulation.synthesis import get_ground_truth_means

        means, true_order = get_ground_truth_means("Core Benchmark", 12, delta=2.0)
        self.assertEqual(len(true_order), 12)
        self.assertAlmostEqual(means["C6"][0], 76.0, places=6)
        self.assertAlmostEqual(means["C11"][0], 68.0, places=6)
        # Monotonically decreasing M1 across middle baseline gradient C6..C11
        m1_mid = [means[f"C{i}"][0] for i in range(6, 12)]
        self.assertTrue(all(a > b for a, b in zip(m1_mid, m1_mid[1:])))

    def test_reporting_wilson_ci_and_ordinal_pi95_bounds(self):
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
