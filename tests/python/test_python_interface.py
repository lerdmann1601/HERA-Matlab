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
                "fixed_d_thresh": [0.2, None],
                "fixed_rel_thresh": [0.05, 0.08],
                "fixed_rel_sem_cap": True,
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
        # Numeric lists converted to matlab.double; mixed lists with None keep cell-array list with empty matlab.double
        self.assertIsInstance(sent["alphas"], _FakeMatlabDouble)
        self.assertIsInstance(sent["selected_permutations"], _FakeMatlabDouble)
        self.assertIsInstance(sent["tuple_pair"], _FakeMatlabDouble)
        self.assertIsInstance(sent["fixed_rel_thresh"], _FakeMatlabDouble)
        self.assertIsInstance(sent["fixed_d_thresh"], list)
        self.assertEqual(sent["fixed_d_thresh"][0], 0.2)
        self.assertIsInstance(sent["fixed_d_thresh"][1], _FakeMatlabDouble)
        self.assertEqual(np.array(sent["fixed_d_thresh"][1]).size, 0)
        self.assertIs(sent["fixed_rel_sem_cap"], True)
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

    def test_prepare_data_marshaling_and_return_conversion(self):
        """Verifies HeraSmartWrapper.prepare_data marshals NumPy/Pandas/Path/None inputs and converts outputs back to NumPy."""
        captured = {}

        class _PrepDummy:
            def prepare_data(self, cfg, **kwargs):
                captured["cfg"] = cfg
                captured["kwargs"] = kwargs
                return {
                    "composite_matrix": _FakeMatlabDouble([[1.2, 0.9, 0.7], [1.1, 0.95, 0.75]]),
                    "diagnostics": {
                        "spearman_corr": _FakeMatlabDouble([[1.0, 0.5], [0.5, 1.0]]),
                        "collinearity_threshold": 0.90,
                    },
                    "output_files": {"data_file": "/tmp/out/Composite.csv"},
                }

        hera = self.rw.HeraSmartWrapper(_PrepDummy())

        # 1. Dict input with NumPy, Pandas, Path, None sentinel, subject_ids, and custom thresholds
        m1 = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]], dtype=np.float64)
        m2 = pd.DataFrame([[6.0, 5.0, 4.0], [3.0, 2.0, 1.0]])
        res = hera.prepare_data(
            {
                "custom_data": [m1, m2],
                "metric_names": ["Acc", "Latency"],
                "subject_ids": ["S1", "S2"],
                "directions": [1, -1],
                "min_valid_metrics": None,
                "collinearity_threshold": 0.90,
                "output_dir": Path("/tmp/hera_prep_out"),
            }
        )
        sent = captured["cfg"]
        self.assertIsInstance(sent["custom_data"], list)
        self.assertIsInstance(sent["custom_data"][0], _FakeMatlabDouble)
        self.assertIsInstance(sent["custom_data"][1], _FakeMatlabDouble)
        self.assertEqual(sent["subject_ids"], ["S1", "S2"])
        self.assertIsInstance(sent["directions"], _FakeMatlabDouble)
        self.assertIsInstance(sent["min_valid_metrics"], _FakeMatlabDouble)
        self.assertEqual(np.array(sent["min_valid_metrics"]).size, 0)
        self.assertEqual(sent["output_dir"], "/tmp/hera_prep_out")
        self.assertIsInstance(res["composite_matrix"], np.ndarray)
        self.assertIsInstance(res["diagnostics"]["spearman_corr"], np.ndarray)

        # 2. Path input to JSON config file is normalized to str
        hera.prepare_data(Path("/tmp/prepare_config.json"))
        self.assertEqual(captured["cfg"], "/tmp/prepare_config.json")

    def test_diary_log_backfill_and_stdout_opt_out(self):
        """
        Verifies Python-SDK diary backfill in HeraSmartWrapper:
        - Passes an io.StringIO subclass to matlab_pysdk, mirrors output to sys.stdout,
          and backfills 0-byte Ranking_*.txt, HERA_Validation_*.txt (incl. nested parens),
          and conv_log_*.txt files.
        - Never overwrites non-empty logs or stale 0-byte logs from earlier runs.
        - Backfills newly created 0-byte logs on early abort while propagating exceptions.
        - Respects explicit caller stdout=..., stdout=None, and background=True untouched.
        """
        import contextlib
        import io
        import json

        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            stale_dir = base / "Ranking_20250101_000000"
            stale_dir.mkdir()
            stale_log = stale_dir / "Ranking_20250101_000000.txt"
            stale_log.touch()
            old_ts = 1700000000.0
            os.utime(stale_log, (old_ts, old_ts))

            seen_kwargs = {}

            class _DiaryMockHera:
                def run_ranking(self, cfg, **kwargs):
                    seen_kwargs["run"] = dict(kwargs)
                    out_stream = kwargs.get("stdout")
                    mode = cfg.get("test_case")
                    if mode == "normal":
                        self_run_dir = Path(cfg["output_dir"]) / "Ranking_20261214_120000"
                        self_run_dir.mkdir(parents=True)
                        (self_run_dir / "Ranking_20261214_120000.txt").touch()
                        assert isinstance(out_stream, io.StringIO)
                        out_stream.write("Ranking is starting...\r\nTotal execution time: 0.50 s\r\n")
                        # Real export_results.m returns base_name with the "Ranking_" prefix
                        return {"meta": {"timestamp": "Ranking_20261214_120000"}, "final_rank": _FakeMatlabDouble([[1.0]])}
                    if mode == "non_empty":
                        self_run_dir = Path(cfg["output_dir"]) / "Ranking_20261214_120001"
                        self_run_dir.mkdir(parents=True)
                        (self_run_dir / "Ranking_20261214_120001.txt").write_text("EXISTING_DIARY", encoding="utf-8")
                        out_stream.write("SHOULD_NOT_OVERWRITE\n")
                        return {"meta": {"timestamp": "20261214_120001"}}
                    if mode == "abort":
                        self_run_dir = Path(cfg["output_dir"]) / "Ranking_20261214_120002"
                        self_run_dir.mkdir(parents=True)
                        (self_run_dir / "Ranking_20261214_120002.txt").touch()
                        out_stream.write("Partial header before abort\n")
                        raise RuntimeError("mock matlab abort")
                    return {"ok": True}

                def start_ranking(self, *args, **kwargs):
                    seen_kwargs["start"] = dict(kwargs)
                    out_stream = kwargs.get("stdout")
                    if args and args[0] == "runtest":
                        val_log = base / "HERA_Validation_20261214_120003.txt"
                        val_log.touch()
                        out_stream.write(f"Log File: {val_log} (Documents (Persistent))\nAll unit tests completed.\n")
                    elif args and args[0] == "convergence":
                        if len(args) > 1 and str(args[1]).endswith(".json"):
                            conv_cfg = json.loads(Path(args[1]).read_text(encoding="utf-8"))
                            rep_dir = Path(conv_cfg["output_dir"]) / "Robustness_Report_20261214_120006"
                            rep_dir.mkdir(parents=True)
                            (rep_dir / "conv_log_20261214_120006.txt").touch()
                            out_stream.write(
                                f"Auto-Log Mode enabled. Saving to: {conv_cfg['output_dir']} (Documents (Persistent))\n"
                                "Partial convergence output before abort\n"
                            )
                            raise RuntimeError("mock convergence abort")
                        rep_dir = base / "Robustness_Report_20261214_120004"
                        rep_dir.mkdir(parents=True)
                        conv_log = rep_dir / "conv_log_20261214_120004.txt"
                        conv_log.touch()
                        out_stream.write(f"Log File:              {conv_log}\nStudy Completed\n")
                    elif args and args[0] == "configFile":
                        cfg_data = json.loads(Path(args[1]).read_text(encoding="utf-8"))
                        run_dir = Path(cfg_data["userInput"]["output_dir"]) / "Ranking_20261214_120005_1"
                        run_dir.mkdir(parents=True)
                        (run_dir / "Ranking_20261214_120005_1.txt").touch()
                        out_stream.write(f'Ranking finished.\nAll outputs successfully saved in: "{run_dir}"\n')

            hera = self.rw.HeraSmartWrapper(_DiaryMockHera())

            # 1. Normal run_ranking: mirrors to sys.stdout and populates 0-byte Ranking_*.txt (LF normalized)
            console_cap = io.StringIO()
            with contextlib.redirect_stdout(console_cap):
                hera.run_ranking({"test_case": "normal", "output_dir": str(base)}, nargout=1)
            self.assertIn("Total execution time", console_cap.getvalue())
            normal_log = (base / "Ranking_20261214_120000" / "Ranking_20261214_120000.txt").read_text(encoding="utf-8")
            self.assertEqual(normal_log, "Ranking is starting...\nTotal execution time: 0.50 s\n")

            # 2. Existing non-empty diary file must never be overwritten
            with contextlib.redirect_stdout(io.StringIO()):
                hera.run_ranking({"test_case": "non_empty", "output_dir": str(base)}, nargout=1)
            self.assertEqual(
                (base / "Ranking_20261214_120001" / "Ranking_20261214_120001.txt").read_text(encoding="utf-8"),
                "EXISTING_DIARY",
            )

            # 3. Early abort still backfills the newly created 0-byte log while leaving stale 0-byte logs untouched
            with contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaisesRegex(RuntimeError, "mock matlab abort"):
                    hera.run_ranking({"test_case": "abort", "output_dir": str(base)}, nargout=1)
            self.assertEqual(
                (base / "Ranking_20261214_120002" / "Ranking_20261214_120002.txt").read_text(encoding="utf-8"),
                "Partial header before abort\n",
            )
            self.assertEqual(stale_log.stat().st_size, 0, "Stale 0-byte log from earlier run must not be modified")

            # 4. start_ranking modes: runtest (nested parens), convergence (complete & early abort), configFile (_1 collision suffix)
            conv_auto_dir = base / "conv_auto"
            conv_auto_dir.mkdir()
            conv_cfg_json = base / "conv_cfg.json"
            conv_cfg_json.write_text(json.dumps({"output_dir": str(conv_auto_dir)}), encoding="utf-8")
            with contextlib.redirect_stdout(io.StringIO()):
                hera.start_ranking("runtest", "true", nargout=0)
                hera.start_ranking("convergence", "true", nargout=0)
                with self.assertRaisesRegex(RuntimeError, "mock convergence abort"):
                    hera.start_ranking("convergence", conv_cfg_json, nargout=0)
                cfg_json = base / "cfg.json"
                cfg_json.write_text(json.dumps({"userInput": {"output_dir": str(base)}}), encoding="utf-8")
                hera.start_ranking("configFile", cfg_json, nargout=0)
            self.assertIn("All unit tests completed.", (base / "HERA_Validation_20261214_120003.txt").read_text(encoding="utf-8"))
            self.assertIn(
                "Study Completed",
                (base / "Robustness_Report_20261214_120004" / "conv_log_20261214_120004.txt").read_text(encoding="utf-8"),
            )
            self.assertIn(
                "Partial convergence output before abort",
                (conv_auto_dir / "Robustness_Report_20261214_120006" / "conv_log_20261214_120006.txt").read_text(encoding="utf-8"),
            )
            self.assertIn(
                "Ranking finished.",
                (base / "Ranking_20261214_120005_1" / "Ranking_20261214_120005_1.txt").read_text(encoding="utf-8"),
            )

            # 5. Explicit stdout=..., stdout=None, and background=True are passed through untouched
            custom_buf = io.StringIO()
            hera.run_ranking({"test_case": "noop"}, stdout=custom_buf)
            self.assertIs(seen_kwargs["run"]["stdout"], custom_buf)

            hera.run_ranking({"test_case": "noop"}, stdout=None)
            self.assertIsNone(seen_kwargs["run"]["stdout"])

            hera.run_ranking({"test_case": "noop"}, background=True)
            self.assertNotIn("stdout", seen_kwargs["run"])

            hera.start_ranking("noop", background=True)
            self.assertNotIn("stdout", seen_kwargs["start"])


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
            self.assertTrue((pkg / "launcher.py").is_file())
            self.assertTrue((pkg / "__init__.pyi").is_file())
            self.assertTrue((pkg / "py.typed").is_file())

            setup_txt = (dist / "setup.py").read_text(encoding="utf-8")
            self.assertIn("'version': '1.4.11'", setup_txt)
            self.assertIn("license_files", setup_txt)
            self.assertIn("setup_dict['install_requires'] = []", setup_txt)
            self.assertIn("hera-python=hera_matlab.launcher:main", setup_txt)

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

    def test_patched_init_defers_bootstrap_for_cli_helpers(self):
        """
        Verifies that the patched hera_matlab/__init__.py skips eager _PathInitializer()
        execution when invoked via the 'hera-python' console script or 'python -m
        hera_matlab.launcher' / 'hera_matlab.install_runtime', while preserving eager
        initialization for normal user scripts (including scripts that receive
        '-m hera_matlab.launcher' as downstream script arguments).
        """
        with tempfile.TemporaryDirectory() as td:
            import json
            dist = Path(td) / "hera_matlab_dist"
            pkg = dist / "hera_matlab"
            pkg.mkdir(parents=True)

            (dist / "setup.py").write_text(
                "from setuptools import setup\nsetup_dict = {'name': 'hera_matlab-R2025b', 'version': '25.2', 'package_data': {'hera_matlab': ['hera_matlab.ctf']}}\nsetup(**setup_dict)\n",
                encoding="utf-8",
            )
            # Mock MathWorks __init__.py whose _PathInitializer emits a Python 3.13+ style warning and records calls
            (pkg / "__init__.py").write_text(
                textwrap.dedent("""\
                import atexit, os, warnings
                _BOOTSTRAPS = []
                class _PathInitializer:
                    instances_of_this_package = []
                    def __init__(self):
                        _BOOTSTRAPS.append("init")
                        warnings.warn("Python versions 3.9, 3.10, 3.11, and 3.12 are supported", UserWarning)
                    def get_paths_from_os(self):
                        raise RuntimeError("mock missing runtime")
                    def update_paths(self): pass
                    def import_cppext(self): pass
                    def import_matlab_pysdk_runtime(self): pass
                    def import_matlab(self): pass
                _pir = _PathInitializer()
                _pir.get_paths_from_os()
                _pir.update_paths()
                _pir.import_cppext()
                _pir.import_matlab_pysdk_runtime()
                _pir.import_matlab()

                def initialize():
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
                """),
                encoding="utf-8",
            )

            env = os.environ.copy()
            env["GITHUB_REF_NAME"] = "v1.5.0"
            env.pop("GITHUB_ACTIONS", None)
            prep = subprocess.run(
                [sys.executable, str(REPO_ROOT / ".github" / "scripts" / "prepare_pypi.py"), str(dist)],
                cwd=td,
                env=env,
                capture_output=True,
                text=True,
            )
            self.assertEqual(prep.returncode, 0, msg=prep.stdout + prep.stderr)

            run_env = os.environ.copy()
            run_env["PYTHONPATH"] = str(dist)

            # 1. '-m hera_matlab.launcher --help' under '-W error' must not trigger eager _PathInitializer warning
            p_mod = subprocess.run(
                [sys.executable, "-W", "error", "-m", "hera_matlab.launcher", "--help"],
                env=run_env,
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_mod.returncode, 0, msg=p_mod.stderr)
            self.assertIn("Usage: hera-python", p_mod.stdout)

            # 2. Console script 'hera-python' must defer bootstrap until initialize() is explicitly called
            fake_console = Path(td) / "hera-python"
            fake_console.write_text(
                textwrap.dedent("""\
                import json, hera_matlab
                before = len(hera_matlab._BOOTSTRAPS)
                raised = False
                try:
                    hera_matlab.initialize()
                except RuntimeError:
                    raised = True
                print(json.dumps({"before": before, "after": len(hera_matlab._BOOTSTRAPS), "raised": raised}))
                """),
                encoding="utf-8",
            )
            p_cli = subprocess.run(
                [sys.executable, str(fake_console)],
                env=run_env,
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_cli.returncode, 0, msg=p_cli.stderr)
            payload_cli = json.loads(p_cli.stdout.strip().splitlines()[-1])
            self.assertEqual(payload_cli["before"], 0)
            self.assertEqual(payload_cli["after"], 1)
            self.assertTrue(payload_cli["raised"])

            # 3. Regular user script that passes '-m hera_matlab.launcher' as a script arg MUST still bootstrap eagerly
            user_script = Path(td) / "user_app.py"
            user_script.write_text(
                "import hera_matlab; print(len(hera_matlab._BOOTSTRAPS))\n",
                encoding="utf-8",
            )
            p_user = subprocess.run(
                [sys.executable, str(user_script), "-m", "hera_matlab.launcher"],
                env=run_env,
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_user.returncode, 0, msg=p_user.stderr)
            self.assertEqual(p_user.stdout.strip(), "1")

            # 4. Re-running prepare_pypi.py upgrades a legacy patched __init__.py cleanly
            legacy_init = textwrap.dedent("""\
            import atexit, os, warnings
            class _PathInitializer:
                instances_of_this_package = []
            # --- INJECTED RUNTIME CHECK ---
            _pir = None
            _initialization_error = None
            try:
                _pir = _PathInitializer()
            except (RuntimeError, ImportError, EnvironmentError) as e:
                _initialization_error = e
            # --- INJECTED RUNTIME CHECK END ---
            __version__ = "1.4.11"
            def _raise_if_runtime_unavailable():
                if _initialization_error is not None or _pir is None:
                    raise RuntimeError("missing")
            """)
            (pkg / "__init__.py").write_text(legacy_init, encoding="utf-8")
            env["GITHUB_REF_NAME"] = "v1.5.1"
            prep_up = subprocess.run(
                [sys.executable, str(REPO_ROOT / ".github" / "scripts" / "prepare_pypi.py"), str(dist)],
                cwd=td,
                env=env,
                capture_output=True,
                text=True,
            )
            self.assertEqual(prep_up.returncode, 0, msg=prep_up.stdout + prep_up.stderr)
            upgraded_txt = (pkg / "__init__.py").read_text(encoding="utf-8")
            self.assertIn("_is_cli_helper_invocation", upgraded_txt)
            self.assertIn("_ensure_runtime_initialized()", upgraded_txt)
            self.assertIn('__version__ = "1.5.1"', upgraded_txt)
            compile(upgraded_txt, "__init__.py", "exec")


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
        apply_method_overrides(hera_mode="M1_M3B")
        apply_method_overrides(hera_mode="M1_M3B_M3B")
        apply_method_overrides(hera_mode="M1_POOLED")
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


class TestSimulationPlotPackage(unittest.TestCase):
    """Unit and integration tests for the modular ``simulation.plot`` visualization package."""

    def setUp(self):
        self._orig_seaborn = sys.modules.get("seaborn")
        self._installed_stub = False
        try:
            import seaborn  # noqa: F401
        except ImportError:
            import matplotlib.pyplot as plt

            stub = types.ModuleType("seaborn")
            stub.set_theme = lambda **kwargs: None

            def _stub_lineplot(data, x, y, ax, color="C0", label=None, estimator="mean", errorbar=None, **kwargs):
                if data is not None and not data.empty:
                    agg = "mean" if estimator == "mean" else "median"
                    grp = data.groupby(x, sort=True)[y].agg(agg).dropna()
                    plot_kws = {k: v for k, v in kwargs.items() if k != "dashes"}
                    ax.plot(grp.index.values, grp.values, color=color, label=label, **plot_kws)
                return ax

            def _stub_barplot(data, x, y, hue=None, order=None, palette=None, ax=None, **kwargs):
                ax = ax if ax is not None else plt.gca()
                if data is None or data.empty:
                    return ax
                cats = list(order) if order is not None else list(dict.fromkeys(data[x].dropna().tolist()))
                vals = [float(data[data[x] == c][y].mean()) if not data[data[x] == c].empty else 0.0 for c in cats]
                ax.bar(np.arange(len(cats)), vals, label=str(hue or y))
                ax.set_xticks(np.arange(len(cats)))
                ax.set_xticklabels([str(c) for c in cats])
                return ax

            def _stub_boxplot(data, x, y, order=None, ax=None, **kwargs):
                ax = ax if ax is not None else plt.gca()
                if data is None or data.empty:
                    return ax
                cats = list(order) if order is not None else list(dict.fromkeys(data[x].dropna().tolist()))
                series = [data[data[x] == c][y].dropna().values for c in cats]
                series = [arr if len(arr) > 0 else np.array([0.0]) for arr in series]
                ax.boxplot(series, positions=np.arange(len(cats)))
                return ax

            stub.lineplot = _stub_lineplot
            stub.barplot = _stub_barplot
            stub.boxplot = _stub_boxplot
            sys.modules["seaborn"] = stub
            self._installed_stub = True

            # Clear previously cached plot modules so they bind cleanly
            for mod_name in list(sys.modules):
                if mod_name in ("plot_results", "simulation.plot_results") or mod_name.startswith("simulation.plot"):
                    sys.modules.pop(mod_name, None)

    def tearDown(self):
        if self._installed_stub:
            for mod_name in list(sys.modules):
                if mod_name in ("plot_results", "simulation.plot_results") or mod_name.startswith("simulation.plot"):
                    sys.modules.pop(mod_name, None)
            if self._orig_seaborn is None:
                sys.modules.pop("seaborn", None)
            else:
                sys.modules["seaborn"] = self._orig_seaborn

    def test_plot_package_exports_and_path_resolution(self):
        """Verifies modular simulation.plot path resolution and 100% backwards-compatible facade exports."""
        import importlib.util
        import simulation.plot as sim_plot
        import simulation.plot_results as pkg_pr

        # Load the top-level wrapper explicitly by path so sys.path order from run_simulation cannot shadow it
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

        # Facade routes cleanly to dedicated modular submodules
        self.assertIs(pkg_pr.plot_master_overview, sim_plot.overview.plot_master_overview)
        self.assertIs(pkg_pr.plot_faceted_top_choice, sim_plot.faceted.plot_faceted_top_choice)
        self.assertIs(pkg_pr.plot_effect_sensitivity, sim_plot.sensitivity.plot_effect_sensitivity)
        self.assertIs(pkg_pr.plot_compensatory_failure, sim_plot.stress.plot_compensatory_failure)
        self.assertIs(pkg_pr.plot_candidate_rank_stability, sim_plot.stability.plot_candidate_rank_stability)
        self.assertIs(pkg_pr.plot_pooled_core_distributions, sim_plot.pooled.plot_pooled_core_distributions)
        self.assertIs(pkg_pr.plot_superordinate_table_figure, sim_plot.tables.plot_superordinate_table_figure)
        self.assertIs(pkg_pr.generate_consolidated_pdf_reports, sim_plot.reports.generate_consolidated_pdf_reports)

        for method in ("HERA", "TOPSIS", "Borda", "Wilcoxon-Copeland", "Copeland"):
            self.assertIn(method, pkg_pr.COLORS)
            self.assertIn(method, pkg_pr.METHOD_SPECS)

    def test_plot_pipeline_end_to_end_and_edge_cases(self):
        """Verifies end-to-end rendering of all figures, PDFs, fallbacks, and TopChoiceRankRegret augmentation."""
        import simulation.plot_results as pr

        methods = ["HERA", "TOPSIS", "Borda", "Wilcoxon-Copeland"]
        res_rows = []
        rank_rows = []
        for suite in ("Core", "Compensatory", "Sample Size Sensitivity", "Effect Magnitude Sensitivity", "Correlation Sensitivity"):
            for N in (10, 12):
                for noise in (2.0, 4.0):
                    sample_sizes = (25, 100) if suite == "Sample Size Sensitivity" else (50,)
                    effects = ("Small", "Large") if suite == "Effect Magnitude Sensitivity" else ("Medium",)
                    corrs = (0.5,) if suite == "Correlation Sensitivity" else (0.0,)
                    for n_s in sample_sizes:
                        for eff in effects:
                            for corr in corrs:
                                scen_id = f"SC_{suite[:2]}_{N}_{int(noise)}_{n_s}_{eff[0]}_{corr}"
                                for it in range(3):
                                    for m_idx, m in enumerate(methods):
                                        res_rows.append({
                                            "ScenarioID": scen_id,
                                            "Suite": suite,
                                            "Candidates": N,
                                            "SampleSize": n_s,
                                            "Noise": noise,
                                            "EffectMagnitude": eff,
                                            "Correlation": corr,
                                            "Iteration": it,
                                            "Method": m,
                                            "TopChoice": 1.0 if m == "HERA" else 0.5,
                                            "CompleteRank": 1.0 if m == "HERA" else 0.0,
                                            "KendallTau": 0.9 - 0.05 * m_idx,
                                            "SpearmanRho": 0.92 - 0.04 * m_idx,
                                            "FalseSuperiority": 0.02 + 0.02 * m_idx,
                                            "CompensatoryError": 0.0 if m == "HERA" else 0.3,
                                            "RankDisplacement": 0.2 * m_idx,
                                        })
                                        for c_idx in range(1, N + 1):
                                            rank_rows.append({
                                                "ScenarioID": scen_id,
                                                "Suite": suite,
                                                "Candidates": N,
                                                "SampleSize": n_s,
                                                "Noise": noise,
                                                "EffectMagnitude": eff,
                                                "Correlation": corr,
                                                "Iteration": it,
                                                "Method": m,
                                                "Candidate": f"C{c_idx}",
                                                "TrueRank": c_idx,
                                                "PredictedRank": c_idx if (m == "HERA" or c_idx > 2) else (3 - c_idx),
                                            })

        df_res = pd.DataFrame(res_rows)
        df_ranks = pd.DataFrame(rank_rows)

        with tempfile.TemporaryDirectory() as td:
            run_dir = Path(td) / "Simulation_Output_20261215_120000"
            csv_dir = run_dir / "CSVs"
            csv_dir.mkdir(parents=True)
            res_csv = csv_dir / "simulation_results_20261215_120000.csv"
            ranks_csv = csv_dir / "candidate_ranks_20261215_120000.csv"
            df_res.to_csv(res_csv, index=False)
            df_ranks.to_csv(ranks_csv, index=False)

            # Verify load_data augments TopChoiceRankRegret from candidate_ranks CSV
            df_loaded, _ = pr.load_data(results_file=res_csv)
            self.assertIn("TopChoiceRankRegret", df_loaded.columns)
            self.assertEqual(pr.get_runs_per_point(df_loaded), 3)
            self.assertFalse(pr._filter_noise_sweep_baseline(df_loaded).empty)

            # Full orchestrator pipeline
            graphics_dir, reports_dir = pr.generate_all_plots(
                results_file=res_csv,
                timestamp="20261215_120000",
            )
            expected_pngs = [
                "validation_overview_20261215_120000.png",
                "top_choice_recovery_vs_noise_20261215_120000.png",
                "complete_rank_recovery_vs_noise_20261215_120000.png",
                "rank_displacement_vs_noise_20261215_120000.png",
                "false_superiority_vs_noise_20261215_120000.png",
                "rank_correlation_vs_sample_20261215_120000.png",
                "effect_magnitude_sensitivity_20261215_120000.png",
                "correlation_sensitivity_20261215_120000.png",
                "compensatory_failure_vs_noise_20261215_120000.png",
                "candidate_rank_stability_20261215_120000.png",
                "pooled_core_distributions_20261215_120000.png",
            ]
            for name in expected_pngs:
                p = graphics_dir / name
                self.assertTrue(p.is_file() and p.stat().st_size > 0, f"Missing or empty PNG: {name}")
            self.assertTrue((run_dir / "Global_Summary_20261215_120000.pdf").is_file())
            self.assertTrue((reports_dir / "Executive_Summary_20261215_120000.pdf").is_file())

            # Additional standalone figures, pooled helpers, and fallback branches without candidate_ranks.csv
            extra_dir = Path(td) / "extra" / "sub"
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
                "KendallTau_IQR": 0.02,
                "FalseSuperiority_Median (%)": 0.5,
                "FalseSuperiority_IQR (%)": 0.1,
                "RankDisplacement_Median (Ranks)": 0.1,
                "RankDisplacement_IQR (Ranks)": 0.05,
                "CompensatoryError_Rate (%)": 0.0,
            }])
            self.assertIsNotNone(pr.plot_superordinate_table_figure(df_super, extra_dir / "table_pop.png"))
            for fname in ("regret.png", "eff_fb.png", "corr_fb.png", "stab_pooled.png", "marginal.png", "comp_stress.png", "sens_sum.png", "table_empty.png", "table_pop.png"):
                self.assertTrue((extra_dir / fname).is_file(), f"Missing extra figure: {fname}")

    def test_plot_cli_entrypoints_and_direct_import(self):
        """Verifies CLI entry points (wrapper, direct script, python -m) and direct import fallback."""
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


class TestSimulationOutputPackage(unittest.TestCase):
    """Unit and integration tests for the modular ``simulation.output`` reporting package."""

    def test_output_package_facade_and_direct_import(self):
        """Verifies simulation.reporting facade matches simulation.output and works via direct import."""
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

    def test_output_streaming_checkpoints_and_config_exports(self):
        """Verifies streaming CSV append, atomic checkpoint/summary writes, and 300-DPI config exports."""
        import json
        import simulation.config as sim_cfg
        import simulation.reporting as rep

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            csv_dir = root / "CSVs"
            gfx_dir = root / "Graphics"

            # 1. Streaming CSV append preserves column schema and ignores extra columns
            stream_csv = csv_dir / "stream.csv"
            rep.append_results_to_csv(stream_csv, [])
            self.assertFalse(stream_csv.exists())
            rep.append_results_to_csv(stream_csv, [{"A": 1, "C": 3}], expected_cols=["A", "B", "C"])
            rep.append_results_to_csv(stream_csv, [{"A": 2, "B": 4, "Extra": 99}], expected_cols=["A", "B", "C"])
            df_stream = pd.read_csv(stream_csv)
            self.assertEqual(list(df_stream.columns), ["A", "B", "C"])
            self.assertEqual(len(df_stream), 2)

            # 2. Atomic JSON checkpoint
            ckpt = root / "checkpoint.json"
            rep.save_checkpoint(ckpt, {"completed": 5, "total": 24})
            self.assertEqual(json.loads(ckpt.read_text(encoding="utf-8")), {"completed": 5, "total": 24})

            # 3. Export summary CSVs with stale duplicate cleanup & atomic global_summary update
            df_min = pd.DataFrame([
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
            ts = "20261215_120000"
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

            # 4. Scenario, method (with dynamic override check), and candidate exports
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


class TestLauncher(unittest.TestCase):
    """Unit and subprocess integration tests for the cross-platform ``hera-python`` launcher."""

    def test_launcher_flag_parsing_preserves_script_flags(self):
        """
        Verifies that leading launcher flags (--with-jvm, --runtime, --help) are parsed
        strictly before the target script/module and that downstream script flags
        (--help, -m, -c) are forwarded verbatim without being intercepted.
        """
        import launcher

        opts, rest = launcher._parse_launcher_args(
            ["--with-jvm", "--runtime", "/opt/mcr", "my_script.py", "--help", "-m", "foo", "-c", "bar"]
        )
        self.assertTrue(opts["with_jvm"])
        self.assertEqual(opts["runtime"], "/opt/mcr")
        self.assertFalse(opts["help"])
        self.assertEqual(rest, ["my_script.py", "--help", "-m", "foo", "-c", "bar"])

        opts_eq, rest_eq = launcher._parse_launcher_args(
            ["--install-kernel", "--kernel-name=custom", "--display-name=Custom HERA", "--", "-m", "mod"]
        )
        self.assertTrue(opts_eq["install_kernel"])
        self.assertEqual(opts_eq["kernel_name"], "custom")
        self.assertEqual(opts_eq["display_name"], "Custom HERA")
        self.assertEqual(rest_eq, ["-m", "mod"])

        opts_help, rest_help = launcher._parse_launcher_args(["--help"])
        self.assertTrue(opts_help["help"])
        self.assertEqual(rest_help, [])

        with self.assertRaises(ValueError):
            launcher._parse_launcher_args(["--runtime"])

    def test_macos_apple_silicon_vs_intel_and_env_preservation(self):
        """
        Verifies macOS launch command construction across Apple Silicon (arm64) and Intel (x86_64):
        - Apple Silicon defaults to '-mlstartup -nojvm' and shields '-m' / '-c' via env JSON.
        - Intel macOS and '--with-jvm' omit '-mlstartup -nojvm'.
        - Virtual environments preserve VIRTUAL_ENV (clearing PYTHONHOME), whereas system/framework
          interpreters set PYTHONHOME (clearing VIRTUAL_ENV).
        - Missing MATLAB Runtime raises FileNotFoundError with actionable guidance.
        """
        import json
        import launcher

        rt_root = Path("/Applications/MATLAB/MATLAB_Runtime/R2025b")
        launcher_file = Path("/tmp/venv/lib/python3.12/site-packages/hera_matlab/launcher.py")

        # 1. Apple Silicon + venv: enables -mlstartup -nojvm and shields ipykernel_launcher
        cmd, env = launcher._build_launch_command(
            "Darwin",
            "arm64",
            ["-u", "-m", "ipykernel_launcher", "-f", "/tmp/conn.json"],
            runtime_root=rt_root,
            with_jvm=False,
            env={"PYTHONHOME": "/stale/home", "PATH": "/usr/bin"},
            python_exe="/tmp/venv/bin/python3",
            sys_prefix="/tmp/venv",
            sys_base_prefix="/opt/python3.12",
            launcher_file=launcher_file,
        )
        self.assertEqual(
            cmd,
            [str(rt_root / "bin" / "mwpython"), "-mlstartup", "-nojvm", str(launcher_file)],
        )
        self.assertEqual(env["VIRTUAL_ENV"], "/tmp/venv")
        self.assertNotIn("PYTHONHOME", env)
        self.assertEqual(env["PYTHONUNBUFFERED"], "1")
        spec = json.loads(env[launcher._LAUNCH_SPEC_ENV])
        self.assertEqual(spec["mode"], "module")
        self.assertEqual(spec["target"], "ipykernel_launcher")
        self.assertEqual(spec["argv"], ["ipykernel_launcher", "-f", "/tmp/conn.json"])

        # 2. --with-jvm on Apple Silicon omits -mlstartup -nojvm
        cmd_jvm, _ = launcher._build_launch_command(
            "Darwin",
            "arm64",
            ["script.py", "--help"],
            runtime_root=rt_root,
            with_jvm=True,
            env={},
            python_exe="/tmp/venv/bin/python3",
            sys_prefix="/tmp/venv",
            sys_base_prefix="/opt/python3.12",
            launcher_file=launcher_file,
        )
        self.assertEqual(cmd_jvm, [str(rt_root / "bin" / "mwpython"), str(launcher_file)])

        # 3. Intel macOS (x86_64) does NOT force -mlstartup -nojvm and sets PYTHONHOME for non-venv Python
        #    (also verifying versioned bin/python3.12 detection when bin/python3 symlink is absent)
        with tempfile.TemporaryDirectory() as td:
            sys_prefix = Path(td) / "py312"
            (sys_prefix / "bin").mkdir(parents=True)
            (sys_prefix / "bin" / "python3.12").touch()
            cmd_intel, env_intel = launcher._build_launch_command(
                "Darwin",
                "x86_64",
                ["-W", "ignore", "-OO", "-s", "-P", "script.py"],
                runtime_root=rt_root,
                with_jvm=False,
                env={"VIRTUAL_ENV": "/stale/venv", "PYTHONWARNINGS": "default", "PYTHONOPTIMIZE": "1"},
                python_exe=str(sys_prefix / "bin" / "python3.12"),
                sys_prefix=str(sys_prefix),
                sys_base_prefix=str(sys_prefix),
                launcher_file=launcher_file,
            )
            self.assertEqual(cmd_intel, [str(rt_root / "bin" / "mwpython"), str(launcher_file)])
            self.assertEqual(env_intel["PYTHONHOME"], str(sys_prefix))
            self.assertNotIn("VIRTUAL_ENV", env_intel)
            self.assertEqual(env_intel["PYTHONWARNINGS"], "default,ignore")
            self.assertEqual(env_intel["PYTHONOPTIMIZE"], "2")
            self.assertEqual(env_intel["PYTHONNOUSERSITE"], "1")
            self.assertEqual(env_intel["PYTHONSAFEPATH"], "1")

        # 4. Empty args launch native interactive REPL directly without dispatch env
        cmd_repl, env_repl = launcher._build_launch_command(
            "Darwin",
            "arm64",
            [],
            runtime_root=rt_root,
            with_jvm=False,
            env={launcher._LAUNCH_SPEC_ENV: "stale"},
            python_exe="/tmp/venv/bin/python3",
            sys_prefix="/tmp/venv",
            sys_base_prefix="/opt/python3.12",
            launcher_file=launcher_file,
        )
        self.assertEqual(cmd_repl, [str(rt_root / "bin" / "mwpython"), "-mlstartup", "-nojvm"])
        self.assertNotIn(launcher._LAUNCH_SPEC_ENV, env_repl)

        # 5. Attached -c / -m / -W flags, stdin '-', '--' filenames, and unknown-flag rejection
        spec_w, env_w = launcher._parse_python_target(["-W", "ignore", "-cprint(1)"])
        self.assertEqual(spec_w["mode"], "code")
        self.assertEqual(spec_w["target"], "print(1)")
        self.assertEqual(env_w["PYTHONWARNINGS"], "ignore")

        spec_m, _ = launcher._parse_python_target(["-mjson.tool"])
        self.assertEqual(spec_m["mode"], "module")
        self.assertEqual(spec_m["target"], "json.tool")

        spec_stdin, _ = launcher._parse_python_target(["-", "--arg"])
        self.assertEqual(spec_stdin["mode"], "stdin")
        self.assertEqual(spec_stdin["argv"], ["-", "--arg"])

        # '-- -- -weird.py' passes '--' through launcher parsing so '-weird.py' is dispatched as a script
        _, after_launcher = launcher._parse_launcher_args(["--", "--", "-weird.py", "--flag"])
        spec_dash, _ = launcher._parse_python_target(after_launcher)
        self.assertEqual(spec_dash["mode"], "script")
        self.assertEqual(spec_dash["target"], "-weird.py")
        self.assertEqual(spec_dash["argv"], ["-weird.py", "--flag"])

        with self.assertRaisesRegex(ValueError, r"\./--unknown-flag"):
            launcher._parse_python_target(["--unknown-flag", "script.py"])

        # 6. Missing runtime on macOS raises explicit FileNotFoundError
        with self.assertRaises(FileNotFoundError):
            launcher._build_launch_command(
                "Darwin",
                "arm64",
                ["script.py"],
                runtime_root=None,
                with_jvm=False,
                env={},
                python_exe="/usr/bin/python3",
                sys_prefix="/usr",
                sys_base_prefix="/usr",
                launcher_file=launcher_file,
            )

    def test_linux_windows_env_and_runtime_discovery(self):
        """
        Verifies runtime root discovery (normalization of nested paths like runtime/glnxa64
        and bin/mwpython) and non-duplicating environment setup for Linux (LD_LIBRARY_PATH)
        and Windows (PATH).
        """
        import launcher

        with tempfile.TemporaryDirectory() as td:
            # Mock Linux runtime layout
            lin_root = Path(td) / "mcr_linux"
            lin_marker = lin_root / "runtime" / "glnxa64" / "libmwmclmcrrt.so.25.2"
            lin_marker.parent.mkdir(parents=True)
            lin_marker.touch()

            found = launcher.find_runtime_root("Linux", env={"HERA_MATLAB_RUNTIME": str(lin_root / "runtime" / "glnxa64")})
            self.assertEqual(found, lin_root)

            cmd_lin, env_lin = launcher._build_launch_command(
                "Linux",
                "x86_64",
                ["run.py", "--flag"],
                runtime_root=lin_root,
                with_jvm=False,
                env={"LD_LIBRARY_PATH": f"{lin_root / 'bin' / 'glnxa64'}:/custom/lib"},
                python_exe="/usr/bin/python3",
                sys_prefix="/usr",
                sys_base_prefix="/usr",
                launcher_file=Path("/unused"),
            )
            self.assertEqual(cmd_lin, ["/usr/bin/python3", "run.py", "--flag"])
            ld_parts = env_lin["LD_LIBRARY_PATH"].split(":")
            self.assertEqual(ld_parts[0], str(lin_root / "runtime" / "glnxa64"))
            self.assertEqual(ld_parts.count(str(lin_root / "bin" / "glnxa64")), 1)
            self.assertIn("/custom/lib", ld_parts)

            # Mock macOS bin/mwpython normalization AND architecture/version validation (must have 25.2 dylib)
            mac_root = Path(td) / "mcr_mac"
            mac_mwpython = mac_root / "bin" / "mwpython"
            mac_mwpython.parent.mkdir(parents=True)
            mac_mwpython.touch()
            # Without R2025b dylib (e.g., wrong MATLAB release or wrong arch), explicit --runtime must fail fast
            with self.assertRaises(FileNotFoundError):
                launcher.find_runtime_root("Darwin", explicit_root=str(mac_mwpython), machine="arm64")

            mac_dylib = mac_root / "runtime" / "maca64" / "libmwmclmcrrt.25.2.dylib"
            mac_dylib.parent.mkdir(parents=True)
            mac_dylib.touch()
            self.assertEqual(
                launcher.find_runtime_root("Darwin", explicit_root=str(mac_mwpython), machine="arm64"),
                mac_root,
            )
            # Architecture mismatch (Intel Python + Apple Silicon Runtime) must not match silently
            with self.assertRaises(FileNotFoundError):
                launcher.find_runtime_root("Darwin", explicit_root=str(mac_root), machine="x86_64")

            # Valid runtime roots nested inside parent folders named 'runtime' or 'bin' must NOT be stripped
            nested_rt_root = Path(td) / "runtime" / "R2025b"
            (nested_rt_root / "bin" / "mwpython").parent.mkdir(parents=True)
            (nested_rt_root / "bin" / "mwpython").touch()
            (nested_rt_root / "runtime" / "maca64" / "libmwmclmcrrt.25.2.dylib").parent.mkdir(parents=True)
            (nested_rt_root / "runtime" / "maca64" / "libmwmclmcrrt.25.2.dylib").touch()
            self.assertEqual(
                launcher.find_runtime_root("Darwin", explicit_root=str(nested_rt_root), machine="arm64"),
                nested_rt_root,
            )
            self.assertEqual(
                launcher.find_runtime_root("Darwin", env={"HERA_MATLAB_RUNTIME": str(nested_rt_root)}, machine="arm64"),
                nested_rt_root,
            )

            nested_bin_root = Path(td) / "bin" / "R2025b"
            (nested_bin_root / "runtime" / "glnxa64" / "libmwmclmcrrt.so.25.2").parent.mkdir(parents=True)
            (nested_bin_root / "runtime" / "glnxa64" / "libmwmclmcrrt.so.25.2").touch()
            self.assertEqual(
                launcher.find_runtime_root("Linux", explicit_root=str(nested_bin_root)),
                nested_bin_root,
            )

            # Mock Windows runtime layout (also verifying ProgramFiles comes from the supplied env dict)
            win_pf = Path(td) / "CustomProgramFiles"
            win_root = win_pf / "MATLAB" / "MATLAB Runtime" / "R2025b"
            win_marker = win_root / "runtime" / "win64" / "mclmcrrt25_2.dll"
            win_marker.parent.mkdir(parents=True)
            win_marker.touch()
            self.assertEqual(launcher.find_runtime_root("Windows", env={"ProgramFiles": str(win_pf)}), win_root)
            found_win = launcher.find_runtime_root("Windows", explicit_root=str(win_root))
            self.assertEqual(found_win, win_root)

            cmd_win, env_win = launcher._build_launch_command(
                "Windows",
                "AMD64",
                ["-m", "pkg"],
                runtime_root=win_root,
                with_jvm=False,
                env={"PATH": r"C:\Windows\System32"},
                python_exe=r"C:\Python312\python.exe",
                sys_prefix=r"C:\Python312",
                sys_base_prefix=r"C:\Python312",
                launcher_file=Path("/unused"),
            )
            self.assertEqual(cmd_win, [r"C:\Python312\python.exe", "-m", "pkg"])
            self.assertTrue(env_win["PATH"].startswith(str(win_root / "runtime" / "win64") + ";"))

    def test_dispatch_from_env_executes_script_module_and_code(self):
        """
        Executes launcher.py in real isolated subprocesses with _HERA_LAUNCH_SPEC set to verify
        actual runtime dispatch behavior:
        - 'script' mode preserves sys.argv (including --help/-m), sets sys.path[0] to script dir,
          and clears _HERA_LAUNCH_SPEC before executing user code.
        - 'module' mode executes a Python module via runpy with alter_sys=True.
        - 'code' mode executes inline Python containing quotes, semicolons, and '$' safely.
        - Missing scripts exit cleanly with status code 2.
        """
        import json
        import launcher

        launcher_py = str(REPO_ROOT / "deploy" / "python_assets" / "launcher.py")

        with tempfile.TemporaryDirectory() as td:
            # 1. Script dispatch: verify argv, sys.path[0], and env cleanup
            script_path = Path(td) / "probe_script.py"
            script_path.write_text(
                textwrap.dedent("""\
                import json, os, sys
                print(json.dumps({
                    "argv": sys.argv,
                    "path0": sys.path[0],
                    "spec_leaked": "_HERA_LAUNCH_SPEC" in os.environ,
                }))
                """),
                encoding="utf-8",
            )
            env_script = os.environ.copy()
            env_script[launcher._LAUNCH_SPEC_ENV] = json.dumps({
                "mode": "script",
                "target": str(script_path),
                "argv": [str(script_path), "--help", "-m", "not_hijacked"],
            })
            p_script = subprocess.run([sys.executable, launcher_py], env=env_script, capture_output=True, text=True)
            self.assertEqual(p_script.returncode, 0, msg=p_script.stderr)
            out_script = json.loads(p_script.stdout.strip())
            self.assertEqual(out_script["argv"], [str(script_path), "--help", "-m", "not_hijacked"])
            self.assertEqual(Path(out_script["path0"]).resolve(), Path(td).resolve())
            self.assertFalse(out_script["spec_leaked"], "_HERA_LAUNCH_SPEC must be popped before user code runs")

            # 2. Module dispatch: verify runpy.run_module with arguments
            mod_path = Path(td) / "probe_mod.py"
            mod_path.write_text(
                "import json, sys; print(json.dumps({'name': __name__, 'argv': sys.argv[1:]}))\n",
                encoding="utf-8",
            )
            env_mod = os.environ.copy()
            env_mod["PYTHONPATH"] = td + (os.pathsep + env_mod["PYTHONPATH"] if env_mod.get("PYTHONPATH") else "")
            env_mod[launcher._LAUNCH_SPEC_ENV] = json.dumps({
                "mode": "module",
                "target": "probe_mod",
                "argv": ["probe_mod", "-f", "/tmp/conn.json"],
            })
            p_mod = subprocess.run([sys.executable, launcher_py], env=env_mod, capture_output=True, text=True)
            self.assertEqual(p_mod.returncode, 0, msg=p_mod.stderr)
            out_mod = json.loads(p_mod.stdout.strip())
            self.assertEqual(out_mod["name"], "__main__")
            self.assertEqual(out_mod["argv"], ["-f", "/tmp/conn.json"])

            # 3. Inline code dispatch: special shell characters (' " ; $) survive and sys.modules['__main__'] is isolated
            env_code = os.environ.copy()
            env_code[launcher._LAUNCH_SPEC_ENV] = json.dumps({
                "mode": "code",
                "target": "import sys; s = \"a'b$c\"; x = 42; print(s, sys.argv, getattr(sys.modules['__main__'], 'x', None))",
                "argv": ["-c", "extra_arg"],
            })
            p_code = subprocess.run([sys.executable, launcher_py], env=env_code, capture_output=True, text=True)
            self.assertEqual(p_code.returncode, 0, msg=p_code.stderr)
            self.assertEqual(p_code.stdout.strip(), "a'b$c ['-c', 'extra_arg'] 42")

            # 4. Stdin dispatch ('hera-python -'): executes code piped on stdin and preserves sys.argv
            env_stdin = os.environ.copy()
            env_stdin[launcher._LAUNCH_SPEC_ENV] = json.dumps({
                "mode": "stdin",
                "target": None,
                "argv": ["-", "from_stdin"],
            })
            p_stdin = subprocess.run(
                [sys.executable, launcher_py],
                input="import sys; print('STDIN_OK', sys.argv)\n",
                env=env_stdin,
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_stdin.returncode, 0, msg=p_stdin.stderr)
            self.assertEqual(p_stdin.stdout.strip(), "STDIN_OK ['-', 'from_stdin']")

            # 5. PYTHONSAFEPATH=1 must preserve PYTHONPATH (e.g. mwpython venv site-packages) at sys.path[0]
            venv_sp = str(Path(td) / "fake_venv_site_packages")
            Path(venv_sp).mkdir()
            env_safe = os.environ.copy()
            env_safe["PYTHONSAFEPATH"] = "1"
            env_safe["PYTHONPATH"] = venv_sp
            env_safe[launcher._LAUNCH_SPEC_ENV] = json.dumps({
                "mode": "script",
                "target": str(script_path),
                "argv": [str(script_path)],
            })
            p_safe = subprocess.run([sys.executable, launcher_py], env=env_safe, capture_output=True, text=True)
            self.assertEqual(p_safe.returncode, 0, msg=p_safe.stderr)
            out_safe = json.loads(p_safe.stdout.strip())
            self.assertEqual(Path(out_safe["path0"]).resolve(), Path(venv_sp).resolve())

            # 6. Directory containing __main__.py executes cleanly in script mode
            pkg_dir = Path(td) / "runnable_dir"
            pkg_dir.mkdir()
            (pkg_dir / "__main__.py").write_text("print('DIR_MAIN_OK')\n", encoding="utf-8")
            env_dir = os.environ.copy()
            env_dir[launcher._LAUNCH_SPEC_ENV] = json.dumps({
                "mode": "script",
                "target": str(pkg_dir),
                "argv": [str(pkg_dir)],
            })
            p_dir = subprocess.run([sys.executable, launcher_py], env=env_dir, capture_output=True, text=True)
            self.assertEqual(p_dir.returncode, 0, msg=p_dir.stderr)
            self.assertEqual(p_dir.stdout.strip(), "DIR_MAIN_OK")

            # 7. Missing script exits cleanly with code 2
            env_miss = os.environ.copy()
            env_miss[launcher._LAUNCH_SPEC_ENV] = json.dumps({
                "mode": "script",
                "target": str(Path(td) / "does_not_exist.py"),
                "argv": ["does_not_exist.py"],
            })
            p_miss = subprocess.run([sys.executable, launcher_py], env=env_miss, capture_output=True, text=True)
            self.assertEqual(p_miss.returncode, 2)
            self.assertIn("No such file or directory", p_miss.stderr)

    def test_install_jupyter_kernel_and_cli_modes(self):
        """
        Verifies Jupyter kernelspec installation (pinned console script vs python -m fallback,
        --with-jvm/--runtime forwarding, path-traversal rejection) and CLI --help / --install-kernel
        end-to-end subprocess execution.
        """
        import json
        import launcher

        launcher_py = str(REPO_ROOT / "deploy" / "python_assets" / "launcher.py")

        with tempfile.TemporaryDirectory() as td:
            jdata = Path(td) / "jupyter_data"
            fake_bin = Path(td) / "venv" / "bin"
            fake_bin.mkdir(parents=True)
            fake_py = fake_bin / "python3"
            fake_py.touch()

            # 1. Without sibling hera-python script: falls back to [python, '-m', 'hera_matlab.launcher']
            kpath_fb = launcher.install_jupyter_kernel(
                kernel_name="hera-fallback",
                display_name="HERA Fallback",
                with_jvm=True,
                system="Linux",
                env={"JUPYTER_DATA_DIR": str(jdata)},
                python_exe=str(fake_py),
            )
            spec_fb = json.loads(kpath_fb.read_text(encoding="utf-8"))
            self.assertEqual(
                spec_fb["argv"],
                [str(fake_py), "-m", "hera_matlab.launcher", "--with-jvm", "-m", "ipykernel_launcher", "-f", "{connection_file}"],
            )

            # 2. With sibling hera-python console script: pins directly to console script
            fake_script = fake_bin / "hera-python"
            fake_script.touch()
            kpath = launcher.install_jupyter_kernel(
                kernel_name="hera-test",
                display_name="HERA Test Kernel",
                runtime_root="/opt/mcr/R2025b",
                system="Darwin",
                env={"JUPYTER_DATA_DIR": str(jdata)},
                python_exe=str(fake_py),
            )
            self.assertTrue(kpath.is_file())
            spec = json.loads(kpath.read_text(encoding="utf-8"))
            self.assertEqual(spec["display_name"], "HERA Test Kernel")
            self.assertEqual(
                spec["argv"],
                [
                    str(fake_script),
                    "--runtime",
                    "/opt/mcr/R2025b",
                    "-m",
                    "ipykernel_launcher",
                    "-f",
                    "{connection_file}",
                ],
            )

            # 3. Windows non-venv Scripts\hera-python.exe resolution
            win_py_dir = Path(td) / "py_win"
            (win_py_dir / "Scripts").mkdir(parents=True)
            win_py = win_py_dir / "python.exe"
            win_py.touch()
            win_script = win_py_dir / "Scripts" / "hera-python.exe"
            win_script.touch()
            self.assertEqual(launcher._resolve_launcher_argv(str(win_py), "Windows"), [str(win_script)])

            # 4. Reject path-traversal and dot-only kernel names (., .., ../escape)
            for bad_name in ("../escape", "..", ".", ".hidden"):
                with self.assertRaises(ValueError, msg=f"Kernel name {bad_name!r} must be rejected"):
                    launcher.install_jupyter_kernel(
                        kernel_name=bad_name,
                        env={"JUPYTER_DATA_DIR": str(jdata)},
                        python_exe=str(fake_py),
                    )

            # 5. End-to-end CLI --help, --install-kernel, invalid combos, and invalid --runtime checks
            p_help = subprocess.run([sys.executable, launcher_py, "--help"], capture_output=True, text=True)
            self.assertEqual(p_help.returncode, 0)
            self.assertIn("Usage: hera-python", p_help.stdout)

            env_cli = os.environ.copy()
            env_cli["JUPYTER_DATA_DIR"] = str(jdata)
            p_kern = subprocess.run(
                [sys.executable, launcher_py, "--install-kernel", "--kernel-name", "hera-cli-test"],
                env=env_cli,
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_kern.returncode, 0, msg=p_kern.stderr)
            self.assertTrue((jdata / "kernels" / "hera-cli-test" / "kernel.json").is_file())

            p_bad_combo = subprocess.run(
                [sys.executable, launcher_py, "--install-kernel", "script.py"],
                env=env_cli,
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_bad_combo.returncode, 2)

            p_bad_rt = subprocess.run(
                [sys.executable, launcher_py, "--runtime", str(Path(td) / "nonexistent_mcr"), "script.py"],
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_bad_rt.returncode, 1)
            self.assertIn("not a valid MATLAB Runtime R2025b", p_bad_rt.stderr)

            # On macOS, unrecognized leading Python flags exit with CLI usage code 2
            if sys.platform == "darwin":
                fake_mac = Path(td) / "valid_mac_mcr"
                (fake_mac / "bin" / "mwpython").parent.mkdir(parents=True)
                (fake_mac / "bin" / "mwpython").touch()
                arch = "maca64" if launcher._is_apple_silicon("Darwin", "") else "maci64"
                (fake_mac / "runtime" / arch / "libmwmclmcrrt.25.2.dylib").parent.mkdir(parents=True)
                (fake_mac / "runtime" / arch / "libmwmclmcrrt.25.2.dylib").touch()
                p_bad_flag = subprocess.run(
                    [sys.executable, launcher_py, "--runtime", str(fake_mac), "--unknown-flag", "script.py"],
                    capture_output=True,
                    text=True,
                )
                self.assertEqual(p_bad_flag.returncode, 2)
                self.assertIn("Unrecognized option", p_bad_flag.stderr)


class TestInstallRuntime(unittest.TestCase):
    """Unit and subprocess tests for the MATLAB Runtime health checker (install_runtime.py)."""

    def test_install_runtime_override_and_standard_paths(self):
        """
        Verifies install_runtime.py parity with launcher.py:
        - Supports HERA_MATLAB_RUNTIME (including nested .../runtime/R2025b roots and subpaths).
        - Includes v252 on macOS and full MATLAB R2025b roots on Linux.
        - Succeeds end-to-end when the runtime is only reachable via HERA_MATLAB_RUNTIME.
        """
        import platform
        import install_runtime

        self.assertIn(
            "/Applications/MATLAB/MATLAB_Runtime/v252/runtime/maca64",
            install_runtime._standard_runtime_dirs("Darwin", "maca64"),
        )
        self.assertIn(
            "/usr/local/MATLAB/R2025b/runtime/glnxa64",
            install_runtime._standard_runtime_dirs("Linux", "glnxa64"),
        )

        # Unrelated parent folder named 'runtime' must not be stripped
        nested_dirs = install_runtime._resolve_override_runtime_dirs("/opt/runtime/R2025b", "maca64")
        self.assertEqual(nested_dirs[0], "/opt/runtime/R2025b/runtime/maca64")

        # Known subpaths (bin/mwpython, runtime/glnxa64) normalize back to runtime/<arch>
        mw_dirs = install_runtime._resolve_override_runtime_dirs("/opt/mcr/R2025b/bin/mwpython", "maca64")
        self.assertIn("/opt/mcr/R2025b/runtime/maca64", mw_dirs)
        sub_dirs = install_runtime._resolve_override_runtime_dirs("/opt/mcr/R2025b/runtime/glnxa64", "glnxa64")
        self.assertIn("/opt/mcr/R2025b/runtime/glnxa64", sub_dirs)

        # End-to-end subprocess check using HERA_MATLAB_RUNTIME for the current host platform
        system = platform.system()
        machine = platform.machine().lower()
        if system == "Darwin":
            arch = "maca64" if (machine == "arm64" or platform.mac_ver()[-1] == "arm64") else "maci64"
            marker_rel = Path("runtime") / arch / "libmwmclmcrrt.25.2.dylib"
            path_var = "DYLD_LIBRARY_PATH"
        elif system == "Linux" and machine not in ("arm64", "aarch64"):
            marker_rel = Path("runtime") / "glnxa64" / "libmwmclmcrrt.so.25.2"
            path_var = "LD_LIBRARY_PATH"
        elif system == "Windows" and machine not in ("arm64", "aarch64"):
            marker_rel = Path("runtime") / "win64" / "mclmcrrt25_2.dll"
            path_var = "PATH"
        else:
            return

        with tempfile.TemporaryDirectory() as td:
            mock_root = Path(td) / "runtime" / "R2025b"
            marker = mock_root / marker_rel
            marker.parent.mkdir(parents=True)
            marker.touch()

            env = os.environ.copy()
            if path_var != "PATH":
                env.pop(path_var, None)
            env["HERA_MATLAB_RUNTIME"] = str(mock_root)

            proc = subprocess.run(
                [sys.executable, str(REPO_ROOT / "deploy" / "python_assets" / "install_runtime.py")],
                env=env,
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 0, msg=proc.stdout + proc.stderr)
            self.assertIn("MATLAB Runtime R2025b found.", proc.stdout)
            self.assertIn(str(marker), proc.stdout)


class TestMatlabCoverageSummary(unittest.TestCase):
    """Unit tests for .github/scripts/summarize_matlab_coverage.py."""

    def _load_module(self):
        import importlib.util

        script_path = REPO_ROOT / ".github" / "scripts" / "summarize_matlab_coverage.py"
        spec = importlib.util.spec_from_file_location("summarize_matlab_coverage", script_path)
        self.assertIsNotNone(spec)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module

    def test_cobertura_deduplication_and_markdown_summary(self):
        import contextlib
        import io
        import json

        mod = self._load_module()
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            cov_xml = tmp / "coverage.xml"
            junit_xml = tmp / "testResults.xml"
            issues_json = tmp / "code_issues.json"
            summary_md = tmp / "summary.md"

            # Cobertura XML mirroring MATLAB's real <source>.../+HERA/</source> layout, 'NaN' branch attrs,
            # Windows/POSIX paths, duplicate class entries for one file, and a 0-line file
            cov_xml.write_text(
                """<?xml version="1.0" encoding="UTF-8"?>
<coverage lines-covered="3" lines-valid="4" line-rate="0.75" branches-covered="NaN" branches-valid="NaN" branch-rate="NaN">
  <sources>
    <source>/work/+HERA/</source>
  </sources>
  <packages>
    <package name="HERA">
      <classes>
        <class name="calculate_ranking" filename="calculate_ranking.m">
          <lines>
            <line number="10" hits="1"/>
            <line number="11" hits="0"/>
          </lines>
        </class>
        <class name="calculate_ranking_local" filename="C:\\work\\+HERA\\calculate_ranking.m">
          <lines>
            <line number="11" hits="3"/>
            <line number="12" hits="0"/>
          </lines>
        </class>
        <class name="cliffs_delta" filename="+stats/cliffs_delta.m">
          <lines>
            <line number="5" hits="4"/>
          </lines>
        </class>
        <class name="empty_helper" filename="+run/empty_helper.m">
          <lines/>
        </class>
        <class name="MainConfig" filename="+start/MainConfig.m">
          <lines>
            <line number="1" hits="0"/>
            <line number="2" hits="0"/>
          </lines>
        </class>
      </classes>
    </package>
  </packages>
</coverage>
""",
                encoding="utf-8",
            )
            junit_xml.write_text(
                """<?xml version="1.0" encoding="UTF-8"?>
<testsuites>
  <testsuite name="HERA.test.UnitTests" tests="30" failures="0" errors="0" skipped="0" time="12.5">
    <testcase classname="HERA.test.UnitTests" name="test_example" time="0.1"/>
  </testsuite>
</testsuites>
""",
                encoding="utf-8",
            )
            issues_json.write_text(
                json.dumps(
                    {
                        "release": "R2025b",
                        "file_count": 96,
                        "error_count": 0,
                        "warning_count": 0,
                        "info_count": 0,
                        "passed": True,
                    }
                ),
                encoding="utf-8",
            )

            with contextlib.redirect_stdout(io.StringIO()):
                rc = mod.main(
                    [
                        "--coverage-xml",
                        str(cov_xml),
                        "--junit-xml",
                        str(junit_xml),
                        "--code-issues-json",
                        str(issues_json),
                        "--trigger",
                        "v1.6.0",
                        "--summary-file",
                        str(summary_md),
                    ]
                )
            self.assertEqual(rc, 0)
            out = summary_md.read_text(encoding="utf-8")
            self.assertIn("`v1.6.0`", out)
            self.assertIn("**30/30** passed", out)
            self.assertIn("**0** errors, **0** warnings", out)
            # Overall: 3 covered / 6 valid = 50.0% across 4 files; Non-Interactive (excl. MainConfig.m): 3/4 = 75.0%
            self.assertIn("**50.0%** (3 / 6 executable lines across 4 production files", out)
            self.assertIn("Non-Interactive Code Coverage", out)
            self.assertIn("**75.0%** (3 / 4 executable lines across 3 files; excludes 1 interactive CLI menu file)", out)
            self.assertIn("`+HERA (core)`", out)
            self.assertIn("`+HERA/+stats`", out)
            self.assertIn("`+HERA/+run/empty_helper.m` | 0 / 0 | N/A |", out)

    def test_missing_reports_degrade_gracefully(self):
        import contextlib
        import io

        mod = self._load_module()
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            summary_md = tmp / "missing_summary.md"
            with contextlib.redirect_stdout(io.StringIO()):
                rc = mod.main(
                    [
                        "--coverage-xml",
                        str(tmp / "nope_cov.xml"),
                        "--junit-xml",
                        str(tmp / "nope_junit.xml"),
                        "--code-issues-json",
                        str(tmp / "nope_issues.json"),
                        "--summary-file",
                        str(summary_md),
                    ]
                )
            self.assertEqual(rc, 0)
            out = summary_md.read_text(encoding="utf-8")
            self.assertIn("`testResults.xml` not found", out)
            self.assertIn("`coverage.xml` not found", out)

    def test_badge_json_generation_and_color_scale(self):
        """Verifies Shields.io endpoint JSON badge generation and industry-standard color tiers."""
        import contextlib
        import io
        import json

        mod = self._load_module()

        # Verify HERA-harmonized industry-standard color thresholds
        self.assertEqual(mod.coverage_badge_color(95.0), "219653")
        self.assertEqual(mod.coverage_badge_color(85.0), "27AE60")
        self.assertEqual(mod.coverage_badge_color(75.0), "97CA00")
        self.assertEqual(mod.coverage_badge_color(65.0), "F2C94C")
        self.assertEqual(mod.coverage_badge_color(55.0), "F2994A")
        self.assertEqual(mod.coverage_badge_color(40.0), "EB5757")
        self.assertEqual(mod.coverage_badge_color(None), "828282")

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            cov_xml = tmp / "coverage.xml"
            junit_xml = tmp / "testResults.xml"
            summary_md = tmp / "summary.md"
            badge_dir = tmp / "badges"

            # 8 covered / 10 valid across all production files = 80.0% (includes interactive CLI file)
            cov_xml.write_text(
                """<?xml version="1.0" encoding="UTF-8"?>
<coverage>
  <sources><source>/work/+HERA/</source></sources>
  <packages>
    <package name="HERA">
      <classes>
        <class name="core" filename="calculate_ranking.m">
          <lines>
            <line number="1" hits="1"/><line number="2" hits="1"/>
            <line number="3" hits="1"/><line number="4" hits="1"/>
            <line number="5" hits="1"/><line number="6" hits="1"/>
            <line number="7" hits="1"/><line number="8" hits="1"/>
          </lines>
        </class>
        <class name="menu" filename="+start/MainConfig.m">
          <lines>
            <line number="1" hits="0"/><line number="2" hits="0"/>
          </lines>
        </class>
      </classes>
    </package>
  </packages>
</coverage>
""",
                encoding="utf-8",
            )
            junit_xml.write_text(
                """<?xml version="1.0" encoding="UTF-8"?>
<testsuites>
  <testsuite name="HERA.test.UnitTests" tests="85" failures="0" errors="0" skipped="0" time="42.0"/>
</testsuites>
""",
                encoding="utf-8",
            )

            with contextlib.redirect_stdout(io.StringIO()):
                rc = mod.main(
                    [
                        "--coverage-xml",
                        str(cov_xml),
                        "--junit-xml",
                        str(junit_xml),
                        "--summary-file",
                        str(summary_md),
                        "--badge-dir",
                        str(badge_dir),
                    ]
                )
            self.assertEqual(rc, 0)

            cov_badge = json.loads((badge_dir / "coverage.json").read_text(encoding="utf-8"))
            self.assertEqual(cov_badge["schemaVersion"], 1)
            self.assertEqual(cov_badge["label"], "Coverage")
            self.assertEqual(cov_badge["message"], "80.0%")
            self.assertEqual(cov_badge["color"], "27AE60")
            self.assertEqual(cov_badge["labelColor"], "333333")
            self.assertEqual(cov_badge["style"], "flat-square")
            self.assertIn("xmlns='http://www.w3.org/2000/svg'", cov_badge["logoSvg"])
            self.assertGreaterEqual(cov_badge["cacheSeconds"], 300)

            tests_badge = json.loads((badge_dir / "tests.json").read_text(encoding="utf-8"))
            self.assertEqual(tests_badge["schemaVersion"], 1)
            self.assertEqual(tests_badge["label"], "MATLAB Tests")
            self.assertEqual(tests_badge["message"], "85/85 passing")
            self.assertEqual(tests_badge["color"], "27AE60")
            self.assertEqual(tests_badge["labelColor"], "333333")
            self.assertEqual(tests_badge["namedLogo"], "githubactions")
            self.assertEqual(tests_badge["logoColor"], "FFFFFF")
            self.assertNotIn("isError", tests_badge)

    def test_badge_json_failing_tests_and_missing_reports(self):
        """Verifies failing test suites emit an error badge and missing inputs never write N/A badges."""
        import contextlib
        import io
        import json

        mod = self._load_module()
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            junit_xml = tmp / "testResults.xml"
            badge_dir = tmp / "badges"
            summary_md = tmp / "summary.md"

            junit_xml.write_text(
                """<?xml version="1.0" encoding="UTF-8"?>
<testsuites>
  <testsuite name="HERA.test.UnitTests" tests="10" failures="1" errors="1" skipped="0" time="3.2">
    <testcase classname="HERA.test.UnitTests" name="test_fail"><failure message="boom"/></testcase>
    <testcase classname="HERA.test.UnitTests" name="test_err"><error message="err"/></testcase>
  </testsuite>
</testsuites>
""",
                encoding="utf-8",
            )

            with contextlib.redirect_stdout(io.StringIO()):
                rc = mod.main(
                    [
                        "--coverage-xml",
                        str(tmp / "missing_cov.xml"),
                        "--junit-xml",
                        str(junit_xml),
                        "--summary-file",
                        str(summary_md),
                        "--badge-dir",
                        str(badge_dir),
                    ]
                )
            self.assertEqual(rc, 0)
            self.assertFalse((badge_dir / "coverage.json").exists())
            tests_badge = json.loads((badge_dir / "tests.json").read_text(encoding="utf-8"))
            self.assertEqual(tests_badge["message"], "2/10 failing")
            self.assertEqual(tests_badge["color"], "EB5757")
            self.assertTrue(tests_badge["isError"])


if __name__ == "__main__":
    unittest.main()
