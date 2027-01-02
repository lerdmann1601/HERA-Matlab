"""
Unit Tests for HERA Python ``runtime_wrapper.HeraSmartWrapper``.

Covers bidirectional NumPy/Pandas/Path/None marshaling, complex-array rejection,
``prepare_data`` and ``aggregate_tasks`` conversion, and MATLAB SDK diary log backfill behavior.

Author: Lukas von Erdmannsdorff
"""

import contextlib
import importlib
import io
import json
import os
import sys
import tempfile
import types
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))

from _helpers import FakeMatlabDouble


class _RuntimeWrapperTestBase(unittest.TestCase):
    """Base test case installing the ``matlab.double`` mock before importing ``runtime_wrapper``."""

    def setUp(self) -> None:
        """Install ``FakeMatlabDouble`` as ``sys.modules['matlab'].double`` and reload wrapper."""
        fake_matlab = types.ModuleType("matlab")
        fake_matlab.double = FakeMatlabDouble
        self._orig_matlab = sys.modules.get("matlab")
        sys.modules["matlab"] = fake_matlab
        import runtime_wrapper

        importlib.reload(runtime_wrapper)
        self.rw = runtime_wrapper

    def tearDown(self) -> None:
        """Restore the previous ``sys.modules['matlab']`` entry."""
        if self._orig_matlab is None:
            sys.modules.pop("matlab", None)
        else:
            sys.modules["matlab"] = self._orig_matlab


class TestRuntimeWrapperMarshaling(_RuntimeWrapperTestBase):
    """Tests argument marshaling and return-value conversion in ``HeraSmartWrapper``."""

    def test_numeric_lists_paths_none_scalars_and_custom_data(self) -> None:
        """Verifies marshaling of NumPy, Pandas, Path, None, tuples, and context-manager cleanup."""
        captured = {}

        class _FakeHera:
            terminated = False

            def run_ranking(self, cfg, **kwargs):
                captured["cfg"] = cfg
                captured["kwargs"] = kwargs
                return {"final_rank": FakeMatlabDouble([[1.0], [2.0]])}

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
        self.assertIsInstance(sent["custom_data"][0], FakeMatlabDouble)
        self.assertIsInstance(sent["custom_data"][1], FakeMatlabDouble)
        self.assertTrue(np.isnan(np.array(sent["custom_data"][1])[1, 0]))
        # Numeric lists converted to matlab.double; mixed lists with None keep cell-array list with empty matlab.double
        self.assertIsInstance(sent["alphas"], FakeMatlabDouble)
        self.assertIsInstance(sent["selected_permutations"], FakeMatlabDouble)
        self.assertIsInstance(sent["tuple_pair"], FakeMatlabDouble)
        self.assertIsInstance(sent["fixed_rel_thresh"], FakeMatlabDouble)
        self.assertIsInstance(sent["fixed_d_thresh"], list)
        self.assertEqual(sent["fixed_d_thresh"][0], 0.2)
        self.assertIsInstance(sent["fixed_d_thresh"][1], FakeMatlabDouble)
        self.assertEqual(np.array(sent["fixed_d_thresh"][1]).size, 0)
        self.assertIs(sent["fixed_rel_sem_cap"], True)
        # String lists stay list
        self.assertEqual(sent["metric_names"], ["M1", "M2"])
        # Path -> str, None -> empty matlab.double, NumPy scalar -> native int
        self.assertEqual(sent["output_dir"], "/tmp/hera_test_out")
        self.assertIsInstance(sent["manual_B_thr"], FakeMatlabDouble)
        self.assertEqual(np.array(sent["manual_B_thr"]).size, 0)
        self.assertIs(type(sent["seed"]), int)
        # MATLAB return converted back to NumPy
        self.assertIsInstance(res["final_rank"], np.ndarray)
        self.assertEqual(captured["start_args"], ("configFile", "/tmp/c.json"))

    def test_complex_array_rejected(self) -> None:
        """Verifies complex NumPy arrays, Python scalars, and Pandas objects fail fast with ``TypeError``."""

        class _Dummy:
            def run_ranking(self, cfg, **kwargs):
                return cfg

        hera = self.rw.HeraSmartWrapper(_Dummy())
        for bad_payload in (
            {"custom_data": [np.array([[1 + 2j, 3 + 4j]])]},
            {"seed": 1 + 2j},
            {"custom_data": [pd.DataFrame({"A": [1 + 2j, 3 + 0j], "B": [4.0, 5.0]})]},
            {"alphas": pd.Series([0.05 + 1j, 0.01])},
            {"alphas": pd.Index([0.05 + 1j, 0.01])},
        ):
            with self.subTest(payload=list(bad_payload.keys())):
                with self.assertRaises(TypeError):
                    hera.run_ranking(bad_payload)

    def test_prepare_data_marshaling_and_return_conversion(self) -> None:
        """Verifies ``prepare_data`` marshals NumPy/Pandas/Path/None inputs and converts outputs back to NumPy."""
        captured = {}

        class _PrepDummy:
            def prepare_data(self, cfg, **kwargs):
                captured["cfg"] = cfg
                captured["kwargs"] = kwargs
                return {
                    "composite_matrix": FakeMatlabDouble([[1.2, 0.9, 0.7], [1.1, 0.95, 0.75]]),
                    "diagnostics": {
                        "spearman_corr": FakeMatlabDouble([[1.0, 0.5], [0.5, 1.0]]),
                        "collinearity_threshold": 0.90,
                    },
                    "output_files": {"data_file": "/tmp/out/Composite.csv"},
                }

        hera = self.rw.HeraSmartWrapper(_PrepDummy())

        # 1. Dict input with NumPy, Pandas (numeric DataFrame, string Series, Index), Path, None sentinel
        m1 = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]], dtype=np.float64)
        m2 = pd.DataFrame([[6.0, 5.0, 4.0], [3.0, 2.0, 1.0]])
        out_cap = io.StringIO()
        err_cap = io.StringIO()
        with contextlib.redirect_stdout(out_cap), contextlib.redirect_stderr(err_cap):
            res = hera.prepare_data(
                {
                    "custom_data": [m1, m2],
                    "metric_names": np.array(["Acc", "Latency"]),
                    "dataset_names": pd.Index(["A", "B", "C"]),
                    "subject_ids": pd.Series(["001", "002"]),
                    "directions": [1, -1],
                    "min_valid_metrics": None,
                    "collinearity_threshold": 0.90,
                    "output_dir": Path("/tmp/hera_prep_out"),
                }
            )
        sent = captured["cfg"]
        self.assertIsInstance(sent["custom_data"], list)
        self.assertIsInstance(sent["custom_data"][0], FakeMatlabDouble)
        self.assertIsInstance(sent["custom_data"][1], FakeMatlabDouble)
        self.assertEqual(sent["metric_names"], ["Acc", "Latency"])
        self.assertEqual(sent["dataset_names"], ["A", "B", "C"])
        self.assertEqual(sent["subject_ids"], ["001", "002"])
        self.assertIsInstance(sent["directions"], FakeMatlabDouble)
        self.assertIsInstance(sent["min_valid_metrics"], FakeMatlabDouble)
        self.assertEqual(np.array(sent["min_valid_metrics"]).size, 0)
        self.assertEqual(sent["output_dir"], "/tmp/hera_prep_out")
        self.assertIsInstance(res["composite_matrix"], np.ndarray)
        self.assertIsInstance(res["diagnostics"]["spearman_corr"], np.ndarray)
        self.assertIsInstance(captured["kwargs"]["stdout"], io.StringIO)
        self.assertIsInstance(captured["kwargs"]["stderr"], io.StringIO)

        # 2. Path input to JSON config file is normalized to str; explicit stdout/stderr/nargout=0 work
        custom_out = io.StringIO()
        custom_err = io.StringIO()
        hera.prepare_data(Path("~/prepare_config.json"), nargout=0, stdout=custom_out, stderr=custom_err)
        self.assertEqual(captured["cfg"], str(Path("~/prepare_config.json").expanduser()))
        self.assertIs(captured["kwargs"]["stdout"], custom_out)
        self.assertIs(captured["kwargs"]["stderr"], custom_err)

        # 3. _extract_output_dir_from_config_file expands '~' paths cleanly
        with tempfile.TemporaryDirectory() as td:
            cfg_tilde = Path(td) / "tilde_cfg.json"
            cfg_tilde.write_text(json.dumps({"userInput": {"output_dir": "~/hera_tilde_test"}}), encoding="utf-8")
            extracted = self.rw._extract_output_dir_from_config_file(str(cfg_tilde))
            self.assertEqual(extracted, Path("~/hera_tilde_test").expanduser())

    def test_aggregate_tasks_marshaling_complex_guard_and_return_conversion(self) -> None:
        """Verifies ``aggregate_tasks`` marshals tasks/NumPy/Pandas/Path/None inputs, rejects complex, and converts outputs."""
        captured = {}

        class _MtDummy:
            def aggregate_tasks(self, cfg, **kwargs):
                captured["cfg"] = cfg
                captured["kwargs"] = kwargs
                return {
                    "final_rank": FakeMatlabDouble([[1.0], [2.0], [3.0]]),
                    "dominance_matrix": FakeMatlabDouble([[np.nan, 0.99, 1.0], [0.01, np.nan, 0.95], [0.0, 0.05, np.nan]]),
                    "summary": [
                        {"Rank": 1.0, "Model": "A", "Score": 1.0},
                        {"Rank": 2.0, "Model": "B", "Score": 0.0},
                        {"Rank": 3.0, "Model": "C", "Score": -1.0},
                    ],
                    "tasks": [
                        {"Task_Index": 1.0, "Task_Name": "T1", "Resolution_Rate": 0.9},
                        {"Task_Index": 2.0, "Task_Name": "T2", "Resolution_Rate": 0.8},
                    ],
                    "meta": {"scope": "fixed_tasks", "timestamp": "20261230_120000"},
                    "output_files": {"summary_csv": "/tmp/mt/Output/multitask_summary_20261230_120000.csv"},
                }

        hera = self.rw.HeraSmartWrapper(_MtDummy())
        boot_t1 = np.array([[1.0, 1.0], [2.0, 2.0], [3.0, 3.0]], dtype=np.float64)
        sig_mat = np.array([[0, 1, 1], [0, 0, 1], [0, 0, 0]], dtype=np.float64)
        sig_bool = np.array([[False, True, True], [False, False, True], [False, False, False]], dtype=bool)
        raw_df = pd.DataFrame({"A": [1.0, 2.0], "B": [3.0, 4.0], "C": [5.0, 6.0]})

        # Verify bool ndarrays marshal via matlab.logical when available (run_ranking -> aggregate_tasks round-trip)
        class _FakeMatlabLogical:
            def __init__(self, values) -> None:
                self.values = values

        self.rw.matlab.logical = _FakeMatlabLogical

        cfg = {
            "mode": "soft_veto",
            "B_agg": np.int64(500),
            "output_dir": Path("/tmp/hera_mt_out"),
            "tasks": [
                {
                    "name": "T1",
                    "method_names": pd.Index(["A", "B", "C"]),
                    "weak_rank": [1.0, 2.0, 3.0],
                    "final_bootstrap_weak_ranks": boot_t1,
                    "all_sig_matrices": [sig_mat, sig_bool],
                },
                {
                    "name": "T2",
                    "custom_data": [raw_df],
                    "result_path": Path("/tmp/runs/T2/Ranking_20261230_110000"),
                    "manual_B_rank": None,
                },
            ],
        }
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            res = hera.aggregate_tasks(cfg, nargout=1)

        sent = captured["cfg"]
        self.assertIs(type(sent["B_agg"]), int)
        self.assertEqual(sent["output_dir"], "/tmp/hera_mt_out")
        self.assertIsInstance(sent["tasks"], list)
        self.assertEqual(len(sent["tasks"]), 2)
        self.assertEqual(sent["tasks"][0]["method_names"], ["A", "B", "C"])
        self.assertIsInstance(sent["tasks"][0]["weak_rank"], FakeMatlabDouble)
        self.assertIsInstance(sent["tasks"][0]["final_bootstrap_weak_ranks"], FakeMatlabDouble)
        self.assertIsInstance(sent["tasks"][0]["all_sig_matrices"], list)
        self.assertIsInstance(sent["tasks"][0]["all_sig_matrices"][0], FakeMatlabDouble)
        self.assertIsInstance(sent["tasks"][0]["all_sig_matrices"][1], _FakeMatlabLogical)
        self.assertEqual(sent["tasks"][0]["all_sig_matrices"][1].values, sig_bool.tolist())
        self.assertIsInstance(sent["tasks"][1]["custom_data"][0], FakeMatlabDouble)
        self.assertEqual(sent["tasks"][1]["result_path"], "/tmp/runs/T2/Ranking_20261230_110000")
        self.assertIsInstance(sent["tasks"][1]["manual_B_rank"], FakeMatlabDouble)
        self.assertEqual(np.array(sent["tasks"][1]["manual_B_rank"]).size, 0)
        self.assertIsInstance(res["final_rank"], np.ndarray)
        self.assertIsInstance(res["dominance_matrix"], np.ndarray)
        self.assertEqual(res["summary"][0]["Model"], "A")
        self.assertIsInstance(captured["kwargs"]["stdout"], io.StringIO)
        self.assertIsInstance(captured["kwargs"]["stderr"], io.StringIO)

        # JSON Path normalization + explicit stdout/stderr/background bypass
        custom_out = io.StringIO()
        custom_err = io.StringIO()
        hera.aggregate_tasks(Path("~/mt_cfg.json"), nargout=0, stdout=custom_out, stderr=custom_err)
        self.assertEqual(captured["cfg"], str(Path("~/mt_cfg.json").expanduser()))
        self.assertIs(captured["kwargs"]["stdout"], custom_out)
        self.assertIs(captured["kwargs"]["stderr"], custom_err)

        hera.aggregate_tasks({"mode": "additive", "tasks": []}, background=True)
        self.assertNotIn("stdout", captured["kwargs"])
        self.assertNotIn("stderr", captured["kwargs"])

        # Complex numeric inputs inside nested tasks must fail fast with TypeError
        with self.assertRaises(TypeError):
            hera.aggregate_tasks({"tasks": [{"weak_rank": np.array([1 + 1j, 2.0])}]})

        # _extract_output_dir_from_config_file supports both "multitaskConfig" and "multitask" wrappers
        with tempfile.TemporaryDirectory() as td:
            for key_name in ("multitaskConfig", "multitask"):
                p = Path(td) / f"{key_name}.json"
                p.write_text(json.dumps({key_name: {"output_dir": f"~/mt_{key_name}"}}), encoding="utf-8")
                self.assertEqual(
                    self.rw._extract_output_dir_from_config_file(str(p)),
                    Path(f"~/mt_{key_name}").expanduser(),
                )

    def test_multitask_python_wrapper_interactive_guards_declared(self) -> None:
        """Verifies compiled MATLAB Python wrappers enforce InteractiveNotSupported for multitask."""
        repo_root = Path(__file__).resolve().parents[2]
        agg_wrapper = (repo_root / "deploy" / "wrappers" / "aggregate_tasks.m").read_text(encoding="utf-8")
        start_wrapper = (repo_root / "deploy" / "wrappers" / "start_ranking.m").read_text(encoding="utf-8")
        build_py = (repo_root / "deploy" / "build_hera_python.m").read_text(encoding="utf-8")
        self.assertIn("HERA:PythonWrapper:InteractiveNotSupported", agg_wrapper)
        self.assertIn("sanitize_for_python", agg_wrapper)
        self.assertIn("strcmpi(key_str, 'multitask')", start_wrapper)
        self.assertIn("HERA:PythonWrapper:InteractiveNotSupported", start_wrapper)
        self.assertIn("'aggregate_tasks.m'", build_py)


class _DiaryMockHera:
    """Mock MATLAB SDK handle simulating diary file creation and stdout streaming."""

    def __init__(self, base: Path, seen_kwargs: dict) -> None:
        """Initialize the mock handle rooted at ``base``.

        Args:
            base: Temporary directory holding mock run/report folders.
            seen_kwargs: Mutable dict capturing forwarded keyword arguments.
        """
        self.base = base
        self.seen_kwargs = seen_kwargs

    def run_ranking(self, cfg, **kwargs):
        """Simulate ``run_ranking`` under normal, non-empty, abort, and noop cases."""
        self.seen_kwargs["run"] = dict(kwargs)
        out_stream = kwargs.get("stdout")
        mode = cfg.get("test_case")
        if mode == "normal":
            run_dir = Path(cfg["output_dir"]) / "Ranking_20261214_120000"
            run_dir.mkdir(parents=True)
            (run_dir / "Ranking_20261214_120000.txt").touch()
            assert isinstance(out_stream, io.StringIO)
            out_stream.write("Ranking is starting...\r\nTotal execution time: 0.50 s\r\n")
            # Real export_results.m returns base_name with the "Ranking_" prefix
            return {"meta": {"timestamp": "Ranking_20261214_120000"}, "final_rank": FakeMatlabDouble([[1.0]])}
        if mode == "non_empty":
            run_dir = Path(cfg["output_dir"]) / "Ranking_20261214_120001"
            run_dir.mkdir(parents=True)
            (run_dir / "Ranking_20261214_120001.txt").write_text("EXISTING_DIARY", encoding="utf-8")
            out_stream.write("SHOULD_NOT_OVERWRITE\n")
            return {"meta": {"timestamp": "20261214_120001"}}
        if mode == "abort":
            run_dir = Path(cfg["output_dir"]) / "Ranking_20261214_120002"
            run_dir.mkdir(parents=True)
            (run_dir / "Ranking_20261214_120002.txt").touch()
            out_stream.write("Partial header before abort\n")
            raise RuntimeError("mock matlab abort")
        if mode == "with_stderr":
            run_dir = Path(cfg["output_dir"]) / "Ranking_20261214_120007"
            run_dir.mkdir(parents=True)
            (run_dir / "Ranking_20261214_120007.txt").touch()
            out_stream.write("Ranking completed.\n")
            err_stream = kwargs.get("stderr")
            assert isinstance(err_stream, io.StringIO)
            err_stream.write("Warning: Low data completeness.\r\n")
            return {"meta": {"timestamp": "Ranking_20261214_120007"}}
        return {"ok": True}

    def start_ranking(self, *args, **kwargs):
        """Simulate ``start_ranking`` modes emitting validation, convergence, and batch diary files."""
        self.seen_kwargs["start"] = dict(kwargs)
        out_stream = kwargs.get("stdout")
        if args and args[0] == "runtest":
            val_log = self.base / "HERA_Validation_20261214_120003.txt"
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
            rep_dir = self.base / "Robustness_Report_20261214_120004"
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
        elif args and args[0] == "multitask":
            cfg_data = json.loads(Path(args[1]).read_text(encoding="utf-8"))
            mt_sec = cfg_data.get("multitaskConfig", cfg_data)
            mt_dir = Path(mt_sec["output_dir"]) / "MultiTask_20261214_120010_1"
            mt_dir.mkdir(parents=True)
            (mt_dir / "MultiTask_20261214_120010_1.txt").touch()
            out_stream.write(f'Multi-task aggregation finished.\nAll outputs successfully saved in: "{mt_dir}"\n')

    def aggregate_tasks(self, cfg, **kwargs):
        """Simulate ``aggregate_tasks`` under normal, non-empty, and early-abort cases."""
        self.seen_kwargs["aggregate_tasks"] = dict(kwargs)
        out_stream = kwargs.get("stdout")
        if isinstance(cfg, str):
            cfg_data = json.loads(Path(cfg).read_text(encoding="utf-8"))
            mt_sec = cfg_data.get("multitaskConfig", cfg_data)
            mt_dir = Path(mt_sec["output_dir"]) / "MultiTask_20261214_120011"
            mt_dir.mkdir(parents=True)
            log_path = mt_dir / "MultiTask_20261214_120011.txt"
            log_path.touch()
            out_stream.write(f'Multi-task JSON run finished.\r\nAll outputs successfully saved in: "{mt_dir}"\r\n')
            return {"meta": {"scope": "fixed_tasks", "timestamp": "20261214_120011", "output_dir": str(mt_dir)}}
        mode = cfg.get("test_case")
        if mode == "normal":
            mt_dir = Path(cfg["output_dir"]) / "MultiTask_20261214_120012"
            mt_dir.mkdir(parents=True)
            log_path = mt_dir / "MultiTask_20261214_120012.txt"
            log_path.touch()
            out_stream.write("Starting HERA Multi-Task Aggregation...\r\nTotal multi-task execution time: 0 min 1.25 s\r\n")
            return {
                "meta": {"scope": "fixed_tasks", "timestamp": "20261214_120012", "output_dir": str(mt_dir)},
                "output_files": {"log_file": str(log_path)},
            }
        if mode == "non_empty":
            mt_dir = Path(cfg["output_dir"]) / "MultiTask_20261214_120013"
            mt_dir.mkdir(parents=True)
            log_path = mt_dir / "MultiTask_20261214_120013.txt"
            log_path.write_text("EXISTING_MT_DIARY", encoding="utf-8")
            out_stream.write("SHOULD_NOT_OVERWRITE_MT\n")
            return {
                "meta": {"scope": "fixed_tasks", "timestamp": "20261214_120013", "output_dir": str(mt_dir)},
                "output_files": {"log_file": str(log_path)},
            }
        if mode == "abort":
            mt_dir = Path(cfg["output_dir"]) / "MultiTask_20261214_120014"
            mt_dir.mkdir(parents=True)
            (mt_dir / "MultiTask_20261214_120014.txt").touch()
            out_stream.write("Partial multi-task log before abort\n")
            raise RuntimeError("mock multitask abort")
        if mode == "stderr_only":
            mt_dir = Path(cfg["output_dir"]) / "MultiTask_20261214_120015"
            mt_dir.mkdir(parents=True)
            log_path = mt_dir / "MultiTask_20261214_120015.txt"
            log_path.touch()
            err_stream = kwargs.get("stderr")
            assert isinstance(err_stream, io.StringIO)
            err_stream.write("Warning: Low-resolution task detected.\n")
            return {
                "meta": {"scope": "fixed_tasks", "timestamp": "20261214_120015", "output_dir": str(mt_dir)},
                "output_files": {"log_file": str(log_path)},
            }
        if mode == "e2e_abort_with_task_logs":
            mt_dir = Path(cfg["output_dir"]) / "MultiTask_20261214_120016"
            t1_dir = mt_dir / "Tasks" / "Organ_Liver" / "Ranking_20261214_120016"
            t2_dir = mt_dir / "Tasks" / "Organ_Brain"
            t1_dir.mkdir(parents=True)
            t2_dir.mkdir(parents=True)
            (t1_dir / "Ranking_20261214_120016.txt").write_text("TASK_1_ISOLATED_LOG\n", encoding="utf-8")
            (t2_dir / "Ranking_Error_20261214_120016.txt").write_text("[HERA:InvalidRankingMode]\n", encoding="utf-8")
            (mt_dir / "MultiTask_20261214_120016.txt").touch()
            # Also plant a decoy newly created 0-byte Ranking_* in base to verify MultiTask priority
            decoy_dir = Path(cfg["output_dir"]) / "Ranking_20261214_120016"
            decoy_dir.mkdir(parents=True)
            (decoy_dir / "Ranking_20261214_120016.txt").touch()
            out_stream.write(
                " -> Running Task 1/2: Organ_Liver...\n"
                " <- Finished Task 1/2: Organ_Liver.\n"
                " -> Running Task 2/2: Organ_Brain...\n"
                "[HERA:MultiTask:TaskFailed] Layer-1 execution failed for task \"Organ_Brain\"\n"
            )
            err_stream = kwargs.get("stderr")
            assert isinstance(err_stream, io.StringIO)
            err_stream.write("Warning: Task 2 aborted.\n")
            raise RuntimeError("mock multitask task2 abort")
        return {"ok": True}


class TestRuntimeWrapperDiaryBackfill(_RuntimeWrapperTestBase):
    """Tests Python-SDK diary log backfill and explicit stdout/background opt-out."""

    def setUp(self) -> None:
        """Create an isolated temporary directory with a stale 0-byte diary file."""
        super().setUp()
        self._tmpdir = tempfile.TemporaryDirectory()
        self.base = Path(self._tmpdir.name)
        stale_dir = self.base / "Ranking_20250101_000000"
        stale_dir.mkdir()
        self.stale_log = stale_dir / "Ranking_20250101_000000.txt"
        self.stale_log.touch()
        old_ts = 1700000000.0
        os.utime(self.stale_log, (old_ts, old_ts))
        self.seen_kwargs: dict = {}
        self.hera = self.rw.HeraSmartWrapper(_DiaryMockHera(self.base, self.seen_kwargs))

    def tearDown(self) -> None:
        """Clean up temporary diary fixture directory and restore ``matlab`` mock."""
        self._tmpdir.cleanup()
        super().tearDown()

    def test_run_ranking_mirrors_stdout_and_backfills_empty_log(self) -> None:
        """Verifies normal ``run_ranking`` mirrors to ``sys.stdout`` and LF-normalizes backfilled diary."""
        console_cap = io.StringIO()
        with contextlib.redirect_stdout(console_cap):
            self.hera.run_ranking({"test_case": "normal", "output_dir": str(self.base)}, nargout=1)
        self.assertIn("Total execution time", console_cap.getvalue())
        normal_log = (self.base / "Ranking_20261214_120000" / "Ranking_20261214_120000.txt").read_text(encoding="utf-8")
        self.assertEqual(normal_log, "Ranking is starting...\nTotal execution time: 0.50 s\n")

    def test_existing_non_empty_diary_is_never_overwritten(self) -> None:
        """Verifies pre-existing non-empty diary files are left untouched."""
        with contextlib.redirect_stdout(io.StringIO()):
            self.hera.run_ranking({"test_case": "non_empty", "output_dir": str(self.base)}, nargout=1)
        self.assertEqual(
            (self.base / "Ranking_20261214_120001" / "Ranking_20261214_120001.txt").read_text(encoding="utf-8"),
            "EXISTING_DIARY",
        )

    def test_early_abort_backfills_new_log_without_touching_stale_logs(self) -> None:
        """Verifies early aborts backfill newly created 0-byte logs while preserving stale 0-byte logs."""
        with contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(RuntimeError, "mock matlab abort"):
                self.hera.run_ranking({"test_case": "abort", "output_dir": str(self.base)}, nargout=1)
        self.assertEqual(
            (self.base / "Ranking_20261214_120002" / "Ranking_20261214_120002.txt").read_text(encoding="utf-8"),
            "Partial header before abort\n",
        )
        self.assertEqual(self.stale_log.stat().st_size, 0, "Stale 0-byte log from earlier run must not be modified")

    def test_start_ranking_modes_backfill_validation_convergence_and_batch_logs(self) -> None:
        """Verifies ``runtest`` (nested parens), ``convergence`` (complete & abort), and ``configFile`` (_1 suffix)."""
        conv_auto_dir = self.base / "conv_auto"
        conv_auto_dir.mkdir()
        conv_cfg_json = self.base / "conv_cfg.json"
        conv_cfg_json.write_text(json.dumps({"output_dir": str(conv_auto_dir)}), encoding="utf-8")
        with contextlib.redirect_stdout(io.StringIO()):
            self.hera.start_ranking("runtest", "true", nargout=0)
            self.hera.start_ranking("convergence", "true", nargout=0)
            with self.assertRaisesRegex(RuntimeError, "mock convergence abort"):
                self.hera.start_ranking("convergence", conv_cfg_json, nargout=0)
            cfg_json = self.base / "cfg.json"
            cfg_json.write_text(json.dumps({"userInput": {"output_dir": str(self.base)}}), encoding="utf-8")
            self.hera.start_ranking("configFile", cfg_json, nargout=0)

        self.assertIn("All unit tests completed.", (self.base / "HERA_Validation_20261214_120003.txt").read_text(encoding="utf-8"))
        self.assertIn(
            "Study Completed",
            (self.base / "Robustness_Report_20261214_120004" / "conv_log_20261214_120004.txt").read_text(encoding="utf-8"),
        )
        self.assertIn(
            "Partial convergence output before abort",
            (conv_auto_dir / "Robustness_Report_20261214_120006" / "conv_log_20261214_120006.txt").read_text(encoding="utf-8"),
        )
        self.assertIn(
            "Ranking finished.",
            (self.base / "Ranking_20261214_120005_1" / "Ranking_20261214_120005_1.txt").read_text(encoding="utf-8"),
        )
        # Whitespace-padded JSON paths in prepare/convergence must still resolve output_dir cleanly
        self.assertIn(conv_auto_dir, self.rw._collect_base_dirs_from_start_args(("prepare", f"  {conv_cfg_json}  ")))

    def test_explicit_stdout_and_background_options_bypass_capture(self) -> None:
        """Verifies explicit ``stdout=...``/``stderr=...``, ``None``, and ``background=True`` pass through untouched."""
        custom_buf = io.StringIO()
        custom_err = io.StringIO()
        self.hera.run_ranking({"test_case": "noop"}, stdout=custom_buf, stderr=custom_err)
        self.assertIs(self.seen_kwargs["run"]["stdout"], custom_buf)
        self.assertIs(self.seen_kwargs["run"]["stderr"], custom_err)

        self.hera.run_ranking({"test_case": "noop"}, stdout=None, stderr=None)
        self.assertIsNone(self.seen_kwargs["run"]["stdout"])
        self.assertIsNone(self.seen_kwargs["run"]["stderr"])

        self.hera.run_ranking({"test_case": "noop"}, background=True)
        self.assertNotIn("stdout", self.seen_kwargs["run"])
        self.assertNotIn("stderr", self.seen_kwargs["run"])

        self.hera.start_ranking("noop", background=True)
        self.assertNotIn("stdout", self.seen_kwargs["start"])
        self.assertNotIn("stderr", self.seen_kwargs["start"])

    def test_aggregate_tasks_and_start_multitask_diary_backfill(self) -> None:
        """Verifies ``MultiTask_*.txt`` diary backfill for ``aggregate_tasks`` and ``start_ranking('multitask', ...)``."""
        mt_cfg_json = self.base / "mt_cfg.json"
        mt_cfg_json.write_text(json.dumps({"multitaskConfig": {"output_dir": str(self.base)}}), encoding="utf-8")

        # 1. Dict call normal backfill + LF normalization
        console_cap = io.StringIO()
        with contextlib.redirect_stdout(console_cap):
            self.hera.aggregate_tasks({"test_case": "normal", "output_dir": str(self.base)}, nargout=1)
        self.assertIn("Total multi-task execution time", console_cap.getvalue())
        self.assertEqual(
            (self.base / "MultiTask_20261214_120012" / "MultiTask_20261214_120012.txt").read_text(encoding="utf-8"),
            "Starting HERA Multi-Task Aggregation...\nTotal multi-task execution time: 0 min 1.25 s\n",
        )

        # 2. Existing non-empty MultiTask diary is never overwritten
        with contextlib.redirect_stdout(io.StringIO()):
            self.hera.aggregate_tasks({"test_case": "non_empty", "output_dir": str(self.base)}, nargout=1)
        self.assertEqual(
            (self.base / "MultiTask_20261214_120013" / "MultiTask_20261214_120013.txt").read_text(encoding="utf-8"),
            "EXISTING_MT_DIARY",
        )

        # 3. Early abort backfills newly created 0-byte MultiTask diary without touching stale logs
        with contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(RuntimeError, "mock multitask abort"):
                self.hera.aggregate_tasks({"test_case": "abort", "output_dir": str(self.base)}, nargout=1)
        self.assertEqual(
            (self.base / "MultiTask_20261214_120014" / "MultiTask_20261214_120014.txt").read_text(encoding="utf-8"),
            "Partial multi-task log before abort\n",
        )
        self.assertEqual(self.stale_log.stat().st_size, 0)

        # 4. JSON Path call on aggregate_tasks and start_ranking('multitask', json) both backfill cleanly
        with contextlib.redirect_stdout(io.StringIO()):
            self.hera.aggregate_tasks(mt_cfg_json, nargout=1)
            self.hera.start_ranking("multitask", mt_cfg_json, nargout=0)
        self.assertIn(
            "Multi-task JSON run finished.",
            (self.base / "MultiTask_20261214_120011" / "MultiTask_20261214_120011.txt").read_text(encoding="utf-8"),
        )
        self.assertIn(
            "Multi-task aggregation finished.",
            (self.base / "MultiTask_20261214_120010_1" / "MultiTask_20261214_120010_1.txt").read_text(encoding="utf-8"),
        )
        self.assertIn(self.base, self.rw._collect_base_dirs_from_start_args(("multitask", f"  {mt_cfg_json}  ")))

    def test_stderr_backfill_and_multitask_task_log_isolation_on_abort(self) -> None:
        """Verifies MATLAB ``stderr`` warnings are backfilled and MultiTask aborts prioritize ``MultiTask_*.txt``."""
        # 1. Combined stdout + stderr backfill on run_ranking
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            self.hera.run_ranking({"test_case": "with_stderr", "output_dir": str(self.base)}, nargout=1)
        log_stderr = (self.base / "Ranking_20261214_120007" / "Ranking_20261214_120007.txt").read_text(encoding="utf-8")
        self.assertEqual(log_stderr, "Ranking completed.\n\n--- MATLAB stderr ---\nWarning: Low data completeness.\n")

        # 2. stderr-only backfill (empty stdout, e.g. quiet_mode=True with MATLAB warning)
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            self.hera.aggregate_tasks({"test_case": "stderr_only", "output_dir": str(self.base)}, nargout=1)
        log_stderr_only = (self.base / "MultiTask_20261214_120015" / "MultiTask_20261214_120015.txt").read_text(
            encoding="utf-8"
        )
        self.assertEqual(log_stderr_only, "--- MATLAB stderr ---\nWarning: Low-resolution task detected.\n")

        # 3. End-to-end abort: isolated task logs stay untouched and MultiTask_*.txt is prioritized over Ranking_*.txt
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaisesRegex(RuntimeError, "mock multitask task2 abort"):
                self.hera.aggregate_tasks(
                    {"test_case": "e2e_abort_with_task_logs", "output_dir": str(self.base)}, nargout=1
                )
        mt_dir = self.base / "MultiTask_20261214_120016"
        mt_log = (mt_dir / "MultiTask_20261214_120016.txt").read_text(encoding="utf-8")
        self.assertIn("HERA:MultiTask:TaskFailed", mt_log)
        self.assertIn("--- MATLAB stderr ---\nWarning: Task 2 aborted.\n", mt_log)
        self.assertEqual(
            (mt_dir / "Tasks" / "Organ_Liver" / "Ranking_20261214_120016" / "Ranking_20261214_120016.txt").read_text(
                encoding="utf-8"
            ),
            "TASK_1_ISOLATED_LOG\n",
        )
        self.assertEqual((self.base / "Ranking_20261214_120016" / "Ranking_20261214_120016.txt").stat().st_size, 0)


if __name__ == "__main__":
    unittest.main()
