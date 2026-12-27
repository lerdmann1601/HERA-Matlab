"""
Unit and Subprocess Tests for ``.github/scripts/prepare_pypi.py``.

Covers CWD-independent patching, package asset copying, idempotency across
re-runs, deferred bootstrap for CLI helper invocations, eager bootstrap for
regular user scripts, and legacy patched ``__init__.py`` upgrades.

Author: Lukas von Erdmannsdorff
"""

import json
import os
import subprocess
import sys
import tempfile
import textwrap
import unittest
from pathlib import Path

if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))

from _helpers import (
    REPO_ROOT,
    TOP_LEVEL_MOCK_SETUP_PY,
    WARN_RECORDING_MOCK_INIT_PY,
    write_mock_mathworks_dist,
)

PREPARE_PYPI_SCRIPT = str(REPO_ROOT / ".github" / "scripts" / "prepare_pypi.py")


def _run_prepare_pypi(dist: Path, cwd: Path, tag: str) -> subprocess.CompletedProcess:
    """Invoke ``prepare_pypi.py`` in a clean non-Actions environment."""
    env = os.environ.copy()
    env["GITHUB_REF_NAME"] = tag
    env.pop("GITHUB_ACTIONS", None)
    return subprocess.run(
        [sys.executable, PREPARE_PYPI_SCRIPT, str(dist)],
        cwd=cwd,
        env=env,
        capture_output=True,
        text=True,
    )


class TestPreparePyPI(unittest.TestCase):
    """Tests PyPI distribution preparation and ``__init__.py`` bootstrap patching."""

    def test_cwd_independent_patching_and_package_assets(self) -> None:
        """Verifies ``prepare_pypi.py`` runs from an unrelated CWD and copies/patches all assets."""
        with tempfile.TemporaryDirectory() as td:
            dist = Path(td) / "hera_matlab_dist"
            pkg = write_mock_mathworks_dist(dist, crlf_init=True)

            proc = _run_prepare_pypi(dist, Path(td), "v1.4.11")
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
            self.assertIn("_pir = None", init_txt)
            self.assertIn('__version__ = "1.4.11"', init_txt)
            self.assertIn("if _pir is None:", init_txt)
            self.assertIn("HERA_NO_UPDATE_CHECK", init_txt)

    def test_rerun_idempotency_and_top_level_setup_indentation(self) -> None:
        """Verifies repeated runs update ``__version__`` cleanly and preserve zero-indent ``setup(**setup_dict)``."""
        with tempfile.TemporaryDirectory() as td:
            dist = Path(td) / "hera_matlab_dist"
            pkg = write_mock_mathworks_dist(dist, crlf_init=True)

            self.assertEqual(_run_prepare_pypi(dist, Path(td), "v1.4.11").returncode, 0)
            proc2 = _run_prepare_pypi(dist, Path(td), "v1.4.12")
            self.assertEqual(proc2.returncode, 0, msg=proc2.stdout + proc2.stderr)
            self.assertIn('__version__ = "1.4.12"', (pkg / "__init__.py").read_text(encoding="utf-8"))

            # Verify re-run preserves zero-indent top-level setup(**setup_dict) without IndentationError
            (dist / "setup.py").write_text(TOP_LEVEL_MOCK_SETUP_PY, encoding="utf-8")
            for tag in ("v1.5.0", "v1.5.1"):
                p_top = _run_prepare_pypi(dist, Path(td), tag)
                self.assertEqual(p_top.returncode, 0, msg=p_top.stdout + p_top.stderr)
                compile((dist / "setup.py").read_text(encoding="utf-8"), "setup.py", "exec")

    def test_patched_init_defers_bootstrap_for_module_and_console_helpers(self) -> None:
        """Verifies eager ``_PathInitializer()`` is skipped for ``-m hera_matlab.launcher`` and ``hera-python``."""
        with tempfile.TemporaryDirectory() as td:
            dist = Path(td) / "hera_matlab_dist"
            write_mock_mathworks_dist(
                dist,
                init_content=WARN_RECORDING_MOCK_INIT_PY,
                setup_content=TOP_LEVEL_MOCK_SETUP_PY,
            )
            prep = _run_prepare_pypi(dist, Path(td), "v1.5.0")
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

    def test_patched_init_bootstraps_eagerly_for_regular_user_scripts(self) -> None:
        """Verifies user scripts passing ``-m hera_matlab.launcher`` as downstream args still bootstrap eagerly."""
        with tempfile.TemporaryDirectory() as td:
            dist = Path(td) / "hera_matlab_dist"
            write_mock_mathworks_dist(
                dist,
                init_content=WARN_RECORDING_MOCK_INIT_PY,
                setup_content=TOP_LEVEL_MOCK_SETUP_PY,
            )
            prep = _run_prepare_pypi(dist, Path(td), "v1.5.0")
            self.assertEqual(prep.returncode, 0, msg=prep.stdout + prep.stderr)

            run_env = os.environ.copy()
            run_env["PYTHONPATH"] = str(dist)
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

    def test_prepare_pypi_upgrades_legacy_patched_init(self) -> None:
        """Verifies re-running ``prepare_pypi.py`` upgrades a legacy patched ``__init__.py`` cleanly."""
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
        with tempfile.TemporaryDirectory() as td:
            dist = Path(td) / "hera_matlab_dist"
            pkg = write_mock_mathworks_dist(
                dist,
                init_content=legacy_init,
                setup_content=TOP_LEVEL_MOCK_SETUP_PY,
            )
            prep_up = _run_prepare_pypi(dist, Path(td), "v1.5.1")
            self.assertEqual(prep_up.returncode, 0, msg=prep_up.stdout + prep_up.stderr)
            upgraded_txt = (pkg / "__init__.py").read_text(encoding="utf-8")
            self.assertIn("_is_cli_helper_invocation", upgraded_txt)
            self.assertIn("_ensure_runtime_initialized()", upgraded_txt)
            self.assertIn('__version__ = "1.5.1"', upgraded_txt)
            compile(upgraded_txt, "__init__.py", "exec")


if __name__ == "__main__":
    unittest.main()
