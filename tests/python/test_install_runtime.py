"""
Unit and Subprocess Tests for the MATLAB Runtime Health Checker (``install_runtime.py``).

Verifies standard runtime path coverage, ``HERA_MATLAB_RUNTIME`` subpath normalization,
and end-to-end runtime detection parity with ``launcher.py``.

Author: Lukas von Erdmannsdorff
"""

import os
import platform
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))

from _helpers import REPO_ROOT


class TestInstallRuntime(unittest.TestCase):
    """Tests ``install_runtime`` standard paths, override resolution, and CLI execution."""

    def test_standard_runtime_dirs_and_override_normalization(self) -> None:
        """Verifies ``v252``/``R2025b`` standard paths and subpath normalization without stripping parent ``runtime``."""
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

    def test_end_to_end_runtime_detection_via_env_override(self) -> None:
        """Verifies ``install_runtime.py`` succeeds when runtime is only reachable via ``HERA_MATLAB_RUNTIME``."""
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
            self.skipTest(f"Unsupported host platform/architecture: {system}/{machine}")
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


if __name__ == "__main__":
    unittest.main()
