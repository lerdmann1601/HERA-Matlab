"""
Unit and Subprocess Integration Tests for the Cross-Platform ``hera-python`` Launcher.

Covers launcher flag parsing, macOS/Linux/Windows command construction and runtime
discovery, isolated subprocess dispatch (script/module/code/stdin/dir), Jupyter
kernelspec installation, and CLI error exit codes.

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

from _helpers import REPO_ROOT

LAUNCHER_PY = str(REPO_ROOT / "deploy" / "python_assets" / "launcher.py")


class TestLauncherArgumentParsing(unittest.TestCase):
    """Tests leading launcher flag parsing and Python target argument parsing."""

    def test_launcher_flag_parsing_preserves_script_flags(self) -> None:
        """Verifies leading launcher flags are parsed strictly before the target script/module."""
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

    def test_python_target_attached_flags_stdin_dash_separator_and_unknown_flag(self) -> None:
        """Verifies attached ``-c``/``-m``/``-W`` flags, stdin ``-``, ``--`` separator, and unknown flags."""
        import launcher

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

        # Supported CPython -X options translate cleanly to env vars; debugger frozen_modules is ignored
        spec_x, env_x = launcher._parse_python_target(["-X", "utf8", "-Xdev", "-X", "faulthandler", "-X", "frozen_modules=off", "app.py"])
        self.assertEqual(spec_x["mode"], "script")
        self.assertEqual(spec_x["target"], "app.py")
        self.assertEqual(env_x["PYTHONUTF8"], "1")
        self.assertEqual(env_x["PYTHONDEVMODE"], "1")
        self.assertEqual(env_x["PYTHONFAULTHANDLER"], "1")


class TestLauncherPlatformCommands(unittest.TestCase):
    """Tests macOS, Linux, and Windows launch command construction and runtime discovery."""

    def setUp(self) -> None:
        """Provide canonical mock macOS runtime and venv launcher paths."""
        self.rt_root = Path("/Applications/MATLAB/MATLAB_Runtime/R2025b")
        self.launcher_file = Path("/tmp/venv/lib/python3.12/site-packages/hera_matlab/launcher.py")

    def test_macos_apple_silicon_venv_launch_and_with_jvm_override(self) -> None:
        """Verifies Apple Silicon defaults to ``-mlstartup -nojvm`` and ``--with-jvm`` omits those flags."""
        import launcher

        # 1. Apple Silicon + venv: enables -mlstartup -nojvm and shields ipykernel_launcher
        cmd, env = launcher._build_launch_command(
            "Darwin",
            "arm64",
            ["-u", "-m", "ipykernel_launcher", "-f", "/tmp/conn.json"],
            runtime_root=self.rt_root,
            with_jvm=False,
            env={"PYTHONHOME": "/stale/home", "PATH": "/usr/bin"},
            python_exe="/tmp/venv/bin/python3",
            sys_prefix="/tmp/venv",
            sys_base_prefix="/opt/python3.12",
            launcher_file=self.launcher_file,
        )
        self.assertEqual(
            cmd,
            [str(self.rt_root / "bin" / "mwpython"), "-mlstartup", "-nojvm", str(self.launcher_file)],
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
            runtime_root=self.rt_root,
            with_jvm=True,
            env={},
            python_exe="/tmp/venv/bin/python3",
            sys_prefix="/tmp/venv",
            sys_base_prefix="/opt/python3.12",
            launcher_file=self.launcher_file,
        )
        self.assertEqual(cmd_jvm, [str(self.rt_root / "bin" / "mwpython"), str(self.launcher_file)])

    def test_macos_intel_non_venv_pythonhome_and_env_flags(self) -> None:
        """Verifies Intel macOS omits ``-mlstartup -nojvm`` and sets ``PYTHONHOME`` for non-venv Python."""
        import launcher

        # Also verifies versioned bin/python3.12 detection when bin/python3 symlink is absent
        with tempfile.TemporaryDirectory() as td:
            sys_prefix = Path(td) / "py312"
            (sys_prefix / "bin").mkdir(parents=True)
            (sys_prefix / "bin" / "python3.12").touch()
            cmd_intel, env_intel = launcher._build_launch_command(
                "Darwin",
                "x86_64",
                ["-W", "ignore", "-OO", "-s", "-P", "script.py"],
                runtime_root=self.rt_root,
                with_jvm=False,
                env={"VIRTUAL_ENV": "/stale/venv", "PYTHONWARNINGS": "default", "PYTHONOPTIMIZE": "1"},
                python_exe=str(sys_prefix / "bin" / "python3.12"),
                sys_prefix=str(sys_prefix),
                sys_base_prefix=str(sys_prefix),
                launcher_file=self.launcher_file,
            )
            self.assertEqual(cmd_intel, [str(self.rt_root / "bin" / "mwpython"), str(self.launcher_file)])
            self.assertEqual(env_intel["PYTHONHOME"], str(sys_prefix))
            self.assertNotIn("VIRTUAL_ENV", env_intel)
            self.assertEqual(env_intel["PYTHONWARNINGS"], "default,ignore")
            self.assertEqual(env_intel["PYTHONOPTIMIZE"], "2")
            self.assertEqual(env_intel["PYTHONNOUSERSITE"], "1")
            self.assertEqual(env_intel["PYTHONSAFEPATH"], "1")

    def test_macos_repl_direct_launch_and_missing_runtime_error(self) -> None:
        """Verifies empty args launch native REPL directly and missing runtime raises ``FileNotFoundError``."""
        import launcher

        cmd_repl, env_repl = launcher._build_launch_command(
            "Darwin",
            "arm64",
            [],
            runtime_root=self.rt_root,
            with_jvm=False,
            env={launcher._LAUNCH_SPEC_ENV: "stale"},
            python_exe="/tmp/venv/bin/python3",
            sys_prefix="/tmp/venv",
            sys_base_prefix="/opt/python3.12",
            launcher_file=self.launcher_file,
        )
        self.assertEqual(cmd_repl, [str(self.rt_root / "bin" / "mwpython"), "-mlstartup", "-nojvm"])
        self.assertNotIn(launcher._LAUNCH_SPEC_ENV, env_repl)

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
                launcher_file=self.launcher_file,
            )

    def test_linux_runtime_discovery_and_ld_library_path_dedup(self) -> None:
        """Verifies Linux nested runtime discovery and non-duplicating ``LD_LIBRARY_PATH`` construction."""
        import launcher

        with tempfile.TemporaryDirectory() as td:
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

            # Valid runtime roots nested inside a parent folder named 'bin' must NOT be stripped
            nested_bin_root = Path(td) / "bin" / "R2025b"
            (nested_bin_root / "runtime" / "glnxa64" / "libmwmclmcrrt.so.25.2").parent.mkdir(parents=True)
            (nested_bin_root / "runtime" / "glnxa64" / "libmwmclmcrrt.so.25.2").touch()
            self.assertEqual(
                launcher.find_runtime_root("Linux", explicit_root=str(nested_bin_root)),
                nested_bin_root,
            )

    def test_macos_runtime_normalization_arch_and_nested_root_validation(self) -> None:
        """Verifies macOS ``bin/mwpython`` normalization, 25.2 dylib & arch checks, and nested ``runtime/`` roots."""
        import launcher

        with tempfile.TemporaryDirectory() as td:
            mac_root = Path(td) / "mcr_mac"
            mac_mwpython = mac_root / "bin" / "mwpython"
            mac_mwpython.parent.mkdir(parents=True)
            mac_mwpython.touch()
            # Without R2025b dylib (wrong MATLAB release or wrong arch), explicit --runtime must fail fast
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

            # Valid runtime roots nested inside parent folders named 'runtime' must NOT be stripped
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

    def test_windows_runtime_discovery_and_path_prepending(self) -> None:
        """Verifies Windows runtime lookup from ``env['ProgramFiles']`` and ``PATH`` prepending."""
        import launcher

        with tempfile.TemporaryDirectory() as td:
            win_pf = Path(td) / "CustomProgramFiles"
            win_root = win_pf / "MATLAB" / "MATLAB Runtime" / "R2025b"
            win_marker = win_root / "runtime" / "win64" / "mclmcrrt25_2.dll"
            win_marker.parent.mkdir(parents=True)
            win_marker.touch()
            self.assertEqual(launcher.find_runtime_root("Windows", env={"ProgramFiles": str(win_pf)}), win_root)
            self.assertEqual(launcher.find_runtime_root("Windows", explicit_root=str(win_root)), win_root)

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


class TestLauncherSubprocessDispatch(unittest.TestCase):
    """Tests isolated subprocess execution via ``_HERA_LAUNCH_SPEC``."""

    def setUp(self) -> None:
        """Create a temporary workspace with a probe script for dispatch tests."""
        self._tmpdir = tempfile.TemporaryDirectory()
        self.td = Path(self._tmpdir.name)
        self.script_path = self.td / "probe_script.py"
        self.script_path.write_text(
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

    def tearDown(self) -> None:
        """Clean up temporary dispatch directory."""
        self._tmpdir.cleanup()

    def test_dispatch_script_preserves_argv_path0_and_clears_spec(self) -> None:
        """Verifies ``script`` mode preserves ``sys.argv``, sets ``sys.path[0]``, and clears env spec."""
        import launcher

        env_script = os.environ.copy()
        env_script[launcher._LAUNCH_SPEC_ENV] = json.dumps({
            "mode": "script",
            "target": str(self.script_path),
            "argv": [str(self.script_path), "--help", "-m", "not_hijacked"],
        })
        p_script = subprocess.run([sys.executable, LAUNCHER_PY], env=env_script, capture_output=True, text=True)
        self.assertEqual(p_script.returncode, 0, msg=p_script.stderr)
        out_script = json.loads(p_script.stdout.strip())
        self.assertEqual(out_script["argv"], [str(self.script_path), "--help", "-m", "not_hijacked"])
        self.assertEqual(Path(out_script["path0"]).resolve(), self.td.resolve())
        self.assertFalse(out_script["spec_leaked"], "_HERA_LAUNCH_SPEC must be popped before user code runs")

    def test_dispatch_module_runs_as_main_with_args(self) -> None:
        """Verifies ``module`` mode executes via ``runpy.run_module`` with ``alter_sys=True``."""
        import launcher

        mod_path = self.td / "probe_mod.py"
        mod_path.write_text(
            "import json, sys; print(json.dumps({'name': __name__, 'argv': sys.argv[1:]}))\n",
            encoding="utf-8",
        )
        env_mod = os.environ.copy()
        env_mod["PYTHONPATH"] = str(self.td) + (os.pathsep + env_mod["PYTHONPATH"] if env_mod.get("PYTHONPATH") else "")
        env_mod[launcher._LAUNCH_SPEC_ENV] = json.dumps({
            "mode": "module",
            "target": "probe_mod",
            "argv": ["probe_mod", "-f", "/tmp/conn.json"],
        })
        p_mod = subprocess.run([sys.executable, LAUNCHER_PY], env=env_mod, capture_output=True, text=True)
        self.assertEqual(p_mod.returncode, 0, msg=p_mod.stderr)
        out_mod = json.loads(p_mod.stdout.strip())
        self.assertEqual(out_mod["name"], "__main__")
        self.assertEqual(out_mod["argv"], ["-f", "/tmp/conn.json"])

    def test_dispatch_inline_code_preserves_special_chars_and_main_isolation(self) -> None:
        """Verifies inline ``code`` dispatch preserves quotes/semicolons/``$`` and isolates ``__main__``."""
        import launcher

        env_code = os.environ.copy()
        env_code[launcher._LAUNCH_SPEC_ENV] = json.dumps({
            "mode": "code",
            "target": "import sys; s = \"a'b$c\"; x = 42; print(s, sys.argv, getattr(sys.modules['__main__'], 'x', None))",
            "argv": ["-c", "extra_arg"],
        })
        p_code = subprocess.run([sys.executable, LAUNCHER_PY], env=env_code, capture_output=True, text=True)
        self.assertEqual(p_code.returncode, 0, msg=p_code.stderr)
        self.assertEqual(p_code.stdout.strip(), "a'b$c ['-c', 'extra_arg'] 42")

    def test_dispatch_stdin_and_runnable_directory(self) -> None:
        """Verifies ``stdin`` piping (``hera-python -``) and runnable directories with ``__main__.py``."""
        import launcher

        env_stdin = os.environ.copy()
        env_stdin[launcher._LAUNCH_SPEC_ENV] = json.dumps({
            "mode": "stdin",
            "target": None,
            "argv": ["-", "from_stdin"],
        })
        p_stdin = subprocess.run(
            [sys.executable, LAUNCHER_PY],
            input="import sys; print('STDIN_OK', sys.argv)\n",
            env=env_stdin,
            capture_output=True,
            text=True,
        )
        self.assertEqual(p_stdin.returncode, 0, msg=p_stdin.stderr)
        self.assertEqual(p_stdin.stdout.strip(), "STDIN_OK ['-', 'from_stdin']")

        pkg_dir = self.td / "runnable_dir"
        pkg_dir.mkdir()
        (pkg_dir / "__main__.py").write_text("print('DIR_MAIN_OK')\n", encoding="utf-8")
        env_dir = os.environ.copy()
        env_dir[launcher._LAUNCH_SPEC_ENV] = json.dumps({
            "mode": "script",
            "target": str(pkg_dir),
            "argv": [str(pkg_dir)],
        })
        p_dir = subprocess.run([sys.executable, LAUNCHER_PY], env=env_dir, capture_output=True, text=True)
        self.assertEqual(p_dir.returncode, 0, msg=p_dir.stderr)
        self.assertEqual(p_dir.stdout.strip(), "DIR_MAIN_OK")

    def test_dispatch_safepath_preserves_pythonpath_and_missing_script_exits_2(self) -> None:
        """Verifies ``PYTHONSAFEPATH=1`` keeps ``PYTHONPATH`` at ``sys.path[0]`` and missing scripts exit 2."""
        import launcher

        venv_sp = self.td / "fake_venv_site_packages"
        venv_sp.mkdir()
        env_safe = os.environ.copy()
        env_safe["PYTHONSAFEPATH"] = "1"
        env_safe["PYTHONPATH"] = str(venv_sp)
        env_safe[launcher._LAUNCH_SPEC_ENV] = json.dumps({
            "mode": "script",
            "target": str(self.script_path),
            "argv": [str(self.script_path)],
        })
        p_safe = subprocess.run([sys.executable, LAUNCHER_PY], env=env_safe, capture_output=True, text=True)
        self.assertEqual(p_safe.returncode, 0, msg=p_safe.stderr)
        out_safe = json.loads(p_safe.stdout.strip())
        self.assertEqual(Path(out_safe["path0"]).resolve(), venv_sp.resolve())

        env_miss = os.environ.copy()
        env_miss[launcher._LAUNCH_SPEC_ENV] = json.dumps({
            "mode": "script",
            "target": str(self.td / "does_not_exist.py"),
            "argv": ["does_not_exist.py"],
        })
        p_miss = subprocess.run([sys.executable, LAUNCHER_PY], env=env_miss, capture_output=True, text=True)
        self.assertEqual(p_miss.returncode, 2)
        self.assertIn("No such file or directory", p_miss.stderr)


class TestLauncherJupyterAndCli(unittest.TestCase):
    """Tests Jupyter kernelspec installation and end-to-end launcher CLI invocations."""

    def setUp(self) -> None:
        """Create temporary Jupyter data and mock venv directories."""
        self._tmpdir = tempfile.TemporaryDirectory()
        self.td = Path(self._tmpdir.name)
        self.jdata = self.td / "jupyter_data"
        self.fake_bin = self.td / "venv" / "bin"
        self.fake_bin.mkdir(parents=True)
        self.fake_py = self.fake_bin / "python3"
        self.fake_py.touch()

    def tearDown(self) -> None:
        """Clean up temporary Jupyter fixture directory."""
        self._tmpdir.cleanup()

    def test_install_jupyter_kernel_fallback_console_script_and_windows_scripts(self) -> None:
        """Verifies kernelspec argv for ``python -m`` fallback, sibling console script, and Windows ``Scripts``."""
        import launcher

        # 1. Without sibling hera-python script: falls back to [python, '-m', 'hera_matlab.launcher']
        kpath_fb = launcher.install_jupyter_kernel(
            kernel_name="hera-fallback",
            display_name="HERA Fallback",
            with_jvm=True,
            system="Linux",
            env={"JUPYTER_DATA_DIR": str(self.jdata)},
            python_exe=str(self.fake_py),
        )
        spec_fb = json.loads(kpath_fb.read_text(encoding="utf-8"))
        self.assertEqual(
            spec_fb["argv"],
            [str(self.fake_py), "-m", "hera_matlab.launcher", "--with-jvm", "-m", "ipykernel_launcher", "-f", "{connection_file}"],
        )

        # 2. With sibling hera-python console script: pins directly to console script
        fake_script = self.fake_bin / "hera-python"
        fake_script.touch()
        kpath = launcher.install_jupyter_kernel(
            kernel_name="hera-test",
            display_name="HERA Test Kernel",
            runtime_root="/opt/mcr/R2025b",
            system="Darwin",
            env={"JUPYTER_DATA_DIR": str(self.jdata), "HERA_MATLAB_RUNTIME": "/ignored/when/pinned"},
            python_exe=str(self.fake_py),
        )
        self.assertTrue(kpath.is_file())
        spec = json.loads(kpath.read_text(encoding="utf-8"))
        self.assertEqual(spec["display_name"], "HERA Test Kernel")
        self.assertNotIn("env", spec)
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

        # 2b. Without --runtime, HERA_MATLAB_RUNTIME is persisted in kernel.json env for GUI notebooks
        kpath_env = launcher.install_jupyter_kernel(
            kernel_name="hera-env",
            display_name="HERA Env Kernel",
            system="Darwin",
            env={"JUPYTER_DATA_DIR": str(self.jdata), "HERA_MATLAB_RUNTIME": "/custom/mcr/R2025b"},
            python_exe=str(self.fake_py),
        )
        spec_env = json.loads(kpath_env.read_text(encoding="utf-8"))
        self.assertEqual(spec_env["env"], {"HERA_MATLAB_RUNTIME": "/custom/mcr/R2025b"})

        # 3. Windows non-venv Scripts\hera-python.exe resolution
        win_py_dir = self.td / "py_win"
        (win_py_dir / "Scripts").mkdir(parents=True)
        win_py = win_py_dir / "python.exe"
        win_py.touch()
        win_script = win_py_dir / "Scripts" / "hera-python.exe"
        win_script.touch()
        self.assertEqual(launcher._resolve_launcher_argv(str(win_py), "Windows"), [str(win_script)])

    def test_install_jupyter_kernel_rejects_traversal_and_dot_names(self) -> None:
        """Verifies path-traversal and dot-only kernel names fail fast with ``ValueError``."""
        import launcher

        for bad_name in ("../escape", "..", ".", ".hidden"):
            with self.subTest(kernel_name=bad_name):
                with self.assertRaises(ValueError, msg=f"Kernel name {bad_name!r} must be rejected"):
                    launcher.install_jupyter_kernel(
                        kernel_name=bad_name,
                        env={"JUPYTER_DATA_DIR": str(self.jdata)},
                        python_exe=str(self.fake_py),
                    )

    def test_cli_help_install_kernel_and_error_exit_codes(self) -> None:
        """Verifies ``--help``, ``--install-kernel``, invalid combos, invalid runtime, and unknown macOS flag."""
        import launcher

        p_help = subprocess.run([sys.executable, LAUNCHER_PY, "--help"], capture_output=True, text=True)
        self.assertEqual(p_help.returncode, 0)
        self.assertIn("Usage: hera-python", p_help.stdout)

        env_cli = os.environ.copy()
        env_cli["JUPYTER_DATA_DIR"] = str(self.jdata)
        p_kern = subprocess.run(
            [sys.executable, LAUNCHER_PY, "--install-kernel", "--kernel-name", "hera-cli-test"],
            env=env_cli,
            capture_output=True,
            text=True,
        )
        self.assertEqual(p_kern.returncode, 0, msg=p_kern.stderr)
        self.assertTrue((self.jdata / "kernels" / "hera-cli-test" / "kernel.json").is_file())

        p_bad_combo = subprocess.run(
            [sys.executable, LAUNCHER_PY, "--install-kernel", "script.py"],
            env=env_cli,
            capture_output=True,
            text=True,
        )
        self.assertEqual(p_bad_combo.returncode, 2)

        p_bad_rt = subprocess.run(
            [sys.executable, LAUNCHER_PY, "--runtime", str(self.td / "nonexistent_mcr"), "script.py"],
            capture_output=True,
            text=True,
        )
        self.assertEqual(p_bad_rt.returncode, 1)
        self.assertIn("not a valid MATLAB Runtime R2025b", p_bad_rt.stderr)

        # On macOS, unrecognized leading Python flags exit with CLI usage code 2
        if sys.platform == "darwin":
            fake_mac = self.td / "valid_mac_mcr"
            (fake_mac / "bin" / "mwpython").parent.mkdir(parents=True)
            (fake_mac / "bin" / "mwpython").touch()
            arch = "maca64" if launcher._is_apple_silicon("Darwin", "") else "maci64"
            (fake_mac / "runtime" / arch / "libmwmclmcrrt.25.2.dylib").parent.mkdir(parents=True)
            (fake_mac / "runtime" / arch / "libmwmclmcrrt.25.2.dylib").touch()
            p_bad_flag = subprocess.run(
                [sys.executable, LAUNCHER_PY, "--runtime", str(fake_mac), "--unknown-flag", "script.py"],
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_bad_flag.returncode, 2)
            self.assertIn("Unrecognized option", p_bad_flag.stderr)


if __name__ == "__main__":
    unittest.main()
