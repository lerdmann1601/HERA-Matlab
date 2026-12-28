"""
Cross-platform Python launcher and Jupyter kernel helper for HERA-Matlab.

Provides the ``hera-python`` console script so users can run HERA Python scripts,
modules, inline snippets, and Jupyter Notebooks consistently across macOS, Linux,
and Windows without manual dynamic-library or Java (JRE) setup:

- **macOS (Apple Silicon & Intel):** Auto-discovers MATLAB Runtime R2025b's
  ``mwpython``, preserves the active virtual environment or interpreter prefix,
  and automatically enables JVM-free mode (``-mlstartup -nojvm``) on Apple Silicon
  (``maca64``) so no manual JRE installation is needed. Dispatches ``-m``, ``-c``,
  and script arguments safely without triggering ``mwpython``'s argument-hijacking
  quirks.
- **Linux:** Auto-discovers MATLAB Runtime R2025b and prepends the required
  ``LD_LIBRARY_PATH`` directories before exec'ing Python.
- **Windows:** Ensures ``runtime\\win64`` is on ``PATH`` if missing and launches
  Python directly.
- **Jupyter / VS Code / PyCharm Notebooks:** ``hera-python --install-kernel``
  registers a user-scoped ``Python (HERA-Matlab)`` Jupyter kernelspec backed by
  ``hera-python``.

Typical usage examples::

    hera-python script.py [args...]
    hera-python -m my_module [args...]
    hera-python -c "import hera_matlab; print(hera_matlab.__version__)"
    hera-python --install-kernel
"""

import importlib.util
import json
import os
import platform
import re
import runpy
import subprocess
import sys
import types
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

# Internal environment variable used to pass target invocation metadata across
# macOS mwpython's shell wrapper without exposing script flags (-h/-m/-c) to it.
_LAUNCH_SPEC_ENV = "_HERA_LAUNCH_SPEC"

# Target MATLAB Runtime version identifier (R2025b / v25.2)
_RUNTIME_VERSION_DOT = "25.2"
_RUNTIME_VERSION_UNDERSCORE = "25_2"

# Platform architecture subdirectories inside a MATLAB Runtime installation
_KNOWN_ARCH_DIRS = frozenset({"maca64", "maci64", "glnxa64", "win64"})

_USAGE = """\
Usage: hera-python [launcher-options] [script.py | -m module | -c code] [args...]

Cross-platform launcher for HERA-Matlab Python scripts and Jupyter kernels.

Launcher options (must appear before script / -m / -c):
  --install-kernel          Register a user-scoped Jupyter kernel ('Python (HERA-Matlab)')
  --kernel-name NAME        Jupyter kernel directory name (default: hera-matlab)
  --display-name NAME       Jupyter kernel display name (default: Python (HERA-Matlab))
  --runtime PATH            Explicit path to MATLAB Runtime R2025b installation
  --with-jvm                Keep JVM enabled on macOS Apple Silicon (requires ARM64 JRE)
  -h, --help                Show this help message and exit

Environment variables:
  HERA_MATLAB_RUNTIME       Default override for the MATLAB Runtime R2025b folder
  JUPYTER_DATA_DIR          Override target data directory for --install-kernel
"""


def _is_apple_silicon(system: str, machine: str) -> bool:
    """Returns True when running on macOS Apple Silicon (arm64 / maca64)."""
    if system != "Darwin":
        return False
    if machine:
        return machine.lower() in ("arm64", "aarch64")
    return platform.mac_ver()[-1] == "arm64"


def _standard_runtime_roots(system: str, env: Optional[Mapping[str, str]] = None) -> List[Path]:
    """Returns standard OS installation root directories for MATLAB Runtime R2025b."""
    if system == "Darwin":
        return [
            Path("/Applications/MATLAB/MATLAB_Runtime/R2025b"),
            Path("/Applications/MATLAB/MATLAB_Runtime/v252"),
            Path("/Applications/MATLAB_R2025b.app"),
            Path("/usr/local/MATLAB/MATLAB_Runtime/R2025b"),
        ]
    if system == "Linux":
        return [
            Path("/usr/local/MATLAB/MATLAB_Runtime/R2025b"),
            Path("/opt/MATLAB/MATLAB_Runtime/R2025b"),
            Path("/usr/local/MATLAB/R2025b"),
            Path("/opt/MATLAB/R2025b"),
        ]
    if system == "Windows":
        env_map = os.environ if env is None else env
        program_files = env_map.get("ProgramFiles", r"C:\Program Files")
        return [
            Path(program_files) / "MATLAB" / "MATLAB Runtime" / "R2025b",
            Path(program_files) / "MATLAB" / "R2025b",
        ]
    return []


def _runtime_marker(root: Path, system: str, machine: str = "") -> List[Path]:
    """Returns platform-specific file markers that confirm a valid R2025b root."""
    if system == "Darwin":
        arch = "maca64" if _is_apple_silicon(system, machine) else "maci64"
        return [
            root / "bin" / "mwpython",
            root / "runtime" / arch / f"libmwmclmcrrt.{_RUNTIME_VERSION_DOT}.dylib",
        ]
    if system == "Linux":
        return [root / "runtime" / "glnxa64" / f"libmwmclmcrrt.so.{_RUNTIME_VERSION_DOT}"]
    if system == "Windows":
        return [root / "runtime" / "win64" / f"mclmcrrt{_RUNTIME_VERSION_UNDERSCORE}.dll"]
    return [root / "__unsupported__"]


def _is_valid_runtime_root(root: Path, system: str, machine: str = "") -> bool:
    """Returns True when all required R2025b runtime markers exist under ``root``."""
    markers = _runtime_marker(root, system, machine)
    return bool(markers) and all(m.is_file() for m in markers)


def _normalize_candidate_root(candidate: Path) -> Path:
    """
    Normalizes a user-supplied runtime subpath (e.g., ``.../bin/mwpython``,
    ``.../runtime/maca64``, or ``.../runtime``) to its MATLAB Runtime root
    without stripping unrelated parent folders named ``runtime`` or ``bin``.
    """
    if candidate.name == "mwpython" and candidate.parent.name == "bin":
        return candidate.parent.parent
    if candidate.name in _KNOWN_ARCH_DIRS and candidate.parent.name in ("runtime", "bin"):
        return candidate.parent.parent
    if candidate.name in ("runtime", "bin"):
        return candidate.parent
    return candidate


def _resolve_valid_candidate(raw_path: str, system: str, machine: str = "") -> Optional[Path]:
    """Checks ``raw_path`` directly first, then its normalized parent root, for valid R2025b markers."""
    expanded = Path(raw_path).expanduser()
    if _is_valid_runtime_root(expanded, system, machine):
        return expanded
    normalized = _normalize_candidate_root(expanded)
    if normalized != expanded and _is_valid_runtime_root(normalized, system, machine):
        return normalized
    return None


def find_runtime_root(
    system: str,
    explicit_root: Optional[str] = None,
    env: Optional[Mapping[str, str]] = None,
    machine: str = "",
) -> Optional[Path]:
    """
    Locates the MATLAB Runtime R2025b root directory for the given platform.

    Resolution order:
        1. Explicit ``--runtime`` CLI argument (fails fast if invalid).
        2. ``HERA_MATLAB_RUNTIME`` environment variable.
        3. Standard platform installation paths.

    Raises:
        FileNotFoundError: If ``explicit_root`` was provided but is not a valid R2025b root.
    """
    if explicit_root:
        resolved = _resolve_valid_candidate(explicit_root, system, machine)
        if resolved is not None:
            return resolved
        raise FileNotFoundError(
            f"Provided --runtime path '{explicit_root}' is not a valid MATLAB Runtime R2025b installation "
            f"for {system} ({machine or platform.machine()})."
        )

    env_map = os.environ if env is None else env

    env_root = env_map.get("HERA_MATLAB_RUNTIME", "").strip()
    if env_root:
        resolved_env = _resolve_valid_candidate(env_root, system, machine)
        if resolved_env is not None:
            return resolved_env

    for root in _standard_runtime_roots(system, env=env_map):
        if _is_valid_runtime_root(root, system, machine):
            return root
    return None


def _parse_launcher_args(argv: Sequence[str]) -> Tuple[Dict[str, Any], List[str]]:
    """
    Parses leading ``hera-python`` flags while leaving all script/module arguments untouched.

    Parsing stops at the first non-launcher token (e.g., ``script.py``, ``-m``, ``-c``,
    or ``--``), ensuring flags like ``hera-python script.py --help`` pass straight to the script.
    """
    opts: Dict[str, Any] = {
        "help": False,
        "install_kernel": False,
        "kernel_name": "hera-matlab",
        "display_name": "Python (HERA-Matlab)",
        "runtime": None,
        "with_jvm": False,
    }
    idx = 0
    n = len(argv)
    while idx < n:
        tok = argv[idx]
        if tok in ("-h", "--help"):
            opts["help"] = True
            idx += 1
        elif tok == "--with-jvm":
            opts["with_jvm"] = True
            idx += 1
        elif tok == "--install-kernel":
            opts["install_kernel"] = True
            idx += 1
        elif tok == "--runtime":
            if idx + 1 >= n:
                raise ValueError("Option '--runtime' requires a directory path.")
            opts["runtime"] = argv[idx + 1]
            idx += 2
        elif tok.startswith("--runtime="):
            opts["runtime"] = tok.split("=", 1)[1]
            idx += 1
        elif tok == "--kernel-name":
            if idx + 1 >= n:
                raise ValueError("Option '--kernel-name' requires a value.")
            opts["kernel_name"] = argv[idx + 1]
            idx += 2
        elif tok.startswith("--kernel-name="):
            opts["kernel_name"] = tok.split("=", 1)[1]
            idx += 1
        elif tok == "--display-name":
            if idx + 1 >= n:
                raise ValueError("Option '--display-name' requires a value.")
            opts["display_name"] = argv[idx + 1]
            idx += 2
        elif tok.startswith("--display-name="):
            opts["display_name"] = tok.split("=", 1)[1]
            idx += 1
        elif tok == "--":
            idx += 1
            break
        else:
            break
    return opts, list(argv[idx:])


def _parse_python_target(py_args: Sequence[str]) -> Tuple[Dict[str, Any], Dict[str, str]]:
    """
    Parses Python invocation arguments into a structured dispatch payload for macOS mwpython.

    Translates common leading interpreter flags (``-u``, ``-B``, ``-O``, ``-s``, ``-P``, ``-W``)
    into equivalent environment variables so they remain effective when executed inside ``mwpython``.
    """
    extra_env: Dict[str, str] = {}
    opt_level = 0
    idx = 0
    n = len(py_args)

    while idx < n:
        tok = py_args[idx]
        if tok == "-u":
            extra_env["PYTHONUNBUFFERED"] = "1"
            idx += 1
        elif tok == "-B":
            extra_env["PYTHONDONTWRITEBYTECODE"] = "1"
            idx += 1
        elif tok == "-s":
            extra_env["PYTHONNOUSERSITE"] = "1"
            idx += 1
        elif tok == "-P":
            extra_env["PYTHONSAFEPATH"] = "1"
            idx += 1
        elif tok.startswith("-O") and set(tok[1:]) == {"O"}:
            opt_level += len(tok) - 1
            extra_env["PYTHONOPTIMIZE"] = str(opt_level)
            idx += 1
        elif tok == "-W":
            if idx + 1 >= n:
                raise ValueError("Argument expected for the -W option.")
            prev_w = extra_env.get("PYTHONWARNINGS", "")
            extra_env["PYTHONWARNINGS"] = f"{prev_w},{py_args[idx + 1]}" if prev_w else py_args[idx + 1]
            idx += 2
        elif tok.startswith("-W") and len(tok) > 2:
            prev_w = extra_env.get("PYTHONWARNINGS", "")
            val = tok[2:]
            extra_env["PYTHONWARNINGS"] = f"{prev_w},{val}" if prev_w else val
            idx += 1
        elif tok == "-X" or (tok.startswith("-X") and len(tok) > 2):
            if tok == "-X":
                if idx + 1 >= n:
                    raise ValueError("Argument expected for the -X option.")
                x_opt = py_args[idx + 1]
                idx += 2
            else:
                x_opt = tok[2:]
                idx += 1
            x_key, _, x_val = x_opt.partition("=")
            if x_key == "utf8":
                extra_env["PYTHONUTF8"] = x_val if x_val in ("0", "1") else "1"
            elif x_key == "dev":
                extra_env["PYTHONDEVMODE"] = "1"
            elif x_key == "faulthandler":
                extra_env["PYTHONFAULTHANDLER"] = "1"
            elif x_key == "warn_default_encoding":
                extra_env["PYTHONWARNDEFAULTENCODING"] = "1"
            elif x_key == "frozen_modules":
                # Benign debugger flag (e.g., debugpy/VS Code) — safe to ignore under mwpython
                pass
            else:
                raise ValueError(f"Unsupported -X option '{x_opt}' under macOS mwpython.")
        elif tok == "-c":
            if idx + 1 >= n:
                raise ValueError("Argument expected for the -c option.")
            code_str = py_args[idx + 1]
            return {"mode": "code", "target": code_str, "argv": ["-c", *py_args[idx + 2 :]]}, extra_env
        elif tok.startswith("-c") and len(tok) > 2:
            return {"mode": "code", "target": tok[2:], "argv": ["-c", *py_args[idx + 1 :]]}, extra_env
        elif tok == "-m":
            if idx + 1 >= n:
                raise ValueError("Argument expected for the -m option.")
            mod_name = py_args[idx + 1]
            return {"mode": "module", "target": mod_name, "argv": [mod_name, *py_args[idx + 2 :]]}, extra_env
        elif tok.startswith("-m") and len(tok) > 2:
            mod_name = tok[2:]
            return {"mode": "module", "target": mod_name, "argv": [mod_name, *py_args[idx + 1 :]]}, extra_env
        elif tok == "--":
            idx += 1
            break
        elif tok.startswith("-") and tok != "-":
            raise ValueError(
                f"Unrecognized option '{tok}' before script/module. "
                f"Pass './{tok}' (or '-- -- {tok}') for filenames starting with '-', or run 'hera-python --help'."
            )
        else:
            break

    if idx >= n:
        return {"mode": "repl", "target": None, "argv": []}, extra_env

    script_path = py_args[idx]
    if script_path == "-":
        return {"mode": "stdin", "target": None, "argv": ["-", *py_args[idx + 1 :]]}, extra_env
    return {"mode": "script", "target": script_path, "argv": [script_path, *py_args[idx + 1 :]]}, extra_env


def _prepend_env_paths(existing: str, dirs: Sequence[Path], sep: str) -> str:
    """Prepends directory paths to a delimited environment variable without duplicating entries."""
    current = [p for p in existing.split(sep) if p] if existing else []
    new_entries: List[str] = []
    for d in dirs:
        s = str(d)
        if s not in current and s not in new_entries:
            new_entries.append(s)
    return sep.join(new_entries + current)


def _build_launch_command(
    system: str,
    machine: str,
    py_args: Sequence[str],
    *,
    runtime_root: Optional[Path],
    with_jvm: bool,
    env: Mapping[str, str],
    python_exe: str,
    sys_prefix: str,
    sys_base_prefix: str,
    launcher_file: Path,
) -> Tuple[List[str], Dict[str, str]]:
    """
    Constructs the OS-specific command vector and environment for launching Python with HERA.

    Returns:
        Tuple of ``(command_argv, environment_dict)``.

    Raises:
        FileNotFoundError: On macOS if MATLAB Runtime R2025b (``mwpython``) cannot be located.
    """
    out_env = dict(env)

    if system == "Darwin":
        if runtime_root is None:
            raise FileNotFoundError(
                "MATLAB Runtime R2025b ('mwpython') not found. "
                "Install it (see 'python3 -m hera_matlab.install_runtime') or pass --runtime <path>."
            )

        # Preserve the exact Python environment where hera-python was invoked
        if sys_prefix != sys_base_prefix:
            out_env["VIRTUAL_ENV"] = sys_prefix
            out_env.pop("PYTHONHOME", None)
        else:
            prefix_bin = Path(sys_prefix) / "bin"
            # Mirror mwpython's PYTHONHOME/bin probe order (versioned binaries, python3, python)
            has_prefix_python = any(
                (prefix_bin / name).is_file()
                for name in ("python3", "python", "python3.12", "python3.11", "python3.10", "python3.9")
            )
            if has_prefix_python:
                out_env["PYTHONHOME"] = sys_prefix
                out_env.pop("VIRTUAL_ENV", None)

        cmd: List[str] = [str(runtime_root / "bin" / "mwpython")]
        if _is_apple_silicon(system, machine) and not with_jvm:
            cmd.extend(["-mlstartup", "-nojvm"])

        spec, extra_env = _parse_python_target(py_args)
        for env_key, env_val in extra_env.items():
            # Preserve pre-existing PYTHONWARNINGS entries (CLI -W applies after env var)
            if env_key == "PYTHONWARNINGS" and out_env.get("PYTHONWARNINGS"):
                out_env[env_key] = f"{out_env[env_key]},{env_val}"
            elif env_key == "PYTHONOPTIMIZE" and out_env.get("PYTHONOPTIMIZE", "").isdigit():
                out_env[env_key] = str(max(int(out_env[env_key]), int(env_val)))
            else:
                out_env[env_key] = env_val

        if spec["mode"] == "repl":
            out_env.pop(_LAUNCH_SPEC_ENV, None)
            return cmd, out_env

        # Pass target invocation via environment JSON so mwpython's shell loop never
        # intercepts script flags (-h/-m/-c/-verbose) or drops '-mlstartup -nojvm'.
        out_env[_LAUNCH_SPEC_ENV] = json.dumps(spec)
        cmd.append(str(launcher_file))
        return cmd, out_env

    if system == "Linux":
        if runtime_root is not None:
            lib_dirs = [
                runtime_root / "runtime" / "glnxa64",
                runtime_root / "bin" / "glnxa64",
                runtime_root / "sys" / "os" / "glnxa64",
            ]
            out_env["LD_LIBRARY_PATH"] = _prepend_env_paths(
                out_env.get("LD_LIBRARY_PATH", ""), lib_dirs, ":"
            )
        return [python_exe, *py_args], out_env

    if system == "Windows":
        if runtime_root is not None:
            out_env["PATH"] = _prepend_env_paths(
                out_env.get("PATH", ""), [runtime_root / "runtime" / "win64"], ";"
            )
        return [python_exe, *py_args], out_env

    return [python_exe, *py_args], out_env


def _configure_sys_path(entry: str) -> None:
    """
    Replaces the launcher directory injected by CPython at ``sys.path[0]`` with
    the target's import root without clobbering ``PYTHONPATH`` / venv
    ``site-packages`` when ``PYTHONSAFEPATH`` / ``-P`` is active.
    """
    launcher_dir = Path(__file__).resolve().parent
    has_launcher_at_0 = False
    if sys.path and sys.path[0]:
        try:
            has_launcher_at_0 = Path(sys.path[0]).resolve() == launcher_dir
        except OSError:
            has_launcher_at_0 = False

    safe_path = bool(getattr(sys.flags, "safe_path", False)) or bool(os.environ.get("PYTHONSAFEPATH"))
    if safe_path:
        if has_launcher_at_0:
            sys.path.pop(0)
        return

    if has_launcher_at_0:
        sys.path[0] = entry
    else:
        sys.path.insert(0, entry)


def _exec_in_main(code_str: str, filename: str) -> None:
    """Executes Python source inside a clean ``__main__`` module registered in ``sys.modules``."""
    main_mod = types.ModuleType("__main__")
    main_mod.__package__ = None
    main_mod.__spec__ = None
    prev_main = sys.modules.get("__main__")
    sys.modules["__main__"] = main_mod
    try:
        exec(compile(code_str, filename, "exec"), main_mod.__dict__)
    finally:
        if prev_main is not None:
            sys.modules["__main__"] = prev_main


def _dispatch_from_env() -> bool:
    """
    Executes a target script, module, inline code snippet, or stdin stream inside
    an active ``mwpython`` session.

    Returns:
        True if a launch specification was present and executed, False otherwise.
    """
    raw_spec = os.environ.pop(_LAUNCH_SPEC_ENV, None)
    if not raw_spec:
        return False

    spec = json.loads(raw_spec)
    mode = spec.get("mode")
    target = spec.get("target")
    argv = list(spec.get("argv") or [])

    if mode == "script":
        raw_target = str(target)
        script_path = Path(raw_target).resolve()
        if not script_path.exists():
            print(f"hera-python: can't open file '{raw_target}': No such file or directory", file=sys.stderr)
            sys.exit(2)
        if script_path.is_dir() and not (script_path / "__main__.py").is_file():
            print(f"hera-python: can't find '__main__' module in '{raw_target}'", file=sys.stderr)
            sys.exit(1)
        sys.argv = argv or [raw_target]
        import_root = str(script_path if script_path.is_dir() else script_path.parent)
        _configure_sys_path(import_root)
        runpy.run_path(raw_target, run_name="__main__")
        return True

    if mode == "module":
        sys.argv = argv or [str(target)]
        _configure_sys_path("")
        runpy.run_module(str(target), run_name="__main__", alter_sys=True)
        return True

    if mode == "code":
        sys.argv = argv or ["-c"]
        _configure_sys_path("")
        _exec_in_main(str(target), "<string>")
        return True

    if mode == "stdin":
        sys.argv = argv or ["-"]
        _configure_sys_path("")
        _exec_in_main(sys.stdin.read(), "<stdin>")
        return True

    raise ValueError(f"Unsupported HERA launch mode: {mode!r}")


def _jupyter_kernels_dir(system: str, env: Mapping[str, str]) -> Path:
    """Returns the standard user-level Jupyter kernels directory for the given OS."""
    override = env.get("JUPYTER_DATA_DIR", "").strip()
    if override:
        return Path(override).expanduser() / "kernels"
    if system == "Darwin":
        return Path.home() / "Library" / "Jupyter" / "kernels"
    if system == "Windows":
        appdata = env.get("APPDATA", "").strip()
        base = Path(appdata) if appdata else (Path.home() / "AppData" / "Roaming")
        return base / "jupyter" / "kernels"
    xdg_data = env.get("XDG_DATA_HOME", "").strip()
    base = Path(xdg_data).expanduser() if xdg_data else (Path.home() / ".local" / "share")
    return base / "jupyter" / "kernels"


def _resolve_launcher_argv(python_exe: str, system: str) -> List[str]:
    """Resolves the environment-pinned ``hera-python`` executable, falling back to ``python -m``."""
    exe_dir = Path(python_exe).parent
    if system == "Windows":
        candidates = [exe_dir / "hera-python.exe", exe_dir / "Scripts" / "hera-python.exe"]
    else:
        candidates = [exe_dir / "hera-python"]
    for candidate in candidates:
        if candidate.is_file():
            return [str(candidate)]
    return [python_exe, "-m", "hera_matlab.launcher"]


def install_jupyter_kernel(
    *,
    kernel_name: str = "hera-matlab",
    display_name: str = "Python (HERA-Matlab)",
    with_jvm: bool = False,
    runtime_root: Optional[str] = None,
    system: Optional[str] = None,
    env: Optional[Mapping[str, str]] = None,
    python_exe: Optional[str] = None,
) -> Path:
    """
    Installs a user-scoped Jupyter kernelspec backed by ``hera-python``.

    Works across JupyterLab, Jupyter Notebook, VS Code Notebooks, and PyCharm Notebooks
    without requiring Jupyter to be installed at installation time.

    Returns:
        Path to the written ``kernel.json`` file.
    """
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", kernel_name) or ".." in kernel_name:
        raise ValueError(
            f"Invalid kernel name '{kernel_name}'. Must start with a letter/digit and contain only letters, digits, '.', '_', or '-' (no '..')."
        )

    eff_system = system or platform.system()
    eff_env = os.environ if env is None else env
    eff_python = python_exe or sys.executable

    argv = _resolve_launcher_argv(eff_python, eff_system)
    if runtime_root:
        argv.extend(["--runtime", str(Path(runtime_root).expanduser())])
    if with_jvm:
        argv.append("--with-jvm")
    argv.extend(["-m", "ipykernel_launcher", "-f", "{connection_file}"])

    kernel_dir = _jupyter_kernels_dir(eff_system, eff_env) / kernel_name
    kernel_dir.mkdir(parents=True, exist_ok=True)
    kernel_json_path = kernel_dir / "kernel.json"

    spec: Dict[str, Any] = {
        "argv": argv,
        "display_name": display_name,
        "language": "python",
        "metadata": {"debugger": True},
    }
    # Persist HERA_MATLAB_RUNTIME in kernel.json when --runtime is not explicitly pinned so
    # GUI-launched JupyterLab / VS Code kernels inherit custom runtime installations.
    env_rt = eff_env.get("HERA_MATLAB_RUNTIME", "").strip()
    if not runtime_root and env_rt:
        spec["env"] = {"HERA_MATLAB_RUNTIME": str(Path(env_rt).expanduser())}
    kernel_json_path.write_text(json.dumps(spec, indent=2) + "\n", encoding="utf-8")
    return kernel_json_path


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Entry point for the ``hera-python`` console script and ``python -m hera_matlab.launcher``."""
    # Step 1: If already re-exec'd inside macOS mwpython, dispatch target immediately
    if _dispatch_from_env():
        return 0

    raw_args = list(sys.argv[1:] if argv is None else argv)
    try:
        opts, py_args = _parse_launcher_args(raw_args)
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    if opts["help"]:
        print(_USAGE)
        return 0

    system = platform.system()
    machine = platform.machine()

    if opts["install_kernel"]:
        if py_args:
            print(
                f"Error: '--install-kernel' cannot be combined with script/module arguments ({py_args[0]}).",
                file=sys.stderr,
            )
            return 2
        try:
            kernel_path = install_jupyter_kernel(
                kernel_name=str(opts["kernel_name"]),
                display_name=str(opts["display_name"]),
                with_jvm=bool(opts["with_jvm"]),
                runtime_root=opts["runtime"],
                system=system,
            )
        except ValueError as exc:
            print(f"Error: {exc}", file=sys.stderr)
            return 2

        if opts["runtime"]:
            try:
                find_runtime_root(system, explicit_root=opts["runtime"], machine=machine)
            except FileNotFoundError as exc:
                print(f"Warning: {exc}", file=sys.stderr)
                print("         The kernel spec was still written; verify the path before launching a notebook.", file=sys.stderr)

        print(f"Installed Jupyter kernel '{opts['display_name']}' at:")
        print(f"  {kernel_path}")
        if importlib.util.find_spec("ipykernel") is None:
            print("")
            print("Note: 'ipykernel' is not installed in this Python environment yet.")
            print("      Install it before opening a notebook: pip install ipykernel")
        return 0

    try:
        runtime_root = find_runtime_root(system, explicit_root=opts["runtime"], machine=machine)
        cmd, launch_env = _build_launch_command(
            system,
            machine,
            py_args,
            runtime_root=runtime_root,
            with_jvm=bool(opts["with_jvm"]),
            env=os.environ,
            python_exe=sys.executable,
            sys_prefix=sys.prefix,
            sys_base_prefix=sys.base_prefix,
            launcher_file=Path(__file__).resolve(),
        )
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    except FileNotFoundError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    # On Windows, os.execve detaches from the parent console; use subprocess instead.
    if system == "Windows":
        try:
            proc = subprocess.run(cmd, env=launch_env)
            return int(proc.returncode)
        except KeyboardInterrupt:
            return 130
        except OSError as exc:
            print(f"Error: Failed to launch '{cmd[0]}': {exc}", file=sys.stderr)
            return 1

    # On POSIX (macOS / Linux), replace the process in-place to preserve PID and signals (important for Jupyter).
    try:
        os.execve(cmd[0], cmd, launch_env)
    except OSError as exc:
        print(f"Error: Failed to execute '{cmd[0]}': {exc}", file=sys.stderr)
        return 1
    return 0  # Unreachable after execve


if __name__ == "__main__":
    sys.exit(main())
