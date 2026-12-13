"""
Prepares the HERA-Matlab Python distribution for PyPI publication.

This script patches the auto-generated MATLAB ``setup.py`` and ``__init__.py`` files
to ensure they meet PyPI metadata standards and include runtime safety checks.
It is intended to be run locally or as part of the CI/CD pipeline from any working directory.

Typical usage example:

    python .github/scripts/prepare_pypi.py [dist_dir]
"""

import glob
import os
import re
import shutil
import subprocess
import sys
import textwrap
from pathlib import Path
from typing import Optional


def _repo_root() -> Path:
    """Returns the repository root regardless of current working directory."""
    return Path(__file__).resolve().parents[2]


def prepare_distribution(target_dir: Optional[str] = None) -> None:
    """
    Main entry point for preparing the distribution.

    Locates the distribution directory, injects necessary assets (README, LICENSE,
    CITATION.cff, runtime wrapper, type stubs, PEP-561 py.typed), patches ``setup.py``
    with enhanced metadata, writes ``MANIFEST.in``, and patches ``__init__.py`` for
    safe MATLAB Runtime initialization and non-blocking update checks.

    Args:
        target_dir: Optional path to the distribution directory. If not provided,
            the script attempts to auto-discover the directory.

    Raises:
        SystemExit: If the distribution directory, required assets, or expected
            patch anchors are missing.
    """
    print("Pre-PyPI Distribution Preparation")
    repo_root = _repo_root()

    # -------------------------------------------------------------------------
    # 1. Distribution Discovery
    # -------------------------------------------------------------------------
    dist_dir = ""

    if target_dir:
        if os.path.isdir(target_dir):
            dist_dir = target_dir
        else:
            print(f"Error: Provided directory '{target_dir}' does not exist.")
            sys.exit(1)
    else:
        dirs = [d for d in glob.glob("hera_matlab*") if os.path.isdir(d)]
        deploy_dir = str(repo_root / "deploy" / "output" / "python")

        if dirs:
            dist_dir = dirs[0]
        elif os.path.isdir(deploy_dir) and os.path.exists(os.path.join(deploy_dir, "setup.py")):
            dist_dir = deploy_dir
        else:
            print("Error: No distribution directory found.")
            print(f"Current working directory: {os.getcwd()}")
            print(f"Repository root: {repo_root}")
            sys.exit(1)

    print(f"Target Directory: {dist_dir}")

    # -------------------------------------------------------------------------
    # 2. Asset Integration (resolved strictly from repo_root, CWD-independent)
    # -------------------------------------------------------------------------
    print("Integrating Assets...")

    for filename in ("README.md", "license.txt", "CITATION.cff"):
        src_path = repo_root / filename
        if src_path.is_file():
            print(f"  - Copying {filename}...")
            shutil.copy2(src_path, dist_dir)
        else:
            print(f"  - Warning: {src_path} not found.")

    # Ensure sdist includes README, license, and citation files reliably
    manifest_path = Path(dist_dir) / "MANIFEST.in"
    manifest_lines = [
        "include README.md",
        "include license.txt",
        "include CITATION.cff",
        "recursive-include hera_matlab *.ctf *.pyi py.typed",
    ]
    manifest_path.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")

    pkg_inner_dir = Path(dist_dir) / "hera_matlab"
    if not pkg_inner_dir.is_dir():
        print(f"Error: Package directory {pkg_inner_dir} not found.")
        sys.exit(1)

    assets_dir = repo_root / "deploy" / "python_assets"
    required_assets = [
        ("install_runtime.py", True),
        ("launcher.py", True),
        ("__init__.pyi", True),
        ("runtime_wrapper.py", True),
        ("py.typed", False),
    ]
    for asset_name, is_required in required_assets:
        src = assets_dir / asset_name
        dst = pkg_inner_dir / asset_name
        if src.is_file():
            print(f"  - Injecting {src} -> {dst}")
            shutil.copy2(src, dst)
        elif is_required:
            print(f"Error: Required Python asset missing: {src}")
            sys.exit(1)
        else:
            # Create empty PEP-561 marker if missing
            dst.touch()

    # -------------------------------------------------------------------------
    # 3. Metadata Injection
    # -------------------------------------------------------------------------
    print("Patching setup.py...")
    setup_path = Path(dist_dir) / "setup.py"
    if not setup_path.is_file():
        print("  - Error: setup.py not found.")
        sys.exit(1)

    content = setup_path.read_text(encoding="utf-8")

    # 3a. Force Package Name Correction
    if re.search(r"hera_matlab-R20\d{2}[ab]", content):
        print("  - Enforcing correct package name 'hera-matlab'...")
        content = re.sub(r"hera_matlab-R20\d{2}[ab]", "hera-matlab", content)

    # 3b. Sync Version with GitHub Tag, +HERA/get_version.m, or Local Tag
    version_match = re.search(r"['\"]version['\"]\s*:\s*['\"]([\d\.]+)['\"]", content)
    if not version_match:
        print("  - Error: Could not detect version string in setup.py.")
        sys.exit(1)

    original_version = version_match.group(1)
    new_version = original_version  # Always initialized to prevent UnboundLocalError

    tag_name = os.environ.get("GITHUB_REF_NAME")
    is_cicd = os.environ.get("GITHUB_ACTIONS") == "true"

    if not tag_name:
        matlab_ver_tag = None
        get_ver_path = repo_root / "+HERA" / "get_version.m"
        if get_ver_path.is_file():
            try:
                ver_match = re.search(
                    r"fallback_version\s*=\s*['\"](v[\d\.]+)['\"]",
                    get_ver_path.read_text(encoding="utf-8"),
                )
                if ver_match:
                    matlab_ver_tag = ver_match.group(1)
            except Exception:
                pass

        try:
            result = subprocess.run(
                ["git", "-C", str(repo_root), "describe", "--tags", "--abbrev=0"],
                capture_output=True,
                text=True,
                check=True,
            )
            git_tag = result.stdout.strip()
            if matlab_ver_tag and matlab_ver_tag != git_tag:
                print(
                    f"  - Notice: +HERA/get_version.m ({matlab_ver_tag}) differs from latest git tag ({git_tag}). "
                    f"Using {matlab_ver_tag}."
                )
                tag_name = matlab_ver_tag
            else:
                tag_name = git_tag
                print(f"  - Detected local git tag: {tag_name}")
        except Exception:
            if is_cicd:
                print("  - Error: Could not determine version via GITHUB_REF_NAME or git tag in CI/CD.")
                sys.exit(1)
            elif matlab_ver_tag:
                tag_name = matlab_ver_tag
                print(f"  - Using version from +HERA/get_version.m: {tag_name}")
            else:
                tag_name = f"v{original_version}"
                print(f"  - Warning: Could not detect git tag. Using setup.py version as local fallback: {tag_name}")

    if tag_name and tag_name.startswith("v"):
        new_version = tag_name[1:]
        print(f"  - Syncing version to Tag: {new_version}")
        content = re.sub(
            r"['\"]version['\"]\s*:\s*['\"][\d\.]+['\"]",
            f"'version': '{new_version}'",
            content,
        )
    else:
        if is_cicd:
            print(f"  - Error: No valid Git tag found (expected 'vX.Y.Z', got '{tag_name}').")
            print("    Aborting to prevent incorrect versioning of the package.")
            sys.exit(1)
        else:
            print(f"  - Warning: Continuing with existing version '{new_version}' (Tag: {tag_name})")

    injection_code = textwrap.dedent("""\
    # --- INJECTED METADATA START ---
    try:
        import os
        here = os.path.abspath(os.path.dirname(__file__))

        # Load Long Description from README.md
        readme_path = os.path.join(here, 'README.md')
        if os.path.exists(readme_path):
            with open(readme_path, 'r', encoding='utf-8') as f:
                setup_dict['long_description'] = f.read()
            setup_dict['long_description_content_type'] = 'text/markdown'

    except Exception as e:
        print(f'Warning: Could not inject README: {e}')

    # Enhanced Metadata
    setup_dict['name'] = 'hera-matlab'
    setup_dict['description'] = 'A Scientific Ranking Framework for Paired Benchmarking'
    setup_dict['author'] = 'Lukas von Erdmannsdorff'
    setup_dict['license'] = 'MIT'
    setup_dict['license_files'] = ['license.txt']

    # Preserve compiled CTF and include PEP-561 type stubs + citation/license metadata
    pkg_data = dict(setup_dict.get('package_data') or {})
    hera_pkg_data = list(pkg_data.get('hera_matlab', []))
    for pattern in ('*.ctf', '*.pyi', 'py.typed'):
        if pattern not in hera_pkg_data:
            hera_pkg_data.append(pattern)
    pkg_data['hera_matlab'] = hera_pkg_data
    setup_dict['package_data'] = pkg_data
    setup_dict['include_package_data'] = True

    # Keywords for PyPI discovery
    setup_dict['keywords'] = [
        'ranking', 'benchmarking', 'statistics', 'effect-size',
        'bootstrapping', 'significance-testing', 'matlab-interface',
        'hierarchical-compensatory', 'scientific-computing'
    ]

    # Dynamic URL handling based on GitHub Actions environment
    repo_url = 'https://github.com/lerdmann1601/HERA-Matlab'  # Fallback
    if 'GITHUB_REPOSITORY' in os.environ:
        repo_url = f"https://github.com/{os.environ['GITHUB_REPOSITORY']}"

    setup_dict['url'] = repo_url
    setup_dict['project_urls'] = {
        'Bug Tracker': f"{repo_url}/issues",
        'Source Code': repo_url,
        'Documentation': 'https://lerdmann1601.github.io/HERA-Matlab/',
    }

    setup_dict['classifiers'] = [
        'Programming Language :: Python :: 3',
        'Programming Language :: Python :: 3.9',
        'Programming Language :: Python :: 3.10',
        'Programming Language :: Python :: 3.11',
        'Programming Language :: Python :: 3.12',
        'License :: OSI Approved :: MIT License',
        'Operating System :: OS Independent',
        'Topic :: Scientific/Engineering',
        'Topic :: Scientific/Engineering :: Mathematics',
        'Topic :: Scientific/Engineering :: Bio-Informatics',
        'Intended Audience :: Science/Research',
        'Topic :: Software Development :: Libraries :: Python Modules',
    ]

    # Python Version Constraint (MATLAB R2025b links against abi3; Python 3.13+
    # works with MATLAB Runtime's built-in compatibility UserWarning)
    setup_dict['python_requires'] = '>=3.9'

    # No third-party runtime dependencies required (update check and launcher use Python stdlib)
    setup_dict['install_requires'] = []

    # Cross-platform launcher CLI ('hera-python') for scripts, modules, and Jupyter kernels
    entry_points = dict(setup_dict.get('entry_points') or {})
    console_scripts = list(entry_points.get('console_scripts') or [])
    hera_ep = 'hera-python=hera_matlab.launcher:main'
    if hera_ep not in console_scripts:
        console_scripts.append(hera_ep)
    entry_points['console_scripts'] = console_scripts
    setup_dict['entry_points'] = entry_points
    # --- INJECTED METADATA END ---

    setup(**setup_dict)
    """)

    if "INJECTED METADATA START" in content:
        # Re-run safe: preserve existing indentation when replacing previously injected metadata block
        indent_match = re.search(r"^([ \t]*)# --- INJECTED METADATA START ---", content, flags=re.MULTILINE)
        indent = indent_match.group(1) if indent_match else ""
        content = re.sub(
            r"^[ \t]*# --- INJECTED METADATA START ---[\s\S]*?setup\(\*\*setup_dict\)",
            textwrap.indent(injection_code.rstrip("\n"), indent),
            content,
            count=1,
            flags=re.MULTILINE,
        )
        setup_path.write_text(content, encoding="utf-8")
        print("  - Updated existing injected metadata block in setup.py.")
    elif "setup(**setup_dict)" in content:
        # Detect indentation of setup(**setup_dict)
        indent_match = re.search(r"^([ \t]*)setup\(\*\*setup_dict\)", content, flags=re.MULTILINE)
        indent = indent_match.group(1) if indent_match else ""
        indented_block = textwrap.indent(injection_code.rstrip("\n"), indent)
        content = content.replace(f"{indent}setup(**setup_dict)", indented_block, 1)
        setup_path.write_text(content, encoding="utf-8")
        print("  - Success: setup.py patched.")
    else:
        print("  - Error: Could not find anchor point 'setup(**setup_dict)' in setup.py.")
        sys.exit(1)

    # -------------------------------------------------------------------------
    # 4. Runtime Safety Injection
    # -------------------------------------------------------------------------
    print("Patching __init__.py for Runtime Safety...")
    init_path = pkg_inner_dir / "__init__.py"
    if not init_path.is_file():
        print(f"  - Error: {init_path} not found.")
        sys.exit(1)

    init_content = init_path.read_text(encoding="utf-8")

    # Normalize CRLF -> LF for consistent regex matching
    newline_style = "\r\n" if "\r\n" in init_content else "\n"
    init_norm = init_content.replace("\r\n", "\n")

    robust_init_block = textwrap.dedent("""\
        # --- INJECTED RUNTIME CHECK ---
        _pir = None
        _initialization_error = None
        _runtime_bootstrap_attempted = False


        def _is_cli_helper_invocation():
            \"\"\"Returns True when invoked solely as the hera-python launcher or install_runtime CLI.\"\"\"
            import sys as _sys

            cli_modules = ("hera_matlab.launcher", "hera_matlab.install_runtime")
            prog = os.path.basename(_sys.argv[0] or "").lower() if _sys.argv else ""
            if prog in ("hera-python", "hera-python.exe", "hera-python-script.py", "hera-python.py"):
                return True
            orig_argv = getattr(_sys, "orig_argv", None) or []
            idx = 1
            while idx < len(orig_argv):
                tok = orig_argv[idx]
                if tok == "-m" and idx + 1 < len(orig_argv):
                    return orig_argv[idx + 1] in cli_modules
                if tok.startswith("-m") and len(tok) > 2:
                    return tok[2:] in cli_modules
                if tok in ("-W", "-X"):
                    idx += 2
                    continue
                if tok == "-c" or tok.startswith("-c") or tok == "--" or not tok.startswith("-"):
                    break
                idx += 1
            # Python 3.9 fallback (sys.orig_argv was added in Python 3.10)
            if not orig_argv and _sys.argv and _sys.argv[0] == "-m" and hasattr(_sys, "_getframe"):
                frame = _sys._getframe(1)
                while frame is not None:
                    if frame.f_code.co_name == "_run_module_as_main":
                        return frame.f_locals.get("mod_name") in cli_modules
                    frame = frame.f_back
            return False


        def _ensure_runtime_initialized():
            \"\"\"Initializes MATLAB Runtime paths and extensions once (deferred for CLI helpers).\"\"\"
            global _pir, _initialization_error, _runtime_bootstrap_attempted
            if _runtime_bootstrap_attempted:
                return
            _runtime_bootstrap_attempted = True
            try:
                _pir = _PathInitializer()
                _pir.get_paths_from_os()
                _pir.update_paths()
                _pir.import_cppext()
                _pir.import_matlab_pysdk_runtime()
                _pir.import_matlab()
            except (RuntimeError, ImportError, EnvironmentError) as e:
                _initialization_error = e


        if not _is_cli_helper_invocation():
            _ensure_runtime_initialized()
        # --- INJECTED RUNTIME CHECK END ---
        """)

    if "INJECTED RUNTIME CHECK" in init_norm:
        # Re-run safe: refresh runtime check block and keep __version__ synchronized
        init_norm = re.sub(
            r"# --- INJECTED RUNTIME CHECK ---[\s\S]*?# --- INJECTED RUNTIME CHECK END ---\n?",
            lambda _: robust_init_block,
            init_norm,
            count=1,
        )
        if "_ensure_runtime_initialized()" not in init_norm.split("def _raise_if_runtime_unavailable():", 1)[-1]:
            init_norm = init_norm.replace(
                "def _raise_if_runtime_unavailable():\n",
                "def _raise_if_runtime_unavailable():\n    _ensure_runtime_initialized()\n",
                1,
            )
        init_norm = re.sub(
            r'__version__\s*=\s*["\'][^"\']+["\']',
            f'__version__ = "{new_version}"',
            init_norm,
            count=1,
        )
        init_path.write_text(init_norm.replace("\n", newline_style), encoding="utf-8")
        print(f"  - Runtime check updated. Synchronized __version__ = '{new_version}'.")
    else:
        strict_init_pattern = textwrap.dedent("""\
            _pir = _PathInitializer()
            _pir.get_paths_from_os()
            _pir.update_paths()
            _pir.import_cppext()
            _pir.import_matlab_pysdk_runtime()
            _pir.import_matlab()""")

        init_func_regex = re.compile(
            r'def initialize\(\):\n(?:[ \t]+"""[\s\S]*?"""\n)?[ \t]+return _pir\.initialize_package\(\)'
        )
        init_check_code = textwrap.dedent(f"""\
            __version__ = "{new_version}"
            _update_check_started = False


            def _parse_semver(ver_str):
                parts = []
                for token in str(ver_str).lstrip("vV").split("."):
                    num = ""
                    for ch in token:
                        if ch.isdigit():
                            num += ch
                        else:
                            break
                    if not num:
                        break
                    parts.append(int(num))
                return tuple(parts)


            def warn_if_outdated():
                \"\"\"Asynchronously checks PyPI for a newer hera-matlab release (non-blocking, opt-out via HERA_NO_UPDATE_CHECK).\"\"\"
                global _update_check_started
                if _update_check_started:
                    return
                if os.environ.get("HERA_NO_UPDATE_CHECK") or os.environ.get("GITHUB_ACTIONS"):
                    return
                _update_check_started = True

                def _worker():
                    try:
                        import json
                        import urllib.request
                        req = urllib.request.Request(
                            "https://pypi.org/pypi/hera-matlab/json",
                            headers={{"User-Agent": f"hera-matlab/{{__version__}}"}},
                        )
                        with urllib.request.urlopen(req, timeout=1.5) as resp:
                            payload = json.loads(resp.read().decode("utf-8"))
                        latest = payload.get("info", {{}}).get("version")
                        if latest and _parse_semver(latest) > _parse_semver(__version__):
                            warnings.warn(
                                f"A newer version of hera-matlab is available on PyPI ({{__version__}} -> {{latest}}). "
                                f"Upgrade via: pip install --upgrade hera-matlab",
                                UserWarning,
                                stacklevel=2,
                            )
                    except Exception:
                        pass

                import threading
                threading.Thread(target=_worker, daemon=True).start()


            def _raise_if_runtime_unavailable():
                _ensure_runtime_initialized()
                if _initialization_error is not None or _pir is None:
                    import sys as _sys

                    err = _initialization_error or RuntimeError("MATLAB Runtime path initializer failed.")
                    print("Error: Failed to initialize MATLAB Runtime.")
                    print(f"Details: {{str(err)}}")
                    print("")
                    print("Run the following command to diagnose and fix the issue:")
                    print("    python3 -m hera_matlab.install_runtime")
                    if _sys.platform == "darwin":
                        print("On macOS, launch scripts via 'hera-python script.py' (or 'hera-python --install-kernel' for Jupyter).")
                    raise err


            def initialize():
                \"\"\"Initialize package and return a wrapped HERA runtime handle.\"\"\"
                warn_if_outdated()
                _raise_if_runtime_unavailable()

                from .runtime_wrapper import HeraSmartWrapper
                return HeraSmartWrapper(_pir.initialize_package())""")

        if strict_init_pattern not in init_norm:
            print("  - Error: Could not find strict initialization block in __init__.py.")
            sys.exit(1)

        init_norm = init_norm.replace(strict_init_pattern, robust_init_block, 1)
        if not init_func_regex.search(init_norm):
            print("  - Error: Could not find 'def initialize():' anchor in __init__.py.")
            sys.exit(1)
        init_norm = init_func_regex.sub(lambda _: init_check_code, init_norm, count=1)

        # Guard initialize_runtime, terminate_runtime, and atexit cleanup against _pir is None
        init_norm = init_norm.replace(
            "_pir.initialize_runtime(option_list)",
            "_raise_if_runtime_unavailable()\n    _pir.initialize_runtime(option_list)",
            1,
        )
        init_norm = init_norm.replace(
            "def terminate_runtime():\n    _pir.terminate_runtime();",
            "def terminate_runtime():\n    _raise_if_runtime_unavailable()\n    _pir.terminate_runtime()",
            1,
        )
        init_norm = init_norm.replace(
            "def __exit_packages():\n    for package in _pir.instances_of_this_package:",
            "def __exit_packages():\n    if _pir is None:\n        return\n    for package in _pir.instances_of_this_package:",
            1,
        )

        init_path.write_text(init_norm.replace("\n", newline_style), encoding="utf-8")
        print("  - Success: __init__.py patched.")

    print("Preparation Complete.")


if __name__ == "__main__":
    target = sys.argv[1] if len(sys.argv) > 1 else None
    prepare_distribution(target)
