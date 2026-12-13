"""
Runtime health checker and installer utility for HERA-Matlab.

This module provides functionality to verify if the required MATLAB Runtime
(R2025b / v25.2) is correctly installed and configured on the system path.
If the runtime is missing, it provides platform-specific instructions for installation.

Typical usage example:

    python3 -m hera_matlab.install_runtime
"""

import os
import platform
import sys
from pathlib import Path
from typing import List

# Platform architecture subdirectories inside a MATLAB Runtime installation
_KNOWN_ARCH_DIRS = frozenset({"maca64", "maci64", "glnxa64", "win64"})


def _standard_runtime_dirs(system: str, arch: str) -> List[str]:
    """Returns standard OS installation directories for MATLAB Runtime R2025b."""
    if system == "Darwin":
        return [
            f"/Applications/MATLAB/MATLAB_Runtime/R2025b/runtime/{arch}",
            f"/Applications/MATLAB/MATLAB_Runtime/v252/runtime/{arch}",
            f"/Applications/MATLAB_R2025b.app/runtime/{arch}",
            f"/usr/local/MATLAB/MATLAB_Runtime/R2025b/runtime/{arch}",
        ]
    if system == "Linux":
        return [
            f"/usr/local/MATLAB/MATLAB_Runtime/R2025b/runtime/{arch}",
            f"/opt/MATLAB/MATLAB_Runtime/R2025b/runtime/{arch}",
            f"/usr/local/MATLAB/R2025b/runtime/{arch}",
            f"/opt/MATLAB/R2025b/runtime/{arch}",
        ]
    if system == "Windows":
        program_files = os.environ.get("ProgramFiles", r"C:\Program Files")
        return [
            os.path.join(program_files, "MATLAB", "MATLAB Runtime", "R2025b", "runtime", arch),
            os.path.join(program_files, "MATLAB", "R2025b", "runtime", arch),
        ]
    return []


def _resolve_override_runtime_dirs(env_root: str, arch: str) -> List[str]:
    """
    Expands ``HERA_MATLAB_RUNTIME`` into candidate ``runtime/<arch>`` directories.

    Accepts a runtime root (e.g., ``/opt/runtime/R2025b``), a ``runtime/<arch>``
    directory, ``bin/mwpython``, or ``bin`` / ``runtime`` subpaths without
    stripping unrelated parent folders named ``runtime`` or ``bin``.
    """
    raw = env_root.strip()
    if not raw:
        return []
    candidate = Path(raw).expanduser()
    dirs: List[str] = []

    def _add(path_obj: Path) -> None:
        s = str(path_obj)
        if s not in dirs:
            dirs.append(s)

    # Check direct runtime/<arch> or direct library directory first
    _add(candidate / "runtime" / arch)
    _add(candidate)

    # Normalize known MATLAB Runtime subpaths back to the root
    if candidate.name == "mwpython" and candidate.parent.name == "bin":
        _add(candidate.parent.parent / "runtime" / arch)
    elif candidate.name in _KNOWN_ARCH_DIRS and candidate.parent.name in ("runtime", "bin"):
        _add(candidate.parent.parent / "runtime" / arch)
    elif candidate.name in ("runtime", "bin"):
        _add(candidate.parent / "runtime" / arch)

    return dirs


def check_runtime() -> None:
    """
    Checks if the correct MATLAB Runtime (R2025b / v25.2) is installed and accessible.

    Scans the OS dynamic library search path, ``HERA_MATLAB_RUNTIME``, and standard
    installation locations (critical on macOS where SIP strips ``DYLD_LIBRARY_PATH``
    under standard ``python3``).
    """
    # -------------------------------------------------------------------------
    # 1. Platform Detection
    # -------------------------------------------------------------------------
    system = platform.system()
    machine = platform.machine().lower()
    arch = ""

    if system == "Windows":
        if machine in ("arm64", "aarch64"):
            print("Error: Windows ARM64 is not supported by MATLAB Runtime R2025b (requires win64 / x86_64).")
            sys.exit(1)
        bit_str = platform.architecture()[0]
        if bit_str == "64bit":
            arch = "win64"
        else:
            print(f"Error: {bit_str} Windows is not supported.")
            sys.exit(1)
    elif system == "Linux":
        if machine in ("arm64", "aarch64"):
            print("Error: Linux ARM64 (aarch64) is not supported by MATLAB Runtime R2025b (requires glnxa64 / x86_64).")
            sys.exit(1)
        arch = "glnxa64"
    elif system == "Darwin":  # macOS
        if machine == "arm64" or platform.mac_ver()[-1] == "arm64":
            arch = "maca64"
        else:
            arch = "maci64"
    else:
        print(f"Error: Operating system {system} is not supported.")
        sys.exit(1)

    # -------------------------------------------------------------------------
    # 2. Runtime Verification
    # -------------------------------------------------------------------------
    # Official MathWorks download page & base URL for R2025b (Update 7 recommended)
    runtime_portal = "https://www.mathworks.com/products/compiler/matlab-runtime.html"
    base_url = "https://ssd.mathworks.com/supportfiles/downloads/R2025b/Release/0/deployment_files/installer/complete"

    download_urls = {
        "win64": f"{base_url}/win64/MATLAB_Runtime_R2025b_win64.zip",
        "glnxa64": f"{base_url}/glnxa64/MATLAB_Runtime_R2025b_glnxa64.zip",
        "maci64": f"{base_url}/maci64/MATLAB_Runtime_R2025b_maci64.dmg.zip",
        "maca64": f"{base_url}/maca64/MATLAB_Runtime_R2025b_maca64.dmg.zip",
    }

    # Determine environment variable and library name conventions based on OS
    path_var = "PATH"
    lib_prefix = ""
    ext = "dll"

    if system == "Linux":
        path_var = "LD_LIBRARY_PATH"
        lib_prefix = "libmw"
        ext = "so"
    elif system == "Darwin":
        path_var = "DYLD_LIBRARY_PATH"
        lib_prefix = "libmw"
        ext = "dylib"

    # Target Runtime Version: R2025b (v25.2)
    runtime_version_underscore = "25_2"
    runtime_version_dot = "25.2"

    if system == "Windows":
        file_to_find = f"{lib_prefix}mclmcrrt{runtime_version_underscore}.{ext}"
    elif system == "Linux":
        file_to_find = f"{lib_prefix}mclmcrrt.{ext}.{runtime_version_dot}"
    else:
        file_to_find = f"{lib_prefix}mclmcrrt.{runtime_version_dot}.{ext}"

    # Scan OS dynamic library path, HERA_MATLAB_RUNTIME override, then standard locations
    search_dirs: List[str] = []
    path_val = os.environ.get(path_var, "")
    if path_val:
        search_dirs.extend([p for p in path_val.split(os.pathsep) if p])
    env_dir_count = len(search_dirs)

    override_dirs = _resolve_override_runtime_dirs(os.environ.get("HERA_MATLAB_RUNTIME", ""), arch)
    search_dirs.extend(override_dirs)
    override_end = len(search_dirs)

    search_dirs.extend(_standard_runtime_dirs(system, arch))

    found = False
    found_via_env = False
    found_via_override = False
    found_path = ""

    for idx, path_elem in enumerate(search_dirs):
        potential_path = os.path.join(path_elem, file_to_find)
        if os.path.isfile(potential_path):
            found = True
            found_via_env = idx < env_dir_count
            found_via_override = env_dir_count <= idx < override_end
            found_path = potential_path
            break

    # -------------------------------------------------------------------------
    # 3. User Reporting
    # -------------------------------------------------------------------------
    if found:
        print("MATLAB Runtime R2025b found.")
        print(f"Platform: {system} ({arch})")
        print(f"Location: {found_path}")
        source_label = "HERA_MATLAB_RUNTIME" if found_via_override else f"standard {system} path"
        if not found_via_env and system == "Darwin":
            print("")
            print(f"Note: Found via {source_label} (not in '{path_var}', which SIP may strip).")
            print("      Run scripts via 'hera-python script.py' (auto-wraps mwpython; no manual JRE required on Apple Silicon).")
            print("      For Jupyter / VS Code Notebooks, run 'hera-python --install-kernel' once.")
        elif not found_via_env and system == "Linux":
            lib_dir = os.path.dirname(found_path)
            parent_dir = os.path.dirname(lib_dir)
            print("")
            print(f"Note: Found via {source_label}; launch scripts via 'hera-python script.py'")
            if os.path.basename(lib_dir) == arch and os.path.basename(parent_dir) == "runtime":
                runtime_root = os.path.dirname(parent_dir)
                print(
                    f"      or ensure '{path_var}' includes: "
                    f"{os.path.join(runtime_root, 'runtime', arch)}:"
                    f"{os.path.join(runtime_root, 'bin', arch)}:"
                    f"{os.path.join(runtime_root, 'sys', 'os', arch)}"
                )
            else:
                print(f"      or ensure '{path_var}' includes: {lib_dir}")
        elif not found_via_env and system == "Windows":
            print("")
            print(f"Note: Found via {source_label}; launch scripts via 'hera-python script.py'")
            print(f"      or ensure '{path_var}' includes: {os.path.dirname(found_path)}")

        if system == "Darwin" and arch == "maca64":
            print("")
            print("Apple Silicon (maca64) note:")
            print("  MathWorks does not bundle a Java Runtime (JRE) on Apple Silicon.")
            print("  'hera-python' automatically passes '-mlstartup -nojvm' to mwpython so no manual JRE is required.")
            print("  (If calling 'mwpython' directly, use 'mwpython -mlstartup -nojvm script.py' or install Amazon Corretto 11.)")
    else:
        print(f"Error: MATLAB Runtime R2025b not found on '{path_var}', 'HERA_MATLAB_RUNTIME', or in standard installation paths.")
        print(f"Platform: {system} ({arch})")
        print("")
        print("Please install MATLAB Runtime R2025b (v25.2; latest update / Update 7 recommended):")
        print(f"  Portal: {runtime_portal}")
        print(f"  Direct: {download_urls.get(arch, runtime_portal)}")

        if system == "Darwin":
            print("")
            print("After installation, launch scripts via 'hera-python script.py' (or 'hera-python --install-kernel' for Jupyter).")
            if arch == "maca64":
                print("On Apple Silicon (maca64), 'hera-python' automatically runs mwpython with '-mlstartup -nojvm' (no manual JRE needed).")

        sys.exit(1)


if __name__ == "__main__":
    check_runtime()
