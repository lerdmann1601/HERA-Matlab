"""
Shared test fixtures, mocks, and path configuration helpers for HERA Python tests.

Runs without requiring MATLAB Runtime (mocks ``matlab.double`` where needed).
This module intentionally omits a ``test_`` prefix so ``unittest discover`` and
``pytest`` do not collect it as a standalone test suite.

Author: Lukas von Erdmannsdorff
"""

import importlib.util
import sys
import textwrap
import types
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
TESTS_PYTHON_DIR = Path(__file__).resolve().parent


def configure_sys_path() -> None:
    """Idempotently add HERA Python source roots to ``sys.path``.

    Notes:
        Ensures every ``test_*.py`` module works identically under
        ``unittest discover``, ``python3 -m unittest <file>``, direct script
        execution (``python3 tests/python/<file>.py``), and ``pytest``.
    """
    candidates = [
        TESTS_PYTHON_DIR,
        REPO_ROOT / "deploy" / "python_assets",
        REPO_ROOT / "data" / "utils",
        REPO_ROOT / ".github" / "scripts",
    ]
    for path in candidates:
        path_str = str(path)
        if path_str not in sys.path:
            sys.path.insert(0, path_str)


configure_sys_path()


class FakeMatlabDouble:
    """Minimal mock of ``matlab.double`` preserving values and module metadata."""

    __module__ = "matlab"
    _is_matlab_array = True

    def __init__(self, data) -> None:
        """Initialize the mock array as a float64 NumPy backing store.

        Args:
            data: Array-like input convertible to ``float64``.
        """
        if isinstance(data, np.ndarray):
            self._arr = np.array(data, dtype=np.float64, copy=True)
        else:
            self._arr = np.asarray(data, dtype=np.float64)

    def __array__(self, dtype=None, copy=None) -> np.ndarray:
        """Expose the NumPy array protocol compatible with NumPy 1.x and 2.x.

        Args:
            dtype: Optional target dtype.
            copy: Optional explicit copy flag.

        Returns:
            Backed or copied NumPy array.
        """
        return np.array(self._arr, dtype=dtype, copy=bool(copy) if copy is not None else False)


class SeabornStubMixin:
    """Mixin installing a lightweight ``seaborn`` stub when ``seaborn`` is unavailable.

    Notes:
        Clears cached ``simulation.plot*`` modules on setup/teardown so tests bind
        cleanly to the stubbed (or real) ``seaborn`` module without cross-test leaks.
    """

    def setUp(self) -> None:
        """Install the stub ``seaborn`` module if the real package is absent."""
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

            for mod_name in list(sys.modules):
                if mod_name in ("plot_results", "simulation.plot_results") or mod_name.startswith("simulation.plot"):
                    sys.modules.pop(mod_name, None)

    def tearDown(self) -> None:
        """Restore the original ``sys.modules['seaborn']`` state and clear stubbed plot caches."""
        if self._installed_stub:
            for mod_name in list(sys.modules):
                if mod_name in ("plot_results", "simulation.plot_results") or mod_name.startswith("simulation.plot"):
                    sys.modules.pop(mod_name, None)
            if self._orig_seaborn is None:
                sys.modules.pop("seaborn", None)
            else:
                sys.modules["seaborn"] = self._orig_seaborn


DEFAULT_MOCK_SETUP_PY = textwrap.dedent("""\
    from setuptools import setup
    setup_dict = {
        'name': 'hera_matlab-R2025b',
        'version': '25.2',
        'package_data': {'hera_matlab': ['hera_matlab.ctf']},
    }
    if __name__ == '__main__':
        setup(**setup_dict)
""")

TOP_LEVEL_MOCK_SETUP_PY = (
    "from setuptools import setup\n"
    "setup_dict = {'name': 'hera_matlab-R2025b', 'version': '25.2', "
    "'package_data': {'hera_matlab': ['hera_matlab.ctf']}}\n"
    "setup(**setup_dict)\n"
)

DEFAULT_MOCK_INIT_PY = textwrap.dedent("""\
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
""")

WARN_RECORDING_MOCK_INIT_PY = textwrap.dedent("""\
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
""")


def write_mock_mathworks_dist(
    dist_dir: Path,
    *,
    init_content: str | None = None,
    setup_content: str | None = None,
    crlf_init: bool = False,
) -> Path:
    """Create a minimal mock MathWorks-generated ``hera_matlab`` distribution tree.

    Args:
        dist_dir: Root directory of the mock distribution.
        init_content: Custom source for ``hera_matlab/__init__.py`` (defaults to ``DEFAULT_MOCK_INIT_PY``).
        setup_content: Custom source for ``setup.py`` (defaults to ``DEFAULT_MOCK_SETUP_PY``).
        crlf_init: When ``True``, write ``__init__.py`` with CRLF line endings.

    Returns:
        Path to the nested ``hera_matlab`` package directory.
    """
    pkg = dist_dir / "hera_matlab"
    pkg.mkdir(parents=True, exist_ok=True)
    (dist_dir / "setup.py").write_text(
        setup_content if setup_content is not None else DEFAULT_MOCK_SETUP_PY,
        encoding="utf-8",
    )
    init_txt = init_content if init_content is not None else DEFAULT_MOCK_INIT_PY
    if crlf_init:
        init_txt = init_txt.replace("\n", "\r\n")
    (pkg / "__init__.py").write_text(init_txt, encoding="utf-8")
    return pkg


def build_synthetic_simulation_frames() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Build deterministic simulation result and candidate rank DataFrames for plot tests.

    Returns:
        Tuple ``(df_results, df_ranks)`` spanning all benchmark suites, candidate
        scales, noise levels, sample sizes, effect magnitudes, and correlations.
    """
    methods = ["HERA", "TOPSIS", "Borda", "Wilcoxon-Copeland"]
    res_rows = []
    rank_rows = []
    for suite in ("Core", "Compensatory", "Sample Size Sensitivity", "Effect Magnitude Sensitivity", "Correlation Sensitivity"):
        for num_candidates in (10, 12):
            for noise in (2.0, 4.0):
                sample_sizes = (25, 100) if suite == "Sample Size Sensitivity" else (50,)
                effects = ("Small", "Large") if suite == "Effect Magnitude Sensitivity" else ("Medium",)
                corrs = (0.5,) if suite == "Correlation Sensitivity" else (0.0,)
                for n_s in sample_sizes:
                    for eff in effects:
                        for corr in corrs:
                            scen_id = f"SC_{suite[:2]}_{num_candidates}_{int(noise)}_{n_s}_{eff[0]}_{corr}"
                            for it in range(3):
                                for m_idx, method in enumerate(methods):
                                    res_rows.append({
                                        "ScenarioID": scen_id,
                                        "Suite": suite,
                                        "Candidates": num_candidates,
                                        "SampleSize": n_s,
                                        "Noise": noise,
                                        "EffectMagnitude": eff,
                                        "Correlation": corr,
                                        "Iteration": it,
                                        "Method": method,
                                        "TopChoice": 1.0 if method == "HERA" else 0.5,
                                        "CompleteRank": 1.0 if method == "HERA" else 0.0,
                                        "KendallTau": 0.9 - 0.05 * m_idx,
                                        "SpearmanRho": 0.92 - 0.04 * m_idx,
                                        "FalseSuperiority": 0.02 + 0.02 * m_idx,
                                        "CompensatoryError": 0.0 if method == "HERA" else 0.3,
                                        "RankDisplacement": 0.2 * m_idx,
                                    })
                                    for c_idx in range(1, num_candidates + 1):
                                        rank_rows.append({
                                            "ScenarioID": scen_id,
                                            "Suite": suite,
                                            "Candidates": num_candidates,
                                            "SampleSize": n_s,
                                            "Noise": noise,
                                            "EffectMagnitude": eff,
                                            "Correlation": corr,
                                            "Iteration": it,
                                            "Method": method,
                                            "Candidate": f"C{c_idx}",
                                            "TrueRank": c_idx,
                                            "PredictedRank": c_idx if (method == "HERA" or c_idx > 2) else (3 - c_idx),
                                        })
    return pd.DataFrame(res_rows), pd.DataFrame(rank_rows)


def load_coverage_summary_module():
    """Dynamically load ``.github/scripts/summarize_matlab_coverage.py`` for unit testing.

    Returns:
        Imported Python module object.
    """
    script_path = REPO_ROOT / ".github" / "scripts" / "summarize_matlab_coverage.py"
    spec = importlib.util.spec_from_file_location("summarize_matlab_coverage", script_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not load module spec from {script_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module
