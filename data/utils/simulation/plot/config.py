"""
Plotting Configuration Defaults & Directory Resolution.

Centralizes simulation baseline constants (with standalone fallbacks) and
canonical directory paths for the HERA publication visualization sub-package.

Author: Lukas von Erdmannsdorff
"""

from pathlib import Path

# Import simulation configuration parameters with standalone fallback defaults
try:
    from ..config import (
        DEFAULT_CANDIDATES,
        DEFAULT_SAMPLE_SIZE,
        DEFAULT_NOISE,
        DEFAULT_EFFECT,
        DEFAULT_CORRELATION,
        NUM_CANDIDATES_LIST,
        SUITE_CORE,
        SUITE_SAMPLE_SIZE,
        SUITE_EFFECT,
        SUITE_CORRELATION,
    )
except ImportError:
    try:
        from simulation.config import (
            DEFAULT_CANDIDATES,
            DEFAULT_SAMPLE_SIZE,
            DEFAULT_NOISE,
            DEFAULT_EFFECT,
            DEFAULT_CORRELATION,
            NUM_CANDIDATES_LIST,
            SUITE_CORE,
            SUITE_SAMPLE_SIZE,
            SUITE_EFFECT,
            SUITE_CORRELATION,
        )
    except ImportError:
        DEFAULT_CANDIDATES = 12
        DEFAULT_SAMPLE_SIZE = 50
        DEFAULT_NOISE = 4.0
        DEFAULT_EFFECT = "Medium"
        DEFAULT_CORRELATION = 0.0
        NUM_CANDIDATES_LIST = [10, 12, 14]
        SUITE_CORE = "Core"
        SUITE_SAMPLE_SIZE = "Sample Size Sensitivity"
        SUITE_EFFECT = "Effect Magnitude Sensitivity"
        SUITE_CORRELATION = "Correlation Sensitivity"

# --- Directory Configuration ---
_PLOT_DIR = Path(__file__).parent.resolve()
if _PLOT_DIR.name == "plot" and _PLOT_DIR.parent.name == "simulation":
    BASE_DIR = _PLOT_DIR.parent
    UTILS_DIR = BASE_DIR.parent
    DATA_DIR = UTILS_DIR.parent
elif _PLOT_DIR.name == "simulation":
    BASE_DIR = _PLOT_DIR
    UTILS_DIR = BASE_DIR.parent
    DATA_DIR = UTILS_DIR.parent
else:
    BASE_DIR = _PLOT_DIR.parent if _PLOT_DIR.name == "plot" else _PLOT_DIR
    UTILS_DIR = BASE_DIR
    DATA_DIR = BASE_DIR.parent

RESULTS_FILE = DATA_DIR / "simulation_results.csv"
SUMMARY_FILE = DATA_DIR / "global_summary.csv"
OUTPUT_DIR = DATA_DIR / "plots"

__all__ = [
    "BASE_DIR",
    "UTILS_DIR",
    "DATA_DIR",
    "RESULTS_FILE",
    "SUMMARY_FILE",
    "OUTPUT_DIR",
    "DEFAULT_CANDIDATES",
    "DEFAULT_SAMPLE_SIZE",
    "DEFAULT_NOISE",
    "DEFAULT_EFFECT",
    "DEFAULT_CORRELATION",
    "NUM_CANDIDATES_LIST",
    "SUITE_CORE",
    "SUITE_SAMPLE_SIZE",
    "SUITE_EFFECT",
    "SUITE_CORRELATION",
]
