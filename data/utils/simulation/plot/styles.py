"""
Publication Styling, Colorblind Palette & Method Specifications.

Defines the global matplotlib/seaborn publication theme, Wong/Okabe-Ito
colorblind-safe method palette, concentric marker specifications, and shared
boxplot/dodge style configurations (mirroring +HERA/design.m).

Author: Lukas von Erdmannsdorff
"""

from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

# Colorblind-safe palette (Okabe-Ito / Seaborn Colorblind)
COLORS: Dict[str, str] = {
    "HERA": "#0173b2",              # Accessible Blue
    "TOPSIS": "#de8f05",            # High-contrast Amber
    "Borda": "#029e73",             # Jade Green
    "Wilcoxon-Copeland": "#cc78bc", # Soft Purple
    "Copeland": "#cc78bc"           # Backwards compatibility alias
}

# Concentric marker and hierarchical linestyle specifications
# Guarantees that when methods achieve identical values (e.g. 1.0 or 0.0),
# all 4 methods remain distinctly visible as a nested 'bullseye' target
# and through interleaved dashed/dotted line styles.
METHOD_SPECS: Dict[str, Dict[str, Any]] = {
    "HERA": {
        "color": "#0173b2",       # Blue
        "linestyle": "-",          # Solid
        "linewidth": 2.8,
        "marker": "o",             # Large filled circle
        "markersize": 9.5,
        "markerfacecolor": "#0173b2",
        "markeredgecolor": "white",
        "markeredgewidth": 1.2,
        "alpha": 0.85,
        "zorder": 10
    },
    "TOPSIS": {
        "color": "#de8f05",       # Amber
        "linestyle": "--",         # Dashed
        "linewidth": 2.2,
        "dashes": (4, 2),
        "marker": "s",             # Open square
        "markersize": 8.0,
        "markerfacecolor": "none",
        "markeredgecolor": "#de8f05",
        "markeredgewidth": 2.0,
        "alpha": 0.90,
        "zorder": 9
    },
    "Borda": {
        "color": "#029e73",       # Green
        "linestyle": ":",          # Dotted
        "linewidth": 2.2,
        "dashes": (1.5, 2),
        "marker": "^",             # Open triangle
        "markersize": 6.5,
        "markerfacecolor": "none",
        "markeredgecolor": "#029e73",
        "markeredgewidth": 2.0,
        "alpha": 0.95,
        "zorder": 8
    },
    "Wilcoxon-Copeland": {
        "color": "#cc78bc",       # Purple
        "linestyle": "-.",         # Dash-dot
        "linewidth": 1.8,
        "dashes": (5, 2, 1.5, 2),
        "marker": "D",             # Small filled diamond
        "markersize": 4.5,
        "markerfacecolor": "#cc78bc",
        "markeredgecolor": "white",
        "markeredgewidth": 0.8,
        "alpha": 0.95,
        "zorder": 7
    },
    "Copeland": {
        "color": "#cc78bc",       # Purple
        "linestyle": "-.",         # Dash-dot
        "linewidth": 1.8,
        "dashes": (5, 2, 1.5, 2),
        "marker": "D",             # Small filled diamond
        "markersize": 4.5,
        "markerfacecolor": "#cc78bc",
        "markeredgecolor": "white",
        "markeredgewidth": 0.8,
        "alpha": 0.95,
        "zorder": 7
    }
}

# Canonical method ordering (4 primary methods and 5-entry legacy-alias variant)
TARGET_METHODS: List[str] = ["HERA", "TOPSIS", "Borda", "Wilcoxon-Copeland"]
TARGET_METHODS_WITH_ALIAS: List[str] = [
    "HERA", "TOPSIS", "Borda", "Wilcoxon-Copeland", "Copeland"
]

# Horizontal dodge offsets for side-by-side candidate rank errorbars
DODGE_OFFSETS: Dict[str, float] = {
    "HERA": -0.22,
    "TOPSIS": -0.07,
    "Borda": 0.08,
    "Wilcoxon-Copeland": 0.23,
    "Copeland": 0.23,
}

# Standardized publication boxplot styling shared across pooled distribution panels
BOXPLOT_STYLE: Dict[str, Dict[str, Any]] = {
    "boxprops": dict(linewidth=1.2, edgecolor="#333333"),
    "medianprops": dict(linewidth=2.0, color="#111111"),
    "whiskerprops": dict(linewidth=1.1, color="#333333"),
    "capprops": dict(linewidth=1.1, color="#333333"),
    "flierprops": dict(marker=".", markersize=3, alpha=0.35, markeredgecolor="none"),
}


def apply_publication_style() -> None:
    """Applies the standardized publication matplotlib/seaborn theme.

    Syntax:
        apply_publication_style()

    Description:
        Configures Seaborn's whitegrid paper context and Matplotlib rcParams for
        clean sans-serif typography, crisp axis borders, and subtle dashed grids
        calibrated for 300 DPI print and digital publication graphics.

    Parameters:
        None

    Returns:
        None

    Author:
        Lukas von Erdmannsdorff
    """
    sns.set_theme(style="whitegrid", context="paper", font_scale=1.2)
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["axes.edgecolor"] = "#333333"
    plt.rcParams["axes.linewidth"] = 0.8
    plt.rcParams["grid.color"] = "#E0E0E0"
    plt.rcParams["grid.linestyle"] = "--"
    plt.rcParams["grid.alpha"] = 0.7


# Apply publication theme on import to guarantee consistent styling across all figures
apply_publication_style()

__all__ = [
    "COLORS",
    "METHOD_SPECS",
    "TARGET_METHODS",
    "TARGET_METHODS_WITH_ALIAS",
    "DODGE_OFFSETS",
    "BOXPLOT_STYLE",
    "apply_publication_style",
]
