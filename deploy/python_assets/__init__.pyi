"""
Type stubs for HERA-Matlab Python Package.
Provides PEP-561 static typing and IDE autocompletion for the MATLAB Runtime handle API.
"""

from pathlib import Path
from types import TracebackType
from typing import Any, Dict, Optional, Sequence, Type, Union

__version__: str = ...


class HeraRuntimeHandle:
    """
    Wrapped MATLAB Runtime package handle returned by ``hera_matlab.initialize()``.

    Supports context-manager usage (``with hera_matlab.initialize() as hera:``).
    """

    def __enter__(self) -> "HeraRuntimeHandle": ...
    def __exit__(
        self,
        exc_type: Optional[Type[BaseException]],
        exc_val: Optional[BaseException],
        exc_tb: Optional[TracebackType],
    ) -> None: ...

    def start_ranking(
        self,
        *args: Union[str, int, float, Path, Dict[str, Any]],
        nargout: int = ...,
        **kwargs: Any,
    ) -> None:
        """
        Runs HERA in batch/configFile, unit-test, convergence-analysis, data-preparation,
        or multi-task aggregation mode.

        MATLAB name-value pairs must be passed positionally, e.g.:
            ``hera.start_ranking('configFile', 'path/to/config.json', nargout=0)``
            ``hera.start_ranking('runtest', 'true', nargout=0)``
            ``hera.start_ranking('convergence', 'true', 'sims', 50, nargout=0)``
            ``hera.start_ranking('prepare', 'path/to/prepare_config.json', nargout=0)``
            ``hera.start_ranking('multitask', 'path/to/multitask_config.json', nargout=0)``
        """
        ...

    def run_ranking(
        self,
        userInput: Dict[str, Any],
        *,
        nargout: int = ...,
        **kwargs: Any,
    ) -> Optional[Dict[str, Any]]:
        """
        Executes the HERA ranking analysis directly from Python (Direct Injection or File Mode).

        NumPy arrays, Pandas DataFrames/Series, numeric lists/tuples, Path objects,
        and None sentinels are automatically marshaled for MATLAB Runtime.
        """
        ...

    def prepare_data(
        self,
        inputConfig: Union[Dict[str, Any], str, Path],
        *,
        nargout: int = ...,
        **kwargs: Any,
    ) -> Optional[Dict[str, Any]]:
        """
        Prepares M >= 2 metrics into a single weight-free, ratio-calibrated composite
        matrix ready for HERA Stage 1 ('M1') ranking (File Mode, JSON Config, or In-Memory Mode).
        """
        ...

    def aggregate_tasks(
        self,
        inputConfig: Union[Dict[str, Any], str, Path],
        *,
        nargout: int = ...,
        **kwargs: Any,
    ) -> Optional[Dict[str, Any]]:
        """
        Aggregates model rankings across T >= 2 independent tasks (End-to-End, Zero-Recompute,
        or In-Memory Mode) using weight-free Mid-Rank Borda ('additive') and Soft-Veto geometric
        utility ('soft_veto') with recombination bootstrap CIs, Piepho CLDs, and LOO diagnostics.
        """
        ...

    def terminate(self) -> None:
        """Terminates this package handle instance."""
        ...


def warn_if_outdated() -> None:
    """Checks asynchronously whether a newer release is available on PyPI."""
    ...


def initialize() -> HeraRuntimeHandle:
    """
    Initialize the MATLAB Runtime package and return a wrapped HERA handle.
    Raises RuntimeError/ImportError/EnvironmentError if the MATLAB Runtime cannot be found.
    """
    ...


def initialize_runtime(option_list: Sequence[str]) -> None:
    """
    Initialize the MATLAB Runtime with startup options (e.g., ``['-nodisplay']``).
    Must be called before the first ``initialize()`` call.
    """
    ...


def terminate_runtime() -> None:
    """
    Gracefully shut down the process-wide MATLAB Runtime.
    Irreversible within the current Python process.
    """
    ...
