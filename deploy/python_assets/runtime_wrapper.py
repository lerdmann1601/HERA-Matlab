
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

try:
    import numpy as np
    HAS_NUMPY = True
except ImportError:
    HAS_NUMPY = False

try:
    import matlab
    HAS_MATLAB = True
except ImportError:
    HAS_MATLAB = False

try:
    import pandas as pd
    HAS_PANDAS = True
except ImportError:
    HAS_PANDAS = False

# Config keys whose top-level sequence must remain a MATLAB cell array (not collapsed into a numeric matrix).
_CELL_LIST_KEYS = frozenset({"custom_data", "metric_names", "dataset_names", "available_metrics"})


def _is_plain_number(val: Any) -> bool:
    """Returns True for real Python/NumPy numeric scalars (excluding booleans)."""
    if isinstance(val, bool):
        return False
    if isinstance(val, (int, float)):
        return True
    if HAS_NUMPY and isinstance(val, np.number) and not isinstance(val, (np.bool_, np.complexfloating)):
        return True
    return False


def _is_rectangular_numeric_seq(seq: Union[List[Any], Tuple[Any, ...]]) -> bool:
    """Returns True if seq is a non-empty 1D or rectangular 2D sequence of real numbers."""
    if not seq:
        return False
    if all(_is_plain_number(x) for x in seq):
        return True
    if all(isinstance(row, (list, tuple)) and len(row) > 0 for row in seq):
        row_len = len(seq[0])
        return all(len(row) == row_len and all(_is_plain_number(x) for x in row) for row in seq)
    return False


class HeraSmartWrapper:
    """
    A smart wrapper around the MATLAB Runtime instance.

    This class acts as a proxy, intercepting specific method calls to provide
    enhanced functionality (automatic NumPy/Pandas/Python data marshaling and
    context-manager lifecycle management) while delegating all other calls to
    the underlying MATLAB Runtime object.

    Notes:
        - MATLAB Runtime handles are NOT thread-safe; avoid concurrent calls
          across Python threads on the same handle.
        - Calling ``hera_matlab.terminate_runtime()`` shuts down the MCR
          permanently for the current Python process and cannot be reversed.

    Attributes:
        _hera: The original MATLAB Runtime instance.
    """

    def __init__(self, original_instance: Any):
        """
        Initializes the wrapper.

        Args:
            original_instance: The instantiated MATLAB Runtime object.
        """
        self._hera = original_instance

    def __enter__(self) -> "HeraSmartWrapper":
        return self

    def __exit__(self, exc_type: Any, exc_val: Any, exc_tb: Any) -> None:
        self.terminate()

    def terminate(self) -> None:
        """Terminates this package instance (does not terminate the process-wide MCR)."""
        if self._hera is not None and hasattr(self._hera, "terminate"):
            self._hera.terminate()

    def __getattr__(self, name: str) -> Any:
        """
        Delegates attribute access to the underlying instance.

        Args:
            name: The name of the attribute to access.

        Returns:
            The attribute from the original MATLAB Runtime instance.
        """
        return getattr(self._hera, name)

    def start_ranking(self, *args: Any, **kwargs: Any) -> Any:
        """
        Delegates start_ranking to MATLAB Runtime after normalizing Path/scalar arguments.
        """
        converted_args: List[Any] = []
        for arg in args:
            if isinstance(arg, Path):
                converted_args.append(str(arg))
            elif isinstance(arg, dict):
                converted_args.append(self._convert_numpy_to_matlab(arg))
            elif HAS_NUMPY and isinstance(arg, np.generic):
                converted_args.append(arg.item())
            else:
                converted_args.append(arg)
        return self._hera.start_ranking(*converted_args, **kwargs)

    def run_ranking(self, userInput: Dict[str, Any], **kwargs: Any) -> Any:
        """
        Intercepts the run_ranking call to perform automatic type conversion.

        Recursively converts NumPy arrays, Pandas objects, numeric Python lists/tuples,
        NumPy scalars, Path objects, and None sentinels within the input dictionary
        into MATLAB-compatible types before passing them to the runtime.

        Args:
            userInput: The configuration dictionary for the ranking.
            **kwargs: Additional keyword arguments passed to the runtime.

        Returns:
            The result from the MATLAB run_ranking function with MATLAB numeric
            arrays converted back to NumPy arrays (when NumPy is installed).
        """
        converted_input = self._convert_numpy_to_matlab(userInput)
        result = self._hera.run_ranking(converted_input, **kwargs)

        # Convert MATLAB arrays back to NumPy (only when both libraries are available)
        if HAS_NUMPY and HAS_MATLAB:
            return self._convert_matlab_to_python(result)

        return result

    def _convert_matlab_to_python(self, data: Any) -> Any:
        """
        Recursively converts MATLAB types back to Python/NumPy types.
        """
        if isinstance(data, dict):
            return {k: self._convert_matlab_to_python(v) for k, v in data.items()}
        elif isinstance(data, list):
            return [self._convert_matlab_to_python(v) for v in data]
        elif isinstance(data, tuple):
            return tuple(self._convert_matlab_to_python(v) for v in data)

        # Convert MATLAB arrays to NumPy
        if HAS_MATLAB and HAS_NUMPY:
            mod_name = getattr(type(data), "__module__", "") or ""
            if hasattr(data, "_is_matlab_array") or mod_name == "matlab" or mod_name.startswith("matlab."):
                try:
                    return np.array(data)
                except Exception:
                    pass

        return data

    def _convert_numpy_to_matlab(self, data: Any, key: Optional[str] = None) -> Any:
        """
        Recursively converts Python/NumPy/Pandas inputs into MATLAB-compatible types.
        """
        if data is None:
            return matlab.double([]) if HAS_MATLAB else []

        if isinstance(data, Path):
            return str(data)

        if isinstance(data, dict):
            return {k: self._convert_numpy_to_matlab(v, key=k) for k, v in data.items()}

        if HAS_NUMPY and isinstance(data, np.generic):
            if isinstance(data, np.complexfloating):
                raise TypeError("Complex numeric inputs are not supported by HERA.")
            return data.item()

        if isinstance(data, (list, tuple)):
            # Convert homogeneous 1D/2D numeric sequences (e.g., alphas, selected_permutations)
            # to matlab.double so MATLAB receives a numeric array rather than a cell array.
            if HAS_MATLAB and key not in _CELL_LIST_KEYS and _is_rectangular_numeric_seq(data):
                try:
                    if isinstance(data[0], (list, tuple)):
                        as_float_2d: List[List[float]] = [[float(x) for x in row] for row in data]
                        return matlab.double(as_float_2d)
                    as_float_1d: List[float] = [float(x) for x in data]
                    return matlab.double(as_float_1d)
                except Exception:
                    pass
            return [self._convert_numpy_to_matlab(v) for v in data]

        # Handle Pandas Types (including nullable Int64/Float64 with pd.NA)
        if HAS_PANDAS and isinstance(data, (pd.DataFrame, pd.Series)):
            try:
                arr = data.to_numpy(dtype=np.float64, na_value=np.nan)
            except (TypeError, ValueError):
                arr = data.to_numpy()
            return self._convert_numpy_to_matlab(arr, key=key)

        # Handle NumPy Arrays
        if HAS_NUMPY and isinstance(data, np.ndarray):
            if np.issubdtype(data.dtype, np.complexfloating):
                raise TypeError("Complex NumPy arrays are not supported by HERA.")
            if data.ndim == 0:
                return data.item()
            # Check for numeric type
            if HAS_MATLAB and np.issubdtype(data.dtype, np.number) and not np.issubdtype(data.dtype, np.bool_):
                contiguous = np.ascontiguousarray(data, dtype=np.float64)
                try:
                    # PERFORMANCE OPTIMIZATION (R2022a+):
                    # Modern MATLAB supports direct conversion from contiguous float64 NumPy arrays
                    # via the buffer protocol. This is significantly faster than .tolist().
                    return matlab.double(contiguous)
                except Exception:
                    # FALLBACK: Use .tolist() for older versions or edge cases
                    # where direct buffer access might fail.
                    try:
                        return matlab.double(contiguous.tolist())
                    except Exception:
                        # Fallback or pass through if conversion fails
                        return data
            return data

        return data
