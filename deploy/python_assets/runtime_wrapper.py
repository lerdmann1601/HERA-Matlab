
import io
import json
import re
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple, Union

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
_CELL_LIST_KEYS = frozenset({
    "custom_data",
    "metric_names",
    "dataset_names",
    "available_metrics",
    "subject_ids",
    "tasks",
    "method_names",
    "task_names",
    "all_sig_matrices",
})

# Patterns matching HERA's console log paths in run_ranking, aggregate_tasks, run_unit_test, and convergence_analysis
_LOG_FILE_LINE_RE = re.compile(r"^\s*Log File:\s+(.+?\.txt)(?:\s+\(.*\))?\s*$", re.MULTILINE)
_RANKING_DIR_QUOTED_RE = re.compile(r'"([^"\r\n]*Ranking_\d{8}_\d{6}(?:_\d+)?)"')
_MULTITASK_DIR_QUOTED_RE = re.compile(r'"([^"\r\n]*MultiTask_\d{8}_\d{6}(?:_\d+)?)"')
_SAVING_TO_DIR_RE = re.compile(
    r"^\s*(?:Auto-Log Mode|Custom Log Path)\s+enabled\.\s+Saving to:\s+(.+?)(?:\s+\((?:Documents|TempDir).*\))?\s*$",
    re.MULTILINE,
)
_DIARY_GLOB_PATTERNS: Tuple[str, ...] = (
    "Ranking_*/Ranking_*.txt",
    "MultiTask_*/MultiTask_*.txt",
    "HERA_Validation_*.txt",
    "Robustness_Report_*/conv_log_*.txt",
    "conv_log_*.txt",
)
_MULTITASK_DIARY_GLOB_PATTERNS: Tuple[str, ...] = (
    "MultiTask_*/MultiTask_*.txt",
    "Ranking_*/Ranking_*.txt",
    "HERA_Validation_*.txt",
    "Robustness_Report_*/conv_log_*.txt",
    "conv_log_*.txt",
)


class _TeeStringIO(io.StringIO):
    """
    ``io.StringIO`` subclass accepted by MATLAB Compiler SDK's ``stdout``/``stderr`` kwargs.

    Mirrors MATLAB console output/warnings to Python's active ``sys.stdout`` or
    ``sys.stderr`` (including Jupyter notebook cells) while keeping an in-memory buffer
    so empty MATLAB ``diary`` files created under ``matlab_pysdk`` can be backfilled
    on disk once the call finishes.
    """

    def __init__(self, target_stream_name: str = "stdout") -> None:
        super().__init__()
        self._target_stream_name = target_stream_name

    def write(self, s: str) -> int:
        written = super().write(s)
        target = getattr(sys, self._target_stream_name, None)
        if target is not None and target is not self:
            try:
                target.write(s)
                target.flush()
            except Exception:
                pass
        return written


def _extract_output_dir_from_config_file(config_path: str) -> Optional[Path]:
    """Safely extracts ``output_dir`` from a HERA batch or convergence JSON config file."""
    try:
        raw = Path(config_path).expanduser().read_text(encoding="utf-8")
        payload = json.loads(raw)
        if not isinstance(payload, dict):
            return None
        # Batch configs nest settings under "userInput", "prepareConfig"/"prepare", or "multitaskConfig"/"multitask"
        section = payload
        for wrapper_key in ("userInput", "prepareConfig", "prepare", "multitaskConfig", "multitask"):
            nested = payload.get(wrapper_key)
            if isinstance(nested, dict):
                section = nested
                break
        out_dir = section.get("output_dir")
        if isinstance(out_dir, str) and out_dir.strip():
            return Path(out_dir).expanduser()
    except Exception:
        pass
    return None


def _collect_base_dirs_from_start_args(args: Sequence[Any]) -> List[Path]:
    """Derives candidate log/output directories from ``start_ranking`` arguments."""
    dirs: List[Path] = []
    if len(args) == 1 and isinstance(args[0], dict):
        raw_out = args[0].get("output_dir")
        if isinstance(raw_out, (str, Path)) and str(raw_out).strip():
            dirs.append(Path(raw_out).expanduser())
    else:
        for idx in range(0, len(args) - 1, 2):
            key = str(args[idx]).strip().lower()
            val = args[idx + 1]
            if key == "configfile" and isinstance(val, (str, Path)):
                val_str = str(val).strip()
                cfg_out = _extract_output_dir_from_config_file(val_str) if val_str else None
                if cfg_out is not None:
                    dirs.append(cfg_out)
            elif key in ("convergence", "prepare", "multitask") and isinstance(val, (str, Path)):
                val_str = str(val).strip()
                if val_str.lower().endswith(".json"):
                    cfg_out = _extract_output_dir_from_config_file(val_str)
                    if cfg_out is not None:
                        dirs.append(cfg_out)
            elif key == "logpath" and isinstance(val, (str, Path)):
                val_str = str(val).strip()
                if val_str and val_str.lower() != "interactive":
                    dirs.append(Path(val_str).expanduser())
    dirs.append(Path.cwd())
    return dirs


def _backfill_empty_diary_log(
    captured_text: str,
    *,
    call_start_ts: float,
    base_dirs: Sequence[Path],
    result: Any = None,
    stderr_text: str = "",
    prefer_multitask: bool = False,
) -> Optional[Path]:
    """
    Writes captured MATLAB stdout (and any non-empty stderr warnings/diagnostics) into
    the 0-byte ``diary`` file created during a Python-SDK run (``Ranking_*.txt``,
    ``MultiTask_*.txt``, ``HERA_Validation_*.txt``, or ``conv_log_*.txt``).

    Safety guarantees:
    - Never creates new files; only populates an existing 0-byte file created by MATLAB.
    - Never overwrites non-empty files (safe if a future MATLAB Runtime populates ``diary``
      or if MATLAB already persisted isolated per-task ``Tasks/*/Ranking_*/*.txt`` logs).
    - Never touches stale 0-byte files from earlier runs (verified via timestamp / exact path).
    - Never raises I/O errors that could mask a completed ranking result.
    """
    norm_stdout = captured_text.replace("\r\n", "\n") if captured_text else ""
    norm_stderr = stderr_text.replace("\r\n", "\n") if stderr_text else ""
    if not norm_stdout and not norm_stderr:
        return None

    if norm_stdout and norm_stderr:
        sep = "" if norm_stdout.endswith("\n") else "\n"
        normalized_text = f"{norm_stdout}{sep}\n--- MATLAB stderr ---\n{norm_stderr}"
    elif norm_stdout:
        normalized_text = norm_stdout
    else:
        normalized_text = f"--- MATLAB stderr ---\n{norm_stderr}"

    exact_candidates: List[Path] = []

    # 1. Exact path from returned results (output_files.log_file, meta.output_dir, or meta.timestamp + base_dirs).
    #    Note: export_results.m stores base_name (e.g. "Ranking_20261214_121245"), so avoid double-prefixing.
    if isinstance(result, dict):
        output_files = result.get("output_files")
        if isinstance(output_files, dict):
            raw_log_file = output_files.get("log_file")
            if isinstance(raw_log_file, str) and raw_log_file.strip():
                exact_candidates.append(Path(raw_log_file.strip()))

        meta = result.get("meta")
        if isinstance(meta, dict):
            raw_out_dir = meta.get("output_dir")
            if isinstance(raw_out_dir, str) and raw_out_dir.strip():
                run_out_dir = Path(raw_out_dir.strip())
                exact_candidates.append(run_out_dir / f"{run_out_dir.name}.txt")

            ts = meta.get("timestamp")
            if isinstance(ts, str) and ts.strip():
                ts_clean = ts.strip()
                is_multitask = meta.get("scope") == "fixed_tasks" or ts_clean.startswith("MultiTask_")
                if is_multitask:
                    folder_name = ts_clean if ts_clean.startswith("MultiTask_") else f"MultiTask_{ts_clean}"
                else:
                    folder_name = ts_clean if ts_clean.startswith("Ranking_") else f"Ranking_{ts_clean}"
                for base in base_dirs:
                    exact_candidates.append(base / folder_name / f"{folder_name}.txt")

    # 2. Exact path printed by run_unit_test.m or convergence_analysis.m ("Log File: ...")
    for match in _LOG_FILE_LINE_RE.finditer(captured_text):
        exact_candidates.append(Path(match.group(1).strip()))

    # 3. Exact run folder printed by aggregate_tasks.m or run_ranking.m
    #    Prioritize MultiTask_<ts> over Ranking_<ts> so outer logs are matched first.
    for match in _MULTITASK_DIR_QUOTED_RE.finditer(captured_text):
        run_dir = Path(match.group(1).strip())
        exact_candidates.append(run_dir / f"{run_dir.name}.txt")
    for match in _RANKING_DIR_QUOTED_RE.finditer(captured_text):
        run_dir = Path(match.group(1).strip())
        exact_candidates.append(run_dir / f"{run_dir.name}.txt")

    seen: Set[str] = set()
    for candidate in exact_candidates:
        key = str(candidate)
        if key in seen:
            continue
        seen.add(key)
        try:
            if candidate.is_file() and candidate.stat().st_size == 0:
                candidate.write_text(normalized_text, encoding="utf-8")
                return candidate
        except OSError:
            continue

    # 4. Early-abort fallback: find the newest 0-byte HERA diary created during this call
    search_dirs: List[Path] = list(base_dirs)
    for match in _SAVING_TO_DIR_RE.finditer(captured_text):
        search_dirs.append(Path(match.group(1).strip()))

    min_mtime = call_start_ts - 2.0
    fallback_matches: List[Tuple[float, Path]] = []
    seen_dirs: Set[str] = set()
    glob_patterns = _MULTITASK_DIARY_GLOB_PATTERNS if prefer_multitask else _DIARY_GLOB_PATTERNS
    for base in search_dirs:
        dir_key = str(base)
        if dir_key in seen_dirs:
            continue
        seen_dirs.add(dir_key)
        try:
            if not base.is_dir():
                continue
            for pattern in glob_patterns:
                for path in base.glob(pattern):
                    try:
                        st = path.stat()
                        if path.is_file() and st.st_size == 0 and st.st_mtime >= min_mtime:
                            fallback_matches.append((st.st_mtime, path))
                    except OSError:
                        continue
        except OSError:
            continue

    if fallback_matches:
        if prefer_multitask:
            fallback_matches.sort(
                key=lambda item: (item[1].name.startswith("MultiTask_"), item[0]),
                reverse=True,
            )
        else:
            fallback_matches.sort(key=lambda item: item[0], reverse=True)
        target_log = fallback_matches[0][1]
        try:
            target_log.write_text(normalized_text, encoding="utf-8")
            return target_log
        except OSError:
            return None

    return None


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

        When called synchronously without an explicit ``stdout`` stream, tees MATLAB
        console output to ``sys.stdout`` and backfills the empty 0-byte MATLAB ``diary``
        log file created under ``matlab_pysdk`` (``Ranking_*.txt``, ``MultiTask_*.txt``,
        ``HERA_Validation_*.txt``, or ``conv_log_*.txt``).
        """
        converted_args: List[Any] = []
        for arg in args:
            if isinstance(arg, Path):
                converted_args.append(str(arg.expanduser()))
            elif isinstance(arg, dict):
                converted_args.append(self._convert_numpy_to_matlab(arg))
            elif HAS_NUMPY and isinstance(arg, np.generic):
                converted_args.append(arg.item())
            else:
                converted_args.append(arg)

        call_kwargs = dict(kwargs)
        is_async = bool(call_kwargs.get("background") or call_kwargs.get("async"))
        tee: Optional[_TeeStringIO] = None
        tee_err: Optional[_TeeStringIO] = None
        call_start = time.time()
        base_dirs: List[Path] = []
        is_multitask_call = any(
            str(args[idx]).strip().lower() == "multitask"
            for idx in range(0, len(args) - 1, 2)
        )

        if "stdout" not in call_kwargs and not is_async:
            tee = _TeeStringIO("stdout")
            call_kwargs["stdout"] = tee
            base_dirs = _collect_base_dirs_from_start_args(args)
        if "stderr" not in call_kwargs and not is_async:
            tee_err = _TeeStringIO("stderr")
            call_kwargs["stderr"] = tee_err

        try:
            return self._hera.start_ranking(*converted_args, **call_kwargs)
        finally:
            if tee is not None:
                _backfill_empty_diary_log(
                    tee.getvalue(),
                    call_start_ts=call_start,
                    base_dirs=base_dirs,
                    stderr_text=tee_err.getvalue() if tee_err is not None else "",
                    prefer_multitask=is_multitask_call,
                )

    def run_ranking(self, userInput: Dict[str, Any], **kwargs: Any) -> Any:
        """
        Intercepts the run_ranking call to perform automatic type conversion.

        Recursively converts NumPy arrays, Pandas objects, numeric Python lists/tuples,
        NumPy scalars, Path objects, and None sentinels within the input dictionary
        into MATLAB-compatible types before passing them to the runtime.

        When called synchronously without an explicit ``stdout`` stream, tees MATLAB
        console output to ``sys.stdout`` and backfills the empty 0-byte ``Ranking_*.txt``
        diary file created under ``matlab_pysdk``.

        Args:
            userInput: The configuration dictionary for the ranking.
            **kwargs: Additional keyword arguments passed to the runtime.

        Returns:
            The result from the MATLAB run_ranking function with MATLAB numeric
            arrays converted back to NumPy arrays (when NumPy is installed).
        """
        converted_input = self._convert_numpy_to_matlab(userInput)

        call_kwargs = dict(kwargs)
        is_async = bool(call_kwargs.get("background") or call_kwargs.get("async"))
        tee: Optional[_TeeStringIO] = None
        tee_err: Optional[_TeeStringIO] = None
        call_start = time.time()
        base_dirs: List[Path] = []

        if "stdout" not in call_kwargs and not is_async:
            tee = _TeeStringIO("stdout")
            call_kwargs["stdout"] = tee
            raw_out = userInput.get("output_dir") if isinstance(userInput, dict) else None
            if isinstance(raw_out, (str, Path)) and str(raw_out).strip():
                base_dirs.append(Path(raw_out).expanduser())
            base_dirs.append(Path.cwd())
        if "stderr" not in call_kwargs and not is_async:
            tee_err = _TeeStringIO("stderr")
            call_kwargs["stderr"] = tee_err

        result: Any = None
        try:
            result = self._hera.run_ranking(converted_input, **call_kwargs)
            # Convert MATLAB arrays back to NumPy (only when both libraries are available)
            if result is not None and HAS_NUMPY and HAS_MATLAB:
                result = self._convert_matlab_to_python(result)
            return result
        finally:
            if tee is not None:
                _backfill_empty_diary_log(
                    tee.getvalue(),
                    call_start_ts=call_start,
                    base_dirs=base_dirs,
                    result=result,
                    stderr_text=tee_err.getvalue() if tee_err is not None else "",
                )

    def prepare_data(self, inputConfig: Union[Dict[str, Any], str, Path], **kwargs: Any) -> Any:
        """
        Executes HERA's weight-free multi-metric data preparation tool (Aggregate-then-Rank
        for Stage 1 'M1') directly from Python.

        Accepts either a configuration dictionary (File Mode with ``folderPath``/``metric_names``
        or In-Memory Mode with ``custom_data`` containing NumPy/Pandas/numeric arrays) or a path
        to a preparation JSON config file. Tees MATLAB console output and warnings to
        ``sys.stdout``/``sys.stderr`` so diagnostics appear inline in Jupyter notebooks, and
        converts MATLAB outputs back to NumPy arrays.

        Args:
            inputConfig: Preparation configuration dictionary or path to a JSON config file.
            **kwargs: Additional keyword arguments passed to the MATLAB Runtime call.

        Returns:
            Dictionary with keys ``composite_matrix`` (NumPy 2D float64 array),
            ``diagnostics`` (dict with Spearman matrix, flags, thresholds), and
            ``output_files`` (dict of exported CSV/XLSX and report paths), or ``None``
            when invoked with ``nargout=0``.
        """
        if isinstance(inputConfig, Path):
            converted_input: Any = str(inputConfig.expanduser())
        elif isinstance(inputConfig, dict):
            converted_input = self._convert_numpy_to_matlab(inputConfig)
        else:
            converted_input = inputConfig

        call_kwargs = dict(kwargs)
        is_async = bool(call_kwargs.get("background") or call_kwargs.get("async"))
        if "stdout" not in call_kwargs and not is_async:
            call_kwargs["stdout"] = _TeeStringIO("stdout")
        if "stderr" not in call_kwargs and not is_async:
            call_kwargs["stderr"] = _TeeStringIO("stderr")

        result = self._hera.prepare_data(converted_input, **call_kwargs)
        if result is not None and HAS_NUMPY and HAS_MATLAB:
            result = self._convert_matlab_to_python(result)
        return result

    def aggregate_tasks(self, inputConfig: Union[Dict[str, Any], str, Path], **kwargs: Any) -> Any:
        """
        Executes HERA's weight-free multi-task ranking aggregation workflow
        (End-to-End Layer 1+2, Zero-Recompute on existing HERA runs, or In-Memory Mode)
        under the conditional ``fixed_tasks`` inference scope.

        Accepts either a configuration dictionary (with ``tasks`` containing raw metric
        folders/NumPy/Pandas arrays, ``result_path`` entries, or in-memory rank structs)
        or a path to a multi-task JSON configuration file. When called synchronously
        without an explicit ``stdout`` stream, tees MATLAB console output and warnings to
        ``sys.stdout``/``sys.stderr``, backfills the empty 0-byte ``MultiTask_*.txt``
        diary file on disk, and converts returned MATLAB numeric arrays back to NumPy.

        Args:
            inputConfig: Multi-task configuration dictionary or path to a JSON config file.
            **kwargs: Additional keyword arguments passed to the MATLAB Runtime call.

        Returns:
            Dictionary containing multi-task aggregation results (``summary``, ``tasks``,
            ``dominance_matrix``, ``rank_distribution``, ``boot_scores``, ``boot_ranks``,
            ``meta``, and ``output_files``), or ``None`` when invoked with ``nargout=0``.
        """
        if isinstance(inputConfig, Path):
            converted_input: Any = str(inputConfig.expanduser())
        elif isinstance(inputConfig, dict):
            converted_input = self._convert_numpy_to_matlab(inputConfig)
        else:
            converted_input = inputConfig

        call_kwargs = dict(kwargs)
        is_async = bool(call_kwargs.get("background") or call_kwargs.get("async"))
        tee: Optional[_TeeStringIO] = None
        tee_err: Optional[_TeeStringIO] = None
        call_start = time.time()
        base_dirs: List[Path] = []

        if "stdout" not in call_kwargs and not is_async:
            tee = _TeeStringIO("stdout")
            call_kwargs["stdout"] = tee
            if isinstance(inputConfig, dict):
                section = inputConfig
                for wrapper_key in ("multitaskConfig", "multitask"):
                    nested = inputConfig.get(wrapper_key)
                    if isinstance(nested, dict):
                        section = nested
                        break
                raw_out = section.get("output_dir")
                if isinstance(raw_out, (str, Path)) and str(raw_out).strip():
                    base_dirs.append(Path(raw_out).expanduser())
            elif isinstance(inputConfig, (str, Path)):
                cfg_str = str(inputConfig).strip()
                cfg_out = _extract_output_dir_from_config_file(cfg_str) if cfg_str else None
                if cfg_out is not None:
                    base_dirs.append(cfg_out)
            base_dirs.append(Path.cwd())
        if "stderr" not in call_kwargs and not is_async:
            tee_err = _TeeStringIO("stderr")
            call_kwargs["stderr"] = tee_err

        result: Any = None
        try:
            result = self._hera.aggregate_tasks(converted_input, **call_kwargs)
            if result is not None and HAS_NUMPY and HAS_MATLAB:
                result = self._convert_matlab_to_python(result)
            return result
        finally:
            if tee is not None:
                _backfill_empty_diary_log(
                    tee.getvalue(),
                    call_start_ts=call_start,
                    base_dirs=base_dirs,
                    result=result,
                    stderr_text=tee_err.getvalue() if tee_err is not None else "",
                    prefer_multitask=True,
                )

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
            return str(data.expanduser())

        if isinstance(data, dict):
            return {k: self._convert_numpy_to_matlab(v, key=k) for k, v in data.items()}

        if isinstance(data, complex):
            raise TypeError("Complex numeric inputs are not supported by HERA.")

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

        # Handle Pandas Types (DataFrame, Series, Index — numeric and string labels)
        if HAS_PANDAS and isinstance(data, (pd.DataFrame, pd.Series, pd.Index)):
            # Fail fast on complex Pandas dtypes BEFORE to_numpy(dtype=np.float64), which otherwise
            # silently discards imaginary parts with only a ComplexWarning.
            if isinstance(data, pd.DataFrame):
                if any(pd.api.types.is_complex_dtype(dt) for dt in data.dtypes):
                    raise TypeError("Complex Pandas inputs are not supported by HERA.")
            elif pd.api.types.is_complex_dtype(data.dtype):
                raise TypeError("Complex Pandas inputs are not supported by HERA.")

            if isinstance(data, pd.Index):
                if pd.api.types.is_numeric_dtype(data.dtype) and not pd.api.types.is_bool_dtype(data.dtype):
                    arr_idx = data.to_numpy(dtype=np.float64, na_value=np.nan)
                    return self._convert_numpy_to_matlab(arr_idx, key=key)
                return [self._convert_numpy_to_matlab(v) for v in data.tolist()]
            try:
                if isinstance(data, pd.Series) and not (
                    pd.api.types.is_numeric_dtype(data.dtype) or pd.api.types.is_bool_dtype(data.dtype)
                ):
                    return [("" if pd.isna(v) else self._convert_numpy_to_matlab(v)) for v in data.tolist()]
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
            # Non-numeric NumPy arrays (e.g., string labels, object arrays, booleans) must be
            # converted to plain Python lists so matlab_pysdk does not reject raw ndarray objects.
            if data.dtype.kind in ("U", "S", "O"):
                return [self._convert_numpy_to_matlab(v) for v in data.tolist()]
            if np.issubdtype(data.dtype, np.bool_):
                if HAS_MATLAB and hasattr(matlab, "logical"):
                    try:
                        return matlab.logical(data.tolist())
                    except Exception:
                        pass
                return data.tolist()
            return data

        return data
