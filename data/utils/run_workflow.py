"""Example workflow for HERA analysis with pruning and stability checking.

This script demonstrates a complete workflow for running HERA on a series of datasets 
(e.g., decreasing contrast/alpha levels). It performs the following steps:
1.  Sets up the necessary directory structure.
2.  Iterates through data folders (sorted by alpha).
3.  Runs the HERA analysis (prioritizing the Python package, then compiled runtime, then local MATLAB).
4.  Analyzes the results, calculating Confidence Intervals (CIs).
5.  Prunes the results to retain only the transition point and stable regions.
6.  Generates a stability curve plot.

Workflow:
  1. Initialization: Define paths and configuration.
  2. Setup: Ensure data and results directories exist.
  3. Data Processing: 
     - Detect input folders.
     - Configure HERA for each dataset.
     - Execute HERA (Python Pkg -> Runtime -> Matlab).
     - Parse JSON output.
  4. Pruning & Plotting:
     - Identify overlap regions between methods (e.g., Method G and Method B).
     - Keep relevant datasets (overlapping + transition point).
     - Remove redundant stable datasets.
     - Plot the optimization curve.

Usage:
    $ pip3 install -r requirements.txt
    $ python3 run_workflow.py

Author: Lukas von Erdmannsdorff
"""

import os
import time
import sys
import shutil
import json
import subprocess
import platform
import glob
from pathlib import Path
from typing import Any, Optional, Dict, List
import logging

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


# --- Configuration ---
BASE_DIR = Path(__file__).parent.resolve()
REPO_ROOT = BASE_DIR.parent.parent
DATA_DIR = BASE_DIR / "data"
RESULTS_DIR = BASE_DIR / "results"

# OS-specific defaults
CURRENT_OS = platform.system()

if CURRENT_OS == "Darwin":
    DEFAULT_DEPLOY_DIR = REPO_ROOT / "release" / "macos"
    DEFAULT_EXE_NAME = "run_HERA_Runtime.sh"
    DEFAULT_MCR_CANDIDATES = [
        "/Applications/MATLAB/MATLAB_Runtime/R2025b",
        "/Applications/MATLAB/MATLAB_Runtime/v252",
        "/Applications/MATLAB_R2025b.app",
        "/usr/local/MATLAB/MATLAB_Runtime/R2025b",
    ]
    DEFAULT_MCR_PATH = DEFAULT_MCR_CANDIDATES[0]
elif CURRENT_OS == "Windows":
    DEFAULT_DEPLOY_DIR = REPO_ROOT / "release" / "windows"
    DEFAULT_EXE_NAME = "HERA_Runtime.exe"
    DEFAULT_MCR_CANDIDATES = [
        r"C:\Program Files\MATLAB\MATLAB Runtime\R2025b",
        r"C:\Program Files\MATLAB\R2025b",
    ]
    DEFAULT_MCR_PATH = DEFAULT_MCR_CANDIDATES[0]
elif CURRENT_OS == "Linux":
    DEFAULT_DEPLOY_DIR = REPO_ROOT / "release" / "linux"
    DEFAULT_EXE_NAME = "run_HERA_Runtime.sh"
    DEFAULT_MCR_CANDIDATES = [
        "/usr/local/MATLAB/MATLAB_Runtime/R2025b",
        "/opt/MATLAB/MATLAB_Runtime/R2025b",
        "/usr/local/MATLAB/R2025b",
        "/opt/MATLAB/R2025b",
    ]
    DEFAULT_MCR_PATH = DEFAULT_MCR_CANDIDATES[0]
else:
    DEFAULT_DEPLOY_DIR = REPO_ROOT / "release"
    DEFAULT_EXE_NAME = "run_HERA_Runtime.sh"
    DEFAULT_MCR_CANDIDATES = []
    DEFAULT_MCR_PATH = ""

HERA_DEPLOY_DIR_ENV = os.environ.get("HERA_DEPLOY_DIR")
HERA_EXECUTABLE_NAME_ENV = os.environ.get("HERA_EXECUTABLE_NAME")
HERA_MCR_PATH_ENV = os.environ.get("HERA_MCR_PATH")


def _resolve_mcr_path() -> str:
    """Resolves the MATLAB Runtime R2025b path from env overrides or standard Runtime/MATLAB directories."""
    for env_key in ("HERA_MCR_PATH", "HERA_MATLAB_RUNTIME"):
        val = os.environ.get(env_key, "").strip()
        if val:
            return val
    if HERA_MCR_PATH_ENV:
        return HERA_MCR_PATH_ENV
    for cand in DEFAULT_MCR_CANDIDATES:
        if Path(cand).is_dir():
            return cand
    return DEFAULT_MCR_PATH

METRIC_NAMES = ["OC", "CNR", "SNR"]
RANKING_MODE = "M1_M2_M3"

# Manual Bootstrap Settings
MANUAL_BOOTSTRAP = {
    "manual_B_thr": 2000,
    "manual_B_ci": 5000,
    "manual_B_rank": 500
}

# Configure Logging
def setup_logging(results_dir: Path) -> None:
    """Configures the standard logging module.
    
    Logs are written to both the terminal (INFO+) and a file (DEBUG+) in the results directory.
    """
    timestamp = time.strftime("%Y%m%d_%H%M%S")
    log_file = results_dir / f"workflow_log_{timestamp}.txt"
    
    logging.basicConfig(
        level=logging.INFO,
        format="%(message)s",
        handlers=[
            logging.FileHandler(log_file, encoding='utf-8'),
            logging.StreamHandler(sys.stdout)
        ]
    )
    logging.info(f"[Info] Logging started. Output saved to: {log_file}")

class HERAWorkflow:
    """Main controller for the HERA analysis workflow.
    
    This class manages the lifecycle of the analysis, including directory setup, 
    configuration generation, execution of the HERA runtime (via Python package, 
    compiled executable, or local MATLAB), and result processing.
    """

    def __init__(self) -> None:
        """Initializes the workflow with default data and results directories."""
        self.data_dir: Path = DATA_DIR
        self.results_dir: Path = RESULTS_DIR
        self._hera_package: Any = None
        self._hera_instance: Any = None
        self._pkg_probe_done: bool = False

    def setup_directories(self) -> None:
        """1. Ensures the directory structure exists.
        
        Checks for data and result directories and creates them if missing.
        """
        # 1. Setup Data Directory
        if not self.data_dir.exists():
            logging.info(f"[Info] Creating Data Directory: {self.data_dir}")
            self.data_dir.mkdir(parents=True)
            
        # 2. Setup Results Directory
        if not self.results_dir.exists():
            logging.info(f"[Info] Creating Results Directory: {self.results_dir}")
            self.results_dir.mkdir(parents=True)

    def create_hera_config(self, input_path: Path, output_path: Path) -> Dict[str, Any]:
        """2. Creates the JSON configuration structure for HERA.
        
        Constructs the dictionary expected by the HERA runtime.

        Args:
            input_path (Path): Path to the input data directory.
            output_path (Path): Path where results should be saved.

        Returns:
            Dict[str, Any]: A dictionary containing the 'userInput' configuration.
        """
        config = {
            "userInput": {
                # --- Mandatory ---
                "folderPath": str(input_path),
                "metric_names": METRIC_NAMES,
                "ranking_mode": RANKING_MODE,
                "output_dir": str(output_path),
                
                # --- Optional ---
                "fileType": ".csv",
                "create_reports": False,
                
                # --- Manual Bootstrap ---
                "manual_B_thr": MANUAL_BOOTSTRAP["manual_B_thr"],
                "manual_B_ci": MANUAL_BOOTSTRAP["manual_B_ci"],
                "manual_B_rank": MANUAL_BOOTSTRAP["manual_B_rank"]
            }
        }
        return config

    def _ensure_hera_package_installed(self) -> bool:
        """Helper: Checks for the hera_matlab Python package (opt-in auto-install via HERA_AUTO_INSTALL=1)."""
        if self._hera_package is not None:
            return True
        if self._pkg_probe_done:
            return False
        self._pkg_probe_done = True

        try:
            import hera_matlab
            self._hera_package = hera_matlab
            return True
        except ImportError:
            pass

        # Avoid modifying the user's Python environment unexpectedly unless opted in.
        if os.environ.get("HERA_NO_INSTALL") or os.environ.get("HERA_AUTO_INSTALL") != "1":
            logging.info("[Info] HERA Python package not installed (set HERA_AUTO_INSTALL=1 to auto-install). Falling back to executable/MATLAB.")
            return False

        logging.info("[Info] 'hera_matlab' package not found. Attempting auto-install...")

        # 1. Try installing from PyPI
        logging.info(" -> Attempting to install from PyPI...")
        try:
            subprocess.check_call([sys.executable, "-m", "pip", "install", "hera-matlab"])
            
            # If successful, check for Runtime
            logging.info(" -> Checking Runtime installation...")
            try:
                subprocess.check_call([sys.executable, "-m", "hera_matlab.install_runtime"])
            except subprocess.CalledProcessError:
                logging.error("\n[Action Required] MATLAB Runtime is missing or not configured correctly.")
                logging.error(" -> Please follow the instructions above to download/install the Runtime.")
                logging.error(" -> Once installed, restart this script.")
                return False
            
            # Retry import
            import hera_matlab
            self._hera_package = hera_matlab
            logging.info("[Success] 'hera_matlab' installed via PyPI and imported successfully.")
            return True
        except subprocess.CalledProcessError:
            logging.warning(" -> PyPI installation failed. Trying local distribution...")
        except ImportError:
            logging.warning(" -> PyPI install seemed successful but import failed.")
        
        # 2. Fallback: Look for wheels in the project deploy/dist directory
        dist_dir = REPO_ROOT / "deploy" / "dist"

        if not dist_dir.exists():
            logging.warning(f"[Warning] Distribution directory not found at {dist_dir}. Cannot auto-install.")
            return False

        wheels = list(dist_dir.glob("hera_matlab*.whl"))
        if not wheels:
            logging.warning(f"[Warning] No .whl files found in {dist_dir}. Cannot auto-install.")
            return False

        # Sort by modification time to get the latest build
        latest_wheel = sorted(wheels, key=lambda p: p.stat().st_mtime)[-1]
        
        logging.info(f" -> Installing local wheel: {latest_wheel.name}...")
        try:
            subprocess.check_call([sys.executable, "-m", "pip", "install", str(latest_wheel)])
            
            # Retry import after install
            import hera_matlab
            self._hera_package = hera_matlab
            logging.info("[Success] Local 'hera_matlab' installed and imported successfully.")
            return True
        except subprocess.CalledProcessError as e:
            logging.error(f"[Error] Failed to install package: {e}")
        except ImportError:
            logging.error("[Error] Package installed but import failed.")
        
        return False

    def find_executable(self) -> Path | str | None:
        """Helper: Searches for the HERA executable in likely locations.
        
        Returns:
            Path | str | None: The path to the executable, "matlab" if using local MATLAB, 
                               or None if not found.
        """
        # 1. Check Environment Variable
        if HERA_DEPLOY_DIR_ENV:
             custom_path = Path(HERA_DEPLOY_DIR_ENV) / str(HERA_EXECUTABLE_NAME_ENV or DEFAULT_EXE_NAME)
             if custom_path.exists():
                 return custom_path
        
        # 2. Check Release/Deploy and Standard Installation Paths
        potential_dirs = [
            REPO_ROOT / "release" / "macos",
            REPO_ROOT / "release" / "windows",
            REPO_ROOT / "release" / "linux",
            REPO_ROOT / "deploy" / "output" / "matlab",
            REPO_ROOT / "deploy" / "output",
            Path("/Applications/HERA_Runtime/application"),
            Path("C:/Program Files/HERA_Runtime/application"),
            Path(f"{Path.home()}/Applications/HERA_Runtime/application"),
            Path("/usr/local/HERA_Runtime/application"),
        ]
        
        target_name = HERA_EXECUTABLE_NAME_ENV or DEFAULT_EXE_NAME
        
        for p_dir in potential_dirs:
            exe_path = p_dir / target_name
            if exe_path.exists():
                return exe_path
                
        # 3. Fallback: HERA_Launcher.command (Mac specific)
        for launcher_path in (
            REPO_ROOT / "release" / "macos" / "HERA_Launcher.command",
            REPO_ROOT / "deploy" / "output" / "matlab" / "HERA_Launcher.command",
        ):
            if launcher_path.exists():
                return launcher_path

        # 4. Fallback: Check for MATLAB executable in PATH
        matlab_path = shutil.which("matlab")
        if matlab_path:
             return "matlab"

        # 5. Fallback: Check for local MATLAB installation (MacOS)
        if CURRENT_OS == "Darwin":
             candidates = sorted(glob.glob("/Applications/MATLAB_*.app/bin/matlab"))
             if candidates:
                 return candidates[-1]

        return None

    def run_hera(self, config_path: Path) -> bool:
        """3. Executes HERA using the best available method.
        
        Locates the executable and runs it with the provided configuration.
        
        Prioritizes:
        1. Compiled Python Package (`hera_matlab`)
        2. Compiled Standalone Executable
        3. Local MATLAB Installation

        Args:
            config_path (Path): Path to the generated JSON configuration file.
            
        Returns:
            bool: True if execution was successful, False otherwise.
        """
        # --- Priority 1: Python Package (reuse single MCR handle across loop iterations) ---
        if self._ensure_hera_package_installed():
            logging.info(" -> Running HERA via Python Package (hera_matlab)...")
            try:
                # Initialize runtime once and reuse the handle across iterations
                if self._hera_instance is None:
                    self._hera_instance = self._hera_package.initialize()
                # Using nargout=0 to suppress return value, while console output
                # (stdout/stderr) from MATLAB/Runtime is passed through to the terminal.
                self._hera_instance.start_ranking('configFile', str(config_path), nargout=0)
                return True
            except Exception as e:
                logging.error(f"[Error] Python Package Execution Failed: {e}")
                logging.info(" -> Falling back to Executable/MATLAB...")
                # Disable broken package handle so subsequent iterations fall back directly instead of re-failing init.
                if self._hera_instance is None:
                    self._hera_package = None
        
        # --- Priority 2 & 3: Executable or MATLAB ---
        hera_cmd = self.find_executable()
        mcr_path = _resolve_mcr_path()

        if not hera_cmd:
             logging.error(f"\n[Error] HERA executable NOT found and MATLAB is NOT in the system path!")
             logging.info(f"  To fix this, either:")
             logging.info(f"  1. Install the 'hera_matlab' Python package.")
             logging.info(f"  2. Build the project using 'deploy/build_HERA_matlab.m'")
             logging.info(f"  3. Ensure 'matlab' is accessible from the terminal.")
             return False

        logging.info(f" -> Running HERA using: {hera_cmd}")
        logging.info(f" -> Config: {config_path}")
        
        cmd_str = str(hera_cmd)
        is_matlab = cmd_str.endswith("matlab") or cmd_str == "matlab"

        if not is_matlab:
            # Only MATLAB Compiler's run_*.sh wrapper script expects <mcr_path> as $1.
            # Windows .exe and macOS HERA_Launcher.command take arguments directly.
            exe_name = Path(cmd_str).name.lower()
            if exe_name.startswith("run_") and exe_name.endswith(".sh"):
                cmd = [cmd_str, mcr_path, "configFile", str(config_path)]
            else:
                cmd = [cmd_str, "configFile", str(config_path)]
            try:
                # Use check_output to capture stdout/stderr, only printing on error if desired,
                # OR stream it if we simply want it to pass through to the console.
                # To suppress output unless error, we capture it.
                result = subprocess.run(cmd, capture_output=True, text=True)
                if result.returncode != 0:
                    logging.error("[Error] HERA Runtime Failed!")
                    if result.stderr and result.stderr.strip():
                        logging.error(result.stderr.strip())
                    if result.stdout and result.stdout.strip():
                        logging.error(result.stdout.strip())
                    return False
                return True
            except OSError as e: # Catch specific OS error for subprocess
                logging.error(f"[Error] Execution Exception: {e}")
                return False
        else:
            # Local MATLAB (escape single quotes and use session-scoped addpath instead of setup_HERA/savepath)
            repo_root = REPO_ROOT.resolve()
            escaped_cfg = str(config_path.resolve()).replace("'", "''")
            matlab_cmd_str = f"addpath(pwd); HERA.start_ranking('configFile', '{escaped_cfg}');"
            cmd = [str(hera_cmd), "-batch", matlab_cmd_str]
            
            try:
                result = subprocess.run(cmd, cwd=repo_root, capture_output=True, text=True)
                if result.returncode != 0:
                    logging.error("[Error] MATLAB Execution Failed!")
                    if result.stderr and result.stderr.strip():
                        logging.error(result.stderr.strip())
                    if result.stdout and result.stdout.strip():
                        logging.error(result.stdout.strip())
                    return False
                return True
            except OSError as e:
                logging.error(f"[Error] MATLAB subprocess error: {e}")
                return False

    def get_latest_result_json(self, result_folder: Path) -> Path | None:
        """Helper: Finds the latest JSON output in the results folder.

        Args:
            result_folder (Path): The folder containing HERA results.

        Returns:
            Path | None: Path to the latest result JSON file, or None if not found.
        """
        if not result_folder.exists():
            return None
        
        timestamp_dirs = sorted([d for d in result_folder.iterdir() if d.is_dir() and d.name.startswith("Ranking_")])
        if not timestamp_dirs:
            timestamp_dirs = sorted([d for d in result_folder.iterdir() if d.is_dir()])
        if not timestamp_dirs:
            return None
            
        latest = timestamp_dirs[-1]
        output_dir = latest / "Output"
        if not output_dir.exists():
            return None
            
        jsons = list(output_dir.glob("*.json"))
        if not jsons:
            return None
            
        return jsons[0]

    def analyze_results(self, json_path: Path) -> Dict[str, Any]:
        """4. Analysis: Reads ranking info and calculates CIs from bootstrap ranks.
        
        Specific logic to extract bootstrap distributions and compute percentiles.

        Args:
            json_path (Path): Path to the HERA result JSON.

        Returns:
            Dict[str, Any]: A dictionary containing rank and CI statistics for each method.
        """
        with open(json_path, 'r') as f:
            data = json.load(f)
            
        results: Dict[str, Any] = data.get('results', {})
        dataset_names: List[str] = data.get('dataset_names', [])
        
        final_ranks = results.get('final_rank', [])
        
        # Calculate CIs from bootstrap distribution or use pre-calculated CIs
        ci_lower = results.get('ci_lower_rank', [])
        ci_upper = results.get('ci_upper_rank', [])
        
        if ci_lower and ci_upper and len(ci_lower) == len(dataset_names):
             logging.info(f" -> Using pre-calculated CIs from JSON.")
        else:
            # Fallback: Calculate from bootstrap ranks
            bootstrap_ranks = results.get('final_bootstrap_ranks', [])
            
            ci_lower = []
            ci_upper = []

            if bootstrap_ranks and len(bootstrap_ranks) == len(dataset_names):
                try:
                    # Convert to numpy array for easy percentile calc
                    bs_data = np.array(bootstrap_ranks)
                    
                    # Calculate 95% CI (2.5th and 97.5th percentiles)
                    ci_lower = np.percentile(bs_data, 2.5, axis=1)
                    ci_upper = np.percentile(bs_data, 97.5, axis=1)
                    logging.info(f" -> Calculated CIs from {bs_data.shape[1]} bootstrap samples.")
                except Exception as e: # Catching broad exception for math/numpy errors here is acceptable as fallback exists
                    logging.warning(f"[Warning] Error calculating CIs from bootstrap ranks: {e}")
                    ci_lower = final_ranks
                    ci_upper = final_ranks
            else:
                 logging.warning(f"[Warning] Bootstrap ranks missing or shape mismatch in {json_path.name}")
                 ci_lower = final_ranks
                 ci_upper = final_ranks

        rank_map: Dict[str, Dict[str, Any]] = {}
        for i, name in enumerate(dataset_names):
            rank_map[name] = {
                "rank": final_ranks[i],
                "ci_min": ci_lower[i],
                "ci_max": ci_upper[i]
            }
            
        return rank_map

    def process_data(self) -> None:
        """Main Loop: Iterates through data folders, runs HERA, and collects results.
        
        This method orchestrates the entire batch processing workflow:
        1. directory setup
        2. processing loop (config -> run -> analyze)
        3. result aggregation
        4. handing off to pruning/plotting.
        """
        self.setup_directories()
 
        # Find all Alpha_XX folders
        alpha_folders = [d for d in self.data_dir.iterdir() if d.is_dir() and d.name.startswith("Alpha_")]
        
        def parse_alpha(p):
            try:
                return int(p.name.split("_")[-1])
            except (ValueError, IndexError):
                return -1
                
        alpha_folders.sort(key=parse_alpha, reverse=True)
        
        if not alpha_folders:
            logging.info("[Info] No data folders found to process.")
            return

        aggregated_results = []

        logging.info("\n--- Starting Processing Loop ---")
        try:
            for data_folder in alpha_folders:
                alpha_str = data_folder.name
                alpha_val = parse_alpha(data_folder)
                
                result_target_dir = self.results_dir / alpha_str
                if not result_target_dir.exists():
                    result_target_dir.mkdir(parents=True)
                    
                config_path = result_target_dir / "config.json"
                
                # Create Config
                config_dict = self.create_hera_config(data_folder, result_target_dir)
                with open(config_path, 'w') as f:
                    json.dump(config_dict, f, indent=4)
                    
                # Run HERA
                success = self.run_hera(config_path)
                if not success:
                    logging.warning(f"[Skip] Failed to process {alpha_str}")
                    continue
                    
                # Analyze Result
                json_path = self.get_latest_result_json(result_target_dir)
                if not json_path:
                    logging.warning(f"[Skip] No output JSON found for {alpha_str}")
                    continue
                    
                stats = self.analyze_results(json_path)
                
                res_entry = {
                    "Alpha": alpha_val / 100.0,
                    "Folder": result_target_dir,
                    "Stats": stats
                }
                aggregated_results.append(res_entry)
        finally:
            if self._hera_instance is not None:
                try:
                    self._hera_instance.terminate()
                except Exception:
                    pass
                self._hera_instance = None
            
        self.prune_and_plot(aggregated_results)

    def prune_and_plot(self, results: List[Dict[str, Any]]) -> None:
        """
        5. Pruning and Plotting Logic.
        
        Applies pruning rules to the aggregated results and triggers plotting.
        
        Pruning Rules:
          1. Keep all results where Method G and Method B CIs OVERLAP.
          2. Keep the method immediately BEFORE the overlap starts (Transition point).
          3. Delete all others (Stable results).
          
        Args:
            results (List[Dict[str, Any]]): List of result dictionaries.
        """
        if not results:
            return
            
        logging.info("\n--- Pruning and Plotting ---")
        # Sort results by Alpha Descending (High -> Low)
        results.sort(key=lambda x: x["Alpha"], reverse=True)
        # Identify Overlaps
        to_keep_indices: set[int] = set()
        first_overlap_index: int = -1
        checked_pairs = 0
        
        for i, res in enumerate(results):
            g_stats = res["Stats"].get("Method G", {})
            b_stats = res["Stats"].get("Method B", {})
            # Ensure both methods exist and have CI data
            if not (g_stats and b_stats and "ci_min" in g_stats and "ci_max" in g_stats and "ci_min" in b_stats and "ci_max" in b_stats):
                logging.warning(f" [Warning] Skipping overlap check for Alpha {res['Alpha']} due to missing Method G or B stats.")
                continue
            checked_pairs += 1

            # Check overlap: max(min_A, min_B) <= min(max_A, max_B)
            lower = max(g_stats["ci_min"], b_stats["ci_min"])
            upper = min(g_stats["ci_max"], b_stats["ci_max"])
            
            is_overlap = lower <= upper
            res["Is_Overlap"] = is_overlap
            
            if is_overlap:
                to_keep_indices.add(i)
                if first_overlap_index == -1:
                    first_overlap_index = i

        if checked_pairs == 0:
            # Never delete result folders when target reference methods are absent from the dataset.
            logging.warning(" [Warning] Neither Method G nor Method B CI stats were found; preserving all result folders and skipping pruning.")
            self.plot_curve(results, first_overlap_index=-1, all_results=results)
            return
        # Transition Point Logic:
        # If we found an overlap at index N, we also want to keep N-1 (Result just before overlap).    
        if first_overlap_index > 0:
             to_keep_indices.add(first_overlap_index - 1)
             logging.info(f" -> Transition Point detected at Alpha {results[first_overlap_index - 1]['Alpha']}")
        elif first_overlap_index == 0:
             logging.info(" -> Overlap starts immediately from highest alpha.")
        else:
             logging.info(" -> No overlap detected in any dataset.")
             if results:
                to_keep_indices.add(len(results) - 1)
             
        final_plot_data = []
        
        for i, res in enumerate(results):
            if i in to_keep_indices:
                final_plot_data.append(res)
                logging.info(f" [Keep] Alpha {res['Alpha']} (Overlap: {res.get('Is_Overlap', 'N/A')})")
            else:
                logging.info(f" [Delete] Alpha {res['Alpha']} (Stable, Redundant)")
                try:
                    shutil.rmtree(res["Folder"])
                except OSError as e: # Catching specific OS/IO error
                    logging.error(f"    Error deleting {res['Folder']}: {e}")

        self.plot_curve(final_plot_data, first_overlap_index=first_overlap_index, all_results=results)

    def plot_curve(self, data: List[Dict[str, Any]], first_overlap_index: int = -1, all_results: Optional[List[Dict[str, Any]]] = None) -> None:
        """6. Plots Rank G vs B with CIs.

        Generates the stability analysis plot and saves it to the results directory.

        Args:
            data (List[Dict[str, Any]]): Filtered list of results to be plotted.
            first_overlap_index (int): Index where overlap was first detected.
            all_results (Optional[List[Dict[str, Any]]]): Full list of results for transition point lookup.
        """
        if not data:
            logging.info("[Info] No data to plot.")
            return
          # Convert to DataFrame for easier plotting              
        rows = []
        for d in data:
            rank_map = d["Stats"]
            row = {
                "Alpha": d["Alpha"] * 100,
                "Rank_G": rank_map.get("Method G", {}).get("rank"),
                "CI_Min_G": rank_map.get("Method G", {}).get("ci_min"),
                "CI_Max_G": rank_map.get("Method G", {}).get("ci_max"),
                
                "Rank_B": rank_map.get("Method B", {}).get("rank"),
                "CI_Min_B": rank_map.get("Method B", {}).get("ci_min"),
                "CI_Max_B": rank_map.get("Method B", {}).get("ci_max"),
                
                "Rank_D": rank_map.get("Method D", {}).get("rank"),
                "CI_Min_D": rank_map.get("Method D", {}).get("ci_min"),
                "CI_Max_D": rank_map.get("Method D", {}).get("ci_max"),
            }
            rows.append(row)
            
        df = pd.DataFrame(rows).sort_values(by="Alpha", ascending=True)

        fig = plt.figure()
        plotted_any = False
        # Guard each series against all-null columns so non-Example-2 datasets never crash fill_between.
        for label, r_col, lo_col, hi_col, color, marker, ls, fill_alpha in (
            ("Method G", "Rank_G", "CI_Min_G", "CI_Max_G", "blue", "o", "-", 0.2),
            ("Method B", "Rank_B", "CI_Min_B", "CI_Max_B", "green", "x", "--", 0.2),
            ("Method D", "Rank_D", "CI_Min_D", "CI_Max_D", "red", "^", ":", 0.15),
        ):
            if r_col in df.columns and not df[r_col].isnull().all():
                sub = df.dropna(subset=[r_col])
                plt.plot(sub["Alpha"], pd.to_numeric(sub[r_col]), label=label, color=color, marker=marker, linestyle=ls)
                if lo_col in sub.columns and hi_col in sub.columns and not sub[[lo_col, hi_col]].isnull().any().any():
                    plt.fill_between(
                        sub["Alpha"],
                        pd.to_numeric(sub[lo_col]),
                        pd.to_numeric(sub[hi_col]),
                        color=color,
                        alpha=fill_alpha,
                    )
                plotted_any = True

        if not plotted_any:
            plt.close(fig)
            logging.info("[Info] No Method G/B/D rank data available to plot.")
            return
             
        # Add Overlap Line
        if all_results and first_overlap_index >= 0:
            # Get the alpha value where overlap STARTS (the first index in the original sorted list that overlapped)
            # Note: results are sorted High Alpha -> Low Alpha. 
            # first_overlap_index is the index in that sorted list.
            # We want to mark the point where we transition from "No Overlap" to "Overlap".
            transition_alpha = all_results[first_overlap_index]["Alpha"] * 100
            plt.axvline(x=transition_alpha, color='black', linestyle='-.', alpha=0.7, label="CI-Overlap")
             
            textstr = '\n'.join((
                r'$\bf{Alpha}$: Enhancement Level (Higher values = Stronger Contrast)',
                ))
             
            plt.subplots_adjust(bottom=0.25)
            props = {'boxstyle': 'round', 'facecolor': 'wheat', 'alpha': 0.5}
            plt.figtext(0.5, 0.02, textstr, ha='center', fontsize=10, bbox=props)

        plt.xlabel("Alpha (%)")
        plt.ylabel("Rank (Lower is Better)")
        plt.title("Stability Analysis using Confidence Intervals")
        plt.legend()
        plt.grid(True, alpha=0.3)
        plt.gca().invert_yaxis()
        
        save_path = self.results_dir / "stability_curve.png"
        plt.savefig(save_path, dpi=300)
        plt.close(fig)
        logging.info(f" -> Optimization Curve saved to: {save_path}")

if __name__ == "__main__":
    # Ensure results directory exists for the log file
    if not RESULTS_DIR.exists():
        RESULTS_DIR.mkdir(parents=True)
        
    setup_logging(RESULTS_DIR)
    
    start_time = time.time()
    workflow = HERAWorkflow()
    workflow.process_data()
    end_time = time.time()
    duration = end_time - start_time
    
    if duration < 60:
        logging.info(f"Total analysis duration: {duration:.2f} seconds")
    elif duration < 3600:
        minutes = int(duration // 60)
        seconds = duration % 60
        logging.info(f"Total analysis duration: {minutes} min {seconds:.0f} sec")
    else:
        hours = int(duration // 3600)
        minutes = int((duration % 3600) // 60)
        seconds = duration % 60
        logging.info(f"Total analysis duration: {hours} h {minutes} min {seconds:.0f} sec")
