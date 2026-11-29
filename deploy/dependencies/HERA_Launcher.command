#!/bin/bash
# HERA Launcher for macOS
# This script launches HERA_Runtime in a Terminal window.

# Get the directory where this script is located
DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"

echo "====================="
echo "HERA Launcher (macOS)"
echo "====================="
echo ""

# ---------------------------------------------------------
# 1. Locate the HERA application execution script
# ---------------------------------------------------------
echo "Searching for HERA application..."

# Define potential paths where the app might be installed
# The installer typically installs to /Applications/HERA_Runtime/application
POSSIBLE_APP_PATHS=(
    "$DIR/run_HERA_Runtime.sh"                                         # Portable / Local
    "/Applications/HERA_Runtime/application/run_HERA_Runtime.sh"       # Default System Install
    "$HOME/Applications/HERA_Runtime/application/run_HERA_Runtime.sh"  # Default User Install
)

APP_SCRIPT=""

for script_path in "${POSSIBLE_APP_PATHS[@]}"; do
    if [ -f "$script_path" ]; then
        APP_SCRIPT="$script_path"
        break
    fi
done

# Helper: Pause only when running in an interactive terminal (prevents hangs in headless/scripted pipelines)
pause_if_interactive() {
    if [ -t 0 ]; then
        read -r -p "$1"
    fi
}

if [ -z "$APP_SCRIPT" ]; then
    echo " -> Error: Could not find 'run_HERA_Runtime.sh'."
    echo "    Make sure HERA is installed or this launcher is in the application folder."
    echo ""
    pause_if_interactive "Press Enter to exit..."
    exit 1
else
    echo " -> Found App: $APP_SCRIPT"
fi
echo ""

# ---------------------------------------------------------
# 2. Locate the MATLAB Runtime
# ---------------------------------------------------------
echo "Searching for MATLAB Runtime..."

# Define potential Runtime paths (prioritize R2025b / v25.2)
POSSIBLE_RUNTIME_PATHS=(
    "/Applications/MATLAB/MATLAB_Runtime/R2025b"
    "/Applications/MATLAB/MATLAB_Runtime/v252"
    "/Applications/MATLAB_R2025b.app"
    "/Applications/MATLAB/MATLAB_Runtime/v918"
)

RUNTIME_PATH=""

# Check for existing MATLAB / Runtime installation
for path in "${POSSIBLE_RUNTIME_PATHS[@]}"; do
    if [ -d "$path" ]; then
        RUNTIME_PATH="$path"
        break
    fi
done

# If not found, search /Applications prioritizing MATLAB R2025b before falling back to any MATLAB*.app
if [ -z "$RUNTIME_PATH" ]; then
    FOUND_R2025B=$(find /Applications -maxdepth 1 -name "MATLAB_R2025b*.app" 2>/dev/null | head -n 1)
    if [ -n "$FOUND_R2025B" ]; then
        RUNTIME_PATH="$FOUND_R2025B"
    else
        FOUND_MATLAB=$(find /Applications -maxdepth 1 -name "MATLAB*.app" 2>/dev/null | sort -r | head -n 1)
        if [ -n "$FOUND_MATLAB" ]; then
            echo " -> Warning: HERA expects MATLAB Runtime R2025b (v25.2); falling back to $FOUND_MATLAB."
            RUNTIME_PATH="$FOUND_MATLAB"
        fi
    fi
fi

# If still not found, ask user when interactive or exit non-zero when headless
if [ -z "$RUNTIME_PATH" ]; then
    echo " -> Could not automatically find MATLAB or MATLAB Runtime (R2025b)."
    echo ""
    if [ -t 0 ]; then
        echo "Please drag and drop your MATLAB/Runtime installation folder here and press Enter:"
        read -r USER_PATH
        RUNTIME_PATH="$USER_PATH"
    else
        echo " -> Error: Non-interactive mode and MATLAB Runtime not found."
        exit 1
    fi
else
    echo " -> Found Runtime: $RUNTIME_PATH"
fi

echo ""
echo "Launching HERA..."
echo ""

# ---------------------------------------------------------
# 3. Execute
# ---------------------------------------------------------

"$APP_SCRIPT" "$RUNTIME_PATH" "$@"
EXIT_CODE=$?

# Keep terminal open on error in interactive sessions, always propagate exit status
if [ "$EXIT_CODE" -ne 0 ]; then
    echo ""
    echo "HERA exited with an error (exit code: $EXIT_CODE)."
    pause_if_interactive "Press Enter to close..."
fi
exit "$EXIT_CODE"
