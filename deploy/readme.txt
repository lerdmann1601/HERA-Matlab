========================
HERA Runtime Application
========================

Thank you for downloading HERA (Hierarchical-Compensatory, Effect-Size-Driven Ranking Algorithm).
This package contains the standalone application and installer.

Note: No MATLAB license or manual Java (JRE) installation is required.
HERA is compiled in JVM-free mode (-R -nojvm) and runs on the free
MATLAB Runtime (R2025b).

SYSTEM REQUIREMENTS (macOS):
Requires macOS 14 (Sonoma) or newer (macOS 13 Ventura and earlier are not supported
by MATLAB Runtime R2025b and may fail during parallel pool initialization).

1. Installation
===============
1. Run "HERA_Runtime_Installer" (.app on macOS, .exe on Windows, .install on Linux).
2. Follow the on-screen setup CLI. The installer will automatically download
   and install the free MATLAB Runtime (R2025b) if needed.
3. Note (macOS): At the end of the installation, the MathWorks installer may
   display generic informational notices suggesting manual configuration of
   "DYLD_LIBRARY_PATH" or installing a Java Runtime Environment (JRE) on Apple Silicon.
   You can safely dismiss both notices:
   - Manual path configuration is not required because "HERA_Launcher.command"
     resolves all runtime library paths automatically.
   - Manual JRE installation is not required because HERA is compiled in JVM-free
     mode (-R -nojvm) and never loads Java at runtime.

2. macOS Security Authorization (Gatekeeper)
============================================
HERA is open-source academic software. While the binaries are ad-hoc signed,
they are distributed without a commercial Apple Developer ID certificate and are
not notarized by Apple. Consequently, macOS Gatekeeper intercepts execution by default
with security dialogs ("Unidentified Developer" or "Apple cannot check for malware").

To run the application, you need to authorize the software TWICE: once for the
Installer and once for the Launcher ("HERA_Launcher.command"). Note: A simple
right-click alone is often insufficient on modern macOS versions. You can choose
between a graphical workaround (Option 1) or a permanent terminal solution (Option 2).

Option 1: Authorization via System Settings
-------------------------------------------
1. Right-click the file (Installer or Launcher) and select "Open".
2. If macOS still blocks it ("Unidentified Developer" or "App is damaged"):
   a. Go to "System Settings" -> "Privacy & Security".
   b. Scroll down to the "Security" section.
   c. Click "Open Anyway" (or "Allow") for the blocked file.
   d. Confirm by clicking "Open" (enter user password or Touch ID).
Repeat these steps for both the Installer and the Launcher when prompted.

Option 2: Permanent Solution via Terminal
------------------------------------------
1. Open the Terminal app (via Spotlight or Applications -> Utilities).
2. Run: sudo xattr -cr /path/to/extracted/HERA_folder
   (Tip: You can type "sudo xattr -cr " with a trailing space, then drag and drop
   the extracted folder from Finder into the Terminal window).
3. Press Enter, enter your administrator password, and press Enter.
4. Both the Installer and Launcher can now be opened directly without Gatekeeper prompts.

DISCLAIMER & SECURITY WARNING:
This software and associated instructions are provided "as is", without warranty
of any kind. The authors disclaim all liability for any damages, errors, or security
risks. Modifying file attributes skips Apple's security checks; proceed at your own risk.

3. How to Run
=============
macOS:
------
1. Double-click "HERA_Launcher.command".
2. A Terminal window will open, automatically locate the MATLAB Runtime, and
   launch HERA in interactive mode. Follow the on-screen prompts.

Windows:
--------
1. Double-click "HERA_Runtime.exe".
2. A Command Prompt window will open and launch the application.

Linux:
------
1. Open a terminal.
2. Run: ./run_HERA_Runtime.sh <Path_to_MATLAB_Runtime>
   (e.g., ./run_HERA_Runtime.sh /usr/local/MATLAB/MATLAB_Runtime/R2025b)

4. Command-Line & Non-Interactive Usage (Terminal / Scripts / Pipelines)
========================================================================
To run HERA directly from the command line, automated scripts, or headless
environments without interactive prompts, invoke the runtime script with your
MATLAB Runtime path and a JSON configuration file:

macOS:
/Applications/HERA_Runtime/application/run_HERA_Runtime.sh /Applications/MATLAB/MATLAB_Runtime/R2025b configFile "/path/to/config.json"
Alternatively, if your MATLAB Runtime is installed in a standard location, you can simply use the launcher from the extracted folder without specifying the runtime path:
/path/to/HERA_Launcher.command configFile "/path/to/config.json"

Linux:
./run_HERA_Runtime.sh /usr/local/MATLAB/MATLAB_Runtime/R2025b configFile "/path/to/config.json"

Windows:
HERA_Runtime.exe configFile "C:\path\to\config.json"

To run multi-metric data preparation (M >= 2 -> Stage 1 'M1' composite):
macOS: /Applications/HERA_Runtime/application/run_HERA_Runtime.sh /Applications/MATLAB/MATLAB_Runtime/R2025b prepare "/path/to/prepare_config.json"
       or /path/to/HERA_Launcher.command prepare "/path/to/prepare_config.json"
Linux: ./run_HERA_Runtime.sh <Path_to_Runtime> prepare "/path/to/prepare_config.json"
Windows: HERA_Runtime.exe prepare "C:\path\to\prepare_config.json"

To run multi-task ranking aggregation (T >= 2 independent tasks):
macOS: /Applications/HERA_Runtime/application/run_HERA_Runtime.sh /Applications/MATLAB/MATLAB_Runtime/R2025b multitask "/path/to/multitask_config.json"
       or /path/to/HERA_Launcher.command multitask "/path/to/multitask_config.json"
Linux: ./run_HERA_Runtime.sh <Path_to_Runtime> multitask "/path/to/multitask_config.json"
Windows: HERA_Runtime.exe multitask "C:\path\to\multitask_config.json"

To run unit tests:
macOS: /Applications/HERA_Runtime/application/run_HERA_Runtime.sh /Applications/MATLAB/MATLAB_Runtime/R2025b runtest true
       or /path/to/HERA_Launcher.command runtest true
Linux: ./run_HERA_Runtime.sh <Path_to_Runtime> runtest true
Windows: HERA_Runtime.exe runtest true

For complete documentation, guides, and tutorials, visit:
https://lerdmann1601.github.io/HERA-Matlab/Standalone_Runtime

================================
Built by Lukas von Erdmannsdorff
================================
