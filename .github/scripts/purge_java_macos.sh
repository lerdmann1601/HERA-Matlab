#!/usr/bin/env bash
# ==============================================================================
# purge_java_macos.sh
#
# Removes all preinstalled Java (JDK/JRE) runtimes and embedded libjvm.dylib
# libraries from an ephemeral macOS CI runner and asserts that zero usable
# Java runtimes remain.
#
# Usage:
#   .github/scripts/purge_java_macos.sh [--log-file /path/to/audit.log]
#
# Safety:
#   Refuses to execute outside CI environments (requires GITHUB_ACTIONS=true)
#   to prevent accidental invocation on developer workstations.
# ==============================================================================

set -euo pipefail

# Guard against accidental local execution on developer machines
if [ "${GITHUB_ACTIONS:-}" != "true" ]; then
  echo "ERROR: This script is restricted to ephemeral GitHub Actions runners (GITHUB_ACTIONS=true)." >&2
  exit 1
fi

LOG_FILE=""
while [ $# -gt 0 ]; do
  case "$1" in
    --log-file)
      if [ $# -lt 2 ]; then
        echo "ERROR: --log-file requires a file path argument." >&2
        exit 2
      fi
      LOG_FILE="$2"
      shift 2
      ;;
    *)
      echo "ERROR: Unknown argument: $1" >&2
      exit 2
      ;;
  esac
done

if [ -n "$LOG_FILE" ]; then
  exec > >(tee "$LOG_FILE") 2>&1
fi

print_header() {
  echo ""
  echo "============================================================"
  echo "$1"
  echo "============================================================"
}

# 1. Record runner platform details for audit traceability
print_header "1. SYSTEM ENVIRONMENT"
sw_vers
uname -a
arch

# 2. Record pre-existing Java installations shipped on the runner image
print_header "2. PRE-PURGE JAVA AUDIT (Runner default image)"
ls -la /Library/Java/JavaVirtualMachines || true
/usr/libexec/java_home -V 2>&1 || true

# 3. Remove system, user, plugin, toolcache, Homebrew, and residual JVM libraries
print_header "3. REMOVING ALL JAVA / JDK / JRE INSTALLATIONS"

# Standard macOS JVM directories and legacy browser plugin
sudo find /Library/Java/JavaVirtualMachines -mindepth 1 -maxdepth 1 -exec rm -rf {} + 2>/dev/null || true
find "$HOME/Library/Java/JavaVirtualMachines" -mindepth 1 -maxdepth 1 -exec rm -rf {} + 2>/dev/null || true
sudo rm -rf "/Library/Internet Plug-Ins/JavaAppletPlugin.plugin" 2>/dev/null || true

# GitHub hosted toolcache JDK entries (if any)
if [ -n "${RUNNER_TOOL_CACHE:-}" ] && [ -d "${RUNNER_TOOL_CACHE}" ]; then
  find "${RUNNER_TOOL_CACHE}" -mindepth 1 -maxdepth 1 \
    \( -iname "*java*" -o -iname "*jdk*" -o -iname "*jre*" \) | while IFS= read -r entry; do
      [ -n "$entry" ] || continue
      echo "Removing toolcache entry: ${entry}"
      rm -rf "$entry"
    done
fi

# Homebrew Java formulae and casks (if any)
while IFS= read -r pkg; do
  [ -n "$pkg" ] || continue
  echo "Uninstalling Homebrew formula: ${pkg}"
  brew uninstall --ignore-dependencies --force "$pkg" || true
done < <(brew list --formula 2>/dev/null | grep -iE '(openjdk|java|jdk|jre|graal)' || true)

while IFS= read -r cask; do
  [ -n "$cask" ] || continue
  echo "Uninstalling Homebrew cask: ${cask}"
  brew uninstall --cask --force "$cask" || true
done < <(brew list --cask 2>/dev/null | grep -iE '(temurin|corretto|zulu|jdk|jre|java|adopt|graal|semeru|liberica)' || true)

# Remove residual embedded libjvm.dylib files from unrelated runner tools (e.g., CodeQL, Bazel)
EXTRA_JVMS=$(find /Library /opt/homebrew /usr/local "$HOME" -name "libjvm.dylib" 2>/dev/null || true)
if [ -n "$EXTRA_JVMS" ]; then
  echo "Removing residual embedded libjvm.dylib libraries discovered on runner:"
  while IFS= read -r jvm_lib; do
    [ -n "$jvm_lib" ] || continue
    echo "::notice::Removing extra JVM library on runner: ${jvm_lib}"
    sudo rm -f "$jvm_lib"
  done <<< "$EXTRA_JVMS"
fi

# Clear all Java-related environment variables for subsequent workflow steps
while IFS='=' read -r var _; do
  [ -n "$var" ] || continue
  if [ -n "${GITHUB_ENV:-}" ]; then
    echo "${var}=" >> "$GITHUB_ENV"
  fi
  unset "$var"
done < <(env | grep -E '^(JAVA|JDK|JRE|MATLAB_JAVA)' || true)

# 4. Hard verification gates — abort immediately if any Java runtime remains
print_header "4. HARD VERIFICATION: ZERO JAVA PRESENT"

ls -la /Library/Java/JavaVirtualMachines
if [ -n "$(ls -A /Library/Java/JavaVirtualMachines 2>/dev/null)" ]; then
  echo "::error::/Library/Java/JavaVirtualMachines is NOT empty!"
  exit 1
fi

if JH_OUT=$(/usr/libexec/java_home -V 2>&1); then
  echo "::error::/usr/libexec/java_home still located a Java runtime: ${JH_OUT}"
  exit 1
else
  echo "$JH_OUT"
  echo "CONFIRMED: /usr/libexec/java_home reports no Java Runtime."
fi

if JAVA_OUT=$(java -version 2>&1); then
  echo "::error::java -version still succeeded: ${JAVA_OUT}"
  exit 1
else
  echo "$JAVA_OUT"
  echo "CONFIRMED: java -version reports no Java Runtime."
fi

REMAINING_JVM=$(find /Library /opt/homebrew /usr/local "$HOME" -name "libjvm.dylib" 2>/dev/null || true)
if [ -n "$REMAINING_JVM" ]; then
  echo "::error::Remaining libjvm.dylib found: ${REMAINING_JVM}"
  exit 1
fi
echo "CONFIRMED: Zero libjvm.dylib files in /Library, /opt/homebrew, /usr/local, or \$HOME."

APP_JVM=$(find /Applications -maxdepth 6 -name "libjvm.dylib" 2>/dev/null || true)
if [ -n "$APP_JVM" ]; then
  echo "::notice::Third-party app bundle libjvm.dylib entries (outside Java search paths): ${APP_JVM}"
else
  echo "CONFIRMED: Zero libjvm.dylib files in /Applications (depth <= 6)."
fi
