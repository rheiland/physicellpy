#!/usr/bin/env bash
# Wipes and recreates build/, configuring CMake against a specific Python
# venv's interpreter (so the compiled module's ABI tag -- cpython-315-darwin,
# etc. -- matches whatever venv you actually import it from; see the several
# ModuleNotFoundError/ABI-mismatch cases in this project's history).
#
# Usage: ./rebuild.sh [/path/to/venv]
#   Defaults to ~/venv_3.15_pybind11 if no venv path is given.

set -euo pipefail

VENV="${1:-$HOME/venv_3.15_pybind11}"
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD_DIR="$REPO_ROOT/build"

if [ ! -x "$VENV/bin/python" ]; then
    echo "error: no python found at $VENV/bin/python -- is that a valid venv?" >&2
    exit 1
fi

# The CMake.app GUI installer (as opposed to `brew install cmake`) only puts
# cmake on PATH in shells that source the profile that adds it -- an
# interactive login shell, typically. This script runs standalone (e.g. from
# a plain `bash rebuild.sh` or non-interactively), so PATH alone can't be
# trusted to already have it.
if ! command -v cmake >/dev/null 2>&1; then
    if [ -x /Applications/CMake.app/Contents/bin/cmake ]; then
        export PATH="/Applications/CMake.app/Contents/bin:$PATH"
    else
        echo "error: cmake not found on PATH, and no /Applications/CMake.app install either." >&2
        exit 1
    fi
fi

echo "Using venv: $VENV"
"$VENV/bin/python" --version

echo "Recreating $BUILD_DIR"
rm -rf "$BUILD_DIR"
mkdir -p "$BUILD_DIR"
cd "$BUILD_DIR"

cmake .. -DPython_EXECUTABLE="$VENV/bin/python"
cmake --build . -j

echo
echo "Built. Run scripts against this module with:"
echo "  PYTHONPATH=$BUILD_DIR $VENV/bin/python your_script.py"
