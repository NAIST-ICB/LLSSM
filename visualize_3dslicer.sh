#!/bin/bash
# ============================================================
#  3D Slicer auto-visualization launcher (Linux/macOS)
#  Usage:
#    ./visualize_3dslicer.sh <vtk_path> [options...]
#    ./visualize_3dslicer.sh --headless <vtk_path> [options...]
# ============================================================

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SCRIPT="${SCRIPT_DIR}/visualize_3dslicer.py"

# --- Slicer executable (edit or set env var) ---
SLICER_EXE="${SLICER_EXE:-Slicer}"

# --- Check for --headless flag ---
HEADLESS=""
if [ "$1" = "--headless" ]; then
    HEADLESS="--no-main-window"
    shift
fi

"${SLICER_EXE}" ${HEADLESS} --python-script "${SCRIPT}" "$@"
