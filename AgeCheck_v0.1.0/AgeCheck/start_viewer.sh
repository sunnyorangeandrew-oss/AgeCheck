#!/usr/bin/env sh
# Start the AgeCheck viewer on Linux or macOS. Your browser opens automatically; press Ctrl+C to stop.
# Needs Python 3 with numpy, pandas and scipy (pip install numpy pandas scipy).
# Optional: set GTEX_COUNTS and GTEX_META to your local GTEx folders to enable raw-expression plots.
cd "$(dirname "$0")" || exit 1
PY="${PYTHON:-python3}"
if ! command -v "$PY" >/dev/null 2>&1; then PY=python; fi
if ! "$PY" -c "import numpy, pandas, scipy" >/dev/null 2>&1; then
  echo "Python 3 with numpy, pandas and scipy is required."
  echo "Install them with:  $PY -m pip install numpy pandas scipy"
  exit 1
fi
if [ -n "$GTEX_COUNTS" ] && [ -n "$GTEX_META" ]; then
  exec "$PY" -I agecheck_cli.py view --counts-dir "$GTEX_COUNTS" --meta-dir "$GTEX_META" "$@"
else
  exec "$PY" -I agecheck_cli.py view "$@"
fi
