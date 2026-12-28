#!/usr/bin/env bash
# Usage: bash run_validation.sh <source directory> <new output directory>
# PYTHON may be set to the user's existing environment executable.
(
  SCRIPT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)" || exit 1
  [[ $# -eq 2 ]] || { echo "Usage: $0 <source_directory> <new_output_directory>"; exit 2; }
  SRC="$(cd "$1" && pwd)" || exit 1
  OUT="$2"
  PY="${PYTHON:-python3}"
  [[ ! -e "$OUT" ]] || { echo "[STOP] Output already exists: $OUT"; exit 1; }
  mkdir -p "$OUT" || exit 1
  "$PY" -B -u "$SCRIPT/validate_glucose.py" \
    --input "$SRC/table_with_slopes.csv" \
    --notebook3 "$SRC/Code 3 Fitness Estimates.ipynb" \
    --notebook4 "$SRC/Code 4 Glucose fitness effects.ipynb" \
    --output "$OUT/results" 2>&1 | tee "$OUT/validation.log"
  [[ ${PIPESTATUS[0]} -eq 0 ]] || exit 1
  "$PY" -B -u "$SCRIPT/plot_glucose.py" \
    --results "$OUT/results" --output "$OUT/figures" 2>&1 | tee -a "$OUT/validation.log"
  [[ ${PIPESTATUS[0]} -eq 0 ]] || exit 1
  echo "[COMPLETE] $OUT"
)
