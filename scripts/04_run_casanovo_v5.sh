#!/usr/bin/env bash
set -euo pipefail

# Runs Casanovo 5.x (casanovo_env_5 = 5.1.2, or override CASANOVO_BIN if you install 5.2.2).
# Optional argument $1: path to .mzML or .mgf (defaults to full centroided mzML).

BASE="/media/mjaimes/Volume1/Mosaiques/Others/Harald/Casanovo"
CASANOVO_BIN="${CASANOVO_BIN:-$BASE/casanovo_env_5/bin/casanovo}"
CFG="$BASE/scripts/casanovo_5_tuned.yaml"
IN="${1:-$BASE/data/210324L000001_centroid.mzML}"
OUT_DIR="$BASE/results/casanovo_v5"
STEM="$(basename "${IN%.*}")"
OUT_ROOT="${STEM}_v5_beam5"

mkdir -p "$OUT_DIR"
rm -f "$OUT_DIR/${OUT_ROOT}.mztab" "$OUT_DIR/${OUT_ROOT}.log"
echo "Running Casanovo v5 (n_beams=5, tol=10ppm)..."
echo "Input:  $IN"
echo "Output: $OUT_DIR/${OUT_ROOT}.mztab"

"$CASANOVO_BIN" sequence "$IN" \
  --config "$CFG" \
  --output_dir "$OUT_DIR" \
  --output_root "$OUT_ROOT" \
  --force_overwrite
