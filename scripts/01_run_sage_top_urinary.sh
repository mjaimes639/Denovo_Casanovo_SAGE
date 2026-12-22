#!/usr/bin/env bash
set -euo pipefail

BASE="/media/mjaimes/Volume1/Mosaiques/Others/Harald/Casanovo"
SAGE="$BASE/scripts/bin/sage"
CFG="$BASE/scripts/sage_top_urinary.json"
OUT="$BASE/results/sage_top_urinary"
MZML="${1:-$BASE/data/210324L000001_centroid.mzML}"

mkdir -p "$OUT"
echo "Running Sage (173 urinary proteins, no-enzyme, P[+15.9949], M[+15.9949], z=2-8)..."
echo "Input:  $MZML"
echo "Output: $OUT"

RUST_LOG=info "$SAGE" \
  --disable-telemetry-i-dont-want-to-improve-sage \
  --write-pin \
  --output_directory "$OUT" \
  "$CFG" "$MZML"
