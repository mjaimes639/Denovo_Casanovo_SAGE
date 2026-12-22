#!/usr/bin/env bash
set -euo pipefail

# Uses casanovo_env_5.2.2 (which currently holds Casanovo 4.2.0) via `python -m`
# so it works even after the directory rename from casanovo_env.
# Optional argument $1: path to .mzML or .mgf (defaults to full centroided mzML).

BASE="/media/mjaimes/Volume1/Mosaiques/Others/Harald/Casanovo"
PY="$BASE/casanovo_env_5.2.2/bin/python"
MODEL="$BASE/casanovo_nontryptic.ckpt"
CFG="$BASE/scripts/casanovo_4_nontryptic.yaml"
IN="${1:-$BASE/data/210324L000001_centroid.mzML}"
OUT_DIR="$BASE/results/casanovo_nontryptic"
STEM="$(basename "${IN%.*}")"
OUT_MZTAB="$OUT_DIR/${STEM}_nontryptic.mztab"

mkdir -p "$OUT_DIR"
echo "Running Casanovo 4.2.0 (casanovo_nontryptic.ckpt, n_beams=5, tol=10ppm, max_charge=10)..."
echo "Input:  $IN"
echo "Output: $OUT_MZTAB"

"$PY" -m casanovo.casanovo sequence "$IN" \
  --model "$MODEL" \
  --config "$CFG" \
  --output "$OUT_MZTAB"
