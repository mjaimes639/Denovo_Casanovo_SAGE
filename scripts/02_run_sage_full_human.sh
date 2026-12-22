#!/usr/bin/env bash
set -euo pipefail

# Runs non-enzymatic Sage over all 20,431 reviewed human proteins (len 6-28,
# P/M oxidation max_var_mods=2, z=2-8) in memory-safe 450-protein chunks
# (~29 GiB peak RAM per chunk, ~15-20 min total) and merges global 1% FDR.
# Resumable: re-running skips already-completed chunks.

BASE="/media/mjaimes/Volume1/Mosaiques/Others/Harald/Casanovo"
MZML="${1:-$BASE/data/210324L000001_centroid.mzML}"

python3 "$BASE/scripts/08_run_sage_chunked_full.py" \
  --mzml "$MZML" \
  --fasta "$BASE/uniprotkb_organism_id_9606_AND_reviewed_2026_03_31.fasta" \
  --out-dir "$BASE/results/sage_full_human" \
  --chunk-size 450 \
  --min-len 6 \
  --max-len 28 \
  --max-var-mods 2
