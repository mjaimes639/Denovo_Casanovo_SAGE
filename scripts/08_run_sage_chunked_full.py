#!/usr/bin/env python3
"""
Run Sage non-specific human proteome search in memory-safe FASTA chunks,
then merge all chunks and compute global 1% target-decoy FDR (hyperscore).

Sized from benchmark on this workstation: 500 proteins @ len 6..28,
max_variable_mods=2 (P/M oxidation) uses ~32 GiB RAM and ~26 s per chunk.
"""

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

BASE = Path("/media/mjaimes/Volume1/Mosaiques/Others/Harald/Casanovo")
SAGE_BIN = BASE / "scripts/bin/sage"
DEFAULT_FASTA = BASE / "uniprotkb_organism_id_9606_AND_reviewed_2026_03_31.fasta"
DEFAULT_MZML = BASE / "data/210324L000001_centroid.mzML"
DEFAULT_OUT = BASE / "results/sage_full_human"


def split_fasta(fasta_path: Path, chunks_dir: Path, chunk_size: int) -> list[Path]:
    chunks_dir.mkdir(parents=True, exist_ok=True)
    chunk_paths: list[Path] = []
    chunk_idx = 0
    prot_in_chunk = 0
    fout = None

    def open_next():
        nonlocal chunk_idx, prot_in_chunk, fout
        if fout is not None:
            fout.close()
        chunk_idx += 1
        p = chunks_dir / f"chunk_{chunk_idx:03d}.fasta"
        chunk_paths.append(p)
        fout = open(p, "w", encoding="utf-8")
        prot_in_chunk = 0

    with open(fasta_path, "r", encoding="utf-8", errors="replace") as fin:
        for line in fin:
            if line.startswith(">"):
                if fout is None or prot_in_chunk >= chunk_size:
                    open_next()
                prot_in_chunk += 1
            if fout is not None:
                fout.write(line)
    if fout is not None:
        fout.close()
    return chunk_paths


def build_config(
    fasta_chunk: Path,
    mzml_path: Path,
    out_dir: Path,
    min_len: int,
    max_len: int,
    max_var_mods: int,
) -> dict:
    return {
        "database": {
            "bucket_size": 32768,
            "enzyme": {
                "missed_cleavages": 0,
                "min_len": min_len,
                "max_len": max_len,
                "cleave_at": "",
                "restrict": None,
                "c_terminal": True,
            },
            "fragment_min_mz": 150.0,
            "fragment_max_mz": 2000.0,
            "peptide_min_mass": 500.0,
            "peptide_max_mass": 5000.0,
            "ion_kinds": ["b", "y"],
            "min_ion_index": 2,
            "static_mods": {},
            "variable_mods": {
                "P": [15.994915],
                "M": [15.994915],
            },
            "max_variable_mods": max_var_mods,
            "decoy_tag": "rev_",
            "generate_decoys": True,
            "fasta": str(fasta_chunk),
        },
        "precursor_tol": {"ppm": [-10.0, 10.0]},
        "fragment_tol": {"ppm": [-20.0, 20.0]},
        "precursor_charge": [2, 8],
        "isotope_errors": [0, 1],
        "deisotope": True,
        "chimera": False,
        "wide_window": False,
        "predict_rt": False,
        "min_peaks": 15,
        "max_peaks": 150,
        "min_matched_peaks": 5,
        "max_fragment_charge": 2,
        "report_psms": 1,
        "output_directory": str(out_dir),
        "mzml_paths": [str(mzml_path)],
    }


def merge_and_fdr(tsv_paths: list[Path], out_dir: Path, fdr_cutoff: float = 0.01) -> None:
    best_by_scan: dict[str, dict] = {}
    fieldnames: list[str] | None = None

    for tsv in tsv_paths:
        if not tsv.exists():
            continue
        with open(tsv, "r", encoding="utf-8", errors="replace") as f:
            reader = csv.DictReader(f, delimiter="\t")
            if fieldnames is None and reader.fieldnames:
                fieldnames = list(reader.fieldnames)
            for row in reader:
                key = f"{row.get('filename', '')}::{row.get('scannr', '')}"
                hs = float(row.get("hyperscore", 0.0))
                prev = best_by_scan.get(key)
                if prev is None or hs > float(prev.get("hyperscore", 0.0)):
                    best_by_scan[key] = row

    if not best_by_scan or fieldnames is None:
        print("No PSMs found across chunks.", file=sys.stderr)
        sys.exit(1)

    psms = list(best_by_scan.values())
    psms.sort(key=lambda r: float(r.get("hyperscore", 0.0)), reverse=True)

    # Target-decoy competition FDR (monotone step-up q-value)
    n_target = 0
    n_decoy = 0
    raw_fdrs = []
    for r in psms:
        if int(r.get("label", 0)) == 1:
            n_target += 1
        else:
            n_decoy += 1
        fdr = (n_decoy + 1) / max(n_target, 1)
        raw_fdrs.append(fdr)

    q_vals = [0.0] * len(raw_fdrs)
    min_q = 1.0
    for i in range(len(raw_fdrs) - 1, -1, -1):
        min_q = min(min_q, raw_fdrs[i], 1.0)
        q_vals[i] = min_q

    out_fields = fieldnames + ["global_q"]
    merged_path = out_dir / "all_scans_merged.tsv"
    fdr_path = out_dir / "results_1pct_fdr.tsv"

    n_pass_psms = 0
    unique_peps = set()
    hyp_psms = 0
    with (
        open(merged_path, "w", newline="", encoding="utf-8") as fm,
        open(fdr_path, "w", newline="", encoding="utf-8") as ff,
    ):
        wm = csv.DictWriter(fm, fieldnames=out_fields, delimiter="\t")
        wf = csv.DictWriter(ff, fieldnames=out_fields, delimiter="\t")
        wm.writeheader()
        wf.writeheader()
        for r, q in zip(psms, q_vals):
            r_out = dict(r)
            r_out["global_q"] = f"{q:.6g}"
            wm.writerow(r_out)
            if int(r.get("label", 0)) == 1 and q <= fdr_cutoff:
                wf.writerow(r_out)
                n_pass_psms += 1
                unique_peps.add(r.get("peptide", ""))
                if "P[+15.994915]" in r.get("peptide", ""):
                    hyp_psms += 1

    print("\n=== Global Merged Full-Human Sage Summary ===")
    print(f"Total scans competing: {len(psms)} (targets={n_target}, decoys={n_decoy})")
    print(f"1% global FDR target PSMs: {n_pass_psms}")
    print(f"1% global FDR unique peptides: {len(unique_peps)}")
    print(f"With Hydroxyproline P[+15.994915]: {hyp_psms}")
    print(f"Saved: {fdr_path}")
    print(f"Saved: {merged_path}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mzml", type=Path, default=DEFAULT_MZML)
    parser.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--chunk-size", type=int, default=450, help="Proteins per chunk (~29 GiB RAM at 450)")
    parser.add_argument("--min-len", type=int, default=6)
    parser.add_argument("--max-len", type=int, default=28)
    parser.add_argument("--max-var-mods", type=int, default=2)
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    chunks_dir = args.out_dir / "chunks"
    chunk_fastas = split_fasta(args.fasta, chunks_dir, args.chunk_size)
    print(f"Split {args.fasta.name} into {len(chunk_fastas)} chunks of <= {args.chunk_size} proteins.")

    tsv_paths: list[Path] = []
    for idx, fasta_chunk in enumerate(chunk_fastas, 1):
        chunk_out = chunks_dir / f"out_{idx:03d}"
        tsv = chunk_out / "results.sage.tsv"
        tsv_paths.append(tsv)
        if tsv.exists():
            print(f"[{idx}/{len(chunk_fastas)}] Skipping existing {tsv.name} ({chunk_out.name})")
            continue
        chunk_out.mkdir(parents=True, exist_ok=True)
        cfg_path = chunk_out / "config.json"
        cfg = build_config(
            fasta_chunk=fasta_chunk,
            mzml_path=args.mzml,
            out_dir=chunk_out,
            min_len=args.min_len,
            max_len=args.max_len,
            max_var_mods=args.max_var_mods,
        )
        with open(cfg_path, "w", encoding="utf-8") as f:
            json.dump(cfg, f, indent=2)

        print(f"[{idx}/{len(chunk_fastas)}] Running Sage on {fasta_chunk.name}...", flush=True)
        subprocess.run(
            [str(SAGE_BIN), "--disable-telemetry-i-dont-want-to-improve-sage", str(cfg_path)],
            check=True,
        )

    merge_and_fdr(tsv_paths, args.out_dir)


if __name__ == "__main__":
    main()
