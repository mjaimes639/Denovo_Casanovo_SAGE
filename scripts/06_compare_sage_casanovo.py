#!/usr/bin/env python3
"""Compare Sage 1% FDR identifications against Casanovo nontryptic and Casanovo v5 mzTab outputs."""

import argparse
import csv
import re
from collections import Counter
from pathlib import Path

BASE = Path("/media/mjaimes/Volume1/Mosaiques/Others/Harald/Casanovo/results")


def extract_scan(text: str) -> str:
    m = re.search(r"scan=(\d+)", str(text))
    if m:
        return m.group(1)
    m = re.search(r"index=(\d+)", str(text))
    return f"idx:{m.group(1)}" if m else str(text)


def load_mgf_index_map(mgf_path: Path | None) -> dict[str, str]:
    if not mgf_path or not mgf_path.exists():
        return {}
    idx_to_scan = {}
    idx = 0
    cur_scan = None
    with open(mgf_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if line == "BEGIN IONS":
                cur_scan = None
            elif line.startswith("SCANS="):
                cur_scan = line.split("=", 1)[1].strip()
            elif line.startswith("TITLE=") and cur_scan is None:
                m = re.search(r"scan=(\d+)", line)
                if m:
                    cur_scan = m.group(1)
            elif line == "END IONS":
                if cur_scan is not None:
                    idx_to_scan[f"idx:{idx}"] = cur_scan
                idx += 1
    return idx_to_scan


def load_mztab(path: Path, idx_map: dict[str, str] | None = None) -> dict[str, dict]:
    if not path.exists():
        return {}
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        lines = [l for l in f if l.startswith("PSH") or l.startswith("PSM")]
    if len(lines) < 2:
        return {}
    rows = list(csv.DictReader(lines, delimiter="\t"))
    by_scan = {}
    for r in rows:
        scan = extract_scan(r.get("spectra_ref", ""))
        if idx_map and scan in idx_map:
            scan = idx_map[scan]
        by_scan[scan] = r
    return by_scan


def load_sage(path: Path, q_thresh: float = 0.01) -> dict[str, dict]:
    if not path.exists():
        return {}
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    by_scan = {}
    for r in rows:
        if int(r.get("label", 0)) != 1:
            continue
        q_val = float(r.get("global_q") or r.get("spectrum_q") or 1.0)
        if q_val > q_thresh:
            continue
        scan = extract_scan(r.get("scannr", ""))
        r["_q_val"] = f"{q_val:.6g}"
        by_scan[scan] = r
    return by_scan


def load_mapped_csv(path: Path) -> dict[str, dict]:
    if not path or not path.exists():
        return {}
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        rows = list(csv.DictReader(f))
    return {str(r["scan"]): r for r in rows if r.get("scan")}


def summarize_casanovo(name: str, by_scan: dict[str, dict]) -> None:
    if not by_scan:
        print(f"\n[{name}] Not found or empty.")
        return
    scores = [float(r["search_engine_score[1]"]) for r in by_scan.values()]
    chgs = Counter(str(r.get("charge", "")).split(".")[0] for r in by_scan.values() if float(r["search_engine_score[1]"]) >= 0.5)
    print(f"\n[{name}] total={len(by_scan)}")
    print(f"  >=0.0: {sum(s >= 0 for s in scores)}, >=0.5: {sum(s >= 0.5 for s in scores)}, >=0.8: {sum(s >= 0.8 for s in scores)}, >=0.9: {sum(s >= 0.9 for s in scores)}")
    print(f"  charges (score>=0.5): {dict(sorted(chgs.items()))}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sage", type=Path, default=BASE / "sage_top_urinary/results.sage.tsv")
    parser.add_argument("--nontryptic", type=Path, default=BASE / "casanovo_nontryptic/210324L000001_centroid_nontryptic.mztab")
    parser.add_argument("--v5", type=Path, default=BASE / "casanovo_v5/210324L000001_centroid_v5_beam5.mztab")
    parser.add_argument("--nt-mapped", type=Path, default=BASE / "casanovo_nontryptic/210324L000001_centroid_nontryptic_mapped.csv")
    parser.add_argument("--mgf", type=Path, default=None, help="Optional MGF used for Casanovo to resolve index=N back to scan=N")
    parser.add_argument("--out", type=Path, default=BASE / "merged_comparison.csv")
    args = parser.parse_args()

    idx_map = load_mgf_index_map(args.mgf)
    sage = load_sage(args.sage)
    nt = load_mztab(args.nontryptic, idx_map)
    v5 = load_mztab(args.v5, idx_map)
    nt_map = load_mapped_csv(args.nt_mapped)

    if sage:
        hyp = [r for r in sage.values() if "P[+15.994915]" in r["peptide"]]
        print(f"[Sage 1% FDR] PSMs={len(sage)}, unique_peptides={len(set(r['peptide'] for r in sage.values()))}, with_hydroxyproline={len(hyp)}")
    else:
        print("[Sage 1% FDR] Not found or 0 hits.")

    summarize_casanovo("Casanovo nontryptic", nt)
    summarize_casanovo("Casanovo v5", v5)

    all_scans = sorted(set(sage) | set(nt) | set(v5), key=lambda s: (0, int(s)) if s.isdigit() else (1, s))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "scan", "sage_peptide", "sage_proteins", "sage_charge", "sage_hyperscore", "sage_q", "sage_ppm",
            "nt_seq", "nt_score", "nt_charge", "nt_proteins", "nt_protein_descriptions",
            "nt_second_pass_match_type", "nt_second_pass_proteins", "nt_second_pass_protein_descriptions",
            "nt_second_pass_fasta_seqs", "nt_second_pass_details",
            "v5_seq", "v5_score", "v5_charge",
        ])
        for s in all_scans:
            sr = sage.get(s, {})
            nr = nt.get(s, {})
            mr = nt_map.get(s, {})
            vr = v5.get(s, {})
            writer.writerow([
                s,
                sr.get("peptide", ""), sr.get("proteins", ""), sr.get("charge", ""),
                sr.get("hyperscore", ""), sr.get("_q_val", ""), sr.get("precursor_ppm", ""),
                nr.get("sequence", ""), nr.get("search_engine_score[1]", ""), nr.get("charge", ""),
                mr.get("proteins", ""), mr.get("protein_descriptions", ""),
                mr.get("second_pass_match_type", ""), mr.get("second_pass_proteins", ""),
                mr.get("second_pass_protein_descriptions", ""), mr.get("second_pass_fasta_seqs", ""),
                mr.get("second_pass_details", ""),
                vr.get("sequence", ""), vr.get("search_engine_score[1]", ""), vr.get("charge", ""),
            ])
    print(f"\nMerged table written to: {args.out} ({len(all_scans)} scans)")


if __name__ == "__main__":
    main()
