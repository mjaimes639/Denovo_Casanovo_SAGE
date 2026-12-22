#!/usr/bin/env python3
"""
Map Casanovo mzTab peptide predictions to human UniProt FASTA proteins.

Pass 1 (exact_IL):
  Exact substring match treating I and L as completely interchangeable.

Pass 2 (second_pass_* columns, only for PSMs with 0 Pass-1 hits):
  Permissive sequence-tag + mass-verified rescue for de novo quirks:
  - Hydroxyproline P[+15.9949] substituted as L/I (since default Casanovo lacks P[Oxidation])
  - Isobaric swaps (GG<->N, GA/AG<->Q, GV/VG<->R, GE/EG/AD/DA/SV/VS<->W)
  - Adjacent dipeptide flips (AB<->BA) or short local de novo errors
  Anchored by >=6-aa exact (I=L) sequence tags and validated against observed precursor mass
  (allowing optional M/P oxidation +15.994915 Da and N-term mods).
"""

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

BASE = Path("/media/mjaimes/Volume1/Mosaiques/Others/Harald/Casanovo")

PROTON = 1.007276466812
H2O = 18.010564684
OX = 15.99491461957
CAM = 57.02146372057

AA_MASS = {
    "G": 57.021464, "A": 71.037114, "S": 87.032028, "P": 97.052764,
    "V": 99.068414, "T": 101.047670, "C": 103.009185, "L": 113.084064,
    "I": 113.084064, "N": 114.042927, "D": 115.026943, "Q": 128.058578,
    "K": 128.094963, "E": 129.042593, "M": 131.040485, "H": 137.058912,
    "F": 147.068414, "R": 156.101111, "Y": 163.063329, "W": 186.079313,
    "U": 150.953633, "O": 237.147727,
}

ISOBARIC_PAIRS = [
    ("GG", "N"), ("GA", "Q"), ("AG", "Q"), ("GV", "R"), ("VG", "R"),
    ("GE", "W"), ("EG", "W"), ("AD", "W"), ("DA", "W"), ("SV", "W"), ("VS", "W"),
]


def strip_mods(seq: str) -> str:
    """Return bare uppercase amino acid sequence from Casanovo 4.x/5.x sequence strings."""
    s = re.sub(r"\[[^\]]*\]-?", "", seq)
    s = re.sub(r"[+-]\d+(?:\.\d+)?(?:-[+-]?\d+(?:\.\d+)?)?", "", s)
    return "".join(ch for ch in s if ch.isalpha() and ch.isupper())


def neutral_mass_from_mz(mz: float, charge: int) -> float:
    return (mz - PROTON) * charge


def fasta_window_matches_mass(
    subseq: str,
    obs_neutral: float,
    ppm_tol: float = 25.0,
) -> tuple[bool, int, int, int, float]:
    """
    Check if FASTA subsequence matches obs_neutral mass allowing:
    - 0..n_P Proline hydroxylations (+15.994915)
    - 0..n_M Met oxidations (+15.994915)
    - 0..n_C Cys carbamidomethyl (+57.021464) or unmodified C
    - optional N-term Acetylation (+42.010565), Carbamylation (+43.005814), or -NH3 (-17.026549)
    - 0 or +1 C13 isotope error (1.003355 Da)
    Returns (ok, n_ox_PM, n_cam_C, iso_err, best_ppm_or_da).
    """
    if any(aa not in AA_MASS for aa in subseq):
        return False, 0, 0, 0, 999.0
    base_mass = sum(AA_MASS[aa] for aa in subseq) + H2O
    n_pm = subseq.count("P") + subseq.count("M")
    n_c = subseq.count("C")
    nterm_opts = [("", 0.0), ("Acetyl", 42.010565), ("Carbamyl", 43.005814), ("NH3loss", -17.026549)]

    best = None
    for iso in (0, 1):
        target = obs_neutral - iso * 1.003355
        for _, nt_mass in nterm_opts:
            for c_mods in range(min(n_c, 2) + 1):
                for ox_mods in range(min(n_pm, 4) + 1):
                    calc = base_mass + nt_mass + c_mods * CAM + ox_mods * OX
                    ppm = abs(target - calc) / max(calc, 1.0) * 1e6
                    if ppm <= ppm_tol:
                        rank = (iso, 0 if nt_mass == 0.0 else 1, c_mods, ox_mods, ppm)
                        if best is None or rank < best[0]:
                            best = (rank, ox_mods, c_mods, iso, ppm)
    if best is None:
        return False, 0, 0, 0, 999.0
    return True, best[1], best[2], best[3], best[4]


def levenshtein_il(a: str, b: str) -> int:
    if a == b:
        return 0
    la, lb = len(a), len(b)
    prev = list(range(lb + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cost = 0 if ca == cb else 1
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + cost))
        prev = cur
    return prev[-1]


def classify_second_pass(query_il: str, cand_seq: str) -> tuple[str, float, str] | None:
    """
    Classify how query_il relates to cand_seq (both already matched on >=6-aa I=L tag).
    Returns (match_type, similarity, detail) or None if too dissimilar.
    """
    cand_il = cand_seq.replace("I", "L")

    # 1. Exact after replacing P with L (hydroxyproline P[+15.995] predicted as L/I)
    if len(query_il) == len(cand_il):
        diffs = [(i, q, c) for i, (q, c) in enumerate(zip(query_il, cand_il)) if q != c]
        if diffs and all(q == "L" and c == "P" for _, q, c in diffs):
            return "second_pass_hyp_L_to_P", 1.0, f"{len(diffs)}x(L->P)"

        # Check adjacent dipeptide flips (e.g. GR <-> RG)
        i = 0
        flips = []
        non_flip = 0
        while i < len(query_il):
            if query_il[i] == cand_il[i]:
                i += 1
            elif (
                i + 1 < len(query_il)
                and query_il[i] == cand_il[i + 1]
                and query_il[i + 1] == cand_il[i]
            ):
                flips.append(f"{query_il[i:i+2]}<->{cand_il[i:i+2]}")
                i += 2
            else:
                non_flip += 1
                i += 1
        if flips and non_flip == 0:
            return "second_pass_dipeptide_flip", 1.0 - 0.05 * len(flips), ",".join(flips)

    # 2. Isobaric dipeptide <-> residue normalization (e.g., GG <-> N, GA <-> Q)
    q_norm, c_norm = query_il, cand_il
    swaps_used = []
    for di, mono in ISOBARIC_PAIRS:
        if di in q_norm and mono in c_norm:
            q_norm = q_norm.replace(di, mono)
            swaps_used.append(f"{di}={mono}")
        if di in c_norm and mono in q_norm:
            c_norm = c_norm.replace(di, mono)
            swaps_used.append(f"{mono}={di}")
    if q_norm == c_norm and swaps_used:
        return "second_pass_isobaric_swap", 0.95, ",".join(sorted(set(swaps_used)))

    # 3. General tag + sequence similarity fallback (allowing L->P plus small local swaps)
    cand_pl = cand_il.replace("P", "L")
    query_pl = query_il.replace("P", "L")
    dist = min(levenshtein_il(query_il, cand_il), levenshtein_il(query_pl, cand_pl))
    max_len = max(len(query_il), len(cand_il))
    sim = 1.0 - dist / max_len
    if sim >= 0.65:
        return "second_pass_tag_mass_match", sim, f"sim={sim:.2f},edit={dist}"
    return None


def load_fasta(fasta_path: Path) -> list[tuple[str, str, str]]:
    entries = []
    acc = desc = ""
    seq_parts = []
    with open(fasta_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if acc:
                    entries.append((acc, desc, "".join(seq_parts)))
                header = line[1:]
                parts = header.split(None, 1)
                acc = parts[0]
                desc = parts[1] if len(parts) > 1 else ""
                seq_parts = []
            else:
                seq_parts.append(line)
        if acc:
            entries.append((acc, desc, "".join(seq_parts)))
    return entries


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mztab",
        type=Path,
        default=BASE / "results/casanovo_nontryptic/210324L000001_centroid_nontryptic.mztab",
    )
    parser.add_argument(
        "--fasta",
        type=Path,
        default=BASE / "uniprotkb_organism_id_9606_AND_reviewed_2026_03_31.fasta",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=BASE / "results/casanovo_nontryptic/210324L000001_centroid_nontryptic_mapped.csv",
    )
    parser.add_argument("--min-score", type=float, default=0.5)
    parser.add_argument("--tag-len", type=int, default=6, help="Anchor tag length (I=L) for second pass")
    parser.add_argument("--ppm-tol", type=float, default=20.0, help="Precursor mass tolerance for second pass")
    parser.add_argument("--mgf", type=Path, default=None, help="MGF given to Casanovo, to resolve index=N back to scan=N")
    args = parser.parse_args()

    mgf_scans = []  # position in MGF -> scan number
    if args.mgf:
        with open(args.mgf, "r", encoding="utf-8", errors="replace") as f:
            mgf_scans = [l.strip().split("=", 1)[1] for l in f if l.startswith("SCANS=")]

    with open(args.mztab, "r", encoding="utf-8", errors="replace") as f:
        lines = [l for l in f if l.startswith("PSH") or l.startswith("PSM")]
    rows = list(csv.DictReader(lines, delimiter="\t"))

    # Collect unique I=L normalized bare sequences passing min_score
    target_seqs = set()
    query_records = []
    for r in rows:
        sc = float(r.get("search_engine_score[1]", -1))
        if sc < args.min_score:
            continue
        bare = strip_mods(r["sequence"])
        if len(bare) < 5:
            continue
        il = bare.replace("I", "L")
        target_seqs.add(il)
        query_records.append((r, bare, il, sc))

    # --- PASS 1: Exact I=L substring match ---
    by_len = defaultdict(set)
    for s in target_seqs:
        by_len[len(s)].add(s)
    lengths = sorted(by_len)

    fasta_entries = [
        (acc, desc, seq)
        for acc, desc, seq in load_fasta(args.fasta)
        if not acc.startswith("DECOY_") and not acc.startswith("rev_")
    ]

    hits = defaultdict(list)
    for acc, desc, prot_seq in fasta_entries:
        prot_il = prot_seq.replace("I", "L")
        n = len(prot_il)
        for L in lengths:
            if L > n:
                continue
            cand_set = by_len[L]
            for i in range(n - L + 1):
                sub = prot_il[i : i + L]
                if sub in cand_set:
                    hits[sub].append((acc, desc, i + 1, i + L, prot_seq[i : i + L]))

    # --- PASS 2: Sequence-tag + precursor-mass rescue for unmapped Pass-1 queries ---
    unmapped_queries = {}  # (il, obs_neutral_round) -> list of (il, exp_neutral)
    k = args.tag_len
    kmer_to_queries = defaultdict(list)  # kmer_il -> list of (query_il, offset_in_query, obs_neutral)

    for r, bare, il, sc in query_records:
        if hits.get(il) or len(il) < k + 1:
            continue
        exp_mz = float(r.get("exp_mass_to_charge") or 0)
        chg = int(float(r.get("charge") or 2))
        obs_neutral = neutral_mass_from_mz(exp_mz, chg) if exp_mz > 0 else 0.0
        key = (il, round(obs_neutral, 4))
        if key in unmapped_queries:
            continue
        unmapped_queries[key] = obs_neutral
        for off in range(len(il) - k + 1):
            kmer_to_queries[il[off : off + k]].append((il, off, obs_neutral, key))

    pass2_hits = defaultdict(dict)  # key -> dedup dict of (acc, start, end) -> tuple
    if kmer_to_queries:
        for acc, desc, prot_seq in fasta_entries:
            prot_il = prot_seq.replace("I", "L")
            n = len(prot_il)
            if n < k:
                continue
            for pos in range(n - k + 1):
                kmer = prot_il[pos : pos + k]
                if kmer not in kmer_to_queries:
                    continue
                for q_il, off, obs_neutral, qkey in kmer_to_queries[kmer]:
                    qlen = len(q_il)
                    base_start = pos - off
                    # Try window length shifts (-2..+2) for dipeptide/residue swaps
                    for d_left in (0, -1, 1):
                        for d_len in (0, -1, 1, -2, 2):
                            s_idx = base_start + d_left
                            e_idx = s_idx + qlen + d_len
                            if s_idx < 0 or e_idx > n or (e_idx - s_idx) < 6:
                                continue
                            cand_seq = prot_seq[s_idx:e_idx]
                            ok, ox_mods, c_mods, iso, ppm = fasta_window_matches_mass(
                                cand_seq, obs_neutral, ppm_tol=args.ppm_tol
                            )
                            if not ok:
                                continue
                            cls = classify_second_pass(q_il, cand_seq)
                            if cls is None:
                                continue
                            mtype, sim, detail = cls
                            # Compute longest exact I=L contiguous block for ranking
                            cand_il = cand_seq.replace("I", "L")
                            tag_max = k
                            for tl in range(min(qlen, len(cand_il)), k, -1):
                                found_t = any(
                                    q_il[a : a + tl] in cand_il
                                    for a in range(qlen - tl + 1)
                                )
                                if found_t:
                                    tag_max = tl
                                    break
                            note = f"{detail};tag={tag_max}aa;ox={ox_mods};ppm={ppm:.1f}"
                            if iso:
                                note += f";iso=+{iso}"
                            rank_key = (sim, tag_max, -ppm)
                            loc_key = (acc, s_idx + 1, e_idx)
                            prev = pass2_hits[qkey].get(loc_key)
                            if prev is None or rank_key > prev[0]:
                                pass2_hits[qkey][loc_key] = (
                                    rank_key, mtype, acc, desc, s_idx + 1, e_idx, cand_seq, note
                                )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    mapped_p1 = mapped_p2 = 0
    total_above = len(query_records)
    p1_seqs = set()
    p2_seqs = set()
    p1_prots = set()
    p2_prots = set()

    with open(args.out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow([
            "scan", "sequence", "bare_seq", "score", "charge", "exp_mz", "calc_mz", "ppm_err",
            "n_proteins", "proteins", "protein_descriptions", "positions", "fasta_exact_seqs",
            "second_pass_match_type", "second_pass_proteins", "second_pass_protein_descriptions",
            "second_pass_positions", "second_pass_fasta_seqs", "second_pass_details",
        ])
        for r, bare, il, sc in query_records:
            m = re.search(r"scan=(\d+)", r.get("spectra_ref", ""))
            scan = m.group(1) if m else r.get("spectra_ref", "")
            m_idx = re.search(r"index=(\d+)", scan)
            if mgf_scans and m_idx:
                scan = mgf_scans[int(m_idx.group(1))]
            exp_mz = float(r.get("exp_mass_to_charge") or 0)
            calc_mz = float(r.get("calc_mass_to_charge") or 0)
            ppm = ((exp_mz - calc_mz) / calc_mz * 1e6) if calc_mz else 0.0
            chg = int(float(r.get("charge") or 2))
            obs_neutral = neutral_mass_from_mz(exp_mz, chg) if exp_mz > 0 else 0.0

            prot_hits = hits.get(il, [])
            if prot_hits:
                mapped_p1 += 1
                p1_seqs.add(il)
                for h in prot_hits:
                    p1_prots.add(h[0])
                p2_type = p2_prot = p2_desc = p2_pos = p2_seq = p2_det = ""
            else:
                qkey = (il, round(obs_neutral, 4))
                cands = sorted(pass2_hits.get(qkey, {}).values(), key=lambda x: x[0], reverse=True)
                if cands:
                    # Keep top similarity tier (within 0.05 of best) and cap at top 5
                    best_sim = cands[0][0][0]
                    kept = [c for c in cands if c[0][0] >= best_sim - 0.05][:5]
                    mapped_p2 += 1
                    p2_seqs.add(il)
                    for c in kept:
                        p2_prots.add(c[2])
                    p2_type = ";".join(dict.fromkeys(c[1] for c in kept))
                    p2_prot = ";".join(c[2] for c in kept)
                    p2_desc = ";".join(c[3].split(" OS=")[0] for c in kept)
                    p2_pos = ";".join(f"{c[4]}-{c[5]}" for c in kept)
                    p2_seq = ";".join(c[6] for c in kept)
                    p2_det = " | ".join(c[7] for c in kept)
                else:
                    p2_type = p2_prot = p2_desc = p2_pos = p2_seq = p2_det = ""

            w.writerow([
                scan, r["sequence"], bare, f"{sc:.5f}", r["charge"],
                r["exp_mass_to_charge"], r["calc_mass_to_charge"], f"{ppm:.2f}",
                len(prot_hits),
                ";".join(h[0] for h in prot_hits),
                ";".join(h[1].split(" OS=")[0] for h in prot_hits),
                ";".join(f"{h[2]}-{h[3]}" for h in prot_hits),
                ";".join(h[4] for h in prot_hits),
                p2_type, p2_prot, p2_desc, p2_pos, p2_seq, p2_det,
            ])

    print(f"Casanovo PSMs >= {args.min_score}: {total_above}")
    print(f"Pass 1 (exact I=L):      {mapped_p1}/{total_above} PSMs ({mapped_p1/max(total_above,1)*100:.1f}%) | {len(p1_seqs)} seqs | {len(p1_prots)} proteins")
    print(f"Pass 2 (tag+mass rescue): {mapped_p2}/{total_above} PSMs ({mapped_p2/max(total_above,1)*100:.1f}%) | {len(p2_seqs)} seqs | {len(p2_prots)} proteins")
    tot_mapped = mapped_p1 + mapped_p2
    print(f"Total mapped (Pass1+2):  {tot_mapped}/{total_above} PSMs ({tot_mapped/max(total_above,1)*100:.1f}%)")
    print(f"Output: {args.out}")


if __name__ == "__main__":
    main()
