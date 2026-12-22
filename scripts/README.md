# Urinary Peptidomics Pipeline Scripts

All outputs are written to `../results/` without altering `../data/`.

## 1. Sage Database Search (supports Proline hydroxylation + z=2..8 + no-enzyme)
- **Fast (~25 sec on 32 cores, 173 top urinary proteins, `len=6..30`, `max_variable_mods=2`):**
  ```bash
  ./01_run_sage_top_urinary.sh
  ```
- **Full reviewed human proteome (20,431 proteins, `len=6..28`, `max_variable_mods=2`, chunked to ~29 GiB RAM/chunk + global 1% FDR, ~15–20 min total, resumable):**
  ```bash
  ./02_run_sage_full_human.sh
  ```
  Outputs `../results/sage_full_human/results_1pct_fdr.tsv`.

## 2. Casanovo De Novo Sequencing & FASTA Protein Mapping
- **Run Casanovo (`casanovo_nontryptic.ckpt`, `max_charge=10`):**
  ```bash
  ./03_run_casanovo_nontryptic.sh
  ```
- **Map Casanovo sequences (with `I=L` normalization) to human UniProt proteins:**
  ```bash
  python3 07_map_casanovo_to_fasta.py
  ```
  Outputs `../results/casanovo_nontryptic/210324L000001_centroid_nontryptic_mapped.csv`.

## 3. Merge & Compare Full-Human Sage vs. Mapped Casanovo
```bash
python3 06_compare_sage_casanovo.py \
  --sage ../results/sage_full_human/results_1pct_fdr.tsv \
  --out ../results/merged_full_human_vs_casanovo.csv
```

## 4. Proteome Discoverer `.msf` Input (no raw file available)
Extract the embedded MS2 spectra to MGF, which both Sage and Casanovo read:
```bash
python3 09_msf_to_mgf.py ../data/New_Data/sample.msf
```
Casanovo numbers MGF spectra by position, so pass `--mgf sample.mgf` to both
`07_map_casanovo_to_fasta.py` and `06_compare_sage_casanovo.py` to recover scan numbers.
