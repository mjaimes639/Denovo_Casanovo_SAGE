#!/usr/bin/env python3
"""Extract a peptide-eluting MS2 slice from a centroided mzML to MGF for quick Casanovo benchmarking."""

import argparse
from pathlib import Path
from pyteomics import mzml


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mzml",
        default="/media/mjaimes/Volume1/Mosaiques/Others/Harald/Casanovo/data/210324L000001_centroid.mzML",
    )
    parser.add_argument(
        "--out",
        default="/media/mjaimes/Volume1/Mosaiques/Others/Harald/Casanovo/results/slice100_centroid.mgf",
    )
    parser.add_argument("--start-scan", type=int, default=6700)
    parser.add_argument("--max-ms2", type=int, default=100)
    args = parser.parse_args()

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    count = 0
    first_scan = last_scan = None
    with mzml.MzML(args.mzml) as reader, open(out_path, "w") as out_f:
        for spec in reader:
            if spec.get("ms level") != 2:
                continue
            sid = spec.get("id", "")
            scan = int(sid.split("scan=")[-1].split()[0])
            if scan < args.start_scan:
                continue
            rt_min = spec.get("scanList", {}).get("scan", [{}])[0].get("scan start time", 0.0)
            rt_sec = float(rt_min) * 60.0
            sel = spec["precursorList"]["precursor"][0]["selectedIonList"]["selectedIon"][0]
            pmz = float(sel["selected ion m/z"])
            chg = int(sel["charge state"]) if "charge state" in sel else 2
            mzs = spec["m/z array"]
            ints = spec["intensity array"]

            out_f.write("BEGIN IONS\n")
            out_f.write(f"TITLE={sid}\nSCANS={scan}\nRTINSECONDS={rt_sec:.4f}\n")
            out_f.write(f"PEPMASS={pmz:.6f}\nCHARGE={chg}+\n")
            for mz, it in zip(mzs, ints):
                if it > 0:
                    out_f.write(f"{mz:.6f} {it:.2f}\n")
            out_f.write("END IONS\n\n")

            if first_scan is None:
                first_scan = scan
            last_scan = scan
            count += 1
            if count >= args.max_ms2:
                break

    print(f"Wrote {count} MS2 scans ({first_scan}..{last_scan}) to {out_path}")


if __name__ == "__main__":
    main()
