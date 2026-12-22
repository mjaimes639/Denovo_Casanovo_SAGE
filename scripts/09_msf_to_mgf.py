#!/usr/bin/env python3
"""
Extract the MS2 spectra embedded in a Proteome Discoverer 2.x/3.x .msf to MGF for Sage / Casanovo.

Uses only the Python standard library and opens the .msf read-only.
Scan numbers are kept in TITLE (same "scan=N" form as msconvert mzML) and SCANS, so results
can be traced back to the raw scan. Casanovo reports MGF spectra as index=N: pass the MGF
via --mgf to 07_map_casanovo_to_fasta.py and 06_compare_sage_casanovo.py.
"""

import argparse
import gzip
import io
import sqlite3
import sys
import xml.etree.ElementTree as ET
import zipfile
import zlib
from collections import Counter
from pathlib import Path

PROTON = 1.007276466812

QUERY = """
SELECT i.FirstScan, i.RetentionTime, i.MassOverCharge, i.Charge, i.Mass,
       i.SpectrumFileName, i.MassAnalyzer, i.ActivationTypes, m.Spectrum
FROM MSnSpectrumInfo i
JOIN MassSpectrumItems m ON m.WorkflowID = i.WorkflowID AND m.ID = i.SpectrumID
ORDER BY i.FirstScan, i.WorkflowID, i.SpectrumID
"""


def local(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def unpack(blob) -> bytes:
    """Return the XML document held in a Spectrum blob (zip; gzip/zlib/plain also accepted)."""
    data = blob.encode("utf-8") if isinstance(blob, str) else bytes(blob)
    if data[:2] == b"PK":
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            data = z.read(z.namelist()[0])
    elif data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    elif data[:1] == b"\x78":
        data = zlib.decompress(data)
    if b"<" not in data[:200].replace(b"\x00", b""):
        raise ValueError(f"unrecognised spectrum blob, first bytes: {data[:24].hex(' ')}")
    return data


def parse_spectrum(xml: bytes) -> tuple[list[tuple[float, float]], dict[str, str]]:
    """Return fragment peaks and scan-event info.

    Only the root-level PeakCentroids holds MS2 fragments; PrecursorInfo has its own
    peak lists (MS1 isotope clusters) that must not be mixed in.
    """
    root = ET.fromstring(xml)
    node = next((c for c in root if local(c.tag) == "PeakCentroids"), None)
    if node is None:
        raise ValueError(f"no PeakCentroids in XML; root children: {[local(c.tag) for c in root]}")
    peaks = [(float(p.get("X")), float(p.get("Y"))) for p in node if local(p.tag) == "Peak"]
    event = next((c for c in root if local(c.tag) == "ScanEvent"), None)
    info = {local(e.tag): (e.text or "").strip() for e in event} if event is not None else {}
    return sorted(p for p in peaks if p[1] > 0), info


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("msf", type=Path)
    parser.add_argument("--out", type=Path, help="Default: same name as the .msf, with .mgf")
    args = parser.parse_args()
    if not args.msf.is_file():
        sys.exit(f"Not found: {args.msf}")
    out = args.out or args.msf.with_suffix(".mgf")

    db = sqlite3.connect(f"{args.msf.resolve().as_uri()}?mode=ro", uri=True)
    files = [r[0] for r in db.execute("SELECT DISTINCT SpectrumFileName FROM MSnSpectrumInfo")]
    if len(files) > 1:
        sys.exit(f"{args.msf.name} mixes several raw files, so scan numbers are ambiguous: {files}")
    expected = db.execute("SELECT COUNT(*) FROM MSnSpectrumInfo").fetchone()[0]

    scans, charges, analyzers, activations = Counter(), Counter(), Counter(), Counter()
    n_peaks: list[int] = []
    empty = no_mz = mass_mismatch = 0
    tmp = out.with_name(out.name + ".tmp")
    with open(tmp, "w", encoding="utf-8") as f:
        for scan, rt, mz, z, mh, _, analyzer, activation, blob in db.execute(QUERY):
            try:
                peaks, info = parse_spectrum(unpack(blob))
            except Exception as e:
                f.close()
                tmp.unlink()
                sys.exit(f"Cannot read the spectrum of scan {scan}: {e}")
            if not mz:
                no_mz += 1
                continue
            if not peaks:
                empty += 1
                continue
            z = int(z or 0)
            # Mass is the singly protonated MH+; it must agree with m/z and charge
            if z and mh and abs(mz * z - (z - 1) * PROTON - mh) / mh * 1e6 > 10:
                mass_mismatch += 1
            scans[scan] += 1
            charges[z] += 1
            analyzers[info.get("MassAnalyzer") or analyzer] += 1
            activations[info.get("ActivationTypes") or info.get("ActivationType") or activation] += 1
            n_peaks.append(len(peaks))
            f.write(
                f"BEGIN IONS\nTITLE=controllerType=0 controllerNumber=1 scan={scan}\nSCANS={scan}\n"
                f"RTINSECONDS={float(rt or 0) * 60:.4f}\nPEPMASS={mz:.6f}\n"
            )
            if z:
                f.write(f"CHARGE={z}+\n")
            f.writelines(f"{x:.6f} {y:.2f}\n" for x, y in peaks)
            f.write("END IONS\n\n")

    if not n_peaks:
        tmp.unlink()
        sys.exit("No spectra extracted.")
    tmp.replace(out)

    n_peaks.sort()
    print(f"Wrote {len(n_peaks)} of {expected} spectra to {out}")
    print(f"  source raw file:  {files[0]}")
    print(f"  scans:            {min(scans)}..{max(scans)}")
    print(f"  precursor charge: {dict(sorted(charges.items()))}")
    print(f"  mass analyzer:    {dict(analyzers)}")
    print(f"  activation:       {dict(activations)}")
    print(f"  peaks/spectrum:   min={n_peaks[0]} median={n_peaks[len(n_peaks) // 2]} max={n_peaks[-1]}")
    lost = expected - len(n_peaks) - empty - no_mz
    dup = sum(c - 1 for c in scans.values())
    for n, msg in [
        (empty, "spectra had no peaks and were skipped"),
        (no_mz, "spectra had no precursor m/z and were skipped"),
        (lost, "spectra differ between MSnSpectrumInfo and MassSpectrumItems (failed join)"),
        (charges[0], "spectra have no charge: Sage will try 2-8, Casanovo will skip them"),
        (dup, "extra spectra share a scan number: script 06 keeps only one per scan"),
        (mass_mismatch, "spectra have m/z, charge and MH+ mass that disagree by >10 ppm"),
    ]:
        if n:
            print(f"  WARNING: {n} {msg}")


if __name__ == "__main__":
    main()
