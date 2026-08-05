#!/usr/bin/env python3
"""Convert Wood et al. 2020 (PLOS Pathog 16:e1009012) Supplemental File 1 into
FASTA, for use as a WY-domain validation or training set.

That table lists 59 WY-domain proteins from the Bremia lactucae SF5 assembly,
with signal-peptide status, RxLR-like and EER-like strings, and WY-domain
counts. It is the right set to VALIDATE a WY model against, because most of its
members carry non-canonical RxLR-like sequences (KvLN, KIK, RFN, GcLR...) and at
least one has no signal peptide at all - exactly the proteins that PF16810 and
the RxLR-EER regex miss.

Usage
-----
    python3 scripts/wy_from_supplement.py ppat.1009012.s009.csv -o wy_bremia.faa

    # split into "would be caught by a canonical RxLR pipeline" and "would not",
    # which is the comparison worth reporting
    python3 scripts/wy_from_supplement.py ppat.1009012.s009.csv \\
        -o wy_bremia.faa --split-canonical

Keep training and validation separate. If you build a WY model from all 59 and
then report that it recovers all 59, you have measured nothing.
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

CANONICAL_RXLR = re.compile(r"^R.LR$", re.IGNORECASE)


def find_header(rows):
    """The real header is not row 0 - there is a title line above it."""
    for i, row in enumerate(rows):
        if any(c.strip() == "Protein_sequence" for c in row):
            return i
    raise SystemExit("could not find a 'Protein_sequence' column - is this the "
                     "right supplementary file?")


def clean(seq: str) -> str:
    return re.sub(r"[^A-Za-z]", "", seq or "").upper()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv_file")
    ap.add_argument("-o", "--out", default="wy_proteins.faa")
    ap.add_argument("--min-wy", type=int, default=0,
                    help="only keep proteins with at least this many WY domains")
    ap.add_argument("--require-sp", action="store_true",
                    help="only keep proteins annotated as having a signal peptide")
    ap.add_argument("--split-canonical", action="store_true",
                    help="also write <out>.canonical.faa and <out>.noncanonical.faa, "
                         "split on whether the RxLR-like string matches R.LR")
    a = ap.parse_args()

    with open(a.csv_file, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.reader(fh))
    h = find_header(rows)
    header = [c.strip() for c in rows[h]]
    idx = {name: i for i, name in enumerate(header)}

    for needed in ("Protein_sequence",):
        if needed not in idx:
            raise SystemExit(f"missing column {needed!r}; found: {header}")

    def col(row, name, default=""):
        i = idx.get(name)
        return (row[i].strip() if i is not None and i < len(row) else default)

    records, canonical, noncanonical = [], [], []
    skipped = 0
    for row in rows[h + 1:]:
        if not any(c.strip() for c in row):
            continue
        seq = clean(col(row, "Protein_sequence"))
        if not seq:
            skipped += 1
            continue
        acc = col(row, "NCBI_ID_SF5") or col(row, "NCBI_Transcript") or "unknown"
        name = col(row, "Protein_name") or col(row, "Nickname") or ""
        sp = col(row, "Signal_Peptide").lower()
        rxlr = col(row, "RXLR-like_seq")
        eer = col(row, "EER-like_seq")
        nwy = col(row, "#WY domains")

        try:
            nwy_i = int(nwy)
        except ValueError:
            nwy_i = 0
        if nwy_i < a.min_wy:
            continue
        if a.require_sp and sp != "yes":
            continue

        header_line = (f"{acc} {name} WY={nwy or 'NA'} SP={sp or 'NA'} "
                       f"RxLRlike={rxlr or 'none'} EERlike={eer or 'none'}")
        rec = (header_line, seq)
        records.append(rec)
        if CANONICAL_RXLR.match(rxlr or "") and sp == "yes":
            canonical.append(rec)
        else:
            noncanonical.append(rec)

    def write(path, recs):
        with open(path, "w") as out:
            for head, seq in recs:
                out.write(f">{head}\n")
                for i in range(0, len(seq), 60):
                    out.write(seq[i:i + 60] + "\n")
        print(f"wrote {len(recs):>3} sequences -> {path}")

    write(a.out, records)
    if a.split_canonical:
        write(Path(a.out).with_suffix(".canonical.faa"), canonical)
        write(Path(a.out).with_suffix(".noncanonical.faa"), noncanonical)
        print(f"\n{len(noncanonical)}/{len(records)} of these WY proteins would be "
              f"MISSED by a canonical RxLR + signal-peptide filter.\n"
              f"That subset is the honest test of a WY model.")
    if skipped:
        print(f"({skipped} rows had no sequence and were skipped)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
