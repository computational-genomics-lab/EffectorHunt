#!/usr/bin/env python3
"""Extract a WY-domain training set from the Wood et al. supplemental motif table.

Input: `motif_counting/20200805_Supplemental_motif_category_table.csv` from
https://github.com/kelseywood/Bremia-lactucae-WY-effector-characterization

That table has one row per secreted ORF across 14 oomycete genomes, with
columns for motif presence and the sequence itself:

    species, seqID, strict_RXLR_or_HMM, [RQGH]XLR_or_HMM, [ED][ED][KR],
    WY_HMM, sequence

The WY_HMM calls were made with an HMM built via the effectR package - NOT with
Pfam PF16810. Seeds taken from here are therefore not circular with respect to
PF16810, which is what made the earlier bootstrap fail.

Held-out design (the default, and the point of this script)
-----------------------------------------------------------
Sequences from the excluded species go to `<out>.heldout.faa`; everything else
goes to `<out>.train.faa`. Train on 13 genomes, test on the 14th. Reporting
recovery on sequences you trained on measures nothing.

Usage
-----
    python3 scripts/wy_from_motif_table.py \\
        ~/Bremia-lactucae-WY-effector-characterization/motif_counting/20200805_Supplemental_motif_category_table.csv \\
        -o /tmp/wy

    # also emit the WY-negative sequences, as a real-sequence negative control
    python3 scripts/wy_from_motif_table.py ... -o /tmp/wy --negatives 2000
"""
from __future__ import annotations

import argparse
import csv
import random
import sys
from collections import Counter
from pathlib import Path

csv.field_size_limit(10_000_000)


def clean(seq: str) -> str:
    return "".join(c for c in (seq or "").upper() if c.isalpha())


def write_fasta(path, records) -> int:
    with open(path, "w") as out:
        for head, seq in records:
            out.write(f">{head}\n")
            for i in range(0, len(seq), 60):
                out.write(seq[i:i + 60] + "\n")
    print(f"  {len(records):>6} sequences -> {path}")
    return len(records)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv_file")
    ap.add_argument("-o", "--prefix", default="wy",
                    help="output prefix; writes <prefix>.train.faa and <prefix>.heldout.faa")
    ap.add_argument("--wy-col", default="WY_HMM")
    ap.add_argument("--positive", default="Y", help="value meaning 'has WY' (default Y)")
    ap.add_argument("--holdout", default="lactucae",
                    help="species substring to hold out for validation (default: lactucae)")
    ap.add_argument("--min-len", type=int, default=50,
                    help="skip sequences shorter than this (default 50 aa)")
    ap.add_argument("--negatives", type=int, default=0,
                    help="also sample N WY-negative sequences as a real-sequence "
                         "negative control (0 = skip)")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()

    rng = random.Random(a.seed)
    train, heldout, negatives = [], [], []
    per_species = Counter()
    n_rows = 0

    with open(a.csv_file, newline="", encoding="utf-8-sig", errors="replace") as fh:
        reader = csv.DictReader(fh)
        if a.wy_col not in (reader.fieldnames or []):
            raise SystemExit(f"column {a.wy_col!r} not found. Columns are:\n"
                             f"  {reader.fieldnames}")
        for row in reader:
            n_rows += 1
            seq = clean(row.get("sequence", ""))
            if len(seq) < a.min_len:
                continue
            species = (row.get("species") or "unknown").strip()
            sid = (row.get("seqID") or f"row{n_rows}").strip()
            is_wy = (row.get(a.wy_col) or "").strip().upper() == a.positive.upper()

            if not is_wy:
                if a.negatives and len(negatives) < a.negatives * 20:
                    negatives.append((f"{sid} {species} WY=N", seq))
                continue

            per_species[species] += 1
            head = f"{sid} species={species.replace(' ', '_')} WY=Y"
            if a.holdout and a.holdout.lower() in species.lower():
                heldout.append((head, seq))
            else:
                train.append((head, seq))

    print(f"read {n_rows:,} rows\n")
    print("WY-positive sequences per species:")
    for sp, n in per_species.most_common():
        mark = "  <- HELD OUT" if a.holdout and a.holdout.lower() in sp.lower() else ""
        print(f"  {sp:<28} {n:>6}{mark}")
    print()

    write_fasta(f"{a.prefix}.train.faa", train)
    write_fasta(f"{a.prefix}.heldout.faa", heldout)
    if a.negatives:
        rng.shuffle(negatives)
        write_fasta(f"{a.prefix}.negative.faa", negatives[:a.negatives])

    if not train:
        print("\nERROR: no training sequences. Check --wy-col / --positive.",
              file=sys.stderr)
        return 1
    if not heldout:
        print(f"\nWARNING: nothing matched --holdout {a.holdout!r}; you have no "
              f"held-out test set and any recovery number will be circular.",
              file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
