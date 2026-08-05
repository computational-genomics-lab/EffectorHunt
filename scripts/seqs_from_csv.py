#!/usr/bin/env python3
"""Extract protein sequences from supplementary CSV tables into FASTA.

Written for the Midgley et al. 2024 (BMC Genomics 25:435) P. cinnamomi CRN
supplement, whose tables share a layout common to journal supplements:

    row 1..n   a long free-text caption spanning merged cells
    row n+1    the real header
    row n+2..  the data

A naive `csv.DictReader` reads the caption as the header and returns nothing
usable. This script finds the real header by scanning for the first row whose
cells look like column labels rather than prose.

Why a separate script from seqs_from_xlsx.py: that one parses the zip/XML of a
real .xlsx. Once a sheet has been exported to CSV the structure is different
enough that sharing code would obscure both.

Species labels
--------------
`--species-col` records the species in the FASTA header as `species=...`.
This matters more than it sounds: a CRN positive set with species labels
supports a leave-one-species-out holdout, which is the only validation design
that has worked on this project. A set without them does not.

Usage
-----
    python3 scripts/seqs_from_csv.py FILE.csv --list
    python3 scripts/seqs_from_csv.py FILE.csv -o out.faa --species-col Species
    python3 scripts/seqs_from_csv.py *.csv -o all.faa --species-col Species \\
        --min-len 50 --dedupe
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

csv.field_size_limit(10_000_000)

AA = set("ACDEFGHIKLMNPQRSTVWYXBZJUO*-")
SEQ_HINTS = ("sequence", "seq", "protein", "amino")
NAME_HINTS = ("id", "name", "accession", "gene", "crn")


def looks_like_protein(s: str, min_len: int = 40) -> bool:
    s = re.sub(r"\s+", "", s or "").upper()
    if len(s) < min_len:
        return False
    return sum(1 for ch in s if ch in AA) / len(s) >= 0.9


def looks_like_dna(s: str) -> bool:
    """Distinguish the NA column from the AA column.

    Several of these tables carry both. A nucleotide string is >95% ACGTN and
    would otherwise satisfy the protein test too, since A, C, G, T and N are
    all valid amino-acid letters.
    """
    s = re.sub(r"\s+", "", s or "").upper()
    if len(s) < 30:
        return False
    return sum(1 for ch in s if ch in "ACGTUN") / len(s) >= 0.95


def find_header(rows, min_len):
    """Return (header_index, header) for the first plausible header row.

    A header row is one where at least two cells are short, non-empty and not
    prose. Captions fail this because they are one very long cell.
    """
    best = None
    for i, r in enumerate(rows[:30]):
        cells = [c.strip() for c in r]
        filled = [c for c in cells if c]
        if len(filled) < 2:
            continue
        if any(len(c) > 120 for c in filled):
            continue          # caption row
        if any(looks_like_protein(c, min_len) for c in filled):
            continue          # already data
        labelish = sum(1 for c in filled if len(c) <= 60)
        if labelish >= 2:
            # Prefer a header that names a sequence column outright.
            score = sum(1 for c in filled
                        if any(h in c.lower() for h in SEQ_HINTS))
            if best is None or score > best[0]:
                best = (score, i, cells)
            if score:
                break
    if best is None:
        return None, None
    return best[1], best[2]


def col_by_hint(header, hints, exclude=()):
    for i, h in enumerate(header):
        hl = (h or "").lower()
        if i in exclude:
            continue
        if any(x in hl for x in hints):
            return i
    return None


def pick_seq_col(header, body, min_len):
    """Choose the protein column, explicitly rejecting nucleotide columns."""
    ncol = max([len(header)] + [len(r) for r in body])
    prot = [0] * ncol
    dna = [0] * ncol
    for r in body:
        for i in range(min(ncol, len(r))):
            v = r[i]
            if looks_like_dna(v):
                dna[i] += 1
            elif looks_like_protein(v, min_len):
                prot[i] += 1
    cand = [i for i in range(ncol) if prot[i] > 0 and prot[i] >= dna[i]]
    if not cand:
        return None
    return max(cand, key=lambda i: prot[i])


def sanitise(name, used):
    n = re.sub(r"\s+", "_", (name or "").strip()) or "seq"
    n = re.sub(r"[^A-Za-z0-9_.:|\-]", "", n)[:80]
    base, k = n, 2
    while n in used:
        n = f"{base}_{k}"
        k += 1
    used.add(n)
    return n


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csvs", nargs="+")
    ap.add_argument("-o", "--out")
    ap.add_argument("--list", action="store_true",
                    help="show the detected header and columns, extract nothing")
    ap.add_argument("--name-col", help="exact header text of the ID column")
    ap.add_argument("--seq-col", help="exact header text of the sequence column")
    ap.add_argument("--species-col", help="exact header text of a species column")
    ap.add_argument("--min-len", type=int, default=40)
    ap.add_argument("--prefix", default="")
    ap.add_argument("--dedupe", action="store_true",
                    help="drop exact duplicate sequences across all inputs")
    a = ap.parse_args()

    out = open(a.out, "w") if a.out else sys.stdout
    used, seen_seqs, total = set(), set(), 0

    for path in a.csvs:
        p = Path(path).expanduser()
        if not p.exists():
            print(f"!! not found: {p}", file=sys.stderr)
            continue
        with open(p, newline="", encoding="utf-8-sig", errors="replace") as fh:
            rows = list(csv.reader(fh))
        if not rows:
            continue
        hi, header = find_header(rows, a.min_len)
        if header is None:
            print(f"!! {p.name}: no header row found", file=sys.stderr)
            continue
        body = rows[hi + 1:]

        if a.list:
            print(f"\n=== {p.name}   header row {hi}   data rows {len(body)}")
            ncol = max([len(header)] + [len(r) for r in body])
            for i in range(ncol):
                h = header[i] if i < len(header) else ""
                sample, kind = "", ""
                for r in body:
                    if i < len(r) and r[i].strip():
                        sample = r[i][:50].replace("\n", " ")
                        if looks_like_dna(r[i]):
                            kind = "  <-- NUCLEOTIDE"
                        elif looks_like_protein(r[i], a.min_len):
                            kind = "  <-- PROTEIN"
                        break
                print(f"  [{i:2d}] {h[:36]:36s} | {sample}{kind}")
            continue

        def exact(label):
            if not label:
                return None
            for i, h in enumerate(header):
                if (h or "").strip().lower() == label.strip().lower():
                    return i
            return None

        si = exact(a.seq_col)
        if si is None:
            si = pick_seq_col(header, body, a.min_len)
        if si is None:
            print(f"!! {p.name}: no protein column found", file=sys.stderr)
            continue
        ni = exact(a.name_col)
        if ni is None:
            ni = col_by_hint(header, NAME_HINTS, exclude=(si,))
        if ni is None:
            ni = 0 if si != 0 else 1
        spi = exact(a.species_col)
        if spi is None and a.species_col:
            spi = col_by_hint(header, ("species", "organism"), exclude=(si,))

        n = 0
        for r in body:
            if si >= len(r):
                continue
            raw = r[si]
            if looks_like_dna(raw) or not looks_like_protein(raw, a.min_len):
                continue
            seq = re.sub(r"[^A-Za-z]", "", raw).upper().replace("*", "")
            if a.dedupe and seq in seen_seqs:
                continue
            seen_seqs.add(seq)
            nm = r[ni] if ni is not None and ni < len(r) and r[ni].strip() else f"row{n+1}"
            desc = ""
            if spi is not None and spi < len(r) and r[spi].strip():
                desc = " species=" + re.sub(r"\s+", "_", r[spi].strip())
            out.write(f">{a.prefix}{sanitise(nm, used)}{desc}\n{seq}\n")
            n += 1
        if n:
            print(f"{p.name}: {n} sequences "
                  f"(id={header[ni] if ni < len(header) else '?'!r}, "
                  f"seq={header[si] if si < len(header) else '?'!r})",
                  file=sys.stderr)
            total += n

    if a.out:
        out.close()
    if not a.list:
        print(f"TOTAL: {total}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
