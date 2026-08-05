#!/usr/bin/env python3
"""Extract protein sequences from a supplementary .xlsx into FASTA.

Written for Midgley et al. 2024 (BMC Genomics 25:435), the P. cinnamomi CRN
paper, but deliberately generic: supplementary tables differ between journals
and guessing a column layout is how these scripts break.

No third-party dependencies. An .xlsx is a zip of XML, so zipfile + the stdlib
XML parser are enough. This matters here because pip installs into the system
Python on this server fail with a permissions error.

Two modes
---------
    --list      print every sheet, its header row, and a sample of each column.
                ALWAYS run this first. Do not guess column names.

    (default)   extract. Auto-detects the sequence column by content: a cell
                counts as protein if it is >=40 characters and >=90% of its
                characters are in the amino-acid alphabet. The name column is
                whichever other column has the highest fraction of unique,
                short, non-numeric values.

Auto-detection is a convenience, not a guarantee. Check the reported column
names against what --list showed before trusting the output.

Usage
-----
    python3 scripts/seqs_from_xlsx.py FILE.xlsx --list
    python3 scripts/seqs_from_xlsx.py FILE.xlsx -o out.faa
    python3 scripts/seqs_from_xlsx.py FILE.xlsx -o out.faa \\
        --sheet "Sheet1" --name-col "Gene ID" --seq-col "Protein sequence"
"""
from __future__ import annotations

import argparse
import re
import sys
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
NS_REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"

AA = set("ACDEFGHIKLMNPQRSTVWYXBZJUO*-")


# --------------------------------------------------------------- xlsx reading
def _shared_strings(z: zipfile.ZipFile):
    """The shared string table. Cells with t="s" hold an index into this."""
    try:
        root = ET.fromstring(z.read("xl/sharedStrings.xml"))
    except KeyError:
        return []
    out = []
    for si in root.findall(f"{NS}si"):
        # A string can be split across several <t> runs when it carries
        # formatting; join them or you silently truncate the value.
        out.append("".join(t.text or "" for t in si.iter(f"{NS}t")))
    return out


def _sheet_names(z: zipfile.ZipFile):
    """Map sheet name -> worksheet part path, via workbook.xml + its rels."""
    wb = ET.fromstring(z.read("xl/workbook.xml"))
    rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
    rid2target = {}
    for r in rels:
        rid2target[r.get("Id")] = r.get("Target").lstrip("/")
    out = {}
    for sh in wb.iter(f"{NS}sheet"):
        tgt = rid2target.get(sh.get(f"{NS_REL}id"), "")
        if tgt and not tgt.startswith("xl/"):
            tgt = "xl/" + tgt
        out[sh.get("name")] = tgt
    return out


def _col_index(ref: str) -> int:
    """'BC12' -> 54. Column letters are base-26 with no zero."""
    letters = re.match(r"([A-Z]+)", ref or "A").group(1)
    n = 0
    for ch in letters:
        n = n * 26 + (ord(ch) - 64)
    return n - 1


def _rows(z: zipfile.ZipFile, path: str, shared):
    """Yield each row as a list of strings, padded to the widest column seen.

    Cells that hold the default value are omitted from the XML entirely, so
    rows must be reconstructed by column reference, not by cell order.
    """
    root = ET.fromstring(z.read(path))
    for row in root.iter(f"{NS}row"):
        cells = {}
        for c in row.findall(f"{NS}c"):
            idx = _col_index(c.get("r", ""))
            t = c.get("t")
            if t == "inlineStr":
                v = "".join(x.text or "" for x in c.iter(f"{NS}t"))
            else:
                node = c.find(f"{NS}v")
                v = node.text if node is not None and node.text else ""
                if t == "s" and v.isdigit():
                    i = int(v)
                    v = shared[i] if i < len(shared) else ""
            cells[idx] = (v or "").strip()
        if not cells:
            continue
        width = max(cells) + 1
        yield [cells.get(i, "") for i in range(width)]


# ------------------------------------------------------------- heuristics
def looks_like_protein(s: str, min_len: int = 40) -> bool:
    s = re.sub(r"\s+", "", s or "").upper()
    if len(s) < min_len:
        return False
    good = sum(1 for ch in s if ch in AA)
    return good / len(s) >= 0.9


def pick_columns(header, body):
    """Return (name_idx, seq_idx) or (None, None)."""
    ncol = max([len(header)] + [len(r) for r in body]) if body else len(header)
    seq_score, name_score = [0] * ncol, [0.0] * ncol
    for r in body:
        for i in range(min(ncol, len(r))):
            if looks_like_protein(r[i]):
                seq_score[i] += 1
    seq_idx = max(range(ncol), key=lambda i: seq_score[i]) if ncol else None
    if seq_idx is None or seq_score[seq_idx] == 0:
        return None, None
    for i in range(ncol):
        if i == seq_idx:
            continue
        vals = [r[i] for r in body if i < len(r) and r[i]]
        if not vals:
            continue
        uniq = len(set(vals)) / len(vals)
        shortish = sum(1 for v in vals if 2 <= len(v) <= 60) / len(vals)
        nonnum = sum(1 for v in vals if not v.replace(".", "").isdigit()) / len(vals)
        name_score[i] = uniq * shortish * nonnum
    name_idx = max(range(ncol), key=lambda i: name_score[i])
    return (name_idx if name_score[name_idx] > 0 else None), seq_idx


def sanitise(name: str, used: set) -> str:
    n = re.sub(r"\s+", "_", (name or "").strip()) or "seq"
    n = re.sub(r"[^A-Za-z0-9_.:|\-]", "", n)
    base, k = n, 2
    while n in used:
        n = f"{base}_{k}"
        k += 1
    used.add(n)
    return n


# ------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("xlsx", nargs="+")
    ap.add_argument("-o", "--out", help="output FASTA (default: stdout)")
    ap.add_argument("--list", action="store_true",
                    help="describe sheets and columns, extract nothing")
    ap.add_argument("--sheet", help="restrict to this sheet name")
    ap.add_argument("--name-col", help="header text of the ID column")
    ap.add_argument("--seq-col", help="header text of the sequence column")
    ap.add_argument("--min-len", type=int, default=40)
    ap.add_argument("--prefix", default="", help="prepend to every sequence ID")
    a = ap.parse_args()

    out_fh = open(a.out, "w") if a.out else sys.stdout
    used, total = set(), 0

    for path in a.xlsx:
        p = Path(path).expanduser()
        if not p.exists():
            print(f"!! not found: {p}", file=sys.stderr)
            continue
        try:
            z = zipfile.ZipFile(p)
        except zipfile.BadZipFile:
            print(f"!! not a valid .xlsx (not a zip): {p}", file=sys.stderr)
            continue
        shared = _shared_strings(z)
        sheets = _sheet_names(z)

        for sname, spath in sheets.items():
            if a.sheet and sname != a.sheet:
                continue
            try:
                rows = list(_rows(z, spath, shared))
            except KeyError:
                continue
            if not rows:
                continue
            header, body = rows[0], rows[1:]

            if a.list:
                print(f"\n=== {p.name}  sheet={sname!r}  rows={len(body)}")
                for i, h in enumerate(header):
                    sample = ""
                    for r in body:
                        if i < len(r) and r[i]:
                            sample = r[i][:60].replace("\n", " ")
                            break
                    prot = sum(1 for r in body
                               if i < len(r) and looks_like_protein(r[i], a.min_len))
                    flag = f"  <-- PROTEIN-LIKE in {prot}/{len(body)} rows" if prot else ""
                    print(f"  [{i:2d}] {h[:38]:38s} | {sample}{flag}")
                continue

            if a.name_col or a.seq_col:
                def find(label):
                    for i, h in enumerate(header):
                        if h.strip().lower() == label.strip().lower():
                            return i
                    return None
                ni = find(a.name_col) if a.name_col else None
                si = find(a.seq_col) if a.seq_col else None
                if si is None:
                    continue
            else:
                ni, si = pick_columns(header, body)
                if si is None:
                    continue

            n = 0
            for r in body:
                if si >= len(r):
                    continue
                seq = re.sub(r"\s+", "", r[si]).upper().replace("-", "").replace("*", "")
                if len(seq) < a.min_len or not looks_like_protein(seq, a.min_len):
                    continue
                raw = r[ni] if (ni is not None and ni < len(r) and r[ni]) else f"row{n+1}"
                out_fh.write(f">{a.prefix}{sanitise(raw, used)}\n{seq}\n")
                n += 1
            if n:
                hn = header[ni] if ni is not None and ni < len(header) else "?"
                hs = header[si] if si < len(header) else "?"
                print(f"{p.name} [{sname}] -> {n} sequences "
                      f"(id={hn!r}, seq={hs!r})", file=sys.stderr)
                total += n

    if a.out:
        out_fh.close()
    if not a.list:
        print(f"TOTAL: {total} sequences", file=sys.stderr)
        if total == 0:
            print("Nothing extracted. Run with --list to see the actual "
                  "columns, then pass --sheet/--name-col/--seq-col.",
                  file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
