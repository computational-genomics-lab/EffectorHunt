#!/usr/bin/env python3
"""Collapse overlapping six-frame ORFs into genomic loci.

Why this exists: `getorf` emits many overlapping ORFs per gene, so an
EffectorHunt candidate count is an ORF count, not a gene count. Reporting
"8,969 effectors" when the genome has perhaps 1,000 effector genes is the most
likely way to get a result rejected.

`sort -u` on the coordinate columns does NOT fix this — every ORF has distinct
coordinates. Overlapping *intervals* have to be merged.

Method: group by (contig, strand), sort by start, merge ORFs whose intervals
overlap or lie within --gap bases of each other. Each merged locus is
represented by its best-evidence member; the locus inherits the union of the
classes assigned to any member.

Usage
-----
    python3 scripts/collapse_loci.py results.tsv -o loci.tsv
    python3 scripts/collapse_loci.py results.tsv -o loci.tsv --gap 300
    python3 scripts/collapse_loci.py results.tsv -o loci.tsv --min-evidence strong

Caveats
-------
* Merging is strand-aware: overlapping ORFs on opposite strands stay separate.
* Tandem duplicates closer than --gap are merged into one locus. For effector
  families that occur in tandem arrays this UNDER-counts. Compare --gap 0
  against --gap 300 and report both if they differ much.
* This is coordinate-based deduplication, not orthology. It answers "how many
  distinct genomic locations", not "how many distinct genes".
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

EVIDENCE_ORDER = ["none", "weak", "moderate", "strong", "very_strong"]


def rank(ev: str) -> int:
    try:
        return EVIDENCE_ORDER.index((ev or "none").strip())
    except ValueError:
        return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tsv")
    ap.add_argument("-o", "--out", default="loci.tsv")
    ap.add_argument("--gap", type=int, default=0,
                    help="merge ORFs within this many bases (default 0 = must overlap)")
    ap.add_argument("--min-evidence", choices=EVIDENCE_ORDER, default=None)
    a = ap.parse_args()

    path = Path(a.tsv)
    if not path.exists():
        raise SystemExit(f"not found: {path}")
    floor = rank(a.min_evidence) if a.min_evidence else -1

    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = reader.fieldnames or []
        rows = [r for r in reader
                if not (a.min_evidence and rank(r.get("evidence_level")) < floor)]

    for needed in ("contig", "orf_start", "orf_end", "strand"):
        if needed not in fields:
            raise SystemExit(f"column {needed!r} missing — is this an EffectorHunt "
                             f"results table?")

    grouped = defaultdict(list)
    positionless = []
    for r in rows:
        try:
            start, end = int(r["orf_start"]), int(r["orf_end"])
        except (ValueError, TypeError):
            positionless.append(r)      # protein input: no coordinates
            continue
        grouped[(r["contig"], r["strand"])].append((min(start, end), max(start, end), r))

    loci = []
    for (contig, strand), items in grouped.items():
        items.sort(key=lambda x: (x[0], x[1]))
        cur_start, cur_end, members = None, None, []
        for start, end, r in items:
            if cur_start is None:
                cur_start, cur_end, members = start, end, [r]
            elif start <= cur_end + a.gap:
                cur_end = max(cur_end, end)
                members.append(r)
            else:
                loci.append((contig, strand, cur_start, cur_end, members))
                cur_start, cur_end, members = start, end, [r]
        if cur_start is not None:
            loci.append((contig, strand, cur_start, cur_end, members))

    for r in positionless:
        loci.append((r.get("contig", "NA"), r.get("strand", "NA"), 0, 0, [r]))

    out_cols = ["locus_id", "contig", "strand", "locus_start", "locus_end",
                "n_orfs", "classes", "best_evidence", "representative_orf",
                "hmm_best_model", "hmm_best_evalue", "EffectorP_call"]
    class_counts = Counter()
    with open(a.out, "w") as out:
        out.write("\t".join(out_cols) + "\n")
        for i, (contig, strand, s, e, members) in enumerate(sorted(loci), 1):
            best = max(members, key=lambda r: (rank(r.get("evidence_level")),
                                               int(r.get("length_aa") or 0)))
            classes = sorted({c for r in members
                              for c in (r.get("assigned_classes") or "").split(",") if c})
            for c in classes:
                class_counts[c] += 1
            out.write("\t".join([
                f"L{i:06d}", contig, strand, str(s), str(e), str(len(members)),
                ",".join(classes) or "NA",
                best.get("evidence_level", "NA"),
                best.get("orf_id", best.get("candidate_id", "NA")),
                best.get("hmm_best_model", "NA"),
                best.get("hmm_best_evalue", "NA"),
                best.get("EffectorP_call", "NA"),
            ]) + "\n")

    orfs_per = Counter(len(m) for _, _, _, _, m in loci)
    print(f"\n{len(rows):,} candidate ORFs -> {len(loci):,} loci  "
          f"(gap={a.gap})")
    print(f"  collapse ratio: {len(rows) / max(1, len(loci)):.2f} ORFs per locus")
    print("\n  ORFs per locus:")
    for n in sorted(orfs_per)[:8]:
        print(f"    {n:>3}: {orfs_per[n]:>7,} loci")
    if len(orfs_per) > 8:
        print(f"    ...  max {max(orfs_per)} ORFs in one locus")

    print("\n--- LOCUS-level class counts (report these, not ORF counts) ---")
    for c, n in class_counts.most_common():
        print(f"  {c:<14} {n:>8,}")
    print(f"\nwritten -> {a.out}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
