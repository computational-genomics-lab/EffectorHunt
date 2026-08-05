#!/usr/bin/env python3
"""Cross-check EffectorHunt recovery against the Baxter/Tyler curated HaRxL set.

The curated spreadsheet carries a per-gene `classification` (the jamboree
confidence tier), w-motif / Y-motif annotations, and the original 2008 SignalP
scores. Scoring recall against all 129 sequences as if they were equally solid
is misleading: in Brett Tyler's own description of how the set was assembled,

    "the number of genes with good RXLR HMMs in the final set is 92 ... the
     remaining 36 are included, despite modest HMM scores, because they have
     WYL motifs"

and of 32 newly identified genes, "19 are probably or definitely wrong
(internal to another oomycete ORF and/or integral membrane proteins)".

This splits recovery by confidence tier so the sensitivity figure means
something.

Usage
-----
    python3 scripts/baxter_crosscheck.py \\
        Baxter_set_all.csv \\
        /tmp/val4_HaRxL/*/effectorhunt_results.tsv \\
        --fasta ~/validation/HaRxL_baxter134.faa
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

csv.field_size_limit(10_000_000)


def norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", (s or "").lower())


def load_curated(path: Path):
    """Return {normalised_name: row_dict}. The header has duplicate column
    names, so index by position rather than using DictReader."""
    with open(path, newline="", encoding="utf-8-sig", errors="replace") as fh:
        rows = list(csv.reader(fh))
    hdr_i = next(i for i, r in enumerate(rows)
                 if any(c.strip() == "classification" for c in r))
    hdr = [c.strip() for c in rows[hdr_i]]

    def idx(name, occurrence=0):
        seen = 0
        for i, c in enumerate(hdr):
            if c == name:
                if seen == occurrence:
                    return i
                seen += 1
        return None

    cols = {
        "cand": idx("RXLR candiate ID") or idx("RXLR candidate ID"),
        "old": idx("Old Standardized Name"),
        "new": idx("New Standardized name"),
        "cls": idx("classification"),
        "comments": idx("comments"),
        "seq": idx("protein sequences"),
        "sp_cs": idx("Signal peptide cleavage site"),
        "sp_nn": idx("SignalP NN-score"),
        "sp_hmm": idx("SignalP HMM-score"),
        "w1": idx("w-motif", 0),
        "w2": idx("w-motif", 1),
        "y": idx("Y-motif"),
    }

    out, by_name = [], {}
    for r in rows[hdr_i + 1:]:
        if not any(c.strip() for c in r):
            continue
        def g(k):
            i = cols[k]
            return (r[i].strip() if i is not None and i < len(r) else "")
        rec = {k: g(k) for k in cols}
        if not (rec["new"] or rec["old"] or rec["cand"]):
            continue
        rec["has_wy"] = bool(rec["w1"] or rec["w2"] or rec["y"])
        out.append(rec)
        for key in (rec["new"], rec["old"], rec["cand"]):
            if key:
                by_name[norm(key)] = rec
    return out, by_name


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("curated_csv")
    ap.add_argument("results_tsv")
    ap.add_argument("--fasta", required=True,
                    help="the FASTA that was run, to get the full ID list")
    a = ap.parse_args()

    curated, by_name = load_curated(Path(a.curated_csv))
    print(f"curated rows: {len(curated)}")

    fasta_ids = [l[1:].split()[0] for l in open(a.fasta) if l.startswith(">")]
    print(f"FASTA sequences: {len(fasta_ids)}")

    found, classes = set(), {}
    with open(a.results_tsv, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for row in rd:
            oid = row.get("orf_id", "")
            found.add(norm(oid))
            classes[norm(oid)] = row.get("assigned_classes", "") or ""

    def recovered(nid):
        return any(c in (classes.get(nid) or "") for c in ("RXLR", "WY"))

    matched = unmatched = 0
    tier = defaultdict(lambda: [0, 0])        # tier -> [total, recovered]
    wy_split = defaultdict(lambda: [0, 0])    # has_wy -> [total, recovered]
    missed_rows = []

    for fid in fasta_ids:
        rec = by_name.get(norm(fid))
        if rec is None:
            unmatched += 1
            continue
        matched += 1
        t = rec["cls"] or "?"
        ok = recovered(norm(fid))
        tier[t][0] += 1
        tier[t][1] += int(ok)
        wy_split[rec["has_wy"]][0] += 1
        wy_split[rec["has_wy"]][1] += int(ok)
        if not ok:
            missed_rows.append((fid, rec))

    print(f"matched to curated table: {matched}   unmatched: {unmatched}")
    if unmatched:
        print("  (unmatched IDs cannot be scored - check the naming column)")

    print("\n--- recovery by curator classification tier ---")
    print(f"  {'tier':<8}{'n':>6}{'recovered':>11}{'%':>8}")
    for t in sorted(tier, key=lambda x: (x.isdigit() is False, x)):
        n, r = tier[t]
        print(f"  {t:<8}{n:>6}{r:>11}{100*r/max(1,n):>7.0f}%")

    print("\n--- recovery by curated WY annotation ---")
    for has, label in ((True, "has w/Y motif"), (False, "no w/Y motif")):
        n, r = wy_split[has]
        if n:
            print(f"  {label:<16}{n:>5}{r:>8}{100*r/max(1,n):>7.0f}%")

    print(f"\n--- the {len(missed_rows)} not recovered ---")
    print(f"  {'id':<16}{'tier':<6}{'WY':<4}{'SP_NN':<8}{'SP_HMM':<8} comment")
    for fid, rec in missed_rows:
        print(f"  {fid:<16}{rec['cls']:<6}{'Y' if rec['has_wy'] else '-':<4}"
              f"{rec['sp_nn'] or '-':<8}{rec['sp_hmm'] or '-':<8}"
              f"{(rec['comments'] or '')[:60]}")

    # ---- WY model vs the curators' own w/Y annotation --------------------
    # The 2008 spreadsheet records w-motif / Y-motif per gene. Comparing our WY
    # HMM against it is the only direct check on whether the model over-calls.
    # Caveat: that annotation was manual and may be incomplete, so a WY call
    # without curator support is not automatically wrong - this bounds the
    # error rather than measuring it exactly.
    tp = fp = fn = tn = 0
    fp_ids, fn_ids = [], []
    for fid in fasta_ids:
        rec = by_name.get(norm(fid))
        if rec is None:
            continue
        ours = "WY" in (classes.get(norm(fid)) or "")
        theirs = rec["has_wy"]
        if ours and theirs:
            tp += 1
        elif ours and not theirs:
            fp += 1
            fp_ids.append(fid)
        elif theirs and not ours:
            fn += 1
            fn_ids.append(fid)
        else:
            tn += 1

    print("\n--- WY model vs curator w/Y annotation ---")
    print(f"  {'':<22}{'curator: WY':>13}{'curator: none':>15}")
    print(f"  {'our WY model: hit':<22}{tp:>13}{fp:>15}")
    print(f"  {'our WY model: no hit':<22}{fn:>13}{tn:>15}")
    if tp + fn:
        print(f"\n  sensitivity vs curator WY : {tp}/{tp+fn} = {100*tp/(tp+fn):.0f}%")
    if tp + fp:
        print(f"  agreement when we call WY : {tp}/{tp+fp} = {100*tp/(tp+fp):.0f}%")
        print(f"  -> {fp} WY calls have no curator w/Y annotation. Upper bound on "
              f"over-calling;\n     the 2008 annotation may simply be incomplete.")
    if fp_ids:
        print(f"\n  WY called, curator silent: {' '.join(fp_ids[:20])}"
              + (" ..." if len(fp_ids) > 20 else ""))
    if fn_ids:
        print(f"  curator WY, we missed    : {' '.join(fn_ids)}")

    tiers_present = [t for t in tier if t.isdigit()]
    if tiers_present:
        conf = [t for t in tiers_present if int(t) <= 3]
        n = sum(tier[t][0] for t in conf)
        r = sum(tier[t][1] for t in conf)
        if n:
            print(f"\nSensitivity on curator tiers 1-3 (high confidence): "
                  f"{r}/{n} = {100*r/n:.0f}%")
    return 0


if __name__ == "__main__":
    sys.exit(main())
