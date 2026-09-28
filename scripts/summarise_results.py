#!/usr/bin/env python3
"""Summarise an effectorhunt_results.tsv: class counts, overlaps, evidence tiers.

A 1.9M-ORF run produces a table too large to read directly. This answers the
questions you actually have:

  * how many candidates per class, and how much evidence supports each
  * how much do the classes overlap (RXLR is a subset of RXLR_LIKE; WY and RXLR
    should overlap heavily, since WY is the fold inside RxLR effectors)
  * how many class hits fall OUTSIDE the secretome - the parallel-topology
    payoff, and the number that a nested pipeline would have lost
  * for iterative runs, how many hits came from which iteration

Usage
-----
    python3 scripts/summarise_results.py ~/eh_final/eh_psorp6/*/effectorhunt_results.tsv
    python3 scripts/summarise_results.py results.tsv --min-evidence strong
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

EVIDENCE_ORDER = ["none", "weak", "moderate", "strong", "very_strong"]


def yes(v: str) -> bool:
    return (v or "").strip().upper() in ("Y", "YES", "TRUE", "1")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tsv")
    ap.add_argument("--min-evidence", choices=EVIDENCE_ORDER, default=None,
                    help="only count candidates at or above this evidence tier")
    ap.add_argument("--min-length", type=int, default=0, metavar="AA",
                    help="only count candidates of at least this length. Use ~50 aa: "
                         "measured on P. infestans, ZERO HMM-confirmed effectors are "
                         "shorter than 70 aa, so 50 costs nothing, while 100 discards "
                         "60 genuine HMM-confirmed hits (7%%). The floor exists for "
                         "the EffectorP-only class, where short six-frame ORFs with a "
                         "hydrophobic N-terminus accumulate - not for the HMM classes.")
    a = ap.parse_args()

    path = Path(a.tsv)
    if not path.exists():
        raise SystemExit(f"not found: {path}")
    floor = EVIDENCE_ORDER.index(a.min_evidence) if a.min_evidence else -1

    per_class = Counter()
    per_class_evidence = defaultdict(Counter)
    per_class_secreted = Counter()
    per_class_effectorp = Counter()
    membership = defaultdict(set)
    by_iter = Counter()
    evidence_total = Counter()
    n = 0
    dropped_with_hmm = 0

    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            ev = (row.get("evidence_level") or "none").strip()
            if floor >= 0 and (ev not in EVIDENCE_ORDER
                               or EVIDENCE_ORDER.index(ev) < floor):
                continue
            if a.min_length:
                try:
                    too_short = int(row.get("length_aa") or 0) < a.min_length
                except ValueError:
                    too_short = True
                if too_short:
                    if (row.get("hmm_classes") or "NA") != "NA":
                        dropped_with_hmm += 1
                    continue
            n += 1
            evidence_total[ev] += 1
            sid = row.get("candidate_id", "")
            secreted = yes(row.get("passes_secretion_funnel", ""))
            effector = yes(row.get("is_predicted_effector", ""))
            it = (row.get("recruited_at_iter") or "").strip()
            if it not in ("", "NA"):
                by_iter[it] += 1

            classes = [c for c in (row.get("assigned_classes") or "").split(",") if c]
            for c in classes:
                per_class[c] += 1
                per_class_evidence[c][ev] += 1
                membership[c].add(sid)
                if secreted:
                    per_class_secreted[c] += 1
                if effector:
                    per_class_effectorp[c] += 1

    filters = []
    if a.min_evidence:
        filters.append(f"evidence >= {a.min_evidence}")
    if a.min_length:
        filters.append(f"length >= {a.min_length} aa")
    print(f"\n{path}")
    print(f"{n:,} candidate rows"
          + (f"  (filtered: {', '.join(filters)})" if filters else ""))

    # Guard against over-filtering: HMM-confirmed hits are real evidence, and
    # discarding them to length is almost always a mistake.
    if a.min_length and dropped_with_hmm:
        print(f"  !! WARNING: the length filter also discarded {dropped_with_hmm:,} "
              f"candidates that had an HMM hit.\n"
              f"     Those are supported by profile evidence, not by length. "
              f"Consider a lower floor.")

    print("\n--- evidence tiers -------------------------------------------")
    for tier in EVIDENCE_ORDER:
        if evidence_total[tier]:
            print(f"  {tier:<12} {evidence_total[tier]:>8,}")

    print("\n--- per class ------------------------------------------------")
    print(f"  {'class':<14}{'total':>9}{'secreted':>10}{'EffectorP+':>12}"
          f"{'outside secretome':>20}")
    for c, total in per_class.most_common():
        outside = total - per_class_secreted[c]
        print(f"  {c:<14}{total:>9,}{per_class_secreted[c]:>10,}"
              f"{per_class_effectorp[c]:>12,}{outside:>20,}")
    print("\n  'outside secretome' = hits a nested (--strict) pipeline would lose.")

    if len(membership) > 1:
        print("\n--- class overlap --------------------------------------------")
        for a_, b_ in combinations(sorted(membership), 2):
            inter = len(membership[a_] & membership[b_])
            if inter:
                pa = 100.0 * inter / max(1, len(membership[a_]))
                pb = 100.0 * inter / max(1, len(membership[b_]))
                print(f"  {a_:<14} & {b_:<14} {inter:>8,}"
                      f"   ({pa:.0f}% of {a_}, {pb:.0f}% of {b_})")

    if by_iter and len(by_iter) > 1:
        print("\n--- HMM hits by iteration ------------------------------------")
        for it in sorted(by_iter, key=lambda x: int(x)):
            print(f"  iteration {it}: {by_iter[it]:>8,}")
        print("  Hits first seen in later iterations are progressively less"
              "\n  reliable - inspect before quoting counts.")

    print("\n--- per-class evidence breakdown -----------------------------")
    for c in per_class:
        bits = "  ".join(f"{t}={per_class_evidence[c][t]:,}"
                         for t in EVIDENCE_ORDER if per_class_evidence[c][t])
        print(f"  {c:<14} {bits}")
    print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
