#!/usr/bin/env python3
"""Recovery of the curated H. arabidopsidis set by curator tier and by w/Y
annotation, for the EffectorHunt benchmark calls actually reported in Table 2.

    python3 scripts/tier_crosscheck_212.py

Uses data/validation/Baxter_set_all.csv (curators' `classification` tier and
w/Y-motif columns) and the EffectorHunt benchmark call lists:
  new  data/benchmark/predictions/eh212_rxlrwy.ids   (clean WY, 155/212)
  old  the same file at commit bff37cc               (previous WY, 159/212)

Harness checks (properties of the curated table, independent of any model):
tiers 25 / 68 / 36 and 60 sequences with a w/Y annotation, as in docs/VALIDATION.md.
"""
from __future__ import annotations

import csv
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
CSV = REPO / "data/validation/Baxter_set_all.csv"
POS = REPO / "data/benchmark/pos212.ids"
NEW = REPO / "data/benchmark/predictions/eh212_rxlrwy.ids"
OLD_REV = "bff37cc:data/benchmark/predictions/eh212_rxlrwy.ids"
EMPTY = {"", "0", "no", "n", "na", "nan", "none", "-", "false"}


def ids_from(text: str) -> set[str]:
    return {l.split()[0] for l in text.splitlines() if l.strip() and not l.startswith("#")}


def main() -> int:
    pos = ids_from(POS.read_text())
    hpa = {i for i in pos if not i.startswith("PvRXLR")}
    new = ids_from(NEW.read_text()) & hpa
    old = ids_from(subprocess.run(["git", "-C", str(REPO), "show", OLD_REV],
                                  capture_output=True, text=True, check=True).stdout) & hpa

    rows = list(csv.DictReader(open(CSV, newline="", encoding="utf-8", errors="replace")))
    name_col = next(c for c in rows[0] if "new standardized" in c.lower())
    tier_col = next(c for c in rows[0] if c.strip().lower() == "classification")
    by_id = {}
    for r in rows:
        n = (r.get(name_col) or "").strip()
        if n in hpa:
            by_id[n] = r
    print(f"curated rows {len(rows)}; matched to the 129 benchmark H. arabidopsidis ids: {len(by_id)}")
    if len(by_id) != len(hpa):
        print(f"!! unmatched benchmark ids: {sorted(hpa - set(by_id))[:10]}")

    def tier(r):
        m = re.match(r"\s*(\d)", r.get(tier_col) or "")
        return int(m.group(1)) if m else None

    tiers = {t: {i for i, r in by_id.items() if tier(r) == t} for t in (1, 2, 3)}
    ok_t = [len(tiers[1]), len(tiers[2]), len(tiers[3])] == [25, 68, 36]
    print(f"harness: tiers {len(tiers[1])}/{len(tiers[2])}/{len(tiers[3])} (expect 25/68/36) "
          f"{'OK' if ok_t else 'MISMATCH'}")

    # The curated sheet has TWO columns both headed "w-motif" (csv.DictReader keeps
    # only the last one). baxter_crosscheck.py reads both plus "Y-motif":
    #     has_wy = bool(w1 or w2 or y)
    raw = list(csv.reader(open(CSV, newline="", encoding="utf-8", errors="replace")))
    head = [h.strip().lower() for h in raw[0]]
    w_idx = [i for i, h in enumerate(head) if h == "w-motif"]
    y_idx = [i for i, h in enumerate(head) if h == "y-motif"]
    n_idx = head.index(name_col.strip().lower())
    cell_wy = {}
    for r in raw[1:]:
        if len(r) > n_idx and r[n_idx].strip() in by_id:
            cell_wy[r[n_idx].strip()] = any(len(r) > i and r[i].strip() for i in w_idx + y_idx)
    print(f"  w/Y rule as baxter_crosscheck.py: w-motif columns {len(w_idx)}, Y-motif columns {len(y_idx)}")
    wy_cols = "baxter" if sum(cell_wy.values()) == 60 else None
    print(f"  sequences with a w/Y annotation: {sum(cell_wy.values())} (expect 60)")
    if not ok_t or wy_cols is None:
        print("!! harness mismatch - do not use; paste this output")
        return 1
    wy = {i for i, v in cell_wy.items() if v}
    print(f"harness: w/Y-annotated 60 (rule: {wy_cols}) OK\n")

    for label, calls in (("old WY model (159/212)", old), ("clean WY model (155/212)", new)):
        print(f"[{label}]  all H. arabidopsidis {len(calls & hpa)}/{len(hpa)}")
        for t in (1, 2, 3):
            print(f"   tier {t}: {len(calls & tiers[t])}/{len(tiers[t])} "
                  f"({100 * len(calls & tiers[t]) / len(tiers[t]):.0f}%)")
        no = hpa - wy
        print(f"   w/Y-annotated {len(calls & wy)}/{len(wy)} ({100 * len(calls & wy) / len(wy):.0f}%); "
              f"no w/Y {len(calls & no)}/{len(no)} ({100 * len(calls & no) / len(no):.0f}%)")
        missed1 = sorted(tiers[1] - calls)
        print(f"   tier-1 missed: {' '.join(missed1) or 'none'}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
