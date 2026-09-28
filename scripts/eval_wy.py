#!/usr/bin/env python3
"""Evaluate a WY profile HMM the way the manuscript reports it.

Two measurements, both at the shipped threshold (sequence E <= 1e-5):

  cal    Table 1: held-out B. lactucae recall, shuffled decoys, WY-negative
         background, in the 2,858-sequence calibration database
         (data/validation/wy/wy_cal.faa + wy_pos.txt + wy_decoy_ids.txt).
  bench  Table 2 / Table 3: WY carriage per species, and EffectorHunt's
         benchmark row = RXLR family (eh212_rxlr.ids, unchanged) UNION WY,
         on the 4,332-sequence benchmark; exact McNemar against comparators;
         the 146-positive clean subset.

Run it on the CURRENT model first: if it does not reproduce the published
numbers (35/39, 60/129 WY, 159/212 union), the harness is wrong and the
numbers for a new model mean nothing.

    python3 scripts/eval_wy.py models/WY_domain.hmm --label current --json out.json
"""
from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
B = REPO / "data" / "benchmark"
V = REPO / "data" / "validation" / "wy"
E_SHIPPED = 1e-5


def ids(path: Path) -> set[str]:
    out = set()
    for line in open(path):
        t = line.strip().split()
        if t and not t[0].startswith("#"):
            out.add(t[0].lstrip(">"))
    return out


def fasta_ids(path: Path) -> list[str]:
    return [l[1:].split()[0] for l in open(path) if l.startswith(">")]


def hmm_hits(hmm: Path, fasta: Path, evalue: float = E_SHIPPED, cpu: int = 4) -> set[str]:
    with tempfile.NamedTemporaryFile(suffix=".tbl", delete=False) as tf:
        tbl = tf.name
    subprocess.run(["hmmsearch", "--tblout", tbl, "--noali", "-E", str(evalue),
                    "--cpu", str(cpu), "-o", "/dev/null", str(hmm), str(fasta)],
                   check=True)
    hits = set()
    for line in open(tbl):
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) > 4 and float(f[4]) <= evalue:
            hits.add(f[0])
    Path(tbl).unlink()
    return hits


def mcnemar_exact(a: set, b: set, universe: set) -> tuple[int, int, float]:
    """b10 = in a not b, b01 = in b not a; two-sided exact binomial p."""
    x = len((a - b) & universe)
    y = len((b - a) & universe)
    n = x + y
    if n == 0:
        return x, y, 1.0
    k = min(x, y)
    p = sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n
    return x, y, min(1.0, 2 * p)


def pct(k: int, n: int) -> str:
    return f"{100 * k / n:.1f}% ({k}/{n})" if n else "n/a"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("hmm", type=Path)
    ap.add_argument("--label", default="model")
    ap.add_argument("--json", type=Path)
    ap.add_argument("--cpu", type=int, default=4)
    a = ap.parse_args()
    res: dict = {"label": a.label, "hmm": str(a.hmm), "evalue": E_SHIPPED}

    # ---------------------------------------------------------------- cal
    cal = V / "wy_cal.faa"
    all_cal = set(fasta_ids(cal))
    pos = ids(V / "wy_pos.txt") & all_cal
    dec = ids(V / "wy_decoy_ids.txt") & all_cal
    bg = all_cal - pos - dec
    h = hmm_hits(a.hmm, cal, cpu=a.cpu)
    res["cal"] = {"db": len(all_cal), "heldout": [len(h & pos), len(pos)],
                  "decoys": [len(h & dec), len(dec)], "background": [len(h & bg), len(bg)]}
    print(f"\n[{a.label}] Table 1 - calibration db {len(all_cal)} seqs, E <= {E_SHIPPED:g}")
    print(f"  held-out B. lactucae   {pct(len(h & pos), len(pos))}")
    print(f"  shuffled decoys        {pct(len(h & dec), len(dec))}")
    print(f"  WY-negative background {pct(len(h & bg), len(bg))}")

    # -------------------------------------------------------------- bench
    bench = B / "benchmark212.faa"
    P = ids(B / "pos212.ids")
    BG = ids(B / "bg212.ids")
    DC = ids(B / "decoy212.ids")
    CLEAN = ids(B / "pos212_clean.ids")
    PV = {i for i in P if i.startswith("PvRXLR")}
    HPA = P - PV
    RX = ids(B / "predictions" / "eh212_rxlr.ids")
    wy = hmm_hits(a.hmm, bench, cpu=a.cpu)
    eh = RX | wy
    tp = len(eh & P)
    fpb = len(eh & BG)
    res["bench"] = {
        "wy_carriage": {"hpa": [len(wy & HPA), len(HPA)], "pv": [len(wy & PV), len(PV)]},
        "wy_background": [len(wy & BG), len(BG)], "wy_decoys": [len(wy & DC), len(DC)],
        "union_recall": [tp, len(P)], "union_hpa": [len(eh & HPA), len(HPA)],
        "union_pv": [len(eh & PV), len(PV)], "union_clean": [len(eh & CLEAN), len(CLEAN)],
        "union_bg": [fpb, len(BG)], "union_decoys": [len(eh & DC), len(DC)],
        "precision": round(100 * tp / (tp + fpb), 1) if tp + fpb else None,
    }
    print(f"\n[{a.label}] benchmark 4,332 seqs")
    print(f"  WY alone: H. arabidopsidis {pct(len(wy & HPA), len(HPA))}; "
          f"P. viticola {pct(len(wy & PV), len(PV))}; background {pct(len(wy & BG), len(BG))}; "
          f"decoys {pct(len(wy & DC), len(DC))}")
    print(f"  EffectorHunt row (RXLR family U WY): recall {pct(tp, len(P))}")
    print(f"      H. arabidopsidis {pct(len(eh & HPA), len(HPA))}; P. viticola {pct(len(eh & PV), len(PV))}; "
          f"clean-146 {pct(len(eh & CLEAN), len(CLEAN))}")
    print(f"      background FP {pct(fpb, len(BG))}; decoy FP {pct(len(eh & DC), len(DC))}; "
          f"precision {res['bench']['precision']}%")

    comps = {"EffectorO": B / "predictions" / "effectoro212.ids",
             "EffectorP": B / "predictions" / "effectorp212.ids",
             "effectR_hmm": B / "predictions" / "effectr" / "RxLR_hmm.ids",
             "effectR_regex": B / "predictions" / "effectr" / "RxLR_regex.ids"}
    res["mcnemar"] = {}
    print("  exact McNemar (EH-only / other-only, p)       all 212            clean 146")
    for name, path in comps.items():
        if not path.exists():
            print(f"    {name:14s} missing {path}")
            continue
        o = ids(path)
        full = mcnemar_exact(eh, o, P)
        cl = mcnemar_exact(eh, o, CLEAN)
        res["mcnemar"][name] = {"all": full, "clean": cl,
                                "other_recall": [len(o & P), len(P)]}
        print(f"    {name:14s} recall {pct(len(o & P), len(P)):>18s}   "
              f"{full[0]:3d}/{full[1]:3d} p={full[2]:.2e}    {cl[0]:3d}/{cl[1]:3d} p={cl[2]:.2e}")

    if a.json:
        a.json.write_text(json.dumps(res, indent=1))
        print(f"\n  -> {a.json}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
