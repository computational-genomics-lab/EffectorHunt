#!/usr/bin/env python3
"""Benchmark statistics for Fig. 4 and Table 2, computed from the per-tool call
lists themselves rather than from rounded percentages.

    python3 scripts/benchmark_stats.py            # check + write data/benchmark_stats.tsv
    python3 scripts/benchmark_stats.py --check    # check only, write nothing

Inputs (data/benchmark/):
  pos212.ids, bg212.ids, decoy212.ids                 the 4,332-sequence benchmark
  predictions/eh212_rxlrwy.ids                        EffectorHunt (RxLR family u WY)
  predictions/effectoro212.ids                        EffectorO
  predictions/effectorp212.ids                        EffectorP 3.0
  predictions/effectr/RxLR_hmm.ids                    effectR regex+HMM
  predictions/effectr/*regex*.ids                     effectR regex only (optional)

Output: data/benchmark_stats.tsv with, per tool, recall on all 212 and on each
species, background and decoy rates, each with a Wilson 95% interval, and the
recovery pattern of every curated effector across the four tools (Fig. 4a).

Harness: every count must reproduce Table 2 and the per-species table exactly.
If one does not, nothing is written and the mismatch is named.
"""
from __future__ import annotations

import argparse
import itertools
import sys
from math import sqrt
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
B = REPO / "data" / "benchmark"
P = B / "predictions"
OUT = REPO / "data" / "benchmark_stats.tsv"

TOOLS = [  # key, label, file
    ("EffectorHunt", "EffectorHunt", P / "eh212_rxlrwy.ids"),
    ("EffectorO", "EffectorO", P / "effectoro212.ids"),
    ("EffectorP", "EffectorP 3.0", P / "effectorp212.ids"),
    ("effectR_hmm", "effectR (regex+HMM)", P / "effectr" / "RxLR_hmm.ids"),
]
UPSET_TOOLS = ["EffectorHunt", "EffectorO", "EffectorP", "effectR_hmm"]

# Table 2 and the per-species table, as published in the manuscript.
EXPECT = {
    #               all212  Hpa129  Pv83  bg2000
    "EffectorHunt": (155, 102, 53, 51),
    "EffectorO":    (189, 120, 69, 493),
    "EffectorP":    (185, 114, 71, 716),
    "effectR_hmm":  (114, 66, 48, 31),
    "effectR_regex": (73, 40, 33, 16),
}
EXPECT_TEXT = {"union": 203, "none": 9,
               "unique": {"EffectorO": 7, "EffectorHunt": 5, "EffectorP": 4, "effectR_hmm": 0}}


def ids(p: Path) -> set[str]:
    out = set()
    for line in p.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith(("#", ">")):
            continue
        out.add(line.split()[0])
    return out


def wilson(k: int, n: int, z: float = 1.959964) -> tuple[float, float]:
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * (c - h), 100 * (c + h)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()

    pos, bg, dc = ids(B / "pos212.ids"), ids(B / "bg212.ids"), ids(B / "decoy212.ids")
    pv = {i for i in pos if i.startswith("PvRXLR")}
    hpa = pos - pv
    print(f"benchmark: {len(pos)} positives ({len(hpa)} H. arabidopsidis, {len(pv)} P. viticola), "
          f"{len(bg)} background, {len(dc)} decoys")
    bad = []
    if (len(pos), len(hpa), len(pv), len(bg), len(dc)) != (212, 129, 83, 2000, 2120):
        bad.append("benchmark set sizes are not 212/129/83/2000/2120")

    tools = list(TOOLS)
    rx = sorted(P.glob("effectr/*regex*.ids"))
    if len(rx) == 1:
        tools.append(("effectR_regex", "effectR (regex only)", rx[0]))
    else:
        print(f"  note: effectR regex-only call list {'ambiguous' if rx else 'not found'} "
              f"({[r.name for r in rx]}); row omitted")

    calls: dict[str, set[str]] = {}
    rows = [("kind", "tool", "subset", "k", "n", "pct", "lo95", "hi95")]
    print(f"\n{'tool':22s} {'all 212':>16s} {'H. arab.':>9s} {'P. vit.':>8s} {'bg 2000':>8s} {'decoy':>7s}")
    for key, label, f in tools:
        if not f.exists():
            bad.append(f"missing {f}")
            continue
        c = ids(f)
        calls[key] = c
        k_all, k_h, k_v, k_bg, k_dc = (len(c & s) for s in (pos, hpa, pv, bg, dc))
        lo, hi = wilson(k_all, 212)
        print(f"{label:22s} {k_all:4d} ({lo:4.1f}–{hi:4.1f}) {k_h:9d} {k_v:8d} {k_bg:8d} {k_dc:7d}")
        got = (k_all, k_h, k_v, k_bg)
        if got != EXPECT[key]:
            bad.append(f"{key}: got all/Hpa/Pv/bg {got}, manuscript has {EXPECT[key]}")
        for subset, k, n in (("all", k_all, 212), ("Hpa", k_h, 129), ("Pv", k_v, 83),
                             ("background", k_bg, 2000), ("decoy", k_dc, 2120)):
            lo, hi = wilson(k, n)
            rows.append(("rate", key, subset, k, n, f"{100 * k / n:.2f}", f"{lo:.2f}", f"{hi:.2f}"))

    if all(t in calls for t in UPSET_TOOLS):
        pattern = {}
        for i in pos:
            pattern[i] = tuple(int(i in calls[t]) for t in UPSET_TOOLS)
        union = sum(1 for v in pattern.values() if any(v))
        none = 212 - union
        uniq = {t: sum(1 for v in pattern.values() if v[j] and sum(v) == 1)
                for j, t in enumerate(UPSET_TOOLS)}
        print(f"\nunion {union}/212, missed by all {none}; unique: "
              + ", ".join(f"{t} {n}" for t, n in uniq.items()))
        if union != EXPECT_TEXT["union"] or none != EXPECT_TEXT["none"]:
            bad.append(f"union/none {union}/{none}, text has "
                       f"{EXPECT_TEXT['union']}/{EXPECT_TEXT['none']}")
        if uniq != EXPECT_TEXT["unique"]:
            bad.append(f"unique contributions {uniq}, text has {EXPECT_TEXT['unique']}")
        for combo in itertools.product((0, 1), repeat=len(UPSET_TOOLS)):
            members = [i for i, v in pattern.items() if v == combo]
            for sp, sset in (("Hpa", hpa), ("Pv", pv)):
                n = sum(1 for i in members if i in sset)
                rows.append(("pattern", "|".join(str(x) for x in combo), sp, n, 212, "", "", ""))
        # McNemar discordant pairs, EffectorHunt against each tool (exact, two-sided)
        from math import comb
        eh = calls["EffectorHunt"] & pos
        print("\nexact McNemar, EffectorHunt vs:")
        for t in UPSET_TOOLS[1:] + (["effectR_regex"] if "effectR_regex" in calls else []):
            o = calls[t] & pos
            b_, c_ = len(eh - o), len(o - eh)
            n = b_ + c_
            k = min(b_, c_)
            p = min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)
            print(f"   {t:14s} EH-only {b_:3d}  other-only {c_:3d}  p = {p:.2g}")
            rows.append(("mcnemar", t, "all", b_, c_, f"{p:.3g}", "", ""))

    if bad:
        print("\n!! harness mismatch - nothing written:")
        for b in bad:
            print("   " + b)
        return 1
    print("\nharness: every count reproduces Table 2 and the per-species table - OK")
    if a.check:
        return 0
    OUT.write_text("# Derived by scripts/benchmark_stats.py from data/benchmark/*.ids. Do not edit.\n"
                   + "\n".join("\t".join(str(x) for x in r) for r in rows) + "\n")
    print(f"wrote {OUT.relative_to(REPO)} ({len(rows) - 1} rows)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
