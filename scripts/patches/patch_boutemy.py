#!/usr/bin/env python3
"""Rescope the Boutemy et al. 2011 WY-carriage figure and stop using it as a
validation of the WY model; add the per-species split of each tool's unique
recoveries (Fig. 4a).

    python3 scripts/patch_boutemy.py          # dry run
    python3 scripts/patch_boutemy.py --go     # write (originals: *.pre_bou)

Why: Boutemy et al. 2011 (J Biol Chem 286:35834) estimate ~44% WY carriage with
an HMM over the annotated RxLRs of three Phytophthora genomes. It is a model
prediction for another genus, so our 43.4% on H. arabidopsidis 'against ~44%'
was not an independent check. The within-benchmark contrast (43.4% vs 12.0%
on P. viticola) already shows carriage is lineage-dependent. The WY threshold
rests on held-out recall, decoys and background, which is what the text now says.

Exact-match edits; nothing is written unless all match.
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
MS = REPO / "paper/EffectorHunt_manuscript.md"
BMC = REPO / "paper/to_bmc.py"
BIB = REPO / "paper/references.bib"
STATS = REPO / "data/benchmark_stats.tsv"
EDITS: dict[Path, list] = {MS: [], BMC: [], BIB: []}


def e(p, what, old, new):
    EDITS[p].append((what, old, new))


def unique_split() -> dict[str, tuple[int, int]]:
    """(Hpa, Pv) counts for effectors recovered by exactly one tool."""
    order = ["EffectorHunt", "EffectorO", "EffectorP", "effectR_hmm"]
    out = {}
    rows = [l.rstrip("\n").split("\t") for l in open(STATS) if l.startswith("pattern\t")]
    for j, t in enumerate(order):
        key = "|".join("1" if i == j else "0" for i in range(4))
        h = sum(int(r[3]) for r in rows if r[1] == key and r[2] == "Hpa")
        v = sum(int(r[3]) for r in rows if r[1] == key and r[2] == "Pv")
        out[t] = (h, v)
    return out


e(MS, "abstract: WY carriage no longer 'against 44%'",
  "43.4% of curated *H. arabidopsidis* RxLRs, a species absent from its training data,\n"
  "against a published carriage rate of approximately 44%.",
  "43.4% of curated *H. arabidopsidis* RxLRs but 12.0% of *P. viticola* RxLRs, neither\n"
  "species being in its training data.")
e(MS, "Background: 44% scoped to the three genomes and to an HMM estimate",
  "and roughly 44%\n"
  "of annotated *Phytophthora* RxLRs additionally contain one or more copies of the WY fold, a\n"
  "three-helix bundle in the C-terminal effector domain [@boutemy2011].",
  "and an HMM survey\n"
  "of *P. infestans*, *P. ramorum* and *P. sojae* places one or more copies of the WY\n"
  "fold, a three-helix bundle in the C-terminal effector domain, in roughly 44% of\n"
  "their annotated RxLRs [@boutemy2011].")
e(MS, "3.2: carriage is descriptive, not a validation",
  "The last row is an independent check: neither the calibration nor the training\n"
  "data contain *H. arabidopsidis*, and the published WY carriage rate among\n"
  "*Phytophthora* RxLR effectors is approximately 44% [@boutemy2011]. At the stricter bit-score threshold of 25 the\n"
  "model gives 38%; relaxed to 15 bits, carriage rises to 78% (100/129) while\n"
  "background calls double to 1.95%, exceeding what the biology permits —\n"
  "evidence of over-calling rather than recall.",
  "The last row describes the model rather than validating it. Neither the\n"
  "calibration nor the training data contain *H. arabidopsidis*, but no carriage\n"
  "rate is known for it independently of a model: the published estimate of\n"
  "approximately 44% [@boutemy2011] is an HMM prediction over three *Phytophthora*\n"
  "genomes, and carriage differs between lineages — the same model calls WY on\n"
  "12.0% of *P. viticola* RxLRs (Section 3.5.2). The threshold therefore rests on\n"
  "the held-out recall and the decoy and background rates, which also bound it:\n"
  "at the stricter bit score of 25 the model gives 38%, and relaxed to 15 bits\n"
  "carriage rises to 78% (100/129) while background calls double to 1.95%, so\n"
  "the additional calls are bought with false positives.")
e(MS, "appendix: boutemy2011 status",
  "| **NO — the ~44% carriage rate is load-bearing in §3.2 and must be checked** |",
  "| Checked: ~44% is an HMM estimate over *P. infestans*, *P. ramorum* and *P. sojae*; no longer used as validation |")
e(MS, "appendix: §3.2 claim status",
  '| §3.2 | "published WY carriage rate ~44%" | @boutemy2011 assumed; **verify** |',
  '| §3.2 | "published WY carriage rate ~44%" | rescoped to three *Phytophthora* genomes; descriptive only |')
e(BMC, "BMC abstract: WY carriage no longer 'against 44%'",
  "43.4% of curated *Hyaloperonospora arabidopsidis* RxLRs, against a published\n"
  "carriage rate of approximately 44%.",
  "43.4% of curated *Hyaloperonospora arabidopsidis* RxLRs but 12.0% of\n"
  "*Plasmopara viticola* RxLRs, neither species being in its training data.")
e(BIB, "boutemy2011 doi",
  "  pages   = {35834--35842},\n  year    = {2011}\n}",
  "  pages   = {35834--35842},\n  year    = {2011},\n  doi     = {10.1074/jbc.M111.262303}\n}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--go", action="store_true")
    a = ap.parse_args()
    if not STATS.exists():
        print("!! data/benchmark_stats.tsv missing - run scripts/benchmark_stats.py")
        return 1
    u = unique_split()
    print("unique recoveries (H. arabidopsidis, P. viticola):", u)
    (eh_h, eh_v), (ep_h, ep_v) = u["EffectorHunt"], u["EffectorP"]

    def sp(h, v):
        if v == 0:
            return "all *H. arabidopsidis*"
        if h == 0:
            return "all *P. viticola*"
        return f"{h} *H. arabidopsidis* and {v} *P. viticola*"

    sentence = (f"EffectorHunt's {eh_h + eh_v} unique recoveries are {sp(eh_h, eh_v)}"
                + (", the species on whose annotation its PF16810 and WY thresholds were\nset" if eh_v == 0 else "")
                + f"; EffectorP's {ep_h + ep_v} are {sp(ep_h, ep_v)}.")
    e(MS, "3.5.2: species of unique recoveries",
      "EffectorP 4 and effectR 0. Nine curated effectors are invisible to every\n",
      f"EffectorP 4 and effectR 0. {sentence} Nine curated effectors are invisible to every\n")
    print("sentence:", sentence.replace("\n", " "))

    texts = {p: p.read_text(encoding="utf-8") for p in EDITS}
    bad = n = 0
    for p, edits in EDITS.items():
        t = texts[p]
        for what, old, new in edits:
            n += 1
            c = t.count(old)
            if c != 1:
                bad += 1
                print(f"  !! {p.name}: '{what}' matched {c}x (need 1)")
                continue
            t = t.replace(old, new)
            print(f"  ok {p.name}: {what}")
        texts[p] = t
    print(f"\n{n - bad}/{n} edits matched")
    if bad:
        print("!! nothing written - paste this output")
        return 1
    if not a.go:
        print("DRY RUN - re-run with --go to write")
        return 0
    for p, t in texts.items():
        shutil.copy2(p, p.with_name(p.name + ".pre_bou"))
        p.write_text(t, encoding="utf-8")
        print(f"  wrote {p.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
