#!/usr/bin/env python3
"""Manuscript revision v2: add Fig. 4 (benchmark statistics), confidence
intervals in Table 2, and fix the statements the published-count correction left
inconsistent.

    python3 scripts/patch_manuscript_v2.py          # dry run, writes nothing
    python3 scripts/patch_manuscript_v2.py --go     # write (originals: *.pre_v2)

Run scripts/benchmark_stats.py first: it checks every count used here against
the per-tool call lists. Every edit below is an exact-match replacement that
must match once; if any fails, NOTHING is written.

What changes, and why each is substantive rather than stylistic:
  1. Table 2 recall gets Wilson 95% intervals. EffectorHunt's interval
     (66.8-78.6) does not overlap EffectorO's (84.2-92.7) or effectR's
     (47.1-60.4): the ranking is not a sampling accident.
  2. Fig. 4 is new and cited: (a) which tools recover which effectors, (b) the
     per-species recall with intervals, (c) the precision each tool's measured
     error rates imply at effector fractions other than the benchmark's 9.6%.
  3. 3.7.2 'Recommendation' said proteome counts are 'directly comparable to
     gene-model-based literature'. The Jiang 2008 correction showed the
     literature counts are six-frame genome scans that proteomes undercount, so
     the recommendation contradicted the section it concludes.
  4. Data availability said all assemblies are public; two are 'local' (Table S1a).
  5. Two grammar faults introduced by earlier patches (Discussion, Limitations).
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
MS = REPO / "paper/EffectorHunt_manuscript.md"
FIG = REPO / "scripts/make_figures.py"
FIGB = REPO / "scripts/make_figures_bmc.py"
BMC = REPO / "paper/to_bmc.py"
BUILD = REPO / "paper/build_bmc.sh"
EDITS: dict[Path, list[tuple[str, str, str]]] = {p: [] for p in (MS, FIG, FIGB, BMC, BUILD)}


def e(path, what, old, new):
    EDITS[path].append((what, old, new))


# ---------------------------------------------------------------- Table 2
e(MS, "Table 2 caption: CI note",
  "all tools. Runtime is classification only.",
  "all tools. Runtime is classification only. Brackets give Wilson 95% confidence\n"
  "intervals.")
for old, new in (
    ("| EffectorO | no | 89.2% (189/212) |", "| EffectorO | no | 89.2% (189/212) [84.2–92.7] |"),
    ("| EffectorP 3.0 | no | 87.3% (185/212) |", "| EffectorP 3.0 | no | 87.3% (185/212) [82.1–91.1] |"),
    ("| **EffectorHunt** | **yes** | **73.1% (155/212)** |",
     "| **EffectorHunt** | **yes** | **73.1% (155/212)** [66.8–78.6] |"),
    ("| effectR (regex+HMM) | yes | 53.8% (114/212) |", "| effectR (regex+HMM) | yes | 53.8% (114/212) [47.1–60.4] |"),
    ("| effectR (regex only) | yes | 34.4% (73/212) |", "| effectR (regex only) | yes | 34.4% (73/212) [28.4–41.1] |"),
):
    e(MS, f"Table 2 CI: {old.split('|')[1].strip()}", old, new)

# ---------------------------------------------------------------- Fig. 4 in the text
e(MS, "3.5.2: precision at other effector fractions (Fig. 4c)",
  "is 75.2% against 27.7% and 20.5%.\n",
  "is 75.2% against 27.7% and 20.5%.\n\n"
  "Precision on a benchmark is fixed by its composition — here 212 effectors in\n"
  "2,212 real proteins, 9.6% — and a genome search will not share it. Because each\n"
  "tool's recall and background rate are measured separately, the precision they\n"
  "imply can be computed for any effector fraction (Figure 4c). If RxLR effectors\n"
  "make up 5% of the secreted proteins searched, 60% of EffectorHunt's calls are\n"
  "expected to be true, against 16% for EffectorO and 11% for EffectorP; at 20%,\n"
  "88% against 48% and 38%. effectR's lower background rate places it slightly\n"
  "above EffectorHunt throughout (65% and 90%), at the recall cost above. Only the\n"
  "two class-aware tools are expected to be right more often than wrong across this\n"
  "range. Background rates are upper bounds, since the background set may contain\n"
  "unrecognised effectors, so these precisions are lower bounds for every tool.\n")
e(MS, "3.5.2: complementarity cites Fig. 4a",
  "for the best single tool. Unique contributions are",
  "for the best single tool (Figure 4a). Unique contributions are")
e(MS, "3.5.2: per-species drop cites Fig. 4b",
  "EffectorHunt falls furthest, and the loss is confined to one component.",
  "EffectorHunt falls furthest (Figure 4b), and the loss is confined to one component.")

# ---------------------------------------------------------------- 3.7.2 recommendation
e(MS, "3.7.2: recommendation consistent with the Jiang 2008 finding",
  "**Recommendation.** Where an annotated proteome exists, use it: counts are then\n"
  "directly comparable to gene-model-based literature. Six-frame ORF calling\n"
  "remains necessary for unannotated assemblies and recovers effectors absent from\n"
  "gene models — notably CRNs (Section 3.1) — but its counts are not comparable to\n"
  "proteome-derived figures and should not be reported as though they were.",
  "**Recommendation.** Report the input type with every count, and compare counts\n"
  "only within an input type. An annotated proteome gives a conservative catalogue\n"
  "but inherits the annotation's omissions: both proteome counts here fall 6–12%\n"
  "below published genome-wide scans, and 43% of the RxLR-family genes in one such\n"
  "scan were absent from the gene models [@jiang2008]. Six-frame ORF calling\n"
  "recovers effectors absent from gene models — notably CRNs (Section 3.1) — at\n"
  "the cost of spurious reading frames (Section 3.7.4).")

# ---------------------------------------------------------------- grammar
e(MS, "Discussion: run-on sentence",
  "function of database size, and counts differ from published figures by",
  "function of database size; RxLR counts differ from published figures by")
e(MS, "Limitations: stray comma",
  "at the shipped threshold, having been trained on neither, (Section 3.5.2).",
  "at the shipped threshold, although it was trained on neither (Section 3.5.2).")

# ---------------------------------------------------------------- data availability
e(MS, "Data availability: two assemblies are not public",
  "[[Zenodo DOI]]. Genome assemblies are public under the accessions in Table 3\n"
  "and Supplementary Table S1.",
  "[[Zenodo DOI]]. Public genome assemblies are listed with their accessions in\n"
  "Table 3 and Supplementary Table S1; the two marked \"local\" there\n"
  "(*P. agathidicida* NZFS3770 and *P. melonis*) are available from the\n"
  "corresponding author on request.")

# ---------------------------------------------------------------- Fig. 4 legend
e(MS, "Figure 4 legend",
  "held identical. (**d**) Difference from published RxLR counts by input type.\n\n"
  "**Supplementary Figure S1.**",
  "held identical. (**d**) Difference from published RxLR counts by input type.\n\n"
  "**Figure 4.** Benchmark statistics on 212 curated RxLR effectors, 2,000\n"
  "background proteins and 2,120 decoys. (**a**) Recovery of each curated effector\n"
  "across the four tools. Bars count the effectors recovered by exactly the\n"
  "combination of tools marked below them, split by species; set sizes are at left.\n"
  "Nine effectors are recovered by no tool. (**b**) Recall by species with Wilson\n"
  "95% confidence intervals. Filled symbols, *H. arabidopsidis*, on whose\n"
  "annotation the PF16810 and WY thresholds were set; open symbols, *P. viticola*,\n"
  "which no EffectorHunt threshold or model saw. (**c**) Expected precision against\n"
  "the fraction of effectors among the secreted proteins searched, computed from\n"
  "each tool's measured recall and background false-positive rate. Bands are 95%\n"
  "parametric-bootstrap intervals; symbols mark the benchmark's own composition.\n"
  "Background rates are upper bounds, so these precisions are lower bounds.\n\n"
  "**Supplementary Figure S1.**")

# ---------------------------------------------------------------- figure code
e(FIG, "register fig4",
  'FIGS["figS7"] = figS7\n',
  'FIGS["figS7"] = figS7\n\n\n'
  'def fig4(rows, out):\n'
  '    """Benchmark statistics: recovery overlap, per-species recall with CIs, precision."""\n'
  '    if not (REPO / "data" / "benchmark_stats.tsv").exists():\n'
  '        sys.exit("!! data/benchmark_stats.tsv missing: run scripts/benchmark_stats.py")\n'
  '    import fig4_benchmark\n'
  '    save(fig4_benchmark.draw(REPO), out, "figure4_benchmark_statistics")\n\n\n'
  'FIGS["fig4"] = fig4\n')
e(FIGB, "BMC name for fig4",
  '"fig1": ("Fig1", True), "fig2": ("Fig2", True), "fig3": ("Fig3", True),',
  '"fig1": ("Fig1", True), "fig2": ("Fig2", True), "fig3": ("Fig3", True),\n'
  '    "fig4": ("Fig4", True),')
e(BMC, "four main figures",
  'MAIN_FIGS = {1: "Fig1", 2: "Fig2", 3: "Fig3"}',
  'MAIN_FIGS = {1: "Fig1", 2: "Fig2", 3: "Fig3", 4: "Fig4"}')
e(BUILD, "build: benchmark stats before figures",
  '  echo "== figures"\n  python3 scripts/make_figures_bmc.py',
  '  echo "== benchmark statistics"\n'
  '  python3 scripts/benchmark_stats.py || { echo "!! benchmark harness failed"; exit 1; }\n'
  '  echo "== figures"\n  python3 scripts/make_figures_bmc.py')
e(BUILD, "build: header comment", "figures/Fig1.tif .. Fig3.tif", "figures/Fig1.tif .. Fig4.tif")
e(BUILD, "build: upload note", "figures/Fig1-3.tif", "figures/Fig1-4.tif")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--go", action="store_true")
    a = ap.parse_args()
    if not (REPO / "data/benchmark_stats.tsv").exists():
        print("!! run  python3 scripts/benchmark_stats.py  first (it verifies the counts used here)")
        return 1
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
        shutil.copy2(p, p.with_name(p.name + ".pre_v2"))
        p.write_text(t, encoding="utf-8")
        print(f"  wrote {p.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
