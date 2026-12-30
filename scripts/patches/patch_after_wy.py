#!/usr/bin/env python3
"""Apply the WY-retrain and leakage-attribution corrections to the manuscript
source, the figure script, the BMC converter and results_summary.tsv.

    python3 scripts/patch_after_wy.py          # dry run: reports every edit, writes nothing
    python3 scripts/patch_after_wy.py --go     # write (originals saved as *.pre_wy)

Every edit is an exact-match replacement that must match exactly once. If any
does not, NOTHING is written and the failing edit is named.

Sources of every number: ~/eh_runs/recompute_after_wy.log (all old-model
harness checks OK) and ~/eh_runs/wy_clean.log (r3, pre-specified).
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
MS = REPO / "paper/EffectorHunt_manuscript.md"
FIG = REPO / "scripts/make_figures.py"
BMC = REPO / "paper/to_bmc.py"
TSV = REPO / "data/results_summary.tsv"

S = " "  # not used; kept to make intent explicit that no thin spaces are inserted

EDITS: dict[Path, list[tuple[str, str, str]]] = {MS: [], FIG: [], BMC: [], TSV: []}


def e(path: Path, what: str, old: str, new: str) -> None:
    EDITS[path].append((what, old, new))


# ============================================================ manuscript: abstract
e(MS, "abstract: WY carriage on H. arabidopsidis",
  "at its shipped threshold and fires on\n42% of curated RxLRs,\n",
  "at its shipped threshold and fires on\n43.4% of curated *H. arabidopsidis* RxLRs, a species absent from its training data,\n")
e(MS, "abstract: EffectorHunt recall",
  "EffectorHunt recovers 75.0% against 53.8% for effectR, the only other\n"
  "class-aware tool (65.1% against 57.8% on the *P. viticola* half, on which no\n"
  "threshold was tuned).",
  "EffectorHunt recovers 73.1% against 53.8% for effectR, the only other\n"
  "class-aware tool (63.9% against 57.8% on the *P. viticola* half, on which no\n"
  "threshold was tuned and no model was trained).")
e(MS, "abstract: McNemar p-values",
  "89.2%, EffectorP 87.3%; exact McNemar p = 2.4 × 10⁻⁵ and 3.1 × 10⁻⁴), and",
  "89.2%, EffectorP 87.3%; exact McNemar p = 3.4 × 10⁻⁶ and 3.6 × 10⁻⁵), and")
e(MS, "abstract: leakage attribution (EffectorO, not EffectorHunt)",
  "effector predictors, that 31% of our own benchmark is homologous to\n"
  "EffectorHunt's training set and that removing it costs EffectorHunt more than\n"
  "any comparator, and that disagreement",
  "effector predictors, that 31% of the benchmark is homologous to one\n"
  "comparator's published training data without changing the ranking, and that disagreement")

# ============================================================ 3.2 Table 1
e(MS, "Table 1 caption: calibration db size; training species",
  "Recall, decoy and background rates were measured in a 2,858-sequence\n"
  "calibration database; RxLR carriage within the 4,332-sequence benchmark.",
  "Recall, decoy and background rates were measured in a 2,429-sequence\n"
  "calibration database; RxLR carriage within the 4,332-sequence benchmark. The\n"
  "model was trained on 928 WY proteins from 11 oomycete species; *H. arabidopsidis*\n"
  "and *P. viticola*, the two benchmark species, were excluded from training.")
e(MS, "Table 1: background row",
  "| WY-negative background proteins | 0.7% (17/2,390) |",
  "| WY-negative background proteins | 0.95% (19/2,000) |")
e(MS, "Table 1: carriage row",
  "| fraction of 129 curated RxLRs called WY | 46.5% (60/129) |",
  "| fraction of 129 curated *H. arabidopsidis* RxLRs called WY | 43.4% (56/129) |")
e(MS, "3.2: carriage paragraph (bit 25, looser threshold)",
  "The last row is an independent check the calibration never saw: the published\n"
  "WY carriage rate among RxLR effectors is approximately 44%, and at the\n"
  "stricter bit-score threshold of 25 the model gives 41%. At looser\n"
  "thresholds the carriage rate rises to 71%, exceeding what the biology permits —\n"
  "evidence of over-calling rather than recall.",
  "The last row is an independent check: neither the calibration nor the training\n"
  "data contain *H. arabidopsidis*, and the published WY carriage rate among RxLR\n"
  "effectors is approximately 44%. At the stricter bit-score threshold of 25 the\n"
  "model gives 38%; relaxed to 15 bits, carriage rises to 78% (100/129) while\n"
  "background calls double to 1.95%, exceeding what the biology permits —\n"
  "evidence of over-calling rather than recall.")
e(MS, "3.2: P. sojae WY count",
  "the model recovers\n428 sequences, against 330",
  "the model recovers\n445 sequences, against 330")

# ============================================================ 3.5
e(MS, "3.5: training-species statement now verified",
  "Neither species contributes to any EffectorHunt training set.",
  "Neither species contributes to any EffectorHunt training set: no benchmark\n"
  "positive is within 90% identity of any training sequence (0/212).")
e(MS, "Table 2: EffectorHunt row",
  "| **EffectorHunt** | **yes** | **75.0% (159/212)** | **0.0%** | 2.5% | **75.7%** | **1.4 s** |",
  "| **EffectorHunt** | **yes** | **73.1% (155/212)** | **0.0%** | 2.5% | **75.2%** | **1.4 s** |")
e(MS, "3.5.1: recall vs effectR",
  "EffectorHunt recovers 75.0% against effectR's 53.8% (regex+HMM) and 34.4%",
  "EffectorHunt recovers 73.1% against effectR's 53.8% (regex+HMM) and 34.4%")
e(MS, "3.5.1: pairwise counts",
  "recovers 57 curated effectors effectR's full pipeline misses; effectR recovers\n12 that EffectorHunt misses",
  "recovers 55 curated effectors effectR's full pipeline misses; effectR recovers\n14 that EffectorHunt misses")
e(MS, "3.5.1: McNemar vs effectR",
  "(p = 3.7 × 10⁻⁸ against effectR's HMM stage;\np = 6.6 × 10⁻²⁴ against regex alone)",
  "(p = 6.9 × 10⁻⁷ against effectR's HMM stage;\np = 9.7 × 10⁻²³ against regex alone)")
e(MS, "3.5.2: deficit",
  "significant: 75.0% against\nEffectorO's 89.2% (exact McNemar p = 2.4 × 10⁻⁵) and EffectorP's 87.3%\n(p = 3.1 × 10⁻⁴).",
  "significant: 73.1% against\nEffectorO's 89.2% (exact McNemar p = 3.4 × 10⁻⁶) and EffectorP's 87.3%\n(p = 3.6 × 10⁻⁵).")
e(MS, "3.5.2: share of sensitivity",
  "at 84% and 86% of their respective sensitivities",
  "at 82% and 84% of their respective sensitivities")
e(MS, "3.5.2: precision",
  "Precision on this benchmark\nis 75.7% against",
  "Precision on this benchmark\nis 75.2% against")
e(MS, "3.5.2: unique contributions",
  "Unique contributions are EffectorO 6, EffectorHunt 5,",
  "Unique contributions are EffectorO 7, EffectorHunt 5,")
e(MS, "3.5.2: species table heading sentence",
  "**Recall on the species no threshold saw.**",
  "**Recall on the species no threshold or model saw.**")
e(MS, "species table: EffectorHunt row",
  "| EffectorHunt | 81.4% | 65.1% |",
  "| EffectorHunt | 79.1% | 63.9% |")
e(MS, "3.5.2: WY per species, sweep, next step",
  "46.5% and 9.6%. *P. viticola* WY domains are not absent: 37% score at least\n"
  "15 bits.",
  "43.4% and 12.0%, although it was trained on neither species. *P. viticola* WY\n"
  "domains are not absent: 35% score at least 15 bits.")
e(MS, "3.5.2: sweep numbers",
  "*P. viticola* WY recall only from 9.6% to 15.7%. We therefore keep the shipped\n"
  "threshold and report 65.1% as the threshold-naive recall. The WY model\n"
  "under-represents *Plasmopara*, and extending its training set to cover it is\n"
  "the evident next step.",
  "*P. viticola* WY recall only from 12.0% to 16.9% (22 bits). We therefore keep\n"
  "the shipped threshold and report 63.9% as the threshold-naive recall. The WY\n"
  "training set contains only 35 *Plasmopara* sequences, all from\n"
  "*Pl. halstedii*, and broadening it within the genus without admitting\n"
  "benchmark species is the evident next step.")

# ============================================================ 3.5.4 rewritten
e(MS, "3.5.4: attribution to EffectorO's training set (section rewritten)",
  "### 3.5.4 A leakage control applied to our own training set\n\n"
  "We applied the contamination control to EffectorHunt rather than to a\n"
  "competitor. 66 of the 212 curated positives (31%) have a homologue in\n"
  "EffectorHunt's 92-sequence training set at E ≤ 1 × 10⁻¹⁰. The contamination is\n"
  "almost entirely in one half of the benchmark: 63 of 129 HaRxL sequences (48.8%)\n"
  "against 1 of 83 PvRXLR (1.2%) — which is itself the argument for including\n"
  "*Pl. viticola*.\n\n"
  "Repeating the comparison on the 146 positives with no such homologue lowers\n"
  "EffectorO to 84.9%, EffectorP to 83.6% and EffectorHunt to 68.5%, while effectR\n"
  "*rises* slightly, to 54.1% (Supplementary Figure S6). **EffectorHunt falls\n"
  "furthest — 6.5 points against 4.3 and 3.7 — and the ranking is unchanged.**\n"
  "effectR's rise is the expected behaviour of a method that recruits no training\n"
  "set, and confirms the control is measuring what it should.\n\n"
  "We can measure our own contamination because we distribute our training set,\n"
  "and EffectorO's can be measured because it distributes its. EffectorP 3.0 does\n"
  "not, so the equivalent figure is unmeasurable for it and may be of similar or\n"
  "greater magnitude. No claim is made that any tool here is more contaminated\n"
  "than another — the numbers that can be computed are not comparable to the one\n"
  "that cannot. That asymmetry is itself an argument for distributing training\n"
  "data alongside trained models, and it is why we applied the control to\n"
  "ourselves rather than to a competitor.",
  "### 3.5.4 Benchmark leakage, measured where training data are published\n\n"
  "66 of the 212 curated positives (31%) have a homologue in EffectorO's published\n"
  "92-sequence positive training set at E ≤ 1 × 10⁻¹⁰. The overlap is almost\n"
  "entirely in one half of the benchmark: 65 of 129 *H. arabidopsidis* effectors\n"
  "(50.4%) against 1 of 83 *P. viticola* effectors (1.2%) — which is itself the\n"
  "argument for including *Pl. viticola*.\n\n"
  "Repeating the comparison on the 146 positives with no such homologue lowers\n"
  "EffectorO to 84.9%, EffectorP to 83.6% and EffectorHunt to 65.8%, while effectR\n"
  "*rises* slightly, to 54.1% (Supplementary Figure S6). **The ranking is\n"
  "unchanged.** EffectorHunt falls furthest (7.3 points, against 4.3 and 3.7)\n"
  "although none of these sequences is in its training data: the removed\n"
  "effectors are the canonical, well-characterised ones that every method finds\n"
  "most easily, so the clean subset is harder for all tools, not only for the one\n"
  "whose training data define it.\n\n"
  "The same check applied to EffectorHunt's own shipped training sets finds no\n"
  "reuse: no benchmark positive is within 90% identity of any training sequence\n"
  "(0/212), and the 37 positives with a remote homologue in the WY training set\n"
  "reflect membership of the WY family, not shared sequences. Leakage can be\n"
  "measured for EffectorO and for EffectorHunt because both distribute their\n"
  "training data. EffectorP 3.0 does not, so the equivalent figure is\n"
  "unmeasurable for it and may be of similar or greater magnitude; no claim is\n"
  "made that any tool is more contaminated than another. That asymmetry is itself\n"
  "an argument for distributing training data alongside trained models.")

# ============================================================ 3.5.5, 3.5.6
e(MS, "3.5.5: motif counts on the benchmark (shipped classes; 194/36 included RXLR_W100)",
  "Of 194 sequences satisfying a motif class rule on the benchmark, 36 were",
  "Of 168 sequences satisfying a motif class rule on the benchmark, 25 were")
e(MS, "3.5.5: motif counts on P. sorghi (698/392 included RXLR_W100)",
  "(1,882,961 ORFs), 698 sequences satisfy a class rule and 392 of them have no\n"
  "HMM or EffectorP support.",
  "(1,882,961 ORFs), 531 sequences satisfy a shipped class rule and 277 of them\n"
  "have no HMM or EffectorP support.")
# WITHDRAWN 2026-12-30. This edit was wrong and it is the origin of an error
# that reached the submitted manuscript: it rewrote the max WY score of the
# nine unrecovered effectors from 1.5 to 2.5. 1.5 was right. The shipped
# post-retrain data/benchmark/invisible9/wy.tbl scores those nine at
#   PvRXLR73 1.5, PvRXLR160 0.1, PvRXLR78 0.1, PvRXLR61 -0.7, HaRxL86 -0.7,
#   PvRXLR124 -0.8, HaRxL84 -1.0, HaRxL83 -1.3, PvRXLR57 -1.7
# so the maximum is 1.5, not 2.5. (PF16810's 2.1 on HaRxL83 was and is correct.)
# The manuscript and the .docx were corrected back to 1.5 on 2026-12-30.
# The argument is unaffected and slightly stronger: the claim is that no
# relaxation of a profile threshold reaches any of the nine.
# Do not reinstate this edit; rerunning it would reintroduce the error.
# e(MS, "3.5.6: max WY score of the nine",
#   "nine is 2.1 and the highest WY score is 1.5,",
#   "nine is 2.1 and the highest WY score is 2.5,")
e(MS, "3.5.6: corroboration is HMM support",
  "the 167 it adds, **none** — 0 of 167 — carries HMM or EffectorP corroboration.",
  "the 167 it adds, **none** — 0 of 167 — carries HMM corroboration.")
e(MS, "3.5.6: corroboration rates",
  "canonical `RXLR` class is 64.6%\n"
  "corroborated (117/181), `RXLR_NOEER` 13.3% (64/481) and the family as a whole\n"
  "23.7% (137/579).",
  "canonical `RXLR` class is 65.2%\n"
  "corroborated (118/181), `RXLR_NOEER` 13.5% (65/481) and the family as a whole\n"
  "23.8% (138/579).")

# ============================================================ 3.7 Table 4 + WY paragraph
for row_old, row_new in [
    ("| *P. ramorum* NA1 | proteome | 15,506 | 1,392 | 329 | 42 | 21 | 322 |", "328"),
    ("| *P. sojae* P6497 | proteome | 26,489 | 1,966 | 371 | 162 | 56 | 428 |", "445"),
    ("| *P. agathidicida* NZFS3770 | ORFs | 237,993 | 6,185 | 212 | 49 | 14 | 206 |", "221"),
    ("| *P. capsici* LT1534 | ORFs | 339,835 | 8,429 | 289 | 189 | 79 | 273 |", "287"),
    ("| *P. ramorum* Pr-102 | ORFs | 351,658 | 8,377 | 392 | 59 | 24 | 378 |", "397"),
    ("| *P. melonis* | ORFs | 412,421 | 9,912 | 382 | 163 | 25 | 383 |", "402"),
    ("| *P. infestans* 1306 | ORFs | 1,523,490 | 30,665 | 653 | 351 | 191 | 527 |", "584"),
    ("| *P. sorghi* P6 | ORFs | 1,882,961 | 28,479 | 181 | 30 | 12 | 173 |", "183"),
]:
    e(MS, f"Table 4 WY: {row_old.split('|')[1].strip()}", row_old,
      row_old.rsplit("|", 2)[0] + f"| {row_new} |")
for row_old, row_new in [
    ("| *P. ramorum* NA1 | 329 | 220 | 250 | 42 | 21 | 322 |", "328"),
    ("| *P. sojae* P6497 | 371 | 258 | 315 | 162 | 56 | 428 |", "445"),
    ("| *P. agathidicida* NZFS3770 | 212 | 132 | 270 | 49 | 14 | 206 |", "221"),
    ("| *P. capsici* LT1534 | 289 | 211 | 361 | 189 | 79 | 273 |", "287"),
    ("| *P. ramorum* Pr-102 | 392 | 221 | 353 | 59 | 24 | 378 |", "397"),
    ("| *P. melonis* | 382 | 241 | 439 | 163 | 25 | 383 |", "402"),
    ("| *P. infestans* 1306 | 653 | 434 | 974 | 351 | 191 | 527 |", "584"),
    ("| *P. sorghi* P6 | 181 | 136 | 481 | 30 | 12 | 173 |", "183"),
]:
    e(MS, f"Table S1b WY: {row_old.split('|')[1].strip()}", row_old,
      row_old.rsplit("|", 2)[0] + f"| {row_new} |")
e(MS, "3.7: Pearson r and ratios",
  "WY counts track RxLR counts closely across all eight genomes (Pearson *r* =\n"
  "0.93 on the values in Table 4), consistent with the WY fold being carried\n"
  "within a substantial fraction of the RxLR repertoire rather than forming an\n"
  "independent class. The two proteome-based genomes give WY:RXLR ratios of 1.15\n"
  "and 0.98; the ORF-based genomes range from 0.94 to 1.01, except *P. sorghi*\n"
  "(0.96) and *P. capsici* (0.94).",
  "WY counts track RxLR counts closely across all eight genomes (Pearson *r* =\n"
  "0.97 on the values in Table 4), consistent with the WY fold being carried\n"
  "within a substantial fraction of the RxLR repertoire rather than forming an\n"
  "independent class. The two proteome-based genomes give WY:RXLR ratios of 1.20\n"
  "(*P. sojae*) and 1.00 (*P. ramorum* NA1); the ORF-based genomes range from\n"
  "0.89 (*P. infestans*) to 1.05 (*P. melonis*).")

# ============================================================ Discussion, legends
e(MS, "Limitations: WY species dependence",
  "species-dependent: it recovers 46.5% of *H. arabidopsidis* but 9.6% of\n*P. viticola* RxLRs at the shipped threshold",
  "species-dependent: it recovers 43.4% of *H. arabidopsidis* but 12.0% of\n*P. viticola* RxLRs at the shipped threshold, having been trained on neither,")
e(MS, "Figure S6 legend",
  "**Supplementary Figure S6.** Sensitivity before and after removing the 66\n"
  "positives homologous to EffectorHunt's own 92-sequence training set\n"
  "(phmmer, E ≤ 1 × 10⁻¹⁰). EffectorHunt falls furthest; effectR, which recruits\n"
  "no training set, rises.",
  "**Supplementary Figure S6.** Sensitivity before and after removing the 66\n"
  "positives homologous to EffectorO's published 92-sequence positive training\n"
  "set (phmmer, E ≤ 1 × 10⁻¹⁰). The ranking is unchanged. EffectorHunt, whose\n"
  "training data contain none of these sequences, falls furthest because the\n"
  "removed effectors are the canonical ones every method finds most easily.")
e(MS, "Figure S7 legend: HMM support, family rate",
  "of which **none** carries HMM or EffectorP\nsupport, against 23.7% for the family itself.",
  "of which **none** carries HMM\nsupport, against 23.8% for the family itself.")

# ============================================================ make_figures.py
e(FIG, "Fig 1: RxLR box recall",
  '"RxLR": "75.0% of 212 curated\\nRxLRs recovered"',
  '"RxLR": "73.1% of 212 curated\\nRxLRs recovered"')
e(FIG, "Fig 2: master table has 55 columns (all 9 runs)",
  "master table   ·   56 columns   ·   per-hit provenance",
  "master table   ·   55 columns   ·   per-hit provenance")
e(FIG, "Fig S6 docstring",
  '''    """Leakage control applied to EffectorHunt's OWN training set.

    The 66 of 212 positives with a homologue in EffectorHunt's 92 training
    sequences (phmmer, E<=1e-10) are removed. This is a self-applied control:
    EffectorHunt loses the most (-6.5 points), and effectR - which recruits
    no training set - slightly RISES, confirming its hits were never
    leakage-driven. The earlier framing attributed this control to
    EffectorO's training set, which we have no access to and never measured.
    """''',
  '''    """Leakage control against EffectorO's published 92-sequence positive
    training set (~/oomycete-effector-prediction/.../positive_training_set_
    effectors.fasta; phmmer E<=1e-10; see leak.tbl footer). 66 of 212
    positives are removed. The ranking is unchanged; EffectorHunt, which was
    never trained on them, falls furthest because the removed effectors are
    the canonical, easily found ones.
    """''')
e(FIG, "Fig S6 title",
  '''    ax.set_title("Removing homologues of EffectorHunt's own training set\\n"''',
  '''    ax.set_title("Removing homologues of EffectorO's published training set\\n"''')
e(FIG, "Fig S7 axis label",
  'a2.set_ylabel("% with HMM or EffectorP support")',
  'a2.set_ylabel("% with HMM support")')

# ============================================================ to_bmc.py (BMC abstract)
e(BMC, "BMC abstract: carriage",
  "46.5% of curated *Hyaloperonospora arabidopsidis* RxLRs, against a published",
  "43.4% of curated *Hyaloperonospora arabidopsidis* RxLRs, against a published")
e(BMC, "BMC abstract: recall",
  "2,000 secreted background proteins, EffectorHunt recovers 75.0% against 53.8%",
  "2,000 secreted background proteins, EffectorHunt recovers 73.1% against 53.8%")
e(BMC, "BMC abstract: p-values",
  "p = 2.4 × 10⁻⁵ and 3.1 × 10⁻⁴); EffectorHunt trades",
  "p = 3.4 × 10⁻⁶ and 3.6 × 10⁻⁵); EffectorHunt trades")
e(BMC, "BMC abstract: P. viticola",
  "threshold was tuned, recall falls to 65.1%, a loss confined to the WY model.",
  "threshold was tuned and no model trained, recall falls to 63.9%, a loss\nconfined to the WY model.")
e(BMC, "BMC Table 3 caption",
  '"annotation; no threshold saw *P. viticola*.\\n",',
  '"annotation; neither the thresholds nor the models saw *P. viticola*.\\n",')
e(BMC, "BMC log line",
  "WY carriage '42%' -> '46.5%' (Table 1, shipped threshold)",
  "WY carriage '42%' -> '43.4%' (Table 1, retrained WY, shipped threshold)")

# ============================================================ results_summary.tsv
for key, old, new in [("P_sojae", "proteome\t428", "proteome\t445"),
                      ("P_ramorum_NA1", "proteome\t322", "proteome\t328"),
                      ("P_capsici", "orfs\t273", "orfs\t287"),
                      ("P_ramorum_2006", "orfs\t378", "orfs\t397"),
                      ("P_infestans", "orfs\t527", "orfs\t584"),
                      ("P_sorghi", "orfs\t173", "orfs\t183"),
                      ("P_agathidicida", "orfs\t206", "orfs\t221"),
                      ("P_melonis", "orfs\t383", "orfs\t402")]:
    e(TSV, f"species WY {key}", f"species\tWY\t{key}\t{old}\t", f"species\tWY\t{key}\t{new}\t")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--go", action="store_true")
    a = ap.parse_args()
    texts = {p: p.read_text(encoding="utf-8") for p in EDITS}
    bad = 0
    n = 0
    for p, edits in EDITS.items():
        t = texts[p]
        for what, old, new in edits:
            c = t.count(old)
            n += 1
            if c != 1:
                bad += 1
                print(f"  !! {p.name}: '{what}' matched {c}x (need 1)")
                continue
            t = t.replace(old, new)
            print(f"  ok {p.name}: {what}")
        texts[p] = t
    print(f"\n{n - bad}/{n} edits matched")
    if bad:
        print("!! nothing written - fix the edits marked !! first")
        return 1
    if not a.go:
        print("DRY RUN - re-run with --go to write")
        return 0
    for p, t in texts.items():
        shutil.copy2(p, p.with_name(p.name + ".pre_wy"))
        p.write_text(t, encoding="utf-8")
        print(f"  wrote {p}  (original: {p.name}.pre_wy)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
