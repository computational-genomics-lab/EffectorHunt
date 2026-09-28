#!/usr/bin/env python3
"""Replace the unverified published RxLR counts (Table 3 / BMC Table 5, Fig. 3d,
Fig. S2b, TSV) with figures read from the primary sources, and fix the
Background and reference entries that go with them.

    python3 scripts/patch_published_counts.py          # dry run, writes nothing
    python3 scripts/patch_published_counts.py --go     # write (originals: *.pre_pub)

Every edit is an exact-match replacement that must match exactly once; if any
fails, NOTHING is written and the failing edit is named.

Sources (read from the PDFs, 2026-09-28):
  Jiang et al. 2008 PNAS 105:4874-4879, Results: "The final RXLR-dEER effector
  consensus list is comprised of 770 proteins, 374 from P. ramorum and 396 from
  P. sojae." 385 is an intermediate Avh count (755 = 370 Pr + 385 Ps) before
  the list was finalised. Search: BLAST/HMM on six-frame translations of the
  2006 assemblies; "Of the Avh genes, 327 were missed from the automated genome
  annotation."
  -> P. sojae 396 (was 385); P. ramorum 374 on the Pr-102 assembly (replaces the
     never-verified ~282 attributed to Tyler 2006, which is no longer cited).
  Lamour et al. 2012 MPMI 25:1350- : P. capsici 357 (replaces stam2013, a CRN
  paper). Chepsergon et al. 2022: P. parasitica 165-358 across 11 strains.
  Percentages below are computed by this script from the TSV counts.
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
BIB = REPO / "paper/references.bib"

EDITS: dict[Path, list[tuple[str, str, str]]] = {MS: [], FIG: [], BMC: [], TSV: [], BIB: []}


def e(path: Path, what: str, old: str, new: str) -> None:
    EDITS[path].append((what, old, new))


OURS = {"sojae": 371, "NA1": 329, "capsici": 289, "infestans": 653, "Pr102": 392}
PUB = {"sojae": 396, "NA1": 374, "capsici": 357, "infestans": 563, "Pr102": 374}


def d(k: str) -> str:
    v = 100 * (OURS[k] - PUB[k]) / PUB[k]
    return f"{'+' if v >= 0 else '−'}{abs(v):.1f}%"


# ============================================================ manuscript
e(MS, "abstract: input-type claim",
  "that disagreement with published counts is attributable to\n"
  "input type rather than threshold choice.",
  "that agreement with published RxLR counts depends on input type, assembly and\n"
  "the published search method, with annotated proteomes returning fewer RxLRs\n"
  "than published genome-wide scans.")

e(MS, "Background: WY 44% scoped to the genus it was measured in",
  "and roughly 44%\nof annotated RxLRs additionally contain",
  "and roughly 44%\nof annotated *Phytophthora* RxLRs additionally contain")

e(MS, "Background: P. infestans / P. parasitica counts sourced",
  "The same\n*P. infestans* genome is variously reported as containing 563, \"approximately\n"
  "500\" and \"more than 450\" RxLR genes, and *Phytophthora parasitica* spans\n"
  "165–358 across strains — variation driven by pipeline choices rather than\n"
  "biology.",
  "Published\nRxLR repertoires are predictions: *P. infestans* is predicted to encode up to\n"
  "563 [@haas2009], predicted repertoires across 11 *Phytophthora parasitica*\n"
  "strains range from 165 to 358 [@chepsergon2022], and in *P. sojae* and\n"
  "*P. ramorum* 327 of 755 RxLR-family genes found by six-frame search were absent\n"
  "from the automated gene annotation [@jiang2008].")

e(MS, "3.2: WY 44% scoped",
  "the published WY carriage rate among RxLR\n"
  "effectors is approximately 44%.",
  "the published WY carriage rate among\n"
  "*Phytophthora* RxLR effectors is approximately 44% [@boutemy2011].")

e(MS, "3.7.2 heading",
  "### 3.7.2 Input type, not threshold choice, explains disagreement with published counts",
  "### 3.7.2 Published counts confound input type, assembly and search method")

e(MS, "Table 3 caption",
  "RxLR counts against published figures. Thresholds, models and\n"
  "configuration were identical throughout; only the input type differs.",
  "RxLR counts against published figures. Our thresholds, models and\n"
  "configuration were identical throughout; the published counts were made with\n"
  "their own search methods.")

e(MS, "Table 3 rows",
  "| *P. sojae* P6497 | GCF_000149755.1 | **proteome** | 371 | 385 [@jiang2008] | **−3.6%** |\n"
  "| *P. ramorum* NA1 | GCA_020800215.1 | **proteome** | 329 | ~282 [@tyler2006]† | +17% |\n"
  "| *P. capsici* LT1534 | GCA_000325885.1 | ORFs | 289 | 357 [@stam2013] | −19% |\n"
  "| *P. infestans* 1306 | Pinf1306_UCR1 | ORFs | 653 | 563 [@haas2009] | +16% |\n"
  "| *P. ramorum* Pr-102 | GCA_000149735.1 | ORFs | 392 | ~282 [@tyler2006] | +39% |",
  f"| *P. sojae* P6497 | GCF_000149755.1 | proteome | 371 | 396 [@jiang2008] | {d('sojae')} |\n"
  f"| *P. ramorum* NA1 | GCA_020800215.1 | proteome | 329 | 374 [@jiang2008]† | {d('NA1')} |\n"
  f"| *P. capsici* LT1534 | GCA_000325885.1 | ORFs | 289 | 357 [@lamour2012] | {d('capsici')} |\n"
  f"| *P. infestans* 1306 | Pinf1306_UCR1 | ORFs | 653 | 563 [@haas2009]‡ | {d('infestans')} |\n"
  f"| *P. ramorum* Pr-102 | GCA_000149735.1 | ORFs | 392 | 374 [@jiang2008] | **{d('Pr102')}** |")

e(MS, "Table 3 footnotes",
  "input type and assembly version.\n\n"
  "The proteome-based comparison for *P. sojae* — the only species where the\n"
  "published count and our input derive from the same gene models — agrees to\n"
  "within 4%. Every ORF-based comparison diverges by 16–39%.",
  "input type and assembly version. ‡ The published count is for isolate T30-4.\n\n"
  "Neither input type reproduces the published counts on its own. Both\n"
  f"proteome-based counts fall below the published figures ({d('sojae')} and {d('NA1')}), the\n"
  "direction expected if gene annotation misses RxLR genes: the published counts\n"
  "for these species come from six-frame searches of the genome, in which 327 of\n"
  "755 RxLR-family genes were absent from the automated annotation [@jiang2008].\n"
  f"ORF-based counts fall on both sides ({d('capsici')} to {d('infestans')}). The closest match,\n"
  f"{d('Pr102')}, is the one comparison in which both counts come from six-frame\n"
  "translations of the same assembly (*P. ramorum* Pr-102). Differences from\n"
  "published counts therefore confound input type, assembly and search method,\n"
  "and are not evidence about thresholds.")

e(MS, "Discussion: range",
  "agreement with published counts ranges from\n"
  "−3.6% to +39% purely as a function of proteome versus ORF input.",
  f"counts differ from published figures by\n"
  f"{d('capsici')} to {d('infestans')}, and annotated proteomes fall {abs(100*(OURS['sojae']-PUB['sojae'])/PUB['sojae']):.0f}–"
  f"{abs(100*(OURS['NA1']-PUB['NA1'])/PUB['NA1']):.0f}% short of genome-wide scans.")

e(MS, "appendix: jiang2008 status",
  "| **NO — cited in the literature as both 374 and 385; the −0.8% agreement depends on which** |",
  "| YES — read from the PDF: final list 396 *P. sojae*, 374 *P. ramorum*; 385 was an intermediate Avh count |")
e(MS, "appendix: tyler2006 status",
  "| *P. ramorum* ~282 RxLR | **NO — figure never verified** |",
  "| *P. ramorum* ~282 RxLR | REMOVED — replaced by Jiang 2008 (374, same Pr-102 assembly) |")
e(MS, "appendix: stam2013 status",
  "| *P. capsici* 357 RxLR | **NO — verify; also the source of the 84-CRN set** |",
  "| *P. capsici* 357 RxLR | REPLACED by @lamour2012 (stam2013 is a CRN paper); verify 357 in Lamour |")

# ============================================================ BMC abstract
e(BMC, "BMC abstract Conclusions: input-type claim",
  "and agreement with published RxLR counts\n"
  "depends on whether a proteome or six-frame ORFs are searched.",
  "and annotated proteomes undercount published\n"
  "genome-wide RxLR scans by 6–12%.")

# ============================================================ figures
e(FIG, "Fig 3d pub dict",
  '    pub = {"P_sojae_proteome": 385, "P_capsici_orfs": 357,\n'
  '           "P_infestans_orfs": 563, "P_ramorum_2006_orfs": 282}',
  '    pub = {"P_sojae_proteome": 396, "P_capsici_orfs": 357,   # Jiang 2008; Lamour 2012\n'
  '           "P_infestans_orfs": 563, "P_ramorum_2006_orfs": 374}  # Haas 2009; Jiang 2008')
e(FIG, "Fig S2b pub dict",
  '    pub = {"P_sojae_proteome": 385, "P_capsici_orfs": 357,\n'
  '           "P_ramorum_2006_orfs": 282, "P_infestans_orfs": 563}',
  '    pub = {"P_sojae_proteome": 396, "P_capsici_orfs": 357,   # Jiang 2008; Lamour 2012\n'
  '           "P_ramorum_2006_orfs": 374, "P_infestans_orfs": 563}  # Jiang 2008; Haas 2009')
e(FIG, "Fig 3d ylim", "    ax.set_ylim(-32, 52)", "    ax.set_ylim(-30, 30)")
e(FIG, "Fig S2b ylim", "    a2.set_ylim(-35, 55)", "    a2.set_ylim(-30, 30)")
e(FIG, "Fig 3d subtitle",
  '"proteome input agrees; ORF input does not"',
  '"proteome input undercounts; ORF input scatters"')
e(FIG, "Fig S2b title",
  '"b  proteome input agrees with the literature"',
  '"b  proteome input undercounts published scans"')

# ============================================================ TSV
e(TSV, "TSV P. sojae published",
  "GCF_000149755.1\t371\tcount\tpublished 385 (Jiang 2008)",
  "GCF_000149755.1\t371\tcount\tpublished 396 (Jiang 2008)")
e(TSV, "TSV P. ramorum NA1 published",
  "GCA_020800215.1\t329\tcount\n",
  "GCA_020800215.1\t329\tcount\tpublished 374 (Jiang 2008; Pr-102 2006 assembly)\n")
e(TSV, "TSV P. capsici source",
  "GCA_000325885.1\t289\tcount\tpublished 357\n",
  "GCA_000325885.1\t289\tcount\tpublished 357 (Lamour 2012)\n")
e(TSV, "TSV P. ramorum Pr-102 published",
  "GCA_000149735.1\t392\tcount\tpublished ~282",
  "GCA_000149735.1\t392\tcount\tpublished 374 (Jiang 2008)")

# ============================================================ references
e(BIB, "bib header VERIFY note",
  "%   jiang2008  - the P. sojae RxLR count is cited in the literature as both\n"
  "%                374 and 385. Table 3's -0.8% agreement depends on which.\n"
  "%   tyler2006  - the ~282 P. ramorum RxLR figure has not been verified.\n",
  "%   jiang2008  - VERIFIED from the PDF 2026-09-28: final list 396 P. sojae,\n"
  "%                374 P. ramorum (385 was an intermediate Avh count).\n"
  "%   tyler2006  - ~282 figure never verified; no longer cited in Table 3.\n")
e(BIB, "bib jiang2008 note",
  "  note    = {VERIFY: P. sojae RxLR count cited as both 374 and 385}",
  "  doi     = {10.1073/pnas.0709303105}")
e(BIB, "bib nur2021 -> journal version (MPMI 2023)",
  "  journal = {Molecular Plant-Microbe Interactions},\n  year    = {2021}\n}",
  "  journal = {Molecular Plant-Microbe Interactions},\n  volume  = {36},\n"
  "  number  = {7},\n  pages   = {397--410},\n  year    = {2023},\n"
  "  doi     = {10.1094/MPMI-11-22-0236-TA}\n}")
e(BIB, "bib wood2020 locator",
  "  journal = {PLoS Pathogens},\n  year    = {2020}\n}",
  "  journal = {PLoS Pathogens},\n  volume  = {16},\n  number  = {10},\n"
  "  pages   = {e1009012},\n  year    = {2020},\n  doi     = {10.1371/journal.ppat.1009012}\n}")
e(BIB, "bib add lamour2012 + chepsergon2022",
  "@article{stam2013,",
  "@article{lamour2012,\n"
  "  author  = {Lamour, Kurt H. and Mudge, Joann and Gobena, Daniel and others},\n"
  "  title   = {Genome sequencing and mapping reveal loss of heterozygosity as a\n"
  "             mechanism for rapid adaptation in the vegetable pathogen\n"
  "             {Phytophthora} {capsici}},\n"
  "  journal = {Molecular Plant-Microbe Interactions},\n"
  "  volume  = {25},\n  number  = {10},\n  pages   = {1350--1360},\n  year    = {2012},\n"
  "  doi     = {10.1094/MPMI-02-12-0028-R}\n}\n"
  "@article{chepsergon2022,\n"
  "  author  = {Chepsergon, Jane and others},\n"
  "  title   = {Short linear motifs ({SLiMs}) in ``core'' {RxLR} effectors of\n"
  "             {Phytophthora} {parasitica} var. {nicotianae}: a case of\n"
  "             {PpRxLR1} effector},\n"
  "  journal = {Microbiology Spectrum},\n"
  "  volume  = {10},\n  number  = {2},\n  pages   = {e01774-21},\n  year    = {2022},\n"
  "  doi     = {10.1128/spectrum.01774-21}\n}\n"
  "@article{stam2013,")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--go", action="store_true")
    a = ap.parse_args()
    for k in OURS:
        print(f"  {k:10s} ours {OURS[k]:4d}  published {PUB[k]:4d}  {d(k)}")
    texts = {p: p.read_text(encoding="utf-8") for p in EDITS}
    bad = n = 0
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
    # TSV cross-check: counts in the table must equal the TSV values
    tsv = texts[TSV]
    for acc, v in (("GCF_000149755.1", 371), ("GCA_020800215.1", 329), ("GCA_000325885.1", 289),
                   ("Pinf1306_UCR1", 653), ("GCA_000149735.1", 392)):
        if f"{acc}\t{v}\tcount" not in tsv:
            bad += 1
            print(f"  !! TSV count for {acc} is not {v}")
    print(f"\n{n - bad}/{n} edits matched")
    if bad:
        print("!! nothing written - paste this output")
        return 1
    if not a.go:
        print("DRY RUN - re-run with --go to write")
        return 0
    for p, t in texts.items():
        shutil.copy2(p, p.with_name(p.name + ".pre_pub"))
        p.write_text(t, encoding="utf-8")
        print(f"  wrote {p}  (original: {p.name}.pre_pub)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
