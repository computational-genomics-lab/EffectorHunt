#!/usr/bin/env python3
"""Convert paper/EffectorHunt_manuscript.md into a BMC Bioinformatics
*Software* article.

    python3 paper/to_bmc.py            # writes paper/bmc/*.md and prints checks

Outputs
  paper/bmc/EffectorHunt_BMC.md        main manuscript (figures NOT embedded;
                                        BMC takes them as separate files)
  paper/bmc/AdditionalFile1.md         Figs S1-S8 + Tables S1-S3

Every edit below is an exact-match replacement that asserts how many times it
matched. If the source manuscript is edited so that a pattern no longer
matches, the script stops and names the edit - it never silently skips one.

Two kinds of change are made:
  FORMAT   - BMC structure: title page, structured abstract, section names,
             declarations, Fig./Additional-file citation style, numbered refs.
  CONTENT  - errors found while converting (each is listed in CONTENT_FIXES
             and printed at the end so they can be carried back to the
             source manuscript).
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE / "EffectorHunt_manuscript.md"
OUT = HERE / "bmc"

LOG: list[str] = []


def sub(text: str, old: str, new: str, n: int = 1, what: str = "",
        regex: bool = False) -> str:
    """Replace exactly n occurrences, or stop."""
    found = len(re.findall(old, text)) if regex else text.count(old)
    if found != n:
        sys.exit(f"!! edit '{what or old[:60]}' expected {n} match(es), found "
                 f"{found}. The source manuscript changed - update to_bmc.py.")
    text = re.sub(old, new, text) if regex else text.replace(old, new)
    if what:
        LOG.append(what)
    return text


def section(text: str, heading: str) -> tuple[int, int]:
    """(start, end) of a '# heading' block, end = next top-level heading."""
    m = re.search(rf"^# {re.escape(heading)}\s*$", text, re.M)
    if not m:
        sys.exit(f"!! heading '# {heading}' not found")
    nxt = re.search(r"^# ", text[m.end():], re.M)
    return m.start(), (m.end() + nxt.start()) if nxt else len(text)


def words(s: str) -> int:
    s = re.sub(r"\[@[^\]]*\]", "", s)
    s = re.sub(r"[*_`#]", "", s)
    return len(re.findall(r"[A-Za-z0-9][\w.,×⁻⁰-⁹%–-]*", s))


# --------------------------------------------------------------------------
# New text. Numbers here are copied from the source manuscript's Results;
# none is new. The abstract is restructured, not re-measured.
# --------------------------------------------------------------------------
TITLE_PAGE = """\
---
title: "EffectorHunt: staged, independently validated prediction of oomycete effector classes from genome assemblies"
---

Deepbendu Das^1^, [[co-author]]^1^, Sucheta Tripathy^1,\\*^

^1^ Structural Biology and Bioinformatics Division, CSIR–Indian Institute of
Chemical Biology, [[street address]], Kolkata [[PIN]], India

Email addresses: DD: [[email]]; [[co-author initials]]: [[email]];
ST: [[email]]

^\\*^ Corresponding author

"""

ABSTRACT = """\
# Abstract

**Background:** Oomycete plant pathogens deploy cytoplasmic effectors whose
classes — RxLR, Crinkler (CRN) and the WY fold — are defined by different kinds
of evidence: short sequence motifs, a modular domain architecture and a
sequence-divergent structural fold. Existing tools either predict effectors
without resolving class, or apply class models inside a secretome-first
pipeline that discards effectors lacking a detectable signal peptide. Published
class counts are rarely reported with a stated detection threshold or held-out
validation, and are therefore not comparable between studies.

**Results:** EffectorHunt is a three-stage, resumable pipeline that predicts a
secretome, applies EffectorP 3.0 and independently classifies RxLR, CRN, WY and
user-defined motif classes. Class models are searched in parallel with the
secretome: in *Phytophthora sorghi* 29 of 30 CRN candidates fall outside the
predicted secretome, so a nested design recovers one. Every shipped threshold is
measured on a held-out set or marked uncalibrated. A WY-domain HMM built here
recovers 90% (35/39) of held-out *Bremia lactucae* WY sequences and calls WY on
43.4% of curated *Hyaloperonospora arabidopsidis* RxLRs but 12.0% of
*Plasmopara viticola* RxLRs, neither species being in its training data. Full-length CRN models recover 87.6–88.2% of
leakage-free curated CRNs. On 212 curated RxLR effectors from
these two species, with 2,120 shuffled decoys and
2,000 background proteins, EffectorHunt recovers 73.1% against 53.8%
for effectR, the only other class-aware tool. The class-agnostic predictors
EffectorO and EffectorP 3.0 recover more at their default cutoffs (89.2% and
87.3%; McNemar p = 3.4 × 10⁻⁶ and 3.6 × 10⁻⁵) with 9.7- and 14.0-fold
more background calls; held to EffectorHunt's background rate, they
recover 35.4% and 16.5%. EffectorHunt calls no decoys and classifies 49.3-fold
faster than EffectorP. On *P. viticola*, on which no
threshold was tuned and no model trained, recall falls to 63.9%, a loss
confined to the WY model.

**Conclusions:** Class detection should not be gated on secretome prediction,
and effector class counts are reproducible only when reported with their
threshold, database size and input type: identical models span 86% to 69%
sensitivity with database size alone, and six-frame ORFs yield up to four-fold more RxLRs than annotated
proteomes. Shuffled-decoy
controls are invalid for composition-based effector predictors.

**Keywords:** oomycete; effector prediction; RxLR; Crinkler; WY domain; profile
hidden Markov model; threshold calibration; benchmark leakage

"""

CONCLUSIONS = """\
# Conclusions

EffectorHunt assigns oomycete effectors to RxLR, CRN, WY and user-defined
classes with thresholds that are either measured on held-out sequences or
explicitly marked uncalibrated. Searching class models in parallel with, rather
than inside, the predicted secretome recovers CRN effectors that a
secretome-first design discards. On a 212-effector benchmark it is less
sensitive than the class-agnostic predictors EffectorO and EffectorP 3.0 and
more sensitive than effectR, the only other class-aware tool, while producing
an order of magnitude fewer background false positives than the class-agnostic
tools and classifying fastest of the four. The benchmark, the leakage control
applied to our own training set and the stage manifests are distributed with
the software so that every number reported here can be regenerated. Across ten public *Phytophthora* assemblies, six-frame ORF counts came within 5% of published genome-wide RxLR scans where the published method was comparable, whereas the annotated proteomes of the same assemblies returned up to four-fold fewer RxLRs, and two annotations of one *P. ramorum* isolate differed two-fold (166 against 329). More
generally, effector class sensitivity should be quoted with its operating
scale, and class counts with their threshold and input type.

"""

AVAILABILITY = """\
# Availability and requirements

**Project name:** EffectorHunt

**Project home page:** [[https://github.com/computational-genomics-lab/EffectorHunt]]

**Archived version:** [[Zenodo DOI]] (version 0.8.0)

**Operating system(s):** Linux

**Programming language:** Python (≥ 3.8)

**Other requirements:** HMMER 3; EMBOSS `getorf`; SignalP 5.0 or Phobius;
TMHMM 2.0 or DeepTMHMM; EffectorP 3.0; MAFFT (model building only); PyYAML

**License:** MIT

**Any restrictions to use by non-academics:** none for EffectorHunt itself.
SignalP 5.0, TMHMM 2.0 and Phobius are distributed under academic licences and
require a separate licence for commercial use.

"""

ABBREVIATIONS = [
    ("aa", "amino acids"),
    ("AUC", "area under the ROC curve"),
    ("CI", "confidence interval"),
    ("CRN", "Crinkler"),
    ("FP", "false positive"),
    ("GA", "gathering threshold"),
    ("HMM", "hidden Markov model"),
    ("ORF", "open reading frame"),
    ("ROC", "receiver operating characteristic"),
    ("SD", "standard deviation"),
]

DECLARATIONS_HEAD = """\
# Declarations

## Ethics approval and consent to participate

Not applicable.

## Consent for publication

Not applicable.

## Availability of data and materials

"""

DECLARATIONS_TAIL = """\
## Competing interests

The authors declare that they have no competing interests.

## Funding

[[Funding body, grant number]]. The funders had no role in the design of the
study, in the collection, analysis and interpretation of data, or in writing
the manuscript.

## Authors' contributions

[[e.g. DD designed and implemented the software, performed the analyses and
wrote the manuscript. ST conceived and supervised the study and revised the
manuscript. All authors read and approved the final manuscript.]]

## Acknowledgements

[[ ]]

"""

ADDITIONAL_FILES = """\
# Additional files

**Additional file 1** (.docx). Supplementary figures and tables.
Figures S1–S8 and Tables S1a, S1b, S2 and S3: class sensitivity against
database size (S1), secretome fraction and RxLR ratio by input type on the same assembly (S2), classification runtime (S3), pairwise tool complementarity (S4),
class counts across eight assemblies (S5), the training-set leakage control (S6),
the RxLR window-width sweep (S7), full ROC curves with bootstrap confidence
intervals (S8), assemblies and all class counts for every genome run (S1a), RxLR evidence by
group (S1b), per-model CRN comparison on *P. infestans* (S2), and
CRN architecture precision on *P. sorghi* (S3).

"""

# First sentence of each legend becomes the BMC figure title (<= 15 words).
MAIN_FIGS = {1: "Fig1", 2: "Fig2", 3: "Fig3", 4: "Fig4"}


def main() -> int:
    text = SRC.read_text(encoding="utf-8")

    # ---------------------------------------------------------- split parts
    s_abs = section(text, "Abstract")
    s_leg = section(text, "Figure legends")
    s_sup = section(text, "Supplementary tables")
    s_dat = section(text, "Data availability")
    legends = text[s_leg[0]:s_leg[1]]
    suptables = text[s_sup[0]:s_sup[1]]
    data_avail = text[s_dat[0]:s_dat[1]].split("\n", 1)[1].strip()
    data_avail = data_avail.rstrip("-").strip()

    body_start = s_abs[1]
    body_end = section(text, "Author contributions")[0]
    body = text[body_start:body_end]

    # ------------------------------------------------------ CONTENT fixes
    # 1. Figure cross-references point at panels of an obsolete Figure 1.
    #    Figure 1 is now a single graphical summary; the pipeline is Fig. 2
    #    and the validation panels are Fig. 3a-d.
    body = sub(body, "parameters its output depends on (Figure 1a):",
               "parameters its output depends on (Fig. 2):",
               what="CONTENT §2.1 'Figure 1a' -> Fig. 2 (pipeline)")
    body = sub(body, "justification for the parallel design (Figure 1a).",
               "justification for the parallel design (Fig. 2).",
               what="CONTENT §3.1 'Figure 1a' -> Fig. 2")
    body = sub(body, "the same model recovers 30/129 (Figure 1c).",
               "the same model recovers 30/129 (Fig. 3b).",
               what="CONTENT §3.3 'Figure 1c' -> Fig. 3b")
    body = sub(body, "(Table 2, Figure 1b).", "(Table 2, Fig. 3a).",
               what="CONTENT §3.5 'Figure 1b' -> Fig. 3a")
    body = sub(body, "held-out *P. megakarya* CRNs (Figure 1c).",
               "held-out *P. megakarya* CRNs (Fig. 3b).",
               what="CONTENT §3.6 'Figure 1c' -> Fig. 3b")
    body = sub(body, "69% in a 1,882,961-ORF database (Supplementary Figure S1).",
               "69% in a 1,882,961-ORF database (Fig. 3c; Supplementary Figure S1).",
               what="CONTENT §3.4 cite Fig. 3c (was never cited)")
    # 2. Figure 1 was never cited in the text; BMC requires every figure cited.
    body = sub(body, "EffectorHunt addresses these three points directly.",
               "EffectorHunt addresses these three points directly (Fig. 1).",
               what="CONTENT Background: cite Fig. 1 (was never cited)")
    # 3. Tables. BMC requires every table numbered, titled and cited in
    #    order. The per-species recall table had no number; it becomes
    #    Table 3. Source Tables 3-5 (Section 3.7: ORF genomes, input type,
    #    assembly version) become Tables 4-6.
    body = re.sub(r"\bTable ([345])\b", lambda m: f"Table {int(m.group(1)) + 1}", body)
    data_avail = re.sub(r"\bTable ([345])\b", lambda m: f"Table {int(m.group(1)) + 1}", data_avail)
    body = sub(body, "threshold-naive positives. Split by species:\n",
               "threshold-naive positives. Split by species (Table 3):\n\n"
               "**Table 3.** Sensitivity by species on the 212-effector benchmark. "
               "PF16810 and WY thresholds were calibrated on *H. arabidopsidis* "
               "annotation; neither the thresholds nor the models saw *P. viticola*.\n",
               what="CONTENT per-species table numbered (Table 3) and cited")
    LOG.append("CONTENT tables renumbered into citation order (old 3 -> 5)")
    # 4. Section cross-references -> BMC has no numbered sections.
    body = sub(body, "with the thresholds calibrated in Sections 3.2, 3.3 and 3.6,",
               "with the thresholds calibrated above,",
               what="FORMAT 'Sections 3.2, 3.3 and 3.6' -> 'above'")

    # ------------------------------------------------ section cross-refs
    heads = {}
    for m in re.finditer(r"^(#{1,3}) (\d+(?:\.\d+)*) (.+)$", body, re.M):
        heads[m.group(2)] = m.group(3).strip()

    def xref(m):
        num = m.group(2)
        if num not in heads:
            sys.exit(f"!! cross-reference to unknown section {num}")
        return f'{m.group(1)}"{heads[num]}"'

    n_xref = len(re.findall(r"\bSection (\d+(?:\.\d+)*)", body))
    body = re.sub(r"\b(see |)Section (\d+(?:\.\d+)*)",
                  lambda m: f"see \"{heads[m.group(2)]}\"" if m.group(2) in heads
                  else sys.exit(f"!! unknown section {m.group(2)}"), body)
    LOG.append(f"FORMAT {n_xref} 'Section x.y' references -> section titles")

    # headings: drop numbers, rename Introduction
    body = re.sub(r"^(#{1,3}) \d+(?:\.\d+)* ", r"\1 ", body, flags=re.M)
    body = sub(body, "# Introduction", "# Background",
               what="FORMAT Introduction -> Background")
    body = body.replace("\n---\n", "\n")
    body = re.sub(r"\n(?=\d\. \*\*)", "\n\n", body)

    # --------------------------------------------------- citations to refs
    body = sub(body, "`getorf` (EMBOSS; @rice2000) ORF calling",
               "`getorf` (EMBOSS) [@rice2000] ORF calling",
               what="FORMAT narrative @rice2000 -> numbered")
    body = sub(body, "profile HMM search (HMMER 3; @eddy2011) and",
               "profile HMM search (HMMER 3) [@eddy2011] and",
               what="FORMAT narrative @eddy2011 -> numbered")
    body = sub(body, "motif table of @wood2020,", "motif table of Wood *et al.* [@wood2020],",
               what="FORMAT narrative @wood2020 -> numbered")
    body = sub(body, "catalogue [@haas2009: 563 RxLR, 196\nCRN].",
               "catalogue (563 RxLR, 196 CRN) [@haas2009].",
               what="FORMAT locator-style @haas2009 -> numbered")
    body = sub(body, "[@haas2009, Supplementary Table 10]",
               "[@haas2009] (Supplementary Table 10 of that study)",
               what="FORMAT @haas2009 locator -> plain text")

    # ------------------------------------------ figure / supplement style
    body, n1 = re.subn(r"Supplementary Figures? (S\d+[a-z]?)", r"Additional file 1: Fig. \1", body)
    body, n2 = re.subn(r"Supplementary Tables? (S\d+[a-z]?)", r"Additional file 1: Table \1", body)
    body, n3 = re.subn(r"\bFigure (\d)", r"Fig. \1", body)
    LOG.append(f"FORMAT {n1} supp. figure, {n2} supp. table, {n3} figure citations restyled")
    body = re.sub(r"^\*\*Table (\d+)\.\*\*", r"**Table \1** ", body, flags=re.M)
    data_avail = re.sub(r"Supplementary Table (S\d+)", r"Additional file 1: Table \1", data_avail)

    # ------------------------------------------------ main figure legends
    fig_md = ["# Figures", ""]
    for m in re.finditer(r"\*\*Figure (\d)\.\*\* (.+?)(?=\n\n\*\*|\Z)", legends, re.S):
        num, leg = int(m.group(1)), " ".join(m.group(2).split())
        leg = re.sub(r"\(Section (\d+(?:\.\d+)*)\)",
                     lambda k: f'(see "{heads[k.group(1)]}")', leg)
        title, _, rest = leg.partition(". ")
        fig_md.append(f"**Fig. {num}** **{title}.** {rest}".rstrip() + "\n")
    if len(fig_md) != 2 + len(MAIN_FIGS):
        sys.exit(f"!! expected {len(MAIN_FIGS)} main figure legends, parsed {len(fig_md)-2}")

    # ------------------------------------------------ Additional file 1
    sup_legs = []
    for m in re.finditer(r"\*\*Supplementary Figure (S\d)\.\*\* (.+?)(?=\n\n\*\*|\n\n---|\Z)",
                         legends, re.S):
        sid, leg = m.group(1), " ".join(m.group(2).split())
        leg = re.sub(r"\(Section (\d+(?:\.\d+)*)\)",
                     lambda k: f'(main text, "{heads[k.group(1)]}")', leg)
        sup_legs.append((sid, leg))
    if [s for s, _ in sup_legs] != [f"S{i}" for i in range(1, 9)]:
        sys.exit(f"!! supplementary legends parsed: {[s for s, _ in sup_legs]}")

    st = suptables.split("\n", 1)[1].replace("\n---\n", "\n")
    st = re.sub(r"\*\*Supplementary Table (S\d+[a-z]?)\.\*\*", r"**Table \1** ", st)
    st = re.sub(r"\(Section (\d+(?:\.\d+)*)\)",
                lambda k: f'(main text, "{heads[k.group(1)]}")', st)

    add = ["---", 'title: "Additional file 1"', "---", "",
           "Supplementary figures S1–S8 and tables S1–S3 for: *EffectorHunt: staged,",
           "independently validated prediction of oomycete effector classes from",
           "genome assemblies*. Deepbendu Das, [[co-author]], Sucheta Tripathy.", "",
           "# Supplementary figures", ""]
    for sid, leg in sup_legs:
        add += [f"![](additional/Fig{sid}.png){{width=16cm}}", "",
                f"**Fig. {sid}** {leg}", "", "```{=openxml}", '<w:p><w:r><w:br w:type="page"/></w:r></w:p>', "```", ""]
    add += ["# Supplementary tables", "", st.strip(), ""]

    # ------------------------------------------------------- abbreviations
    used = [(a, d) for a, d in ABBREVIATIONS if re.search(rf"\b{a}\b", body)]
    abbr = "# Abbreviations\n\n" + "\n\n".join(f"{a}: {d}" for a, d in used) + "\n\n"

    # ------------------------------------------------------- data statement
    data_avail = data_avail.replace(
        "complete benchmark are available at",
        "complete benchmark, together with every run manifest needed to "
        "regenerate the reported numbers, are available at")
    data_avail += ("\nSupplementary figures and tables are provided in "
                   "Additional file 1.\n\n")

    # ------------------------------------------------------------ assemble
    ms = (TITLE_PAGE + ABSTRACT + body.strip() + "\n\n" + CONCLUSIONS
          + AVAILABILITY + abbr + DECLARATIONS_HEAD + data_avail
          + DECLARATIONS_TAIL + "# References\n\n::: {#refs}\n:::\n\n"
          + "\n".join(fig_md) + "\n" + ADDITIONAL_FILES)

    # --------------------------------------------------------------- checks
    problems = []
    abs_txt = ABSTRACT.split("**Keywords:**")[0]
    wa = words(abs_txt.replace("# Abstract", "").replace("**Background:**", "")
               .replace("**Results:**", "").replace("**Conclusions:**", ""))
    if wa > 350:
        problems.append(f"abstract {wa} words > 350")
    kw = ABSTRACT.split("**Keywords:**")[1].split(";")
    if not 3 <= len(kw) <= 10:
        problems.append(f"{len(kw)} keywords (BMC: 3-10)")
    for line in fig_md[2:]:
        t = re.search(r"\*\*Fig\. \d\*\* \*\*(.+?)\.\*\*", line)
        if t and words(t.group(1)) > 15:
            problems.append(f"figure title > 15 words: {t.group(1)[:50]}")
        if words(line) > 300:
            problems.append(f"legend > 300 words: {line[:40]}")
    order = [int(x) for x in re.findall(r"\bFig\. (\d)", body)]
    firsts = list(dict.fromkeys(order))
    if firsts != sorted(firsts):
        problems.append(f"figures first cited out of order: {firsts}")
    torder = list(dict.fromkeys(int(x) for x in re.findall(r"\bTable (\d)\b", body)))
    if torder != sorted(torder):
        problems.append(f"tables first cited out of order: {torder}")
    for stale in ("Supplementary Fig", "Bioinformatics Advances", "Section 3",
                  "§", "Figure 1a", "Running title", "Appendix"):
        if stale in ms:
            problems.append(f"stale string present: '{stale}'")
    placeholders = sorted(set(re.findall(r"\[\[[^\]]*\]\]", ms)))

    OUT.mkdir(exist_ok=True)
    (OUT / "EffectorHunt_BMC.md").write_text(ms, encoding="utf-8")
    (OUT / "AdditionalFile1.md").write_text("\n".join(add), encoding="utf-8")

    print(f"wrote {OUT/'EffectorHunt_BMC.md'}  ({words(ms)} words)")
    print(f"wrote {OUT/'AdditionalFile1.md'}")
    print("\nEdits applied:")
    for e in LOG:
        print("  -", e)
    print("  - CONTENT abstract: WY carriage '42%' -> '43.4%' (Table 1, retrained WY, shipped threshold)")
    print(f"\nChecks: abstract {wa}/350 words; {len(kw)} keywords; "
          f"figure order {firsts}; table order {torder}")
    for p in problems:
        print("  !!", p)
    print(f"\n{len(placeholders)} placeholder(s) still to fill:")
    for p in placeholders:
        print("   ", p)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
