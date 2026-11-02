#!/usr/bin/env python3
"""Rewrite manuscript Section 3.7 (genome application) with the 0.8.0 rerun.

Replaces: '## 3.7 Application to eight genomes' up to '### 3.7.3', and the
Supplementary Table S1a block. Adds Tables 3-5 and an evidence-decomposition
supplementary table. Refuses to run if any anchor is missing.

Usage: python3 patch_s37.py paper/EffectorHunt_manuscript.md [paper/references.bib]
"""
import sys, re, shutil, glob, datetime, os

md_path = sys.argv[1]
bib_path = sys.argv[2] if len(sys.argv) > 2 else (sorted(glob.glob(os.path.join(os.path.dirname(md_path) or '.', '*.bib'))) or [None])[0]
src = open(md_path, encoding='utf-8').read()

def need(s, what):
    if s not in src:
        sys.exit(f"ANCHOR MISSING ({what}): {s[:70]!r} -- nothing changed")

A0 = "## 3.7 Application to eight genomes"
A1 = "### 3.7.3 Runtime is dominated by third-party secretome prediction"
K0 = "### 3.7.1 Recovery of a published catalogue, gene by gene"
K1 = "### 3.7.2 Published counts confound input type, assembly and search method"
S0 = "**Supplementary Table S1a.**"
S1 = "too large`, consistent with uncollapsed haplotypes, which inflates every count."
for s, w in [(A0, 's3.7 start'), (A1, 's3.7.3'), (K0, 's3.7.1'), (K1, 's3.7.2'), (S0, 'S1a caption'), (S1, 'S1a note end')]:
    need(s, w)

# keep 3.7.1 verbatim
keep_371 = src[src.index(K0):src.index(K1)].rstrip() + "\n"

# where does the new evidence table go, and what is it called?
has_s1b = "**Supplementary Table S1b.**" in src
EVID = "Supplementary Table S1c" if has_s1b else "Supplementary Table S1b"

S37 = f"""## 3.7 Application to eight genomes

Published effector counts are not comparable between studies. We therefore ran
eight assemblies of seven species through one configuration (version 0.8.0),
with the thresholds calibrated in Sections 3.2, 3.3 and 3.6, using six-frame
ORFs of each assembly as input (Table 3, Supplementary Figure S5). Re-running
the earlier analysis with this version reproduced every count exactly. For the
seven assemblies with a public annotation, we also ran the annotated proteome
(Section 3.7.2).

**Table 3.** Eight assemblies, six-frame ORFs, one pipeline and one calibrated
threshold per class. `CRN` is the union of the three CRN models; the
high-confidence `CRN_nterm` subset (Section 3.6) lies within it in every genome
and is listed with the motif-only classes in Supplementary Table S1a. Published
counts were made with each study's own method (footnotes).

| species (assembly) | accession | size (Mb) / sequences | ORFs | secretome | RXLR | CRN | WY | published RxLR | published CRN (+pseudogenes) |
|---|---|---|---|---|---|---|---|---|---|
| *P. agathidicida* NZFS3770 (v2) | GCA_001314445.1 | 37.2 / 3,689 | 237,993 | 6,185 | 212 | 49 | 221 | 78 [@guo2020]ᵃ | — |
| *P. capsici* LT1534 (v11) | GCA_000325885.1 | 56.0 / 10,750 | 339,835 | 8,429 | 289 | 189 | 287 | 357 [@lamour2012]ᵇ | 29 (+70) [@lamour2012]ᵇ |
| *P. ramorum* Pr-102 (v1, 2006) | GCA_000149735.1 | 66.7 / 2,576 | 351,658 | 8,377 | 392 | 59 | 397 | 374 [@jiang2008]ᶜ | 19 (+42) [@haas2009]ᵈ |
| *P. ramorum* Pr-102 (v3 principal, 2021) | GCA_020800215.1 | 57.5 / 28 | 362,800 | 8,481 | 383 | 50 | 372 | 374 [@jiang2008]ᶜ† | 19 (+42) [@haas2009]ᵈ† |
| *P. melonis* | local | 78.8 / 7,449 | 412,421 | 9,912 | 382 | 163 | 402 | — | — |
| *P. sojae* P6497 | GCF_000149755.1 | 82.6 / 82 | 489,670 | 11,040 | 412 | 207 | 435 | 396 [@jiang2008]ᶜ | 100 (+102) [@haas2009]ᵈ |
| *P. infestans* 1306 | GCA_026225685.1 | 246.9 / 632 | 1,523,490 | 30,665 | 653 | 351 | 584 | 563 [@haas2009]ᵈ‡ | 196 (+255) [@haas2009]ᵈ‡ |
| *P. sorghi* P6 | GCA_026184515.1 | 325.3 / 6,744 | 1,882,961 | 28,479 | 181 | 30 | 183 | — | — |

ᵃ Gene models of the same assembly; an RxLR was called only when three
motif-based predictors (the Bhattacharjee, Whisson and Win rules) agreed.
ᵇ RxLR: all ORFs longer than 210 nt with RXLR at residues 30–60, a SignalP
score above 0.9 and cleavage before the motif; CRN: BLASTP of 16 *P. infestans*
CRNs against the JGI gene models, curated for the LFLAK motif and C-terminal
domain. ᶜ Genome-wide six-frame search. ᵈ CRN genes, with pseudogenes in
parentheses. † Counted on the v1 assembly of the same isolate. ‡ Counted on
isolate T30-4.

Among ORF inputs the secretome fraction falls from 2.6% (238 K ORFs) to 1.5%
(1.88 M ORFs), the expected signature of dilution by spurious six-frame reading
frames (Supplementary Figure S2a); annotated proteomes run at 3.6–9.0%
(Table 4). WY counts track RxLR counts closely (Pearson *r* = 0.99 across
Table 3; WY:RXLR 0.89–1.06), consistent with the WY fold being carried within
a substantial fraction of the RxLR repertoire rather than forming an
independent class.

{keep_371}
### 3.7.2 Published counts confound input type, assembly and search method

Three factors separate our counts from the literature: input type, assembly
version and the published search method. We measured the first two directly.

**Input type.** For every assembly with a public annotation, six-frame ORF
calling returned more RxLR candidates than the annotated proteome (1.11–4.08×;
Table 4), and the gap tracked the annotation rather than the species. The same
isolate shows this most clearly: *P. ramorum* Pr-102 yields 166 RxLRs from the
2006 gene models and 329 from the 2021 annotation, but 392 and 383 from
six-frame ORFs of the two assemblies. Proteome counts therefore measure the
annotation as much as the genome, consistent with 327 of 755 RxLR-family genes
having been absent from the automated annotations of *P. sojae* and
*P. ramorum* [@jiang2008].

**Table 4.** Annotated proteome against six-frame ORFs of the same assembly
(proteome / ORFs). Pr-102 v1: JGI gene models (via Ensembl Protists);
*P. agathidicida* 3770: chromosome-level assembly GCA_025722995.1 with the
annotation of Cox *et al.* [@cox2022]; all others: NCBI annotation of the
accession in Table 3 or listed here.

| genome (annotation) | sequences | secretome | RXLR | CRN | WY |
|---|---|---|---|---|---|
| *P. ramorum* Pr-102 v1 (2006 gene models) | 15,605 / 351,658 | 1,380 / 8,377 | 166 / 392 | 22 / 59 | 207 / 397 |
| *P. ramorum* Pr-102 v3 (2021 annotation) | 15,506 / 362,800 | 1,392 / 8,481 | 329 / 383 | 42 / 50 | 328 / 372 |
| *P. sojae* P6497 | 26,489 / 489,670 | 1,966 / 11,040 | 371 / 412 | 162 / 207 | 445 / 435 |
| *P. agathidicida* 3770 (chromosome-level) | 16,902 / 359,218 | 1,339 / 8,145 | 202 / 266 | 174 / 228 | 211 / 261 |
| *P. capsici* LT1534 (Pcap_4.1, GCA_016618375.1) | 23,748 / 566,106 | 1,958 / 12,987 | 304 / 440 | 117 / 283 | 336 / 455 |
| *P. infestans* 1306 | 19,981 / 1,523,490 | 1,385 / 30,665 | 160 / 653 | 72 / 351 | 239 / 584 |
| *P. sorghi* P6 | 19,118 / 1,882,961 | 693 / 28,479 | 112 / 181 | 24 / 30 | 193 / 183 |

**Assembly version.** With input type held constant, the assembly mattered
only where one assembly was fragmented (Table 5). The 2006 and 2021
*P. ramorum* Pr-102 assemblies give 392 and 383 RxLRs. The 37-Mb short-read
*P. agathidicida* assembly gives 49 CRN candidates; the 57-Mb chromosome-level
assembly of the same isolate gives 228, consistent with CRNs residing in
repeat-rich regions that short-read assemblies lose [@cox2022].

**Table 5.** The same isolate on two assemblies, six-frame ORFs.

| isolate | assemblies | ORFs | RXLR | CRN | WY |
|---|---|---|---|---|---|
| *P. ramorum* Pr-102 | v1 2006 (66.7 Mb, 2,576 scaffolds) → v3 principal 2021 (57.5 Mb, 28 scaffolds) | 351,658 → 362,800 | 392 → 383 | 59 → 50 | 397 → 372 |
| *P. agathidicida* 3770 | v2 (37.2 Mb, 3,689 scaffolds) → chromosome-level (57.0 Mb) | 237,993 → 359,218 | 212 → 266 | 49 → 228 | 221 → 261 |
| *P. capsici* LT1534 | v11 (56.0 Mb, 10,750 contigs) → Pcap_4.1 (94.2 Mb) | 339,835 → 566,106 | 289 → 440 | 189 → 283 | 287 → 455 |

**Search method.** Six-frame RxLR counts lie within 5% of the published
figures for *P. sojae* (+4.0%) and both *P. ramorum* assemblies (+4.8% and
+2.4%; Table 3), and CRN counts fall at the top of the published range of genes
plus pseudogenes (207 against 100–202 for *P. sojae*; 59 against 19–61 for
*P. ramorum*), as expected when ORF calling also translates pseudogenes. The
larger differences follow from the published methods. For *P. agathidicida*
(+172% on the v2 assembly; 266 against 147 [@cox2022] on the chromosome-level
assembly), the published counts accept an RxLR only when three motif
predictors agree. For *P. capsici* (−19%), Lamour *et al.* counted every
secreted ORF with an RXLR at residues 30–60 [@lamour2012]; a comparable
motif-only rule in EffectorHunt (`RXLR_NOEER`) gives 361 against their 357.
EffectorHunt's `RXLR` class keeps 212 of these and adds 77 recognised by the
RxLR-domain HMM alone (289 in all). The 149 it excludes remain listed under
`RXLR_NOEER` and resemble random secreted ORFs: 32% carry an EffectorP effector
call, against 39% of all secreted *P. capsici* ORFs, and none carries a WY
domain.

The same pattern holds in all ten ORF-mode runs ({EVID}). An RxLR-domain HMM
hit places a sequence in `RXLR` by definition, so we judged each group by two
lines of evidence that do not use that model: EffectorP 3.0 and the WY-domain
HMM. Retained motif candidates were EffectorP-positive in 84–94% of cases,
against 31–39% of secreted ORFs; excluded motif-only candidates sat at
background (22–42%) and carried a WY domain in 0–4% of cases. RxLR calls made
by the HMM without a canonical-window motif (69–240 per genome) were not
enriched for EffectorP calls (20–48%), as expected for a predictor that relies
on N-terminal features, but carried a WY domain in 26–74% of cases, 6–14 times
the rate among all candidates. *P. sorghi*, the largest and among the most
fragmented assemblies (325 Mb in 6,744 sequences), is the weakest case: its
HMM-only calls have the lowest median score (17.5 bits against a cutoff of
12.5) and WY rate (26%).

**Recommendation.** Report the input type and assembly with every count, and
compare counts only within an input type. Six-frame ORF calling came within 5%
of published genome-wide scans where the published method was comparable, and
was stable across assembly versions of the same isolate; annotated proteomes
inherit the annotation's omissions, with up to four-fold fewer RxLRs on the
same assembly. ORF calling recovers effectors absent from gene models — notably
CRNs (Section 3.1) — at the cost of spurious reading frames (Section 3.7.4).

"""

S1A = """**Supplementary Table S1a.** Assemblies, secretome prediction and all
EffectorHunt classes for every run in Section 3.7 (version 0.8.0). `CRN` is the
union of the CRN models; `CRN_nterm` and `WY_STRICT` are subsets of `CRN` and
`WY` in every run. `RXLR_NOEER`, `RXLR_W100` and `RXLR_LIKE` are motif-only
diagnostic classes, not reported as RxLR calls. EffectorP+ is the EffectorP 3.0
stage-2 call on the secretome.

| species (assembly) | accession | input | sequences | secretome | EffectorP+ | RXLR | RXLR_LIKE | RXLR_NOEER | RXLR_W100 | CRN | CRN_nterm | WY | WY_STRICT |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| *P. agathidicida* NZFS3770 (v2) | GCA_001314445.1 | ORFs | 237,993 | 6,185 | 2,325 | 212 | 132 | 270 | 357 | 49 | 14 | 221 | 141 |
| *P. capsici* LT1534 (v11) | GCA_000325885.1 | ORFs | 339,835 | 8,429 | 3,285 | 289 | 211 | 361 | 453 | 189 | 79 | 287 | 152 |
| *P. ramorum* Pr-102 (v1) | GCA_000149735.1 | ORFs | 351,658 | 8,377 | 2,987 | 392 | 221 | 353 | 478 | 59 | 24 | 397 | 274 |
| *P. agathidicida* 3770 (chromosome-level) | GCA_025722995.1 | ORFs | 359,218 | 8,145 | 2,815 | 266 | 168 | 323 | 485 | 228 | 172 | 261 | 164 |
| *P. ramorum* Pr-102 (v3 principal) | GCA_020800215.1 | ORFs | 362,800 | 8,481 | 3,065 | 383 | 224 | 364 | 523 | 50 | 23 | 372 | 259 |
| *P. melonis* | local | ORFs | 412,421 | 9,912 | 3,530 | 382 | 241 | 439 | 584 | 163 | 25 | 402 | 234 |
| *P. sojae* P6497 | GCF_000149755.1 | ORFs | 489,670 | 11,040 | 4,017 | 412 | 243 | 484 | 654 | 207 | 82 | 435 | 226 |
| *P. capsici* LT1534 (Pcap_4.1) | GCA_016618375.1 | ORFs | 566,106 | 12,987 | 4,838 | 440 | 353 | 627 | 785 | 283 | 121 | 455 | 259 |
| *P. infestans* 1306 | GCA_026225685.1 | ORFs | 1,523,490 | 30,665 | 11,786 | 653 | 434 | 974 | 1,192 | 351 | 191 | 584 | 308 |
| *P. sorghi* P6 | GCA_026184515.1 | ORFs | 1,882,961 | 28,479 | 8,969 | 181 | 136 | 481 | 648 | 30 | 12 | 183 | 73 |
| *P. ramorum* Pr-102 (v3 principal) | GCA_020800215.1 | proteome | 15,506 | 1,392 | 657 | 329 | 220 | 250 | 281 | 42 | 21 | 328 | 237 |
| *P. ramorum* Pr-102 (v1, JGI models) | GCA_000149735.1 | proteome | 15,605 | 1,380 | 507 | 166 | 111 | 130 | 150 | 22 | 17 | 207 | 161 |
| *P. agathidicida* 3770 (chromosome-level) | GCA_025722995.1 | proteome | 16,902 | 1,339 | 593 | 202 | 170 | 190 | 213 | 174 | 130 | 211 | 147 |
| *P. sorghi* P6 | GCA_026184515.1 | proteome | 19,118 | 693 | 407 | 112 | 94 | 126 | 137 | 24 | 12 | 193 | 86 |
| *P. infestans* 1306 | GCA_026225685.1 | proteome | 19,981 | 1,385 | 586 | 160 | 120 | 138 | 166 | 72 | 33 | 239 | 159 |
| *P. capsici* LT1534 (Pcap_4.1) | GCA_016618375.1 | proteome | 23,748 | 1,958 | 1,016 | 304 | 286 | 320 | 346 | 117 | 39 | 336 | 205 |
| *P. sojae* P6497 | GCF_000149755.1 | proteome | 26,489 | 1,966 | 1,023 | 371 | 258 | 315 | 357 | 162 | 56 | 445 | 255 |

The *P. melonis* assembly was supplied by the authors and matches none of the
five *P. melonis* assemblies in NCBI; the *P. agathidicida* NZFS3770 and
*P. infestans* 1306 files used are sequence-identical to the accessions given.
`GCA_003956735.1` (*P. ramorum* Pr102_V2) was evaluated and excluded: NCBI
flags it `is_atypical: genome length too large`, consistent with uncollapsed
haplotypes, which inflates every count.
"""

EVID_TABLE = f"""
**{EVID}.** RxLR evidence by group, six-frame ORFs. Motif-only = `RXLR_NOEER`;
kept = motif-only candidates also in `RXLR`; HMM-only = `RXLR` calls without a
canonical-window motif; excluded = motif-only candidates not in `RXLR` (still
reported under `RXLR_NOEER`). EffectorP and WY rates are the independent
evidence; an RxLR-domain HMM hit defines membership of `RXLR` and is not used as
evidence. Background = EffectorP+ / secretome for the genome; "all" = WY rate
among all candidate rows.

| genome | motif-only | kept | HMM-only | excluded | EffectorP+ kept % | EffectorP+ HMM-only % | EffectorP+ excluded % | EffectorP+ background % | WY HMM-only % | WY excluded % | WY all % | median HMM score, HMM-only / kept |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| *P. agathidicida* v2 | 270 | 136 | 76 | 134 | 89.7 | 31.6 | 41.8 | 37.6 | 52.6 | 0.7 | 8.4 | 34.4 / 55.6 |
| *P. capsici* v11 | 361 | 212 | 77 | 149 | 93.9 | 20.8 | 32.2 | 39.0 | 63.6 | 0.0 | 7.7 | 36.0 / 48.7 |
| *P. ramorum* Pr-102 v1 | 353 | 212 | 180 | 141 | 88.2 | 43.9 | 30.5 | 35.7 | 70.0 | 3.5 | 11.7 | 41.6 / 68.7 |
| *P. agathidicida* chromosome-level | 323 | 172 | 94 | 151 | 87.2 | 31.9 | 38.4 | 34.6 | 55.3 | 0.7 | 7.8 | 37.0 / 55.6 |
| *P. ramorum* Pr-102 v3 | 364 | 219 | 164 | 145 | 91.8 | 48.2 | 29.7 | 36.1 | 73.8 | 2.8 | 10.7 | 43.2 / 73.8 |
| *P. melonis* | 439 | 237 | 145 | 202 | 89.0 | 24.8 | 41.6 | 35.6 | 57.9 | 1.5 | 9.7 | 34.4 / 51.9 |
| *P. sojae* P6497 | 484 | 250 | 162 | 234 | 91.2 | 32.7 | 38.0 | 36.4 | 51.9 | 2.1 | 9.2 | 31.3 / 44.8 |
| *P. capsici* Pcap_4.1 | 627 | 347 | 93 | 280 | 92.8 | 20.4 | 22.1 | 37.3 | 73.1 | 0.0 | 8.1 | 38.3 / 52.0 |
| *P. infestans* 1306 | 974 | 413 | 240 | 561 | 91.5 | 32.1 | 28.9 | 38.4 | 31.2 | 3.2 | 4.5 | 22.4 / 40.5 |
| *P. sorghi* P6 | 481 | 112 | 69 | 369 | 83.9 | 31.9 | 29.3 | 31.5 | 26.1 | 4.3 | 1.9 | 17.5 / 32.5 |

Regenerate with `scripts/rxlr_decompose_all.py` and `scripts/genome_class_table.py`
on `$EH_FINAL/eh_rerun_20261030`.
"""

# 1) section 3.7
out = src[:src.index(A0)] + S37 + src[src.index(A1):]
# 2) S1a block
i0 = out.index(S0); i1 = out.index(S1) + len(S1)
out = out[:i0] + S1A.rstrip() + out[i1:]
# 3) evidence table
if has_s1b:
    j = out.index("**Supplementary Table S1b.**")
    nxt = [m.start() for m in re.finditer(r"\n\*\*Supplementary Table |\n# ", out) if m.start() > j]
    pos = nxt[0] if nxt else len(out)
else:
    pos = out.index(S1A.rstrip()) + len(S1A.rstrip())
out = out[:pos] + "\n" + EVID_TABLE + out[pos:]

stamp = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy(md_path, f"{md_path}.bak_s37_{stamp}")
open(md_path, 'w', encoding='utf-8').write(out)
print(f"PATCHED {md_path} (backup .bak_s37_{stamp}); evidence table = {EVID}")

# report what still needs a human look
lines = out.splitlines()
def span(block):
    a = out.index(block.strip()[:60]); b = a + len(block.strip())
    return out[:a].count("\n") + 1, out[:b].count("\n") + 1
skip = [span(S37), span(S1A), span(EVID_TABLE)]
print("\n== leftovers to review (old numbers / labels / table refs OUTSIDE the rewritten blocks):")
for n, line in enumerate(lines, 1):
    if any(a <= n <= b for a, b in skip): continue
    if re.search(r"NA1|−6\.3|-6\.3|−12\.0|-12\.0|Table [345]\b|1\.20\b|r\* =\s*0\.97|0\.97 on", line):
        print(f"{n:5d}: {line[:150]}")
print("\n== table captions in order:")
for n, line in enumerate(out.splitlines(), 1):
    if re.match(r"\*\*(Supplementary )?Table ", line):
        print(f"{n:5d}: {line[:90]}")
if bib_path and os.path.exists(bib_path):
    bib = open(bib_path, encoding='utf-8').read()
    miss = [k for k in ('guo2020', 'cox2022', 'lamour2012', 'jiang2008', 'haas2009') if not re.search(r"@\w+\{\s*" + k + r"\s*,", bib)]
    print(f"\n== bib {bib_path}: missing keys: {miss or 'none'}")
    ADD = {
     'cox2022': "@article{cox2022,\n  author = {Cox, Murray P. and Guo, Yanan and Winter, David J. and Sen, Diya and Cauldron, Nicholas C. and Shiller, Jason and Bradley, Ellie L. and Ganley, Austen R. and Gerth, Monica L. and Lacey, Randy F. and McDougal, Rebecca L. and Panda, Preeti and Williams, Nari M. and Grunwald, Niklaus J. and Mesarich, Carl H. and Bradshaw, Rosie E.},\n  title = {Chromosome-level assembly of the {Phytophthora agathidicida} genome reveals adaptation in effector gene families},\n  journal = {Frontiers in Microbiology},\n  volume = {13},\n  pages = {1038444},\n  year = {2022},\n  doi = {10.3389/fmicb.2022.1038444}\n}\n",
     'guo2020': "@article{guo2020,\n  author = {Guo, Yanan and others},\n  title = {Functional analysis of {RXLR} effectors from the {New Zealand} kauri dieback pathogen {Phytophthora agathidicida}},\n  journal = {Molecular Plant Pathology},\n  volume = {21},\n  number = {9},\n  pages = {1131--1148},\n  year = {2020},\n  doi = {10.1111/mpp.12967}\n}\n"}
    add = [ADD[k] for k in miss if k in ADD]
    if add:
        shutil.copy(bib_path, f"{bib_path}.bak_s37_{stamp}")
        open(bib_path, 'a', encoding='utf-8').write("\n" + "\n".join(add))
        print(f"   appended: {[k for k in miss if k in ADD]} (guo2020 author list is 'Guo, Yanan and others' - complete it from the DOI)")
    if [k for k in miss if k not in ADD]:
        print(f"   STILL MISSING, fix by hand: {[k for k in miss if k not in ADD]}")
else:
    print("\n== no .bib found next to the manuscript; check citation keys guo2020, cox2022 by hand")
