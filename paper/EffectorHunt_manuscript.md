---
title: "EffectorHunt: staged, independently validated prediction of oomycete effector classes from genome assemblies"
author:
  - Deepbendu Das
  - "[[co-author]]"
  - "[[PI name]]"
institute: "[[Department, Institution, City, Country]]"
date: "[[submission date]]"
---

**Running title:** Validated effector class prediction in oomycetes

**Corresponding author:** [[name]], [[email]]

**Keywords:** oomycete; effector prediction; RxLR; Crinkler; WY domain; profile HMM; threshold calibration

---

# Abstract

**Motivation.** Oomycete plant pathogens deploy cytoplasmic effectors whose
classes — RxLR, Crinkler (CRN) and the WY fold — are defined by different kinds
of evidence: short sequence motifs, a modular domain architecture, and a
sequence-divergent structural fold. Existing tools either predict effectors
generically without resolving class, or apply class models inside a
secretome-first pipeline that discards effectors lacking a detectable signal
peptide. Published class counts are routinely reported without a stated
detection threshold or held-out validation, and are consequently not comparable
between studies.

**Results.** EffectorHunt is a three-stage, resumable pipeline that predicts a
secretome, applies EffectorP 3.0, and independently classifies RxLR, CRN, WY
and user-defined motif classes. Class models are searched in parallel with the
secretome rather than nested inside it: in *Phytophthora sorghi* 29 of 30 CRN
candidates fall outside the predicted secretome, so a nested design recovers
one. Every shipped threshold is either measured against a held-out set or
explicitly marked uncalibrated. A WY-domain HMM built here recovers 90% of held-out
*Bremia lactucae* WY sequences (35/39) at its shipped threshold and fires on
43.4% of curated *H. arabidopsidis* RxLRs but 12.0% of *P. viticola* RxLRs, neither
species being in its training data. A CRN N-terminal model
validated on two independent species holdouts (82–95% recall) returns, on an
unseen genome, only candidates that Pfam PF20147 also returns at its gathering
threshold — containment from entirely independent training sequences. Against 212 curated RxLR effectors — 129 *Hyaloperonospora arabidopsidis* and
83 *Plasmopara viticola* — with composition-matched and biological negatives,
EffectorHunt recovers 73.1% against 53.8% for effectR, the only other
class-aware tool (63.9% against 57.8% on the *P. viticola* half, on which no
threshold was tuned and no model was trained). The two class-agnostic predictors recover more at their default cutoffs
(EffectorO 89.2%, EffectorP 87.3%; exact McNemar p = 3.4 × 10⁻⁶ and
3.6 × 10⁻⁵) but make 9.7- and 14.0-fold more background calls; held to
EffectorHunt's background rate, they recover 35.4% and 16.5%. EffectorHunt
classifies 49.3-fold faster than EffectorP and calls 0 of 2,120 shuffled
decoys. We
further show that shuffled-decoy controls are invalid for composition-based
effector predictors, that 31% of the benchmark is homologous to one
comparator's published training data without changing the ranking, and that agreement with published RxLR counts depends on input type, assembly and
the published search method, with annotated proteomes returning fewer RxLRs
than published genome-wide scans.

**Availability and implementation.** Source code, models, motif registry,
validation data and benchmark sets: [[https://github.com/computational-genomics-lab/EffectorHunt]],
archived at [[Zenodo DOI]] under [[MIT]]. Python 3.8+.

**Contact.** [[email]]

**Supplementary information.** Supplementary Figures S1–S8 and Supplementary
Tables S1–S3 are available online.

---

# 1 Introduction

Oomycetes cause some of the most economically damaging plant diseases on
record, and their virulence depends on effector proteins delivered into host
cells. Two cytoplasmic families dominate the literature. RxLR effectors carry
an N-terminal RxLR motif frequently followed by a dEER motif, and an HMM survey
of *P. infestans*, *P. ramorum* and *P. sojae* places one or more copies of the WY
fold, a three-helix bundle in the C-terminal effector domain, in roughly 44% of
their annotated RxLRs [@boutemy2011]. Crinkler
(CRN) effectors have a modular architecture: a conserved N-terminal LxLFLAK
domain, a DWL domain terminating in HVLVxxP, and a variable C-terminal effector
domain [@haas2009; @schornack2010].

These classes are recognised by fundamentally different evidence, and current
tooling handles the consequences inconsistently.

First, **class membership and effector likelihood are separate questions.**
EffectorP 3.0 [@sperschneider2022] predicts whether a protein is an effector but
does not assign class, and its features are composition-based. EffectorO
[@nur2021] is likewise class-agnostic. effectR [@tabima2019] performs motif and
HMM searches for RxLR and CRN, but applies no significance threshold to its HMM
stage and was archived from CRAN in June 2025. No available tool delivers a
class assignment with an independently validated detection threshold.

Second, **secretome-first pipelines lose CRN effectors.** The canonical
workflow — ORF calling, signal-peptide prediction, transmembrane filtering,
effector prediction, then class assignment — discards any candidate without a
predicted signal peptide before class models are applied. Because CRN effectors
are frequently annotated from ORFs whose N-terminus is truncated or falls in a
different reading frame, this is not a marginal loss (Section 3.1).

Third, **detection thresholds are widely reported without justification.** HMM
E-value cutoffs are inherited from Pfam or chosen conventionally, and an
E-value is not a fixed stringency: it scales with the size of the searched
database, so the same configuration is substantially stricter on a
1.9-million-ORF genome than on a benchmark file (Section 3.4). Published
RxLR repertoires are predictions: *P. infestans* is predicted to encode up to
563 [@haas2009], predicted repertoires across 11 *Phytophthora parasitica*
strains range from 165 to 358 [@chepsergon2022], and in *P. sojae* and
*P. ramorum* 327 of 755 RxLR-family genes found by six-frame search were absent
from the automated gene annotation [@jiang2008].

EffectorHunt addresses these three points directly. It separates class
detection from effector prediction, searches class models in parallel with
rather than inside the secretome, and ships no threshold that has not either
been measured against a held-out set or explicitly flagged as uncalibrated.

---

# 2 Implementation

## 2.1 Three resumable stages

EffectorHunt runs as three stages, each with a manifest recording the
parameters its output depends on (Figure 1a):

1. **Secretome** — `getorf` (EMBOSS; @rice2000) ORF calling, SignalP 5.0
   [@almagro2019] or Phobius signal-peptide prediction, TMHMM 2.0 [@krogh2001]
   or DeepTMHMM transmembrane filtering.
2. **Effectors** — EffectorP 3.0 [@sperschneider2022].
3. **Classify** — profile HMM search (HMMER 3; @eddy2011) and
   regular-expression motif matching for RxLR, CRN, WY and user-defined
   classes. Pfam models PF16810 (RxLR) and PF20147 (Crinkler) are used where
   available [@mistry2021]; the WY and CRN N-terminal models were built here
   using MAFFT [@katoh2013] and `hmmbuild`.

Because each stage records the parameters affecting its output, changing a
classification threshold re-runs only stage 3, while changing the
signal-peptide tool correctly invalidates all three. Re-classifying 1.88 M
*P. sorghi* ORFs under a revised model registry took 105 s by reusing cached
stage 1 and 2 output, in place of approximately 11 h of secretome prediction.
Chunk-level resume with completeness verification allows interrupted runs to
continue.

## 2.2 Parallel rather than nested topology

Class HMMs are searched against the complete ORF set, not against the
EffectorP-positive subset. Each candidate carries provenance columns recording
which evidence supported it: HMM only, motif only, or both. Nested behaviour
remains available via `--strict` for comparability with published pipelines.

## 2.3 A user-definable motif engine

Motifs are declared in YAML with a pattern, an anchor (`n_term`, `cleavage`,
`c_term`, `anywhere`, or `after:<motif>`), a positional window and an optional
class assignment. Class rules combine motifs with `require_all`, `require_any`,
`forbid`, `require_sp` and `require_hmm`. New classes can be added without
modifying code. The shipped registry defines eleven motifs and rules for CRN,
RXLR, RXLR_LIKE, RXLR_NOEER and RXLR_W100.

## 2.4 Database-size-independent thresholds

Both E-value (`-E`, optionally with `-Z`) and bit-score (`-T`) thresholds are
supported. Bit scores are independent of database size and therefore transfer
between a benchmark file and a whole genome; E-values do not (Section 3.4).
Model thresholds are declared per model in `models.yaml` alongside the
calibration data supporting them.

---

## A model library built once, then frozen

Model building is separated from classification. In-house models are built
offline from curated seed sequences, aligned with MAFFT [@katoh2013] and
converted to profiles with `hmmbuild`, then frozen in a versioned registry
(`models/`, `models.yaml`) that classification reads but never modifies. Each
entry records the model's threshold and the calibration data supporting it. The
WY model was refined iteratively, but only within its curated training set: the
current profile re-searched the 928 training sequences and was rebuilt, and the
round released was fixed before evaluation. No sequence outside a curated
training set entered any shipped model.

The build tool can also recruit sequences from an unlabelled pool. A hit is
recruited only if it also carries the class motif, and building stops when a
round adds no recruits or when fewer than half of its hits pass this motif gate.
Classification offers the same idea per genome as `--iterate N` (off by
default), guarded by a separate inclusion threshold, a growth cap and a
diminishing-returns stop. Neither is used for any result reported here; both
were tested and rejected (see "Iterative recruitment does not improve the
models").

# 3 Results

## 3.1 The parallel topology recovers CRN effectors a nested design discards

On the *P. sorghi* P6 assembly (GCA_026184515.1; 1,882,961 ORFs), 29 of the 30
CRN candidates fall outside the predicted secretome. A nested, secretome-first
topology recovers only that one exception, and none at a 100-aa minimum
length. This is
the single largest behavioural difference between EffectorHunt and conventional
pipelines and the primary justification for the parallel design (Figure 1a).

## 3.2 A validated WY-domain model

No Pfam family exists for the oomycete WY fold. We built a WY HMM from the
motif table of @wood2020, holding out all *B. lactucae* sequences (Table 1).
The WY labels in that table were themselves assigned with a profile HMM built
in effectR [@tabima2019], so the model learns that definition of the fold: the
held-out recall measures agreement with it, while the decoy and background
rates bound the model's specificity independently of it.

**Table 1.** WY model performance at the shipped threshold (E ≤ 1 × 10⁻⁵).
Recall, decoy and background rates were measured in a 2,429-sequence
calibration database; RxLR carriage within the 4,332-sequence benchmark. The
model was trained on 928 WY proteins from 11 oomycete species; *H. arabidopsidis*
and *P. viticola*, the two benchmark species, were excluded from training.

| measure | value |
|---|---|
| recall, 39 held-out *B. lactucae* WY sequences | 90% (35/39) |
| composition-matched shuffled decoys | 0.0% (0/390) |
| WY-negative background proteins | 0.95% (19/2,000) |
| fraction of 129 curated *H. arabidopsidis* RxLRs called WY | 43.4% (56/129) |

The last row describes the model rather than validating it. Neither the
calibration nor the training data contain *H. arabidopsidis*, but no carriage
rate is known for it independently of a model: the published estimate of
approximately 44% [@boutemy2011] is an HMM prediction over three *Phytophthora*
genomes, and carriage differs between lineages — the same model calls WY on
12.0% of *P. viticola* RxLRs (Section 3.5.2). The threshold therefore rests on
the held-out recall and the decoy and background rates, which also bound it:
at the stricter bit score of 25 the model gives 38%, and relaxed to 15 bits
carriage rises to 78% (100/129) while background calls double to 1.95%, so
the additional calls are bought with false positives. On the *P. sojae* proteome the model recovers
445 sequences, against 330 for Pfam PF16810 at its shipped threshold of 12.5
bits and 123 at its Pfam gathering cutoff.

## 3.3 Curated-set recovery and tiered agreement

Against 129 curated *H. arabidopsidis* RxLR effectors with the curators' own
confidence annotations, EffectorHunt recovers 24 of 25 (96%) tier-1 sequences,
against 75% of tier-2 (51/68) and 75% of tier-3 (27/36); the one tier-1 miss is
HaRxL19, which carries no R.LR motif anywhere and whose WY domain scores
17.9 bits, below the shipped threshold (E = 7.8 × 10⁻⁴ at the benchmark's
size); it was missed before the WY retrain too. Recovery is 85% (51/60) for sequences the curators annotated with a
w/Y motif versus 74% (51/69) for the rest, a difference in the expected
direction that is not significant (Fisher exact p = 0.14); tier 1 against
tiers 2 and 3 gives p = 0.026, uncorrected.
PF16810 alone recovers 2/129 at its gathering threshold; relaxed to 12.5 bits
the same model recovers 30/129 (Figure 1c). The long-standing observation that
PF16810 is insensitive to RxLR effectors is therefore a threshold artefact, not
model blindness.

## 3.4 Sensitivity depends on the size of the database searched

Identical class models applied to identical sequences recover 86% (111/129) of
the curated set in a 129-sequence database, 79% (102/129) in a 3,419-sequence database and
69% in a 1,882,961-ORF database (Supplementary Figure S1). Nothing changes but
the number of sequences searched: HMMER multiplies the per-sequence p-value by
the database size, so a fixed E-value is progressively stricter as the database
grows. The whole effect is carried by the WY model, the one component
thresholded by E-value: alone it falls from 67% to 44% to 21%, while the RxLR
motif rules and the PF16810 bit-score threshold do not depend on database size.
Values are regenerated by `scripts/dbsize_rescale.py`, which first reproduces
Table 2 at the benchmark's own size.

Benchmark-scale sensitivity figures therefore do not transfer to genome-scale
application. **We report 69% as the genome-scale figure and recommend that
class sensitivity always be quoted with its operating scale.**

## 3.5 Benchmark against effectR, EffectorP 3.0 and EffectorO

All tools were run on one identical file of 4,332 sequences: 212 curated RxLR
effectors (129 *H. arabidopsidis* HaRxL and 83 functionally characterised
*Plasmopara viticola* PvRXLR), 2,120 composition-matched shuffles of those, and
2,000 real secreted oomycete proteins absent from every curated effector list
(Table 2, Figure 1b). Neither species contributes to any EffectorHunt training set: no benchmark
positive is within 90% identity of any training sequence (0/212).

**Table 2.** Benchmark on 4,332 sequences. EffectorHunt's row is the union of
the RxLR family (`RXLR` ∪ `RXLR_LIKE` ∪ `RXLR_NOEER`) with `WY`. Precision
treats background as negatives and excludes decoys; it is an upper bound for
all tools. Background FP is the fraction of 2,000 background proteins called,
given to two decimals. Runtime is classification only. Brackets give Wilson
95% confidence intervals.

| tool | class-aware | sensitivity | decoy FP | background FP | precision | runtime |
|---|---|---|---|---|---|---|
| EffectorO | no | 89.2% (189/212) [84.2–92.7] | 89.2% | 24.65% | 27.7% | 2.8 s |
| EffectorP 3.0 | no | 87.3% (185/212) [82.1–91.1] | 87.3% | 35.80% | 20.5% | 70.4 s |
| **EffectorHunt** | **yes** | **73.1% (155/212)** [66.8–78.6] | **0.0%** | 2.55% | **75.2%** | **1.4 s** |
| effectR (regex+HMM) | yes | 53.8% (114/212) [47.1–60.4] | 0.1% | 1.55% | 78.6% | 13.6 s |
| effectR (regex only) | yes | 34.4% (73/212) [28.4–41.1] | 0.1% | 0.80% | 82.0% | — |

The effectR regex path is not timed separately: the R workflow runs regex and
HMM in one invocation, and 13.6 s covers both, MAFFT and `hmmbuild` included. Runtimes are means of three
runs (Supplementary Figure S3). EffectorO requires NumPy < 2 and was run in an
environment isolated from the user site (`PYTHONNOUSERSITE=1`).

### 3.5.1 Against the only other class-aware tool

EffectorP and EffectorO predict whether a protein is an effector; neither
assigns a class. effectR is the only comparator that answers the same question
as EffectorHunt, and is therefore the primary comparison.

EffectorHunt recovers 73.1% against effectR's 53.8% (regex+HMM) and 34.4%
(regex alone), with an equal or lower decoy rate. Pairwise, EffectorHunt
recovers 55 curated effectors effectR's full pipeline misses; effectR recovers
14 that EffectorHunt misses (Supplementary Figure S4). Across all four tools
effectR contributes **no** sequence that no other tool finds. The difference is
significant by exact McNemar test (p = 6.9 × 10⁻⁷ against effectR's HMM stage;
p = 9.7 × 10⁻²³ against regex alone).

The gap is partly structural and partly a threshold effect.

**Structural.** effectR's RxLR pattern requires RxLR *and* a dEER within 40
residues, both mandatory. It cannot report an RxLR lacking dEER. That
population is substantial: EffectorHunt assigns 481 sequences to `RXLR_NOEER`
in *P. sorghi* against 181 to `RXLR`.

**Threshold.** effectR's HMM stage runs at `score >= 0` — every sequence
scoring above zero bits is reported, with no significance threshold applied.
The consequence is directly observable: effectR's HMM stage returns a
composition-matched shuffled decoy (E = 3.3 × 10⁻³) as an RxLR candidate.
EffectorHunt's class models return 0 of 2,120 decoys.

Two points of fairness. effectR is more *specific* than EffectorHunt on the
background set (0.80–1.55% versus 2.55%); the two occupy different operating
points. And effectR was designed for exploratory analysis of a single
secretome: its `hmm.search` builds a profile from the regex hits in the input
it is given, so on this benchmark its HMM stage reports 148 candidates against
92 from the regex alone — the additional candidates recruited by a model
derived from the test set itself. We therefore report the regex-only row
alongside it, and compare EffectorHunt's canonical `RXLR` class against
effectR's regex arm as the like-for-like contrast (p = 3.6 × 10⁻⁵).

### 3.5.2 Against class-agnostic effector predictors

EffectorHunt recovers fewer curated effectors than either composition-based
predictor, and the deficit is statistically significant: 73.1% against
EffectorO's 89.2% (exact McNemar p = 3.4 × 10⁻⁶) and EffectorP's 87.3%
(p = 3.6 × 10⁻⁵). We state this before the trade it buys.

That trade is specificity and speed. EffectorHunt's class models produce
9.7-fold fewer background false positives than EffectorO and 14.0-fold fewer
than EffectorP, at 82% and 84% of their respective sensitivities, with the
shortest classification time of any tool tested — 1.4 s against EffectorP's
70.4 s (means of three runs), a factor of 49.3 (Supplementary Figure S3). Precision on this benchmark
is 75.2% against 27.7% and 20.5%.

The class-agnostic tools' extra recall at their default cutoff is bought with
background calls, not better ranking. Both output an effector probability, so
each can be held to EffectorHunt's background rate by raising its own cutoff
until it makes no more than 51 background calls of 2,000. EffectorO then
recovers 75 of 212 curated effectors (35.4%, probability ≥ 0.83) and
EffectorP 3.0 recovers 35 (16.5%, ≥ 0.899), against 155 (73.1%) for
EffectorHunt (exact McNemar p = 2.1 × 10⁻¹⁵ and 4.4 × 10⁻³¹; Figure 3a,
Supplementary Figure S8). No cutoff of either tool's score gives more
sensitivity at that background rate. The curves are computed from each tool's
reported probabilities by `scripts/roc_curve_check.py`, which first reproduces
the tool's own calls. Areas under the curves are not compared, because
EffectorHunt combines motif rules with per-model thresholds and has no single
score to sweep.

Precision on a benchmark is fixed by its composition — here 212 effectors in
2,212 real proteins, 9.6% — and a genome search will not share it. Because each
tool's recall and background rate are measured separately, the precision they
imply can be computed for any effector fraction (Figure 4c). If RxLR effectors
make up 5% of the secreted proteins searched, 60% of EffectorHunt's calls are
expected to be true, against 16% for EffectorO and 11% for EffectorP; at 20%,
88% against 48% and 38%. effectR's lower background rate places it slightly
above EffectorHunt throughout (65% and 90%), at the recall cost above. Only the
two class-aware tools are expected to be right more often than wrong across this
range. Background rates are upper bounds, since the background set may contain
unrecognised effectors, so these precisions are lower bounds for every tool.

All four are complementary: their union recovers 203/212 (95.8%) against 89.2%
for the best single tool (Figure 4a). Unique contributions are EffectorO 7, EffectorHunt 5,
EffectorP 4 and effectR 0. EffectorHunt's 5 unique recoveries are 4 *H. arabidopsidis* and 1 *P. viticola*; EffectorP's 4 are all *P. viticola*. Nine curated effectors are invisible to every
method (Section 3.5.6).

**Recall on the species no threshold or model saw.** The PF16810 and WY thresholds were
calibrated on *H. arabidopsidis* annotation, so the 83 *P. viticola* effectors are
the benchmark's only threshold-naive positives. Split by species:

| tool | *H. arabidopsidis* (129) | *P. viticola* (83) |
|---|---|---|
| EffectorO | 93.0% | 83.1% |
| EffectorP 3.0 | 88.4% | 85.5% |
| EffectorHunt | 79.1% | 63.9% |
| effectR (regex+HMM) | 51.2% | 57.8% |
| effectR (regex only) | 31.0% | 39.8% |

EffectorHunt falls furthest (Figure 4b), and the loss is confined to one component. The
RxLR-family motif rules, which have no fitted threshold, recover 53.5% of
*H. arabidopsidis* and 62.7% of *P. viticola* effectors; the WY model recovers
43.4% and 12.0%, although it was trained on neither species. *P. viticola* WY
domains are not absent: 35% score at least 15 bits. But the whole distribution sits below *H. arabidopsidis*'s, and no
cutoff chosen on background and decoys alone recovers them. The lowest threshold
holding background at or below 1% and decoys at or below 0.1% raises
*P. viticola* WY recall only from 12.0% to 16.9% (22 bits). We therefore keep
the shipped threshold and report 63.9% as the threshold-naive recall. The WY
training set contains only 35 *Plasmopara* sequences, all from
*Pl. halstedii*, and broadening it within the genus without admitting
benchmark species is the evident next step. Against effectR, the only other class-aware tool,
EffectorHunt's advantage holds on the held-out species.

### 3.5.3 The shuffled-decoy control is invalid for composition-based classifiers

EffectorP 3.0 returns byte-identical probabilities for a protein and its
shuffled copies. EffectorO's features are per-residue physicochemical values
averaged over the sequence, which shuffling cannot change. On this benchmark
each tool's decoy rate equals its sensitivity **exactly**: EffectorO 1,890/2,120
and 189/212 are both 89.2%; EffectorP 1,850/2,120 and 185/212 are both 87.3%.
The equality is not approximate and not coincidental — it is what
order-invariance entails.

Both tools are structurally incapable of scoring a shuffled sequence
differently from its parent. Their high decoy rates measure the inapplicability
of the control, not a defect. The column is meaningful only for motif- and
profile-based methods, whose signal shuffling destroys. **We recommend that
shuffled-decoy controls not be reported for composition-based effector
predictors.**

### 3.5.4 Benchmark leakage, measured where training data are published

66 of the 212 curated positives (31%) have a homologue in EffectorO's published
92-sequence positive training set at E ≤ 1 × 10⁻¹⁰. The overlap is almost
entirely in one half of the benchmark: 65 of 129 *H. arabidopsidis* effectors
(50.4%) against 1 of 83 *P. viticola* effectors (1.2%) — which is itself the
argument for including *Pl. viticola*.

Repeating the comparison on the 146 positives with no such homologue lowers
EffectorO to 84.9%, EffectorP to 83.6% and EffectorHunt to 65.8%, while effectR
*rises* slightly, to 54.1% (Supplementary Figure S6). **The ranking is
unchanged.** EffectorHunt falls furthest (7.3 points, against 4.3 and 3.7)
although none of these sequences is in its training data: the removed
effectors are the canonical, well-characterised ones that every method finds
most easily, so the clean subset is harder for all tools, not only for the one
whose training data define it.

The same check applied to EffectorHunt's own shipped training sets finds no
reuse: no benchmark positive is within 90% identity of any training sequence
(0/212), and the 37 positives with a remote homologue in the WY training set
reflect membership of the WY family, not shared sequences. Leakage can be
measured for EffectorO and for EffectorHunt because both distribute their
training data. EffectorP 3.0 does not, so the equivalent figure is
unmeasurable for it and may be of similar or greater magnitude; no claim is
made that any tool is more contaminated than another. That asymmetry is itself
an argument for distributing training data alongside trained models.

### 3.5.5 Contribution of the motif engine

Of 168 sequences satisfying a motif class rule on the benchmark, 25 were
recovered by motif evidence alone — found by neither any class HMM nor
EffectorP. At genome scale the contribution is larger: on *P. sorghi*
(1,882,961 ORFs), 531 sequences satisfy a shipped class rule and 277 of them
have no HMM or EffectorP support. Motif rules are therefore not redundant with the
profile models.

### 3.5.6 What no tool recovers, and why the RxLR window stays at 40 residues

Nine of the 212 curated effectors are recovered by no tool. They divide
cleanly. Six — HaRxL84, HaRxL86, PvRXLR57, PvRXLR61, PvRXLR124 and PvRXLR160 —
receive no signal peptide call from SignalP, a secretome-filter ceiling that
binds every signal-peptide-dependent method identically. The remaining three —
PvRXLR78, HaRxL83 and PvRXLR73 — carry `R.LR` at 43, 60 and 80 residues past
the cleavage site, outside the canonical 40-residue window.

None of the nine is threshold-limited. The highest PF16810 bit score across all
nine is 2.1 and the highest WY score is 2.5, so no relaxation of any profile
threshold recovers any of them. They are invisible to profile evidence, not
excluded by a cutoff.

The three motif-distant sequences invite widening the window, and we measured
that rather than assuming it. Across the benchmark, widening from 40 to 100
residues raises motif recall from 113/212 (53.3%) to 125/212 (59.0%) and
background false positives from 42 to 53 of 2,000. Composition-matched decoys
remain at **zero** at every width, confirming that an anchored `R.LR` is not a
compositional artefact. On this set the exchange is roughly one true positive
per one background protein, which is arguable either way.

It is not arguable at genome scale (Supplementary Figure S7). On *P. sorghi*
the 100-residue class
(`RXLR_W100`) returns 648 candidates against the shipped RxLR family's 579. Of
the 167 it adds, **none** — 0 of 167 — carries HMM corroboration.
For comparison, on the same genome the canonical `RXLR` class is 65.2%
corroborated (118/181), `RXLR_NOEER` 13.5% (65/481) and the family as a whole
23.8% (138/579). Under even the weakest of those rates, observing zero of 167
has probability of order 10⁻¹¹.

We therefore keep the canonical 40-residue window and report the three
motif-distant effectors as a known limitation. `RXLR_W100` ships as a
diagnostic column so that users can inspect the trade for their own species.
The general point is worth stating: **a window width cannot be calibrated on a
curated set.** A benchmark of two thousand background proteins cannot represent
two million ORFs, and a parameter tuned to recover sequences from the set used
to evaluate it is not evidence of anything.

## 3.6 A CRN model with a measured threshold, and an honest negative result

The CRN family resists conventional validation. Every candidate CRN positive
set we tested was already homologous to our full-length models' training data:
21 of 23 literature-derived CRNs, and 20 of 20 functionally characterised
*P. cinnamomi* CRNs [@midgley2024], had a training homologue at E ≤ 1 × 10⁻¹⁰.
Three holdout designs failed: homology holdout removes the family itself, since
every CRN is homologous to every other through the LFLAK domain;
realign-and-rebuild does not reproduce the original model; and an assembly
holdout returned a flat 100% across all thresholds, measuring redundancy rather
than recall.

We therefore trained a new N-terminal model on 85 unique, motif-verified,
species-labelled sequences [@midgley2024], which permits leave-one-species-out
validation. At a bit score of 57.5 it recovers 95% of 20 held-out
*P. cinnamomi* CRNs and 82% of 17 held-out *P. megakarya* CRNs (Figure 1c).
Both curves decay, unlike the failed designs. We report 82–95% and name the
held-out species.

**This model does not improve CRN detection and we do not claim that it does.**
On *P. sorghi* its 12 candidates are a strict subset of both other CRN models.
It is reported as a high-confidence tier, analogous to `WY_STRICT`.

Its value is corroborative rather than additive. On *P. sorghi* the three CRN
models form a strict nested hierarchy: every ORF hit of `CRN_nterm` at its
shipped threshold (14) is also returned by PF20147 at its gathering threshold
(23), and every PF20147 hit is returned by `CRN_128_sharp` at E ≤ 1 × 10⁻⁵
(30). Relaxing `CRN_nterm` to bit 50 adds two hits, both still within PF20147's
set. The containment is arrived at from entirely independent training sequences
and unrelated calibration criteria, and it holds in one direction only:
`CRN_nterm` finds nothing the Pfam model misses. (ORF hits exceed reported
candidates — 14 against 12, 23 against 22 — because the pipeline consolidates
overlapping ORFs of the same locus into one candidate.)

**Benchmark-scale CRN sensitivity.** The published CRN catalogue of Haas *et al.*
[@haas2009, Supplementary Table 10] provides 315 curated CRN proteins with
sequences — 196 *P. infestans*, 100 *P. sojae* and 19 *P. ramorum* genes
(pseudogenes excluded). We searched them embedded in the 17,787-protein
*P. infestans* T30-4 proteome at each model's shipped threshold. Because the
family is defined by a shared domain, homology to training data cannot serve as
a leakage criterion — every CRN is homologous to every other (above). We instead
excluded positives sharing ≥ 90% identity over ≥ 40 residues with a model's own
training set, which measures sequence reuse rather than family membership.

On those leakage-free subsets, PF20147 recovers 88.2% (240/272; 95% CI
83.9–91.5) and `CRN_128_sharp` 87.6% (163/186; 82.1–91.6), consistent across all
three species and unchanged at a 95%-identity criterion (88.6%, 86.8%). Any
model together recovers 91.7% of all 315. `CRN_nterm` at its high-confidence
threshold recovers 49.5% (97/196), with strong species dependence: 68% of clean
*P. sojae* sequences but 21% (17/81) of clean *P. infestans* sequences. Its
training set was restricted to CRNs carrying both LXLFLAK and HVLVXXP
[@midgley2024], so the *P. infestans* sequences it did not include are enriched
for non-canonical N-termini; this figure is a floor, not an estimate, and it is
not in tension with the 82–95% species holdouts, which tested canonical CRNs.

Twenty-six curated CRNs are missed by every model. Ten carry no LFLAK domain
and are invisible to an N-terminal model by construction; thirteen belong to a
single tandem subfamily at *PITG_047xx* whose LFLAK domain has diverged below
every threshold. The full-length models also return 0 hits on 2,000 shuffled
sequences, so neither scores on composition or length.

## Iterative recruitment does not improve the models

We tested whether rebuilding profiles from their own hits, and iterating until
a round finds nothing new, recovers more effectors. It does not, either when
the model library is built or when a genome is classified.

**Library building.** For an in-house RxLR library, motif-gated recruitment
converged after two rounds (652 → 707 members, 55 recruits) and left recall
unchanged on a 41,480-sequence cross-genus target: 4.3% against 4.2% for the
seeds alone at the zero-decoy operating point (18 bits), with identical
enrichment (10.3×). Recruiting from a four-species pool of 82,826 proteins
tripped the gate-rate floor (0.41) and gave a library with 3.7× lower
enrichment. Without the motif gate the library grew from 652 to 36,273 members
in 15 rounds without converging, by which point 43.8% of the pool was called
RxLR. Pfam PF16810 outperformed every in-house library (42 of 42 correct calls
at 12.5 bits, against 89 of 350), and no in-house RxLR library is shipped.

**Per-genome iteration.** Each shipped model was iterated to convergence in
three ways: rebuilding from the previous round's hits at E ≤ 10⁻¹⁰ with the
default guards, the same without guards, and rebuilding from every hit found
so far. The test used the 4,332-sequence benchmark and all 1,882,961
*P. sorghi* ORFs, with pass criteria fixed beforehand, and was run with a
stand-alone HMMER script distributed with the software so that it does not
depend on the `--iterate` implementation. With the default rebuild, WY gained
2 of 212 benchmark effectors (exact McNemar p = 0.50) and no other model gained
any. Rebuilding from every hit raised WY from 66 to 120 of 212, adding no decoys
and 4 background proteins, but the gain came from rebuilding on the benchmark
itself, the same circularity noted
for effectR's `hmm.search` above. A model iterated on the 129
*H. arabidopsidis* effectors (+20 within that set, p = 1.9 × 10⁻⁶) recovered 5
of 83 unseen *P. viticola* effectors, against 10 for the shipped model
(p = 0.125): the in-sample gain did not transfer. On *P. sorghi*, hits added by iteration carried independent
support (a signal peptide, an EffectorP call or a motif rule) in 6 of 36 cases
(16.7%), against 220 of 376 (58.5%) for single-pass hits (one-sided Fisher
p = 1.0 × 10⁻⁶). Rebuilding from every hit, PF16810 grew from 126 to 33,526
hits over 30 rounds without converging, and 2.2% of the added hits were
supported, close to the 1.5% of all ORFs. All reported runs are therefore
single-pass.

## 3.7 Application to eight genomes

Published effector counts are not comparable between studies. We therefore ran
eight genomes through one configuration, with the thresholds calibrated in
Sections 3.2, 3.3 and 3.6, and record the accession and input type for each
(Table 4, Supplementary Figure S5).

**Table 4.** Eight oomycete genomes under one pipeline and one calibrated
threshold per class. `CRN` is the class total; `CRN_nterm` is the
high-confidence subset at bit score 57.5 (Section 3.6). Proteome and ORF counts
are not directly comparable (Section 3.7.2). Accessions, `RXLR_LIKE` and
`RXLR_NOEER` counts are in Supplementary Table S1.

| species | input | sequences | secretome | RXLR | CRN | CRN_nterm | WY |
|---|---|---|---|---|---|---|---|
| *P. ramorum* NA1 | proteome | 15,506 | 1,392 | 329 | 42 | 21 | 328 |
| *P. sojae* P6497 | proteome | 26,489 | 1,966 | 371 | 162 | 56 | 445 |
| *P. agathidicida* NZFS3770 | ORFs | 237,993 | 6,185 | 212 | 49 | 14 | 221 |
| *P. capsici* LT1534 | ORFs | 339,835 | 8,429 | 289 | 189 | 79 | 287 |
| *P. ramorum* Pr-102 | ORFs | 351,658 | 8,377 | 392 | 59 | 24 | 397 |
| *P. melonis* | ORFs | 412,421 | 9,912 | 382 | 163 | 25 | 402 |
| *P. infestans* 1306 | ORFs | 1,523,490 | 30,665 | 653 | 351 | 191 | 584 |
| *P. sorghi* P6 | ORFs | 1,882,961 | 28,479 | 181 | 30 | 12 | 183 |

The secretome fraction declines monotonically with sequence count, from 9.0% at
15.5 K proteins to 1.5% at 1.88 M ORFs — the expected signature of dilution by
spurious six-frame reading frames (Supplementary Figure S2a).

WY counts track RxLR counts closely across all eight genomes (Pearson *r* =
0.97 on the values in Table 4), consistent with the WY fold being carried
within a substantial fraction of the RxLR repertoire rather than forming an
independent class. The two proteome-based genomes give WY:RXLR ratios of 1.20
(*P. sojae*) and 1.00 (*P. ramorum* NA1); the ORF-based genomes range from
0.89 (*P. infestans*) to 1.05 (*P. melonis*).

### 3.7.1 Recovery of a published catalogue, gene by gene

*P. infestans* has a published effector catalogue [@haas2009: 563 RxLR, 196
CRN]. On the *P. infestans* 1306 assembly, `CRN_nterm` returns 191 CRN
candidates against the published 196, and the full-length models 302 and 325
(Supplementary Table S2). Agreement of counts is not agreement of genes,
however, and the catalogue permits the stronger test. Searching the 196
published *P. infestans* CRN proteins directly (Section 3.6), the full-length
models recover 172 (PF20147, 87.8%) and 176 (`CRN_128_sharp`, 89.8%), and
`CRN_nterm` 129 (65.8%). The near-match of `CRN_nterm`'s count to the published
total is therefore partly coincidental: it misses a third of the catalogued
genes while calling a comparable number of others. We report the gene-level
figures as the evidence that the calibration transfers.

### 3.7.2 Published counts confound input type, assembly and search method

Comparing RxLR totals against the literature for the three species with
published figures (Table 3, Supplementary Figure S2):

**Table 3.** RxLR counts against published figures. Our thresholds, models and
configuration were identical throughout; the published counts were made with
their own search methods.

| species | accession | input | RxLR | published | difference |
|---|---|---|---|---|---|
| *P. sojae* P6497 | GCF_000149755.1 | proteome | 371 | 396 [@jiang2008] | −6.3% |
| *P. ramorum* NA1 | GCA_020800215.1 | proteome | 329 | 374 [@jiang2008]† | −12.0% |
| *P. capsici* LT1534 | GCA_000325885.1 | ORFs | 289 | 357 [@lamour2012] | −19.0% |
| *P. infestans* 1306 | Pinf1306_UCR1 | ORFs | 653 | 563 [@haas2009]‡ | +16.0% |
| *P. ramorum* Pr-102 | GCA_000149735.1 | ORFs | 392 | 374 [@jiang2008] | **+4.8%** |

† The published figure derives from the 2006 Pr-102 assembly; the NA1 row uses
the 2021 phased assembly of the same isolate, so the comparison spans both
input type and assembly version. ‡ The published count is for isolate T30-4.

Neither input type reproduces the published counts on its own. Both
proteome-based counts fall below the published figures (−6.3% and −12.0%), the
direction expected if gene annotation misses RxLR genes: the published counts
for these species come from six-frame searches of the genome, in which 327 of
755 RxLR-family genes were absent from the automated annotation [@jiang2008].
ORF-based counts fall on both sides (−19.0% to +16.0%). The closest match,
+4.8%, is the one comparison in which both counts come from six-frame
translations of the same assembly (*P. ramorum* Pr-102). Differences from
published counts therefore confound input type, assembly and search method,
and are not evidence about thresholds.

***P. ramorum* isolates the effect with the species held constant:** 392 RxLR
from six-frame ORF calling of the 2006 assembly against 329 from the annotated
proteome of the 2021 phased assembly, a 19% difference from input type and
assembly version alone.

*P. capsici* is the one species where ORF calling **under**-counts (−19%). The
likely cause is assembly fragmentation splitting loci below the 90-nt `getorf`
minimum, but we have not tested this and report it as an outlier rather than
explaining it.

**Recommendation.** Report the input type with every count, and compare counts
only within an input type. An annotated proteome gives a conservative catalogue
but inherits the annotation's omissions: both proteome counts here fall 6–12%
below published genome-wide scans, and 43% of the RxLR-family genes in one such
scan were absent from the gene models [@jiang2008]. Six-frame ORF calling
recovers effectors absent from gene models — notably CRNs (Section 3.1) — at
the cost of spurious reading frames (Section 3.7.4).

### 3.7.3 Runtime is dominated by third-party secretome prediction

Stage timings for *P. agathidicida* (237,993 ORFs) are representative: `getorf`
3 s, SignalP 5.0 44 min, TMHMM 2.0 36 min, EffectorP 3.0 83 s, classification
13 s. **97% of wall-clock time is signal-peptide and transmembrane prediction**,
both performed by third-party licensed software; classification is 0.3%. Total
runtimes were 82 min (*P. agathidicida*), 157 min (*P. melonis*) and 8.2 h
(*P. infestans*, 1.5 M ORFs) on eight threads.

### 3.7.4 Six-frame ORF calling produces pathological sequences

The *P. infestans* assembly yielded six ORFs of 221,000–230,000 aa, arising
where long runs of N translate to X, which is not a stop codon, so `getorf`
spans the gap. HMMER 3 aborts an entire search on any target over 100,000
residues rather than skipping it, so a single such sequence terminates
classification after the secretome stage has completed. EffectorHunt drops
sequences above this limit at ORF-remapping time and reports them.

---

# 4 Discussion

EffectorHunt's contribution is less a new detection algorithm than a change in
what is reported alongside a prediction. Four practices follow from the
results above and we suggest they generalise beyond this tool.

**Class detection should not be gated on secretome prediction.** The *P.
sorghi* CRN result — 29 of 30 candidates recovered against 1 — is not a
marginal difference.

**Sensitivity must be reported with its operating scale, and counts with their
input type.** The same models and configuration span 86% to 69% purely as a
function of database size; RxLR counts differ from published figures by
−19.0% to +16.0%, and annotated proteomes fall 6–12% short of genome-wide scans. A class count
quoted without a threshold, a database size and an input type cannot be
reproduced.

**For domain-defined families, leakage must be measured as reuse, not
homology.** Three holdout designs for our full-length CRN models failed, and a
homology-based leakage filter removed 98% of a published catalogue, because
every CRN is homologous to every other through the LFLAK domain. Excluding
instead only sequences reused in training (≥ 90% identity) left 186–272 clean
positives and gave a stable 87–88% recall across three species. The same
distinction applies to any effector family defined by a conserved domain. Current best practice for calling
a CRN "true" requires several orthogonal lines of evidence per protein
[@midgley2024]; a sequence-only sensitivity figure for this family was never
available to us.

**Profile iteration should be judged on held-out sequences.** Rebuilding the
WY profile from every hit it found on the benchmark raised its recall there
from 31% to 57%. A profile iterated in the same way on the *H. arabidopsidis*
effectors alone recovered 5 of 83 *P. viticola* effectors, which it never saw,
where the shipped model recovers 10. A gain measured on the sequences that
rebuilt a model is not evidence of sensitivity, which is why EffectorHunt
confines iteration to curated training data and ships frozen models.

**Limitations.** Class sensitivity is measured on curated RxLR sets from two
species and may not generalise across oomycetes. The WY model in particular is
species-dependent: it recovers 43.4% of *H. arabidopsidis* but 12.0% of
*P. viticola* RxLRs at the shipped threshold, although it was trained on neither (Section 3.5.2). The WY and CRN species
holdouts are upper bounds, since both domains are conserved within their
respective genera. The CRN N-terminal model covers the LFLAK region only.
Background false-positive rates are upper bounds throughout, since no
gold-standard non-effector set exists for oomycetes.

---

# Author contributions

[[ ]]

# Acknowledgements

[[ ]]

# Funding

[[ ]]

# Conflict of interest

None declared.

# Data availability

Source code, HMM models, motif registry, curated validation sets and the
complete benchmark are available at [[repository URL]] and archived at
[[Zenodo DOI]]. Public genome assemblies are listed with their accessions in
Table 3 and Supplementary Table S1; the two marked "local" there
(*P. agathidicida* NZFS3770 and *P. melonis*) are available from the
corresponding author on request. SignalP, TMHMM and EffectorP require separate
registration and are not redistributed.

---

# Figure legends

**Figure 1.** Graphical summary. EffectorHunt takes a genome assembly or
proteome from any oomycete and returns RxLR, CRN and WY candidates, plus any
user-defined motif class. Two design choices distinguish it: class models are
searched in parallel with the secretome rather than nested inside it, and every
shipped threshold is either calibrated against a held-out set or explicitly
marked uncalibrated.

**Figure 2.** Pipeline design. Loop 1 builds each in-house profile HMM once from curated seeds; sequences recruited from a pool are admitted only if they carry the class motif. Each model's threshold is calibrated on held-out species, decoys and background, or marked uncalibrated, and the model is frozen in the library. Loop 2 classifies each genome in three resumable, manifest-tracked stages using the frozen library, so changing a classification threshold re-runs only stage 3. Class models search all ORFs, not just the secretome; `--strict` restores the nested design.

**Figure 3.** Validation. (**a**) Sensitivity against background false-positive
rate for five tools on 4,332 sequences. Lines sweep EffectorO's and
EffectorP 3.0's own effector probabilities; hollow symbols mark each tool at
EffectorHunt's background rate (51/2,000), where they recover 35.4% and 16.5%.
EffectorHunt has no single score to sweep and is shown as a point.
Shuffled-decoy rates are not plotted because that control is invalid for the
two composition-based tools (Section 3.5.3). (**b**) Recall on held-out sets at the shipped thresholds. WY
and CRN thresholds were set by species holdouts whose recall decays with
threshold; PF16810 is shown at its Pfam gathering cutoff and relaxed,
demonstrating that a GA cutoff is not a sensitivity floor. (**c**) Class
sensitivity against database size, with models, thresholds and input sequences
held identical. (**d**) Difference from published RxLR counts by input type.

**Figure 4.** Benchmark statistics on 212 curated RxLR effectors, 2,000
background proteins and 2,120 decoys. (**a**) Recovery of each curated effector
across the four tools. Bars count the effectors recovered by exactly the
combination of tools marked below them, split by species; set sizes are at left.
Nine effectors are recovered by no tool. (**b**) Recall by species with Wilson
95% confidence intervals. Filled symbols, *H. arabidopsidis*, on whose
annotation the PF16810 and WY thresholds were set; open symbols, *P. viticola*,
which no EffectorHunt threshold or model saw. (**c**) Expected precision against
the fraction of effectors among the secreted proteins searched, computed from
each tool's measured recall and background false-positive rate. Bands are 95%
parametric-bootstrap intervals; symbols mark the benchmark's own composition.
Background rates are upper bounds, so these precisions are lower bounds.

**Supplementary Figure S1.** Class sensitivity against database size, identical
models and thresholds throughout.

**Supplementary Figure S2.** (**a**) Secretome as a percentage of input
sequences. (**b**) Difference from published RxLR counts by input type.

**Supplementary Figure S3.** Classification time for 4,332 sequences, mean ± SD of three runs.
effectR's regex and HMM stages run in a single invocation and are timed
together.

**Supplementary Figure S4.** Pairwise complementarity: curated effectors found
by one tool and missed by another.

**Supplementary Figure S5.** RxLR, CRN and WY candidate counts across eight
genomes under one pipeline and one calibrated threshold per class.

**Supplementary Figure S6.** Sensitivity before and after removing the 66
positives homologous to EffectorO's published 92-sequence positive training
set (phmmer, E ≤ 1 × 10⁻¹⁰). The ranking is unchanged. EffectorHunt, whose
training data contain none of these sequences, falls furthest because the
removed effectors are the canonical ones every method finds most easily.

**Supplementary Figure S7.** Why the RxLR window stays at 40 residues.
(**a**) Widening the cleavage-anchored window on the 4,332-sequence benchmark
raises curated recall from 53.3% to 59.0% and background false positives from
2.10% to 2.65%; composition-matched shuffled decoys remain at zero at every
width, confirming that an anchored RxLR is not a compositional artefact.
(**b**) The same widening on 1,882,961 *P. sorghi* ORFs adds 167 candidates
beyond the shipped RxLR family, of which **none** carries HMM
support, against 23.8% for the family itself. A window width cannot be
calibrated on a curated set.

**Supplementary Figure S8.** ROC-space comparison on the 212-effector
benchmark. Sensitivity on 212 curated RxLR effectors against false-positive
rate on 2,000 secreted background proteins; bars are Wilson 95% intervals.
(**a**) Each tool at its shipped setting, with curves sweeping EffectorO's and
EffectorP 3.0's own effector probabilities; below the lowest probability a tool
reports, no curve is drawn. (**b**) The low-background region enlarged. The
vertical line marks EffectorHunt's background rate (51/2,000), at which
EffectorO recovers 75/212 (35.4%) and EffectorP 3.0 35/212 (16.5%), against
155/212 (73.1%) for EffectorHunt. No tool lies in the shaded region, where it
would be both more sensitive than EffectorHunt and make fewer background calls.
Nine background proteins score exactly 0.5 in EffectorO and are not called by
it, so its curve passes 189/502 at that cutoff; Table 2 uses the tool's own
calls (493). Shuffled decoys are not used as negatives (main text, "The
shuffled-decoy control is invalid for composition-based classifiers").
EffectorHunt has no single score to sweep, so it is shown as a point and no
area under the curve is reported.

---

# Supplementary tables

**Supplementary Table S1a.** Assemblies and secretome prediction for the eight
genomes of Table 4. Rows are ordered by input type, then by sequence count.

| species | accession | input | sequences | secretome | EffectorP+ |
|---|---|---|---|---|---|
| *P. ramorum* NA1 | GCA_020800215.1 | proteome | 15,506 | 1,392 | 657 |
| *P. sojae* P6497 | GCF_000149755.1 | proteome | 26,489 | 1,966 | 1,023 |
| *P. agathidicida* NZFS3770 | local | ORFs | 237,993 | 6,185 | 2,325 |
| *P. capsici* LT1534 | GCA_000325885.1 | ORFs | 339,835 | 8,429 | 3,285 |
| *P. ramorum* Pr-102 | GCA_000149735.1 | ORFs | 351,658 | 8,377 | 2,987 |
| *P. melonis* | local | ORFs | 412,421 | 9,912 | 3,530 |
| *P. infestans* 1306 | Pinf1306_UCR1 | ORFs | 1,523,490 | 30,665 | 11,786 |
| *P. sorghi* P6 | GCA_026184515.1 | ORFs | 1,882,961 | 28,479 | 8,969 |

Assemblies marked "local" were supplied by the authors and are not deposited
under an accession at the time of writing. `GCA_003956735.1` (*P. ramorum*
Pr102_V2) was evaluated and excluded: NCBI flags it `is_atypical: genome length
too large`, consistent with uncollapsed haplotypes, which inflates every count.

**Supplementary Table S1b.** Full class breakdown for the same eight genomes,
in the same row order. `RXLR_LIKE` and `RXLR_NOEER` are motif-only classes with
no associated HMM; `CRN_nterm` is the calibrated high-confidence subset of
`CRN`.

| species | RXLR | RXLR_LIKE | RXLR_NOEER | CRN | CRN_nterm | WY |
|---|---|---|---|---|---|---|
| *P. ramorum* NA1 | 329 | 220 | 250 | 42 | 21 | 328 |
| *P. sojae* P6497 | 371 | 258 | 315 | 162 | 56 | 445 |
| *P. agathidicida* NZFS3770 | 212 | 132 | 270 | 49 | 14 | 221 |
| *P. capsici* LT1534 | 289 | 211 | 361 | 189 | 79 | 287 |
| *P. ramorum* Pr-102 | 392 | 221 | 353 | 59 | 24 | 397 |
| *P. melonis* | 382 | 241 | 439 | 163 | 25 | 402 |
| *P. infestans* 1306 | 653 | 434 | 974 | 351 | 191 | 584 |
| *P. sorghi* P6 | 181 | 136 | 481 | 30 | 12 | 183 |

**Supplementary Table S2.** Per-model CRN comparison on *P. infestans*
(Section 3.7.1).

| model | threshold basis | candidates (1306) | Haas genes recovered (T30-4) |
|---|---|---|---|
| `CRN_nterm` | bit ≥ 57.5; two species holdouts | 191 | 129/196 (65.8%) |
| `CRN_PF20147` | Pfam gathering cutoff | 302 | 172/196 (87.8%) |
| `CRN_128_sharp` | E ≤ 1e-5; 87.6% leakage-free recall (Section 3.6) | 325 | 176/196 (89.8%) |

Candidate counts are from the *P. infestans* 1306 assembly; gene recovery is
measured on the 196 catalogued T30-4 CRN proteins themselves. Count agreement
with the published total does not imply the same genes.

**Supplementary Table S3.** Architecture precision on *P. sorghi*: fraction of
CRN candidates carrying both LXLFLAK and HVLVXXP. Differences are within
sampling error at these counts.

| model (shipped threshold) | ORF hits | architecture-supported | precision |
|---|---|---|---|
| `CRN_nterm` (bit ≥ 57.5) | 14 | 6 | 43% |
| `CRN_PF20147` (GA) | 23 | 6 | 26% |
| `CRN_128_sharp` (E ≤ 1e-5) | 30 | 7 | 23% |

Architecture is scored with the shipped motif definitions (LXLFLAK within 100
residues of the N-terminus, and HVLVxxP anywhere); the strict HVLVxxP pattern
makes these floors on true architecture rather than estimates. Relaxing
`CRN_nterm` from 57.5 to 20 bits adds 12 ORF hits, none with the
architecture. Counts are regenerated by `scripts/crn_architecture.py`.

---

# References

::: {#refs}
:::

---

# Appendix: reference usage map

Where each citation is used, what claim it supports, and whether the figure it
supplies has been verified against the source. **Remove this appendix before
submission** — it is a working aid, not part of the manuscript.

| # | key | cited in | supports | verified? |
|---|---|---|---|---|
| 1 | @boutemy2011 | §1 ¶2 | WY fold is a three-helix bundle in the C-terminal effector domain; ~44% carriage among RxLRs | Checked: ~44% is an HMM estimate over *P. infestans*, *P. ramorum* and *P. sojae*; no longer used as validation |
| 2 | @haas2009 | §1 ¶2; §3.7.1; Table 3 | *P. infestans* 563 RxLR, 196 CRN | YES — web-verified |
| 3 | @schornack2010 | §1 ¶2 | CRN modular architecture, N-terminal translocation domain | YES — abstract confirmed |
| 4 | @sperschneider2022 | §1 ¶3; §2.1; Table 2 | EffectorP 3.0 as comparator | not checked (standard method citation) |
| 5 | @nur2021 | §1 ¶3; Table 2 | EffectorO as comparator, class-agnostic | not checked |
| 6 | @tabima2019 | §1 ¶3; §3.5.1; Table 2 | effectR as the only class-aware comparator | not checked; CRAN archival date 2025-06-13 web-verified |
| 7 | @jiang2008 | §3.7.2; Table 3 | *P. sojae* published RxLR count | YES — read from the PDF: final list 396 *P. sojae*, 374 *P. ramorum*; 385 was an intermediate Avh count |
| 8 | @tyler2006 | §3.7.2; Table 3 | *P. ramorum* ~282 RxLR | REMOVED — replaced by Jiang 2008 (374, same Pr-102 assembly) |
| 9 | @stam2013 | §3.7.2; Table 3 | *P. capsici* 357 RxLR | REPLACED by @lamour2012 (stam2013 is a CRN paper); verify 357 in Lamour |
| 10 | @midgley2024 | §3.6 (×2); §4 | *P. cinnamomi* CRN set; 85 species-labelled N-terminal training sequences; four-evidence standard for calling a CRN "true" | YES — web-verified, BMC Genomics 25:435 |
| 11 | @wood2020 | §3.2 | source motif table for WY training labels | not checked |
| 12 | @eddy2011 | §2.1 | HMMER 3 | not checked (standard) |
| 13 | @almagro2019 | §2.1 | SignalP 5.0 | not checked (standard) |
| 14 | @krogh2001 | §2.1 | TMHMM 2.0 | not checked (standard) |
| 15 | @rice2000 | §2.1 | EMBOSS `getorf` | not checked (standard) |
| 16 | @katoh2013 | — | MAFFT; **currently uncited in the text** — cite in §2 or drop | not checked |
| 17 | @mistry2021 | — | Pfam; **currently uncited** — should be cited where PF16810/PF20147 first appear (§3.3) | not checked |

## Claims made without a citation that may need one

| location | claim | status |
|---|---|---|
| §1 ¶4 | "*P. infestans* variously reported as 563, ~500, >450" | needs a citation for each variant, or soften to "reported inconsistently" |
| §1 ¶4 | "*P. parasitica* spans 165–358 across strains" | needs the source |
| §3.2 | "published WY carriage rate ~44%" | rescoped to three *Phytophthora* genomes; descriptive only |
| §3.7 | "~5–10% of an annotated oomycete proteome is predicted secreted" | needs a citation or should be dropped as a rule of thumb |
| §3.5.1 | effectR "archived from CRAN in June 2025" | CRAN package page; add as a URL footnote |
