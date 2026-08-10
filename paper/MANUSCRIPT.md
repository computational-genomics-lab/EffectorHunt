# EffectorHunt: staged, independently validated prediction of oomycete effector classes from genome assemblies

**Draft — Application Note, *Bioinformatics Advances* (OUP/ISCB)**

> DRAFT STATUS. Placeholders are marked `[[ ]]`. Three results are pending and
> marked `[[PENDING]]`; see `paper/CHECKLIST.md`. Every number below traces to
> `VALIDATION.md` or `BENCHMARK_PROTOCOL.md` in the repository.

---

## Authors

`[[Deepu Das]]`^1^, `[[co-authors]]`^1^, `[[PI name]]`^1,\*^

^1^ `[[Department, Institution, City, Country]]`

\* Corresponding author: `[[email]]`

---

## Abstract

**Motivation.** Oomycete plant pathogens deploy cytoplasmic effectors whose
classes — RxLR, Crinkler (CRN) and the WY fold — are defined by different kinds
of evidence: short sequence motifs, a modular domain architecture, and a
sequence-divergent structural fold. Existing tools either predict effectors
generically without resolving class, or apply class models inside a
secretome-first pipeline that discards effectors lacking a detectable signal
peptide. Published class counts are frequently reported without a stated
detection threshold or any held-out validation, making them difficult to
compare between studies.

**Results.** EffectorHunt is a three-stage, resumable pipeline that predicts a
secretome, applies EffectorP 3.0, and independently classifies RxLR, CRN, WY
and user-defined motif classes. Class models are searched in parallel with the
secretome rather than nested inside it: on *Phytophthora sorghi* all 38 CRN
candidates fall outside the predicted secretome, so a nested design recovers
one. Every shipped threshold is either measured against a held-out set or
explicitly marked uncalibrated. A WY-domain HMM built here recovers 90% of
held-out *Bremia lactucae* WY sequences and fires on 42% of curated RxLRs,
against a published carriage rate of ~44%. A CRN N-terminal model validated on
two species holdouts (82–95% recall) returns, on an unseen genome, exactly the
same 16 candidates as Pfam PF20147 at its gathering threshold, from entirely
independent training data. Against 129 curated *Hyaloperonospora arabidopsidis*
RxLRs with composition-matched and biological negatives, EffectorHunt recovers
81% against 55% for effectR — the only other class-aware tool — and produces
8.5- to 12.6-fold fewer background false positives than EffectorO and
EffectorP 3.0 while classifying 56-fold faster than EffectorP. All tools are
complementary, together recovering 98%. We further show that shuffled-decoy
controls are invalid for composition-based effector predictors, that 50% of a
standard curated benchmark is homologous to one comparator's published training
data, and that an uncalibrated profile threshold admits composition-matched
shuffled decoys as effector candidates.

**Availability.** `[[https://github.com/USER/EffectorHunt]]`, archived at
`[[Zenodo DOI]]`, under `[[MIT]]`. Python 3.8+.

**Contact.** `[[email]]`

**Supplementary information.** Available at *Bioinformatics Advances* online.

---

## 1 Introduction

Oomycetes cause some of the most damaging plant diseases on record, and their
virulence depends on effector proteins delivered into host cells. Two
cytoplasmic effector families dominate the literature. RxLR effectors carry an
N-terminal RxLR motif, frequently followed by a dEER motif, and roughly 44% of
annotated RxLRs additionally contain one or more copies of the WY fold — a
three-helix bundle in the C-terminal effector domain (Boutemy *et al.*, 2011).
Crinkler (CRN) effectors have a modular architecture: a conserved N-terminal
LxLFLAK domain, a DWL domain terminating in HVLVxxP, and a variable C-terminal
effector domain (Haas *et al.*, 2009; Schornack *et al.*, 2010).

These three classes are recognised by fundamentally different evidence, and
this has consequences that current tooling handles inconsistently.

First, **class membership and effector likelihood are separate questions.**
EffectorP 3.0 (Sperschneider and Dodds, 2022) predicts whether a protein is an
effector; it does not assign class, and its features are composition-based.
EffectorO (Nur *et al.*, 2021) is likewise class-agnostic. effectR (Tabima and
Grünwald, 2019) performs motif and HMM searches for RxLR and CRN. None
delivers a class assignment with an independently validated detection
threshold.

Second, **secretome-first pipelines lose CRN effectors.** The canonical
workflow — ORF calling, signal peptide prediction, transmembrane filtering,
effector prediction, then class assignment — discards any candidate without a
predicted signal peptide before class models are applied. Because CRN effectors
are frequently annotated from ORFs whose N-terminus is truncated or falls in a
different reading frame, this is not a minor loss (Section 3.1).

Third, **detection thresholds are widely reported without justification.** HMM
E-value cutoffs are inherited from Pfam or chosen conventionally, and — as we
show in Section 3.4 — an E-value is not a fixed stringency: it scales with the
size of the searched database, so the same configuration is substantially
stricter on a 1.9-million-ORF genome than on a benchmark file. Sensitivity
figures quoted without the operating scale are not comparable between studies.

EffectorHunt addresses these three points directly. It separates class
detection from effector prediction, searches class models in parallel with
rather than inside the secretome, and ships no threshold that has not either
been measured against a held-out set or explicitly flagged as uncalibrated.

---

## 2 Implementation

### 2.1 Three resumable stages

EffectorHunt runs as three stages, each with a manifest recording the
parameters its output depends on:

1. **Secretome** — `getorf` (EMBOSS) ORF calling, SignalP 5.0/6.0 or Phobius
   signal-peptide prediction, TMHMM 2.0 or DeepTMHMM transmembrane filtering.
2. **Effectors** — EffectorP 3.0.
3. **Classify** — profile HMM search (HMMER3) and regular-expression motif
   matching for RxLR, CRN, WY and user-defined classes.

Because each stage records the parameters affecting its output, changing a
classification threshold re-runs only stage 3, while changing the
signal-peptide tool correctly invalidates all three. Chunk-level resume with
completeness verification allows interrupted runs to continue — relevant for
genome-scale ORF sets on shared infrastructure.

### 2.2 Parallel rather than nested topology

Class HMMs are searched against the complete ORF set, not against the
EffectorP-positive subset. Each candidate carries provenance columns recording
which evidence supported it: HMM only, motif only, or both. Nested behaviour
remains available via `--strict` for comparability with published pipelines.

### 2.3 A user-definable motif engine

Motifs are declared in YAML with a pattern, an anchor (`n_term`, `cleavage`,
`c_term`, `anywhere`, or `after:<motif>`), a positional window, and an optional
class assignment. Class rules combine motifs with `require_all`, `require_any`,
`forbid`, `require_sp` and `require_hmm`. New effector classes can be added
without modifying code. The shipped registry defines eleven motifs and rules
for CRN, RXLR, RXLR_LIKE, RXLR_NOEER and RXLR_W100.

### 2.4 Database-size-independent thresholds

Both E-value (`-E`, optionally with `-Z`) and bit-score (`-T`) thresholds are
supported. Bit scores are independent of database size and therefore transfer
between a benchmark file and a whole genome; E-values do not (Section 3.4).
Model thresholds are declared per model in `models.yaml` alongside the
calibration data supporting them.

---

## 3 Results

### 3.1 The parallel topology recovers CRN effectors a nested design discards

On the *P. sorghi* P6 assembly (GCA_026184515.1; 1,882,961 ORFs), all 38
CRN candidates fall outside the predicted secretome. A nested, secretome-first
topology recovers one of these — zero at a 100-aa minimum length. This is the
single largest behavioural difference between EffectorHunt and conventional
pipelines and the primary justification for the parallel design.

### 3.2 A validated WY-domain model

No Pfam family exists for the oomycete WY fold. We built a WY HMM from the
Wood *et al.* (2020) motif table, holding out all *B. lactucae* sequences.

At a bit score of 25:

| measure | value |
|---|---|
| recall, 39 held-out *B. lactucae* WY sequences | **90%** |
| composition-matched shuffled decoys | 0.0% |
| WY-negative background proteins | 0.9% |
| fraction of 129 curated RxLRs called WY | **42%** |

The last row is an independent check the calibration never saw: the published
WY carriage rate among RxLR effectors is approximately 44%. At looser
thresholds the carriage rate rises to 71%, exceeding what the biology permits —
evidence of over-calling rather than recall. On *P. sojae* the model recovers
415 sequences against Pfam PF16810's 112.

### 3.3 Curated-set recovery and tiered agreement

Against 129 curated *H. arabidopsidis* RxLR effectors with the curators' own
confidence annotations, EffectorHunt recovers 25/25 (100%) of tier-1
sequences. Recovery is 93% for WY-annotated versus 78% for non-annotated
sequences. PF16810 alone recovers 2/129 at its gathering threshold — a
threshold artefact rather than model blindness: relaxed to 12.5 bits the same
model recovers 30/129 (Section 3.5).

### 3.4 Sensitivity depends on the size of the database searched

Identical class models applied to identical sequences recover:

| database size | class sensitivity |
|---|---|
| 129 sequences | 89% |
| 3,419 sequences | 80% |
| 1,882,961 ORFs (`-Z`) | **66%** |

Nothing changes but the number of sequences searched: HMMER multiplies the
per-sequence p-value by the database size, so a fixed E-value is progressively
stricter as the database grows. Benchmark-scale sensitivity figures therefore
do not transfer to genome-scale application. **We report 66% as the
genome-scale figure and recommend that class sensitivity always be quoted with
its operating scale.**

### 3.5 Benchmark against effectR, EffectorP 3.0 and EffectorO

All tools were run on one identical file of 3,419 sequences: 129 curated
*H. arabidopsidis* RxLR effectors, 1,290 composition-matched shuffles of those,
and 2,000 real secreted oomycete proteins negative for every motif class.

| tool | class-aware | sensitivity | decoy FP | background FP | precision\* | runtime† |
|---|---|---|---|---|---|---|
| EffectorO | no | 93% (120/129) | 93.0% | 24.6% | 20% | 2.4 s |
| EffectorP 3.0 | no | 88% (114/129) | 88.4% | 35.8% | 14% | 63 s |
| **EffectorHunt** | **yes** | **81% (105/129)** | **0.0%** | 2.9% | **64%** | **1.1 s** |
| effectR (regex+HMM) | yes | 55% (71/129) | 0.1% | 1.2% | 74% | 5.2 s |
| effectR (regex only) | yes | 31% (40/129) | 0.0% | 0.8% | 71% | 0.4 s |

\* background treated as negatives; an upper bound for all tools.
† classification only; see 3.5.4.

#### 3.5.1 Against the only other class-aware tool

EffectorP and EffectorO predict whether a protein is an effector; neither
assigns a class. **effectR is the only comparator that answers the same
question as EffectorHunt**, and is therefore the primary comparison.

EffectorHunt recovers **81% against effectR's 55%** (regex+HMM) and **31%**
(regex alone), with an equal or lower decoy rate. Pairwise, EffectorHunt
recovers 39 curated effectors effectR's full pipeline misses; effectR recovers
5 that EffectorHunt misses.

The gap is partly structural and partly a threshold effect.

**Structural.** effectR's RxLR pattern is
`^\w{10,40}\w{1,96}R\wLR\w{1,40}eer` — RxLR *and* a dEER within 40 residues,
both mandatory. It cannot report an RxLR lacking dEER. That population is
substantial: EffectorHunt assigns 481 sequences to `RXLR_NOEER` in *P. sorghi*
against 181 to `RXLR`. Separating the classes makes the distinction visible
rather than silently excluding it.

**Threshold.** effectR's HMM stage runs at `score >= 0` — every sequence
scoring above zero bits is reported, with no significance threshold applied.
The consequence is directly observable on this benchmark: effectR's HMM stage
returns a **composition-matched shuffled decoy** (`shuffled_420_HaRxL41_rep10`,
E = 3.3e-3) as an RxLR candidate. EffectorHunt's class models return 0 of 1,290
decoys. This is a like-for-like demonstration, in the field's standard
class-aware tool, of the failure mode that calibrated thresholds prevent.

Two points of fairness. effectR is more *specific* than EffectorHunt on the
background set (0.8-1.2% versus 2.9%); the two occupy different operating
points, and effectR's is the more conservative. And effectR was designed for
exploratory analysis of a single secretome, not for benchmark comparison: its
`hmm.search` builds a profile **from the regex hits in the input it is given**,
so 41 of its 97 hits were recruited by a model derived from the test set
itself. That makes its HMM sensitivity non-comparable to a fixed curated model,
and we report the regex-only row alongside it for that reason.

We note also that effectR was archived from CRAN on 2025-06-13 and must now be
installed from source.

#### 3.5.2 Against class-agnostic effector predictors

EffectorHunt's class models produce **8.5-fold fewer background false positives
than EffectorO and 12.6-fold fewer than EffectorP**, at 87% and 92% of their
respective sensitivities, with the shortest classification time of any tool
tested. All five are **complementary**: their union recovers 126/129 (98%)
against 93% for the best single tool, and only `HaRxL83`, `HaRxL84` and
`HaRxL86` are invisible to every method.

#### 3.5.3 The shuffled-decoy control is invalid for composition-based classifiers

EffectorP 3.0 returns byte-identical probabilities for a protein and its
shuffled copies. EffectorO's features are per-residue physicochemical values
(hydropathy, hydrophobicity, solvent exposure, disorder, bulkiness, interface
propensity) averaged over the sequence, which shuffling cannot change; its
decoy rate (93.0%) accordingly equals its sensitivity (93%) to within one
sequence.

Both tools are therefore **structurally incapable** of scoring a shuffled
sequence differently from its parent. Their high decoy rates measure the
inapplicability of the control, not a defect in the tools. The column is
meaningful only for profile- and motif-based methods, whose signal shuffling
destroys — and EffectorHunt's 0.0% demonstrates exactly that. **We recommend
that shuffled-decoy controls not be reported for composition-based effector
predictors.**

Note this applies only to EffectorP and EffectorO. effectR and EffectorHunt are
motif- and profile-based, so shuffling destroys their signal and the control is
valid for both — which is what makes their 0.0% and 0.1% meaningful.

#### 3.5.4 Benchmark leakage is substantial, but does not explain the ranking

EffectorO distributes its training data, allowing contamination to be measured
directly. **65 of our 129 curated positives (50%) have a homologue in
EffectorO's 92-sequence positive training set at E ≤ 1×10⁻¹⁰**, including
sequences matching by name (`HaRxL96`, `ATR5`, `RXLR3`).

Repeating the comparison on the 64 positives with no such homologue:

| tool | sensitivity (leakage-free, n=64) | change |
|---|---|---|
| EffectorO | 88% (56/64) | −5 pts |
| EffectorP 3.0 | 81% (52/64) | −7 pts |
| EffectorHunt classes | 73% (47/64) | −8 pts |

**All three fall by comparable amounts and the ranking is unchanged.** We had
expected EffectorO to fall disproportionately; it did not. The removed
sequences are the canonical, heavily studied effectors that every method
recovers easily, so excluding them raises difficulty for all tools rather than
correcting an advantage held by one. Leakage is present and should be reported,
but it does not account for the sensitivity differences observed.

Two points follow. First, the leakage-free figures are the more conservative
and we recommend them for comparison. Second, and importantly, **this analysis
was only possible for EffectorO because it publishes its training data.**
EffectorP 3.0 does not, so the equivalent contamination is unmeasurable and may
be of similar or greater magnitude. No claim is made that EffectorO is more
contaminated than its competitors — only that it is the one tool for which the
question can be answered. This asymmetry is itself an argument for distributing
training data alongside trained models.

#### 3.5.5 Runtime

Only the classification stage is directly comparable between the three tools.
Both figures are reported, because reporting either alone would mislead.

**Like-for-like: classification of the same 3,419 protein sequences.**

| | EffectorHunt | EffectorP 3.0 | EffectorO | effectR |
|---|---|---|---|---|
| classification | **1.1 s** | 63 s | 2.4 s | 5.2 s |

All receive identical input and return per-sequence calls; EffectorHunt's class
models perform only HMM search and regular-expression matching. On that basis
EffectorHunt classifies **56-fold faster than EffectorP 3.0**, twice as fast as
EffectorO and five times as fast as effectR. The comparison does not extend to
the `EFFECTORS` class, which is EffectorP's own verdict and therefore requires
EffectorP to have run. effectR's figure includes a MAFFT alignment and
`hmmbuild`, since it constructs its profile at run time.

**Not comparable: end-to-end cost, which EffectorHunt alone incurs.**

| input | total | secretome share |
|---|---|---|
| benchmark, 3,419 proteins (no ORF calling) | 159 s | ~99% |
| *P. agathidicida*, 237,993 ORFs | 82 min | 97% |
| *P. infestans*, 1,523,490 ORFs | 8.2 h | >97% |

EffectorP and EffectorO take protein sequences and predict nothing else, so
they have no equivalent figure. EffectorHunt additionally calls ORFs, predicts
signal peptides and filters transmembrane helices — and **that third-party
secretome prediction, not classification, accounts for ~97% of wall-clock time
at every scale tested** (Section 3.7.2). A user supplying a predicted proteome
rather than a genome assembly, or selecting `--sp-tool none`, avoids most of
it; the manifest system also means a re-run under revised models re-executes
only classification (105 s on 1.88M ORFs).

Quoting the 1.1 s alone would misrepresent the cost of applying the tool to a
genome. Quoting the end-to-end figure alone would attribute to EffectorHunt the
runtime of SignalP and TMHMM.

#### 3.5.6 Contribution of the motif engine

Of 116 sequences satisfying a motif class rule on this benchmark, **21 were
recovered by motif evidence alone** — found by neither any class HMM nor
EffectorP. Motif rules are therefore not redundant with the profile models,
and the provenance columns allow these to be identified and treated separately
where a user requires HMM support.

### 3.6 A CRN model with a measured threshold, and an honest negative result

The CRN family resists conventional validation. Every candidate CRN positive
set we tested was already homologous to our full-length models' training data:
21 of 23 literature-derived CRNs, and 20 of 20 functionally characterised
*P. cinnamomi* CRNs, had a training homologue at E ≤ 1×10⁻¹⁰. Three holdout
designs failed — homology holdout removes the family itself, since every CRN is
homologous to every other through the LFLAK domain; realign-and-rebuild does
not reproduce the original model; and an assembly holdout returned a flat 100%
across all thresholds, measuring redundancy rather than recall.

We therefore trained a new N-terminal model on 85 unique, motif-verified,
**species-labelled** sequences (Midgley *et al.*, 2024), which permits
leave-one-species-out validation. At a bit score of 57.5:

| held-out species | n | recall | decoy FP | background FP |
|---|---|---|---|---|
| *P. cinnamomi* | 20 | **95%** | 0.0% | 0.2% |
| *P. megakarya* | 17 | **82%** | 0.0% | 0.2% |

Both curves decay, unlike the failed designs. We report 82–95% and name the
held-out species; the *P. megakarya* test was the easier of the two yet scored
lower, so 82% is the more conservative figure.

**This model does not improve CRN detection and we do not claim that it does.**
On *P. sorghi* its 14 candidates are a strict subset of both other CRN models.
Its value is corroborative: at a bit score of 50 it returns **exactly the same
16 candidates as PF20147** at PF20147's gathering threshold — an exact set
identity from entirely independent training sequences and an unrelated
calibration criterion. Those 16 are the best-supported CRN calls in the
assembly. The full-length in-house models' sensitivity remains
**uncharacterised**, and they are reported as screens.

### 3.7 Application to four oomycete genomes

All four were run under one configuration, with EffectorP 3.0 enabled and
SignalP 5.0 / TMHMM 2.0 for the secretome.

| genome | ORFs | secretome | (% of ORFs) | EffectorP+ | RXLR | RXLR_LIKE | RXLR_NOEER | CRN | WY |
|---|---|---|---|---|---|---|---|---|---|
| *P. agathidicida* NZFS3770 | 237,993 | 6,185 | 2.60% | 2,325 | 212 | 132 | 270 | 49 | 206 |
| *P. melonis* | 412,421 | 9,912 | 2.40% | 3,530 | 382 | 241 | 439 | 163 | 383 |
| *P. infestans* 1306 | 1,523,490 | 30,665 | 2.01% | 11,786 | 653 | 434 | 974 | 351 | 527 |
| *P. sorghi* P6 | 1,882,961 | 28,479 | 1.51% | 8,969 | 181 | 136 | 481 | 30 | 173 |

The secretome fraction **declines monotonically as ORF count rises**, from
2.60% at 238K ORFs to 1.51% at 1.88M. This is the expected signature of
dilution by spurious six-frame ORFs: a more fragmented assembly yields more
short, frame-shifted reading frames, which have no signal peptide and enlarge
the denominator without adding to the secretome. It is a reason to report
secretome size in absolute terms as well as as a fraction, and supports the
warning EffectorHunt emits above ~1M ORFs.

#### 3.7.1 A calibrated threshold reproduces a published catalogue

*P. infestans* has a published effector catalogue (Haas *et al.*, 2009: 563
RxLR, 196 CRN), allowing external comparison:

| model | *P. infestans* CRN candidates | vs. published 196 |
|---|---|---|
| `CRN_128_sharp` (uncalibrated) | 325 | +66% |
| `CRN_PF20147` (Pfam GA) | 302 | +54% |
| **`CRN_nterm` (calibrated, Section 3.6)** | **191** | **−2.6%** |

The only CRN model with a threshold set by measured holdout lands within 3% of
an independently derived catalogue, while the uncalibrated models overshoot by
half to two-thirds. Combined with the exact set identity between `CRN_nterm`
and PF20147 on *P. sorghi* (Section 3.6), this is the strongest available
evidence that the calibration transfers to genomes it was not derived from.

Our RxLR class total (653) exceeds the published 563 by 16%. Section 3.7.3
shows this is an input-type effect, not a threshold effect.

`CRN_nterm` counts also track known biology across species — 12, 14 and 25
candidates in *P. sorghi*, *P. agathidicida* and *P. melonis* against 191 in
*P. infestans*, consistent with the CRN family's documented expansion in the
latter.

#### 3.7.2 Six species, one pipeline

Published effector counts are not comparable between studies: the same
*P. infestans* genome is variously reported as 563, "~500" and ">450" purely
from threshold and secretome-prediction choices, and *P. parasitica* spans
165-358 across strains. We therefore ran six species through one configuration,
with the thresholds calibrated in Sections 3.2, 3.3 and 3.6, and record the
assembly accession and input type for each.

| species | accession | input | sequences | secretome | RXLR | RXLR_NOEER | CRN | CRN_nterm | WY |
|---|---|---|---|---|---|---|---|---|---|
| *P. sojae* P6497 | GCF_000149755.1 | proteome | 26,489 | 1,966 | 371 | 315 | 162 | 56 | 428 |
| *P. ramorum* NA1 | GCA_020800215.1 | proteome | 15,506 | 1,392 | 329 | 250 | 42 | 21 | 322 |
| *P. capsici* LT1534 | GCA_000325885.1 | ORFs | 339,835 | 8,429 | 289 | 361 | 189 | 79 | 273 |
| *P. ramorum* Pr-102 | GCA_000149735.1 | ORFs | 351,658 | 8,377 | 392 | 353 | 59 | 24 | 378 |
| *P. infestans* 1306 | Pinf1306_UCR1 | ORFs | 1,523,490 | 30,665 | 653 | 974 | 351 | 191 | 527 |
| *P. sorghi* P6 | GCA_026184515.1 | ORFs | 1,882,961 | 28,479 | 181 | 481 | 30 | 12 | 173 |

#### 3.7.3 Input type, not threshold choice, explains disagreement with published counts

Comparing RXLR totals against the literature for the three species with
published figures:

| species | input | RXLR | published | difference |
|---|---|---|---|---|
| *P. sojae* | **proteome** | 371 | 374 (Jiang *et al.* 2008) | **−0.8%** |
| *P. infestans* | ORFs | 653 | 563 (Haas *et al.* 2009) | +16% |
| *P. ramorum* | ORFs | 392 | ~282 (Tyler *et al.* 2006) | +39% |

**The single proteome-based comparison agrees with the published count to
within 1%; the ORF-based comparisons do not.** Thresholds, models and
configuration were identical across all three.

*P. ramorum* isolates this directly, with the species held constant: 392 RXLR
from six-frame ORF calling of the 2006 assembly against 329 from the annotated
proteome of the 2021 phased assembly — a 19% difference attributable to input
type and assembly version alone.

The secretome fraction shows the same effect and explains the mechanism:

| input | secretome, % of sequences |
|---|---|
| proteomes (n=2) | 7.4%, 9.0% |
| ORF sets (n=4) | 1.5% - 2.5% |

Approximately 5-10% of an annotated oomycete proteome is predicted secreted.
The proteome runs fall in that range; the ORF runs are diluted roughly
three-fold by short, frame-shifted reading frames that carry no signal peptide.
Those spurious frames enlarge the denominator, and fragment genuine loci across
frames, inflating class counts.

**Recommendation.** Where an annotated proteome exists, use it: counts are then
directly comparable to gene-model-based literature. Six-frame ORF calling
remains necessary for unannotated assemblies and recovers effectors absent from
gene models — notably CRNs (Section 3.1) — but its counts are not comparable to
proteome-derived figures and should not be reported as though they were.

#### 3.7.4 Runtime is dominated by third-party secretome prediction

Stage timings for *P. agathidicida* (237,993 ORFs) are representative:

| stage | time | share |
|---|---|---|
| getorf | 3 s | <0.1% |
| SignalP 5.0 | 44 min | 54% |
| TMHMM 2.0 | 36 min | 44% |
| EffectorP 3.0 | 83 s | 2% |
| **classification** | **13 s** | **0.3%** |

**97% of wall-clock time is signal peptide and transmembrane prediction**, both
performed by third-party licensed software. Classification — the work
EffectorHunt itself performs — is 0.3%. Total runtimes were 82 min
(*P. agathidicida*), 157 min (*P. melonis*) and 8.2 h (*P. infestans*,
1.5M ORFs), on 8 threads.

Because stages are independently manifested, re-classifying *P. sorghi*'s
1.88M ORFs under a revised model registry took **105 s** by reusing cached
stage 1 and 2 output, rather than repeating ~11 h of secretome prediction.

#### 3.7.5 Six-frame ORF calling produces pathological sequences

The *P. infestans* assembly yielded six ORFs of 221,000–230,000 aa. These arise
where long runs of `N` translate to `X`, which is not a stop codon, so `getorf`
spans the gap. They are assembly artefacts, not proteins.

They matter operationally: HMMER3 aborts an entire search on any target over
100,000 residues rather than skipping it, so a single such sequence terminates
classification after the secretome stage has already completed. EffectorHunt
therefore drops sequences above this limit at ORF-remapping time and reports
them. Users applying six-frame ORF calling to fragmented assemblies should
expect these; the tool also warns when ORF counts exceed ~1M, where false
discovery becomes dominated by spurious frames.

---

## 4 Discussion

EffectorHunt's contribution is less a new detection algorithm than a change in
what is reported alongside a prediction. Three practices follow from the
results above and we suggest they generalise beyond this tool.

**Class detection should not be gated on secretome prediction.** The *P.
sorghi* CRN result (38 versus 1) is not a marginal difference.

**Sensitivity must be reported with its operating scale.** The same models and
configuration span 89% to 66% purely as a function of database size. A class
count quoted without a threshold and a database size cannot be reproduced.

**A negative validation result is worth reporting.** Our full-length CRN models
cannot be validated with available data, and we say so rather than quoting a
figure derived from training-set redundancy. The field's current best practice
for calling a CRN "true" requires several orthogonal lines of evidence per
protein (Midgley *et al.*, 2024); a sequence-only sensitivity figure for this
family was never available to us.

Limitations. Class sensitivity is measured on curated RxLR sets from two
species and may not generalise across oomycetes. The WY and CRN species
holdouts are upper bounds, since both domains are conserved within their
respective genera. The CRN N-terminal model covers the LFLAK region only.
Background false-positive rates are upper bounds throughout, since no
gold-standard non-effector set exists for oomycetes.

---

## Availability and implementation

Source code, model registry, motif registry and full validation protocols:
`[[URL]]`. Archived release: `[[Zenodo DOI]]`. Licence: `[[MIT]]`.
Prerequisites requiring separate registration (SignalP, TMHMM, EffectorP) are
documented in `PREREQUISITES.md`.

## Acknowledgements

`[[ ]]`

## Funding

`[[ ]]`

## Conflict of interest

None declared.

## References

`[[Format per journal. Cited above: Boutemy et al. 2011; Haas et al. 2009;
Midgley et al. 2024 (BMC Genomics 25:435); Nur et al. 2021; Schornack et al.
2010; Sperschneider and Dodds 2022; Tabima and Grünwald 2019; Wood et al.
2020.]]`
