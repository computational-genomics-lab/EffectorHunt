# Measured sensitivity on curated effector sets

Run with EffectorHunt 0.6.0 on two sets of published, curated RxLR effectors.
These are proteins that are RxLR effectors *by definition*, so anything the
pipeline fails to recover is a measured false negative — not an estimate.

**Why this matters more than benchmark agreement.** On *Peronosclerospora
sorghi* the pipeline found 432 RxLR candidates against a published 419. That
looked like validation. It isn't: both methods use motif-in-secretome logic and
therefore share the same blind spots, so agreement between them measures
consistency, not accuracy. The numbers below measure accuracy.

---

## Stage-by-stage losses

### HaRxL (Baxter et al., *H. arabidopsidis*) — 129 sequences

| stage | retained | lost | cumulative recall |
|---|---|---|---|
| input | 129 | — | 100% |
| SignalP 5.0 | 114 | **15 (12%)** | 88% |
| TM filter | 113 | 1 | 88% |
| EffectorP 3.0 | 103 | **10 (9%)** | 80% |
| RXLR_NOEER (motif) | 61 | — | 47% |
| WY (HMM) | 84 | — | 65% |
| **union RXLR ∪ RXLR_LIKE ∪ WY** | **110** | 19 | **85%** |
| never became a candidate at all | — | **11** | — |

### PvRXLR functional (*P. viticola*) — 83 sequences

| stage | retained | lost | cumulative recall |
|---|---|---|---|
| input | 83 | — | 100% |
| SignalP 5.0 | 73 | **10 (12%)** | 88% |
| TM filter | 73 | 0 | 88% |
| EffectorP 3.0 | 66 | **7 (10%)** | 80% |
| RXLR_NOEER (motif) | 49 | — | 59% |
| WY (HMM) | 18 | — | 22% |
| **union RXLR ∪ RXLR_LIKE ∪ WY** | **55** | 28 | **66%** |
| never became a candidate at all | — | **13** | — |

---

## Method comparison on 129 curated *H. arabidopsidis* RxLR effectors

Every sequence in this set is a published RxLR effector, so recovery is
sensitivity. All methods run on identical input.

| method | recovered | % |
|---|---|---|
| Pfam PF20147 (Crinkler) | 0 | 0% |
| **Pfam PF16810 (RXLR), GA threshold** | **2** | **1.6%** |
| WY model (built here) | 84 | 65% |
| EffectorP 3.0 | 103 | 80% |
| **EffectorHunt union (RXLR ∪ RXLR_LIKE ∪ WY)** | **115** | **89%** |

**Pfam's RxLR family recovers 2 of 129 known RxLR effectors.** It is not a
usable RxLR detector on its own, which is consistent with PF16810 having been
built from 18 seed sequences. The same model finds 1/59 WY-domain proteins in
*B. lactucae* and fires 9 times on the *P. sorghi* genome against 108 RXLR
calls from the motif engine.

This is the quantitative justification for building the WY model rather than
relying on Pfam, and for running motif and profile evidence in parallel rather
than nesting them.

Note on fairness: PF16810 is run at its own gathering threshold, which is how
Pfam intends it to be used and how most pipelines apply it. A relaxed E-value
would recover more at unknown cost in specificity.

### EffectorP and the class models are complementary, not redundant

|  | EffectorP + | EffectorP − | total |
|---|---|---|---|
| **class models +** | 98 | **17** | 115 |
| **class models −** | **5** | 9 | 14 |
| **total** | 103 | 26 | 129 |

* class models recover **17** curated effectors EffectorP misses
* EffectorP recovers **5** the class models miss
* **combined: 120/129 = 93%**, against 80% for EffectorP alone and 89% for the
  class models alone
* only **9 of 129** are invisible to both

This is the measured justification for running motif-independent effector
prediction and family-level profile/motif evidence as parallel, independent
lines rather than nesting one inside the other. Neither instrument subsumes the
other, and the union beats both.

---

## The WY model's recall depends on the scale you run it at

Measured with `scripts/calibrate_score.py` on 39 held-out *B. lactucae* WY=Y
sequences (never seen in training), 390 composition-matched shuffles of them,
and 2,000 WY-negative real proteins:

| score >= | recall (39 held-out) | decoy FP | bg FP | fires on % of 129 HaRxL |
|---|---|---|---|---|
| 17.5 | 92% | 0.0% | 1.5% | 71% |
| **25.0** | **90%** | **0.0%** | **0.9%** | **42%** |
| 37.5 | 69% | 0.0% | 0.2% | 19% |

Two independent lines converge on ~25 bits. It holds 90% recall on held-out
true positives, and it fires on 42% of curated RxLRs against a **published WY
carriage rate of ~44%** — a figure this calibration never saw. Below 25 bits
the carriage rate exceeds what the biology allows (71% at 17.5), which is
over-calling rather than recall.

**The number that must be quoted carefully.** `E<=1e-5` is not a fixed
stringency: HMMER scales it by database size, so it lands near 25 bits on a
3,419-sequence benchmark and near 37.5 bits on 1.9M ORFs. The same model and
the same config therefore run at **~90% recall on the benchmark and ~69% on a
genome**. The 92% figure quoted elsewhere in this document is a benchmark-scale
result. Genome-scale WY claims should use ~69%.

This is not a defect in the E-value — the multiple-testing correction is doing
its job, and it is why the *P. sorghi* run returned a plausible 173 WY hits
rather than the thousands a fixed bit score would have admitted. It is a
reason to state the operating scale beside any sensitivity figure.

---

## CRN

Two results, and the distinction between them matters:

* **`CRN_nterm`** — an N-terminal LFLAK-region model with **82-95% recall
  across two independent species holdouts**. Validated.
* **`128_CRN_model` / `pfam_128_CRN_model`** — the original full-length models.
  Sensitivity **uncharacterised**, and not characterisable from their own
  training data. Screens, not calibrated classifiers.

### CRN_nterm: a validated N-terminal model

Trained on 85 unique 50-residue N-terminal sequences from Midgley et al. 2024
(BMC Genomics 25:435, Supplementary Table 11) — all verified to carry both
LXLFLAK and HVLVXXP, and **labelled by species**. That last property is the
whole reason this model could be validated when the others could not.

At **score >= 57.5**:

| held-out species | n | recall | decoy FP | bg FP |
|---|---|---|---|---|
| *P. cinnamomi* | 20 (full-length) | **95%** (19/20) | 0.0% | 0.2% |
| *P. megakarya* | 17 (N-terminal) | **82%** (14/17) | 0.0% | 0.2% |

Both curves decay (100% -> 75% and 94% -> 82%), which the three failed holdout
designs below never did. Zero decoy hits at every threshold in both.

`M=49`, `eff_nseq 6.78` — the latter essentially identical to Pfam PF20147's
6.71, from independent data.

**Report 82-95% and name the held-out species.** Quoting 95% alone would be
misleading: the *P. megakarya* test was the *easier* one (50-mer query against
a 49-position model) and still scored lower, which means *P. megakarya* CRNs
are genuinely more divergent from the training set. 82% is the more
conservative and more informative number.

**Two bounds on the claim.** This measures generalisation to an unseen
*Phytophthora* species, not to a novel genus — the LFLAK domain is conserved
across the genus, so a species holdout is an upper bound. And it models the
**LFLAK region only**: the published table contains 50-residue sequence starts,
not whole proteins, so this is not a full-length CRN model.

**It does not improve detection, and should not be claimed to.** On *P. sorghi*
its 14 hits are a strict subset of both other CRN models (PF20147: 16;
`CRN_128_sharp`: 24). Ship it as a **high-confidence tier**, analogous to
`WY_STRICT` — the CRN calls that carry a validated recall figure — not as the
sensitive model.

### A methodological point: a small holdout validates, it does not calibrate

Recall was flat at 95% from score 17.5 to 57.5, because 20 test sequences
cannot discriminate across a 40-bit range. The threshold was therefore set from
architecture precision on a real genome instead:

| T | hits | architecture-supported | precision |
|---|---|---|---|
| 20 | 26 | 11 | 44% |
| 30 | 21 | 9 | 43% |
| 40 | 18 | 9 | 50% |
| 50 | 16 | 9 | 56% |
| **57.5** | **14** | **8** | **57%** |

Relaxing from 57.5 to 20 adds 12 hits but only 3 with CRN architecture — a 25%
precision increment, matching the poor marginal quality seen when relaxing
PF16810's threshold. Two independent measurements were needed: the holdout to
show the model works, the genome sweep to show where to cut. Conflating them
produced a threshold chosen on a saturated curve, which happened to be right
for a reason not yet established at the time.

### Independent containment within Pfam

**Corrected 2026-09-24.** An earlier version of this section claimed exact set
identity (16/16) between `CRN_nterm` at T=50 and PF20147 at its gathering
threshold. That was wrong: PF20147 returns **23** *P. sorghi* ORF hits, not 16.
The relationship is containment, not identity.

Re-measured on the *P. sorghi* P6 assembly (1,882,961 ORFs):

| model | threshold | ORF hits | relation |
|---|---|---|---|
| `CRN_nterm` | T >= 57.5 (shipped) | 14 | strict subset of PF20147 |
| `CRN_nterm` | T >= 50 | 16 | strict subset of PF20147 |
| `CRN_PF20147` | Pfam GA | 23 | strict subset of `CRN_128_sharp` |
| `CRN_128_sharp` | E <= 1e-5 | 30 | — |

The three models form a strict nested hierarchy. `CRN_nterm` finds nothing
PF20147 misses, and PF20147 finds nothing `CRN_128_sharp` misses.

The two models still share nothing by construction: `CRN_nterm` was built from
85 curated N-terminal 50-mers published by Midgley et al. 2024; PF20147 was
built by Pfam from 185 seed sequences; their thresholds were set by unrelated
criteria. Containment from independent data and independent calibration is
corroboration — but it is one-directional corroboration, and weaker than the
convergence originally claimed here.

Practical consequence for reporting: `CRN_nterm`'s calls are the
best-supported CRN candidates in the *P. sorghi* set, being endorsed by both
other models. Candidates that only `CRN_128_sharp` contributes rest on a
single uncalibrated model and should be reported as a separate, weaker tier.

(ORF hits exceed reported candidates — 14 against 12, 23 against 22 — because
the pipeline consolidates overlapping ORFs of one locus into one candidate.
The architecture-precision figures quoted elsewhere in this file were computed
against the earlier hit sets and have not been re-derived.)

This is also the clearest evidence that `CRN_nterm` is sound. It was validated
on 20 held-out *P. cinnamomi* proteins and 17 *P. megakarya* sequences; it then
independently reproduced Pfam's answer on a genome neither model was built
from.

### The original full-length models remain uncharacterised

Everything below concerns `128_CRN_model` and `pfam_128_CRN_model`, and records
why no honest sensitivity figure was obtainable for them.

### No independent positive set exists

The in-house models were built from a 482-sequence alignment
(`pfam_128_CRN.aln`) drawn from a broad multi-genome ORF sweep across ~97
assemblies. Every candidate external positive set tested was already inside it:

* **POOE** (curated oomycete effectors, 549 sequences): 52 headers mention CRN,
  but 29 are UniProt's *automatic* "Crinkler domain-containing protein"
  annotation — assigned because PF20147 matched them. Scoring PF20147 against
  sequences UniProt named via PF20147 is circular. Of the 23 remaining
  literature-derived CRNs, **21 had a training-set homologue at E<=1e-10.**
  Two survived: `A0A0W8D9Y8` (CRN8, *P. nicotianae*) and `D0N1Y0` (PITG_04742).
* **Schornack et al. 2010** functionally validated CRNs: CRN2 and CRN16 are
  both among the 21 contaminated. The functional set is inside the training
  data too.

### Three holdout designs, three failures — all for one reason

| design | result | why it failed |
|---|---|---|
| homology holdout (drop training seqs homologous to the test set) | 468/482 removed, 14 left, `eff_nseq` 3.14 | Every CRN is homologous to every other CRN through the LFLAK/DWL domain. That *is* the family definition, so the exclusion removes the family. |
| realign-and-rebuild | M 165 vs the original 653, `relE` 0.09 vs 0.52 | A MAFFT realignment of the same 482 does not reproduce the shipped model, so it characterises something else. |
| assembly holdout (drop one WGS accession group) | model comparable (M 409 vs 423), but **100% sensitivity at every threshold to 60 bits, zero decay** | CRNs are conserved across *Phytophthora*, so held-out sequences still have close relatives in the other ~96 assemblies. Held-out bit scores were 177-301 — near-duplicates. |

A genuine holdout decays: the WY model went 97% -> 26% across the same sweep.
A flat 100% is the signature of a failed partition, not a good model.

### What can be claimed

* **Both CRN models return 0 hits on 2,000 composition-matched shuffled
  sequences** (`128_CRN_model` and `CRN_PF20147`, E<=1e-5). Neither is matching
  on amino-acid composition or length, despite the in-house model's 653
  positions against Pfam's 106.
* Per-position information content is identical to Pfam's (`relent` 0.59 for
  both), so the length difference does not indicate a degenerate model.
* PF20147's provenance is public and checkable; the in-house models' is not
  independently verifiable beyond the recovered 482-sequence alignment.

### Architecture precision: the one metric that needs no positive set

Recall is unmeasurable here, but precision is not. CRN has a defined
architecture (SP -> LFLAK -> DWL -> HVLVxxP -> variable C-terminal domain), so
the fraction of a model's hits carrying that architecture is an independent
check requiring no external set. Measured on *P. sorghi* (1,882,961 ORFs,
E<=1e-5):

| model | hits | architecture-supported | precision |
|---|---|---|---|
| `CRN_PF20147` | 16 | 9 | 56% |
| `CRN_nterm` (N-terminal 150 aa rebuild) | 24 | 12 | 50% |
| `128_CRN_model` (shipped) | 24 | 11 | 46% |

**These are indistinguishable at n=16-24** — the spread is one or two
sequences. Do not report one model as more precise than another on this data.

Two things the table does support:

* The in-house models CONTAIN everything PF20147 finds and add more:
  PF20147 returns 23 ORF hits, `CRN_128_sharp` 30, so the excess is 7, not the
  "8 more than 16" stated in an earlier version of this file (which wrongly
  put PF20147 at 16). The marginal hits are largely unsupported by motif
  evidence, which is worth stating when reporting CRN counts; the exact
  architecture-supported fraction has not been re-derived since the counts
  were corrected.
* `CRN_nterm` and `128_CRN_model` share 23 of 24 hits. Truncating the model
  from 653 to 141 positions changed one hit in each direction, so the shipped
  model's length is not causing spurious matches — the variable C-terminus
  contributes almost nothing to what it detects. **This was tested as a
  candidate improvement and rejected on the evidence.**

Caveat: "architecture-supported" depends on the LFLAK and HVLVxxP regexes,
which will miss divergent instances. An unsupported hit is not proven false.

### Recommended framing

Report CRN as a **screen** producing candidates for manual inspection, not as a
calibrated classifier with a sensitivity figure. WY and RXLR carry the
quantitative claims. Any CRN sensitivity number derived from the data currently
available would be measuring training-set redundancy.

### Provenance note

The 482-sequence training alignment was nearly lost: a January 2025 clustering
run reused the name `clustered_CRN` and overwrote the September 2024 training
FASTA with a 17,783-sequence file. Only `pfam_128_CRN.aln` survived, because it
had a different name. The recovered set is preserved as
`validation/crn/crn_training_482.faa` and must not be overwritten.

---

## Head-to-head with negative controls

Full protocol and caveats in `BENCHMARK_PROTOCOL.md`. Identical input for all
tools: 129 curated effectors + 1,290 composition-matched shuffles + 2,000 real
secreted oomycete proteins called motif-negative.

| tool | sensitivity | decoy FP | background FP | precision* | runtime |
|---|---|---|---|---|---|
| EffectorP 3.0 | 88% | 88.4% | 35.8% | 14% | 63 s |
| **EffectorHunt classes** | **80%** | **0.0%** | **2.9%** | **64%** | 159 s |

\* treating background as negatives; both figures are upper bounds because the
background labels are weak.

**12.6x fewer background false positives at 91% of the sensitivity.** Union of
both tools: 122/129 = 95%, against 88% for the better single tool — 8 effectors
found only by the class models, 19 only by EffectorP.

Two caveats carried from the protocol: the shuffled-decoy column is not a valid
test of EffectorP (its features are order-invariant, so shuffles are invisible
to it by construction), and the background set is labelled for motif classes
rather than effector activity, which penalises the broader tool.

---

## Cross-check against the curators' own confidence tiers

> **Updated 2026-09-28.** The tables below come from an earlier EffectorHunt
> configuration (110/129 recovered). For the calls reported in the manuscript
> (Table 2: RxLR family plus WY, clean WY model, 102/129;
> `scripts/tier_crosscheck_212.py`): tier 1 24/25 (96%, HaRxL19 missed),
> tier 2 51/68, tier 3 27/36; w/Y-annotated 51/60 (85%), none 51/69 (74%).
> The figures below are kept for history only.

The Baxter/Tyler curated spreadsheet carries a per-gene `classification` (the
annotation jamboree confidence tier) and w/Y-motif annotations. All 129 FASTA
sequences matched the table (`scripts/baxter_crosscheck.py`).

| curator tier | n | recovered | recall |
|---|---|---|---|
| **1 (highest confidence)** | 25 | **25** | **100%** |
| 2 | 68 | 54 | 79% |
| 3 | 36 | 31 | 86% |
| **all** | **129** | **110** | **85%** |

**Not one tier-1 effector was missed.** The 19 misses are 14 tier-2 and 5
tier-3.

| curated annotation | n | recovered | recall |
|---|---|---|---|
| **has w/Y motif** | 60 | 56 | **93%** |
| no w/Y motif | 69 | 54 | 78% |

This is the important one. From the assembly notes for this set:

> "the number of genes with good RXLR HMMs in the final set is 92 ... the
>  remaining 36 are included, despite modest HMM scores, because they have
>  WYL motifs"  — B. Tyler

The curators needed the WY motif to justify 28% of their own set. The WY model
built here recovers the WY-annotated population at 93%, i.e. it reproduces the
curators' manual reasoning automatically. It also sets a ceiling for RxLR-only
methods on this set: 92/128 = 72%.

### Leads from the two commented misses

* `HaRxL134` (tier 2, "good HMM; no WYL") — curator reports a good RxLR HMM
  score; neither our RxLR motif nor WY fired. A true RxLR-detection miss.
* `HaRxL136` (tier 3, "weak HMM; 2+ W motifs") — curator-annotated with two or
  more W motifs that the WY model did not detect. The best single test case for
  improving that model.

### Why the 19 were missed

| cause | n |
|---|---|
| SignalP 5 rejects (SP prob 0.03–0.37; SignalP 3 called them secreted in 2008) | 8 |
| secreted, but no motif and no WY fired | 8 |
| secreted, EffectorP-negative, no motif/WY | 3 |

**42% SignalP, 58% detection.** Three of the detection failures
(`HaRxL44`, `HaRxL45`, `HaRxL89`) carry `R.LR` between residues 40 and 100 past
the cleavage site — real motifs outside the canonical window.

### Window width: measured, and rejected as a default

`RXLR_W100` uses a 100-residue window instead of 40, everything else identical.

| | 40 aa window | 100 aa window | relative gain |
|---|---|---|---|
| curated set (all true positives) | 61 | 69 | **1.13x** |
| *P. sorghi* genome | 481 | 648 | **1.35x** |

On a set where every sequence is a known effector the wider window gains 13%.
On the genome it gains 35%. Had the extra genome candidates been as enriched in
real effectors as the base set, the expected count would be ~543, not 648 — so
roughly **100 of the 167 additional candidates (~60%) are noise**.

Recall on the curated set rises 85% -> 88%. That is not worth a 35% inflation
of the genome-scale candidate list. **Default stays at 40 residues**;
`RXLR_W100` is retained as a sensitivity analysis to report alongside, not
instead.

### Is the WY model over-calling? Measured, and the answer is "partly"

Direct comparison against the curators' own w/Y annotation on the 129 curated
sequences, at the default E<=1e-5:

|  | curator: WY | curator: none |
|---|---|---|
| WY model: hit | 49 | 35 |
| WY model: no hit | 11 | 34 |

Sensitivity 49/60 = 82%. Agreement when we call WY: 49/84 = 58%. So 35 calls
have no curator support — an **upper bound** on over-calling, since the 2008
w-motif column was compiled manually and is certainly incomplete.

E-value sweep against the same annotation (`scripts/wy_evalue_sweep.sh`):

| E-value | recall (of 60) | also hit (of 69) | precision | F1 |
|---|---|---|---|---|
| 1e-2 | 91% | 68% | 54% | 0.68 |
| **1e-5 (default)** | **83%** | **50%** | **59%** | **0.69** |
| 1e-10 | 38% | 2% | 92% | 0.54 |
| 1e-15 | 16% | 0% | 100% | 0.27 |

There is **no clean knee** — sensitivity and unannotated hits fall together.
1e-5 maximises F1. But the enrichment ratio shifts sharply: 11:1
curator-annotated at 1e-10 versus 1.4:1 at 1e-5, so the strong hits are
overwhelmingly supported and the marginal ones are not.

**Resolution: report two tiers.** `WY` (E<=1e-5, sensitive) and `WY_STRICT`
(E<=1e-10, conservative), same model. Neither threshold is defensible as the
single right answer while the reference annotation is known to be incomplete.

Supporting concern that motivated this check: on *P. infestans* the pipeline
reports 469–501 WY ORFs, whereas the literature rate (~44% of 563 annotated
RxLRs carry the WY fold) predicts ~250 WY-containing effectors. Some excess is
expected — six-frame ORF redundancy, plus genuine WY proteins that lack RxLR —
but roughly 2x warrants the conservative tier being available.

### SignalP: a version difference, not absent signal peptides

The 19 missed sequences carry 2008 SignalP NN scores of 0.46–0.81 and HMM
scores of 0.62–1.00 — SignalP 3 called them secreted with confidence, and
SignalP 5 does not. The "SignalP loses 12%" figure above is therefore at least
partly a tool-version effect rather than evidence that these proteins lack
signal peptides.

---

## Findings

**1. The WY model outperforms RxLR motif detection on RxLR effectors.**
On HaRxL, WY recovers 84/129 while the RxLR motif recovers 61/129. A model
built from scratch, trained on unrelated data, beats the canonical motif
approach on the canonical positive set. On *P. viticola* WY recovers only
18/83 — so WY-rich and WY-poor RxLR repertoires both exist, and the two
instruments are complementary rather than redundant. **Report the union.**

**2. SignalP is the hard ceiling: 12% of known RxLR effectors get no signal
peptide call.** These are not marginal calls — SP probabilities are 0.003–0.09,
i.e. SignalP is confident. `--sp-min-prob 0.3` rescues 7 of 129 and 1 of 83,
so it is not a fix. A sequence with no SP cannot enter the secretome, cannot
reach EffectorP, and cannot anchor the RxLR motif; only an HMM hit can rescue
it. On HaRxL, WY rescued 7 of the 15 SP-negative sequences. On *P. viticola*
it rescued none of 10.

**3. EffectorP 3.0 rejects known, functionally validated effectors** — 10 of
113 secreted HaRxL sequences and 7 of 73 *P. viticola* ones. Verified not to be
a pipeline artefact: `PvRXLR71/73/78` have clean signal peptides
(SP probability 0.77/0.95/0.97, cleavage sites `FQA-AG`, `IAA-QH`, `AKA-EP`),
the pipeline's SignalP values match standalone SignalP exactly, and they were
discarded at the EffectorP step. If maximum recall matters more than
precision, `--no-effectorp` reports the whole secretome instead.

**4. No pipeline bug was found.** Pipeline SignalP output is byte-identical to
standalone SignalP on the same sequences.

**5. EffectorP has zero influence on class calls — demonstrated, not assumed.**
Re-running *P. sorghi* stage 2 with `--no-effectorp` (whole secretome treated
as effectors) and re-classifying gives **identical counts for every class**:

| class | with EffectorP | with `--no-effectorp` |
|---|---|---|
| CRN | 30 | 30 |
| RXLR | 108 | 108 |
| RXLR_LIKE | 136 | 136 |
| RXLR_NOEER | 481 | 481 |
| WY | 173 | 173 |
| EFFECTOR | 8,969 | 28,479 (= the secretome) |

The HMM and motif classes never consult EffectorP; it defines only the
`EFFECTOR` class. In the standard run, 97% of CRN, 47% of WY and 56% of
RXLR_NOEER candidates are reported *without* EffectorP support. EffectorP and
the class models operate as independent lines of evidence.

Caveat when reading a `--no-effectorp` run: the `EffectorP+` column becomes a
duplicate of `secreted` and is not comparable across the two runs, and
`EFFECTOR` is the secretome size rather than an effector count.

---

## Implications for reported counts

* Genome-scale sensitivity is **below** these figures. These are curated
  proteins with intact N-termini; six-frame ORFs are frequently truncated, so
  motif detection anchored to a cleavage site fares worse.
* The *P. sorghi* figure of 481 RxLR candidates is therefore a **floor**, not
  an estimate.
* Quote sensitivity as measured — 85% (*H. arabidopsidis*) and 66%
  (*P. viticola*) for the union — and attribute the losses to SignalP (12%)
  and EffectorP (9–10%). That is a stronger methods statement than agreement
  with a published count.

## Reproducing

```bash
for F in HaRxL_baxter134 PvRXLR_functional_83; do
  python3 -m effectorhunt predict -i ~/validation/$F.faa -o /tmp/val_$F \
      -c config/config.aryabhatt.yaml -t 4 \
      --classes EFFECTORS RXLR RXLR_NOEER RXLR_LIKE WY -v 2>&1 | grep -E 'stage [123]:'
done
```

Note: `HaRxL_baxter134.faa` contains 129 sequences, not 134.
