# Findings

Consolidated index of every empirical result in this project, with a pointer to
where the evidence lives. Written because the findings had scattered across
four documents, YAML comments and one per-genome file, and were becoming hard
to retrieve.

Ordered by how load-bearing each is for the manuscript.

---

## 1. Topology: class models must not be nested inside the secretome

**All 38 CRN candidates in *P. sorghi* fall outside the predicted secretome.**
A nested, secretome-first pipeline recovers 1 of them; 0 at a 100-aa minimum
length. This is the single largest behavioural difference between EffectorHunt
and conventional pipelines.

→ `FINDINGS_PsorP6.md`, manuscript 3.1

## 2. Sensitivity depends on the size of the database searched

Identical models and configuration:

| database | class sensitivity |
|---|---|
| 129 sequences | 89% |
| 3,419 sequences | 80% |
| 1,882,961 ORFs (`-Z`) | **66%** |

HMMER multiplies the per-sequence p-value by database size, so a fixed E-value
is progressively stricter as the database grows. **Benchmark-scale sensitivity
does not transfer to genome scale.** Bit-score thresholds (`--min-score`) are
independent of database size; E-values are not.

→ `BENCHMARK_PROTOCOL.md`, manuscript 3.4

## 3. Input type, not threshold choice, explains disagreement with published counts

*Rewritten 2026-11-02 from the 0.8.0 rerun (`$EH_FINAL/eh_rerun_20261030`,
commit 372713e); supersedes the 0.6.0 table, which compared against a
superseded *P. sojae* figure (374) and Tyler 2006 for *P. ramorum* (~282).
Manuscript Section 3.7, BMC Tables 4-6.*

**ORF counts track published genome-wide scans; proteome counts track the
annotation.** On the same assembly, six-frame ORFs give more RxLRs than the
annotated proteome in all 7 paired genomes (1.11-4.08x). Same isolate, two
annotations: *P. ramorum* Pr-102 gives 166 (2006 JGI models) and 329 (2021
annotation) as proteomes, but 392 and 383 as ORFs.

| genome | ORFs | proteome | published | ORF diff | proteome diff |
|---|---|---|---|---|---|
| *P. sojae* P6497 | 412 | 371 | 396 (Jiang 2008) | +4.0% | -6.3% |
| *P. ramorum* Pr-102 v1 (2006) | 392 | 166 | 374 (Jiang 2008) | +4.8% | -55.6% |
| *P. ramorum* Pr-102 v3 (2021) | 383 | 329 | 374 (counted on v1) | +2.4% | -12.0% |
| *P. infestans* 1306 | 653 | 160 | 563 (Haas 2009, strain T30-4) | +16.0% | -71.6% |
| *P. capsici* LT1534 v11 | 289 | - | 357 (Lamour 2012) | -19.0% | - |

*P. capsici*: Lamour's 357 is an ORF + motif rule (RXLR at residues 30-60,
SignalP > 0.9). Our comparable `RXLR_NOEER` gives 361; `RXLR` keeps 212 of
those and adds 77 HMM-only calls (289). The 149 excluded sit at background for
EffectorP (32% vs 39% of secreted ORFs) and carry WY in 0%. Across all 10 ORF
runs: excluded motif-only candidates 22-42% EffectorP, 0-4% WY; HMM-only calls
WY 26-74% (5-14x all candidates). Evidence table: manuscript S1b;
`scripts/rxlr_decompose_all.py`.

Assembly matters only when one is fragmented: *P. agathidicida* 3770 v2
(37 Mb, 3,689 scaffolds) gives 49 CRNs, the chromosome-level assembly 228.

Secretome fraction: 1.5-2.6% for ORF sets, 3.6-9.0% for annotated proteomes;
ORF sets are diluted by spurious frames, which the class models tolerate.

**Rule: use six-frame ORFs for counts; report input type and assembly with
every count. A proteome count measures the annotation as much as the genome.**

## 4. Shuffled decoys are an invalid control for composition-based classifiers

EffectorP 3.0 returns **byte-identical probabilities** for a protein and its
shuffles. EffectorO averages per-residue physicochemical values over the
sequence (`get_average_features`), which shuffling cannot change — its decoy
rate (93.0%) equals its sensitivity (93%) to within one sequence.

Both are structurally incapable of scoring a shuffle differently from its
parent. The control is valid only for motif- and profile-based methods.

→ `BENCHMARK_PROTOCOL.md`, manuscript 3.5.3

## 5. An uncalibrated profile threshold admits shuffled decoys

effectR's HMM stage runs at `score >= 0` — no significance threshold. On this
benchmark it returned a composition-matched shuffled decoy
(`shuffled_420_HaRxL41_rep10`, E = 3.3e-3) as an RxLR candidate. EffectorHunt's
class models returned 0 of 1,290 decoys.

→ manuscript 3.5.1

## 6. Benchmark leakage is substantial but does not explain tool ranking

**65 of 129 curated positives (50%)** have a homologue in EffectorO's published
92-sequence training set at E ≤ 1e-10, including matches by name (`HaRxL96`,
`ATR5`, `RXLR3`).

Removing them drops **all three tools by 5-8 points** and does not change the
ranking. The removed sequences are the canonical effectors every method finds
easily. Measurable only for EffectorO because it publishes its training data;
EffectorP's contamination is unknown.

→ `BENCHMARK_PROTOCOL.md`, manuscript 3.5.4

## 7. WY: a validated model where no Pfam family exists

At bit score 25: **90% recall** on 39 held-out *B. lactucae* WY sequences,
0.0% on shuffled decoys, 0.9% background. Fires on **42% of curated RxLRs**
against a published carriage rate of ~44% — an independent check the
calibration never saw. Below 25 the carriage rate reaches 71%, above what the
biology allows.

Recovers 415 sequences on *P. sojae* against PF16810's 112.

→ `VALIDATION.md`, manuscript 3.2

## 8. CRN: three failed holdouts, then one that worked

Every candidate CRN positive set is already inside the full-length models'
training data: **21/23** literature-derived CRNs and **20/20** functionally
characterised *P. cinnamomi* CRNs had a training homologue at E ≤ 1e-10.

Three holdout designs failed:

| design | outcome | why |
|---|---|---|
| homology holdout | 468/482 removed, `eff_nseq` 3.14 | every CRN is homologous to every other through LFLAK |
| realign-and-rebuild | M 165 vs 653, `relE` 0.09 | MAFFT does not reproduce the original model |
| assembly holdout | flat 100% to 60 bits | held-out sequences have relatives in the other 96 assemblies |

`CRN_nterm`, trained on 85 species-labelled motif-verified N-terminal
sequences, succeeded: **95% (*P. cinnamomi*, n=20) and 82% (*P. megakarya*,
n=17)** at score ≥ 57.5, both curves decaying.

→ `VALIDATION.md`, manuscript 3.6

## 9. The calibrated CRN model reproduces a published catalogue

*P. infestans*: `CRN_nterm` returns **191** candidates against Haas *et al.*'s
**196** (−2.6%). Uncalibrated models give 302 and 325 (+54%, +66%).

And on *P. sorghi*, every sequence `CRN_nterm` returns is also returned by
PF20147 at its gathering threshold — 14 of PF20147's 23 ORF hits at the
shipped T>=57.5, 16 of 23 at T=50. **Containment**, not set identity: an
earlier version of this note claimed the two returned the same 16, which was
wrong because PF20147 returns 23. Corroboration from independent training data
and unrelated calibration criteria, in one direction.

→ manuscript 3.6, 3.7.1

## 10. A Pfam GA cutoff is not a floor, and an E-value is not a relaxation

PF16810 at its GA (26.9 bits) finds **2/129** curated RxLRs. At 12.5 bits it
finds **30/129**. The long-standing "PF16810 is blind to RxLRs" result is a
threshold artefact.

But switching GA → `E<=1e-5` changed **nothing** (85 TP before and after),
because E≤1e-5 is ~28 bits at benchmark scale and ~37.5 bits at 1.9M ORFs —
both *stricter* than the GA it replaced. Only a bit score holds a chosen
stringency across database sizes.

→ `config/models.yaml` (RXLR block), manuscript 3.5

## 11. Architecture precision as a metric needing no positive set

Fraction of CRN hits carrying both LXLFLAK and HVLVXXP, on *P. sorghi*:

| model | hits | supported | precision |
|---|---|---|---|
| `CRN_PF20147` | 16 | 9 | 56% |
| `CRN_nterm` | 24* | 12 | 50% |
| `128_CRN_model` | 24 | 11 | 46% |

\* at score 20; 14 at the shipped 57.5.

Indistinguishable at these sample sizes. What the data does support: the
in-house models' 8 hits beyond PF20147 include only 2 architecture-supported
ones, so the extra recall is largely unsupported.

→ `VALIDATION.md`

## 12. The motif engine contributes independently

**21 of 116** motif-satisfying sequences on the benchmark, and **426 of 1,291**
on *P. infestans*, were recovered by motif evidence alone — no class HMM, no
EffectorP.

→ manuscript 3.5.6

## 13. Complementarity, not superiority

Union of EffectorHunt, EffectorP, EffectorO and effectR: **126/129 = 98%**,
against 93% for the best single tool. Only `HaRxL83`, `HaRxL84` and `HaRxL86`
are invisible to every method.

→ `BENCHMARK_PROTOCOL.md`, manuscript 3.5.2

---

## Operational findings

* **HMMER aborts on targets >100,000 aa.** Six ORFs of 221-230 kaa in the
  *P. infestans* assembly (long N-runs translating to X, no stop codon) killed
  a run after 8 hours of SignalP and TMHMM. Now dropped at remap time with 5
  regression tests. → `tests/test_oversized_orfs.py`
* **TMHMM 2.0 leaks scratch directories** into the working directory, one per
  chunk. ~200 accumulated before being noticed. Now run in a scratch dir and
  cleaned. → `effectorhunt/predictors.py`
* **The CRN training alignment was nearly lost** — a 2025 clustering run reused
  the name `clustered_CRN` and overwrote the September 2024 file. Only
  `pfam_128_CRN.aln` survived, because it had a different name. Recovered to
  `data/validation/crn/crn_training_482.faa`.
* **Config that does not load is invisible to unit tests.** 106 tests passed
  against a `models.yaml` PyYAML refused to parse. → `tests/test_shipped_config.py`
* **A small holdout validates but cannot calibrate.** WY recall was flat at 95%
  from 17.5 to 57.5 bits on 20 sequences; the threshold had to be set from
  architecture precision on a genome instead. Two measurements, two questions.
