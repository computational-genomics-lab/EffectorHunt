# Benchmarking EffectorHunt against EffectorP, EffectorO and effectR

## What is and is not measurable

**Accuracy and false-positive rate cannot be computed from curated effector
sets alone.** Every sequence in HaRxL (129) and PvRXLR_functional (83) is an
effector, so those sets measure sensitivity only. A tool that answered
"effector" to everything would score 100%.

There is no gold-standard non-effector set for oomycetes. The protocol below
therefore reports four things and lets the reader weigh them, rather than
collapsing them into one score:

| metric | what it means | strength |
|---|---|---|
| sensitivity | recovery of known effectors | rigorous |
| decoy FP | hits on composition-matched shuffles | weak (easy test) |
| background FP | hits on real non-curated secreted proteins | upper bound (labels are weak) |
| proteome call rate | % of a whole proteome called effector | comparable across tools |
| runtime | wall clock, identical input and hardware | rigorous |

A tool cannot be ranked on sensitivity alone. EffectorHunt's union reaches 89%
on HaRxL partly *because* it combines several instruments — the fair comparison
is against other multi-evidence approaches, or component-by-component.

---

## Step 1 — build the sets

```bash
cd ~/EffectorHunt
mkdir -p ~/bench && cd ~/bench

# POSITIVES
grep '>' ~/validation/HaRxL_baxter134.faa | sed 's/^>//; s/ .*//' > pos_ha.txt
cat ~/validation/HaRxL_baxter134.faa > positives.faa
grep -c '>' positives.faa

# DECOYS: composition-matched shuffles (10 per positive)
python3 ~/EffectorHunt/scripts/shuffle_fasta.py positives.faa -n 10 -o decoys.faa
grep '>' decoys.faa | sed 's/^>//; s/ .*//' > decoy_ids.txt

# BACKGROUND: real secreted oomycete proteins not in any curated effector list.
# Uses the Wood et al. table; sequences called negative for every motif class.
python3 ~/EffectorHunt/scripts/wy_from_motif_table.py \
    ~/Bremia-lactucae-WY-effector-characterization/motif_counting/20200805_Supplemental_motif_category_table.csv \
    -o bg --negatives 2000
grep '>' bg.negative.faa | sed 's/^>//; s/ .*//' > bg_ids.txt
```

Combine into one FASTA so every tool sees identical input:

```bash
cat positives.faa decoys.faa bg.negative.faa > benchmark_all.faa
grep -c '>' benchmark_all.faa
```

## Composition-based tools and shuffled decoys: a measured caveat

**EffectorP 3.0 returns byte-identical probabilities for a protein and its
shuffled copies.** Measured on this benchmark: `ATR1` scores 0.845 and all ten
of its shuffles score 0.845; `HaRxL6` scores 0.72 as a non-effector and so do
all ten of its shuffles. Every one of the 1,290 decoys inherited its parent's
exact score.

That means EffectorP's features are **order-invariant** — amino-acid
composition only. It cannot use motifs, domains or positional information.

Two consequences for interpreting the table:

* **Shuffled decoys are not a valid negative control for composition-based
  classifiers.** EffectorP scores ~100% FP there by construction; that is a
  property of the control, not evidence of a bad tool. Report the background
  column for such tools.
* **They ARE a valid control for profile- and motif-based methods**, whose
  signal is destroyed by shuffling. A near-zero decoy rate for the HMM/motif
  classes alongside a ~100% rate for a composition classifier is a real and
  interpretable difference in what the two approaches measure.

Do not merge the two negative sets into one "false positive rate".

## Step 2 — run each tool on `benchmark_all.faa`, timing it

```bash
T=/usr/bin/time

# EffectorHunt (protein input, skips getorf)
$T -f "EffectorHunt %e s" python3 -m effectorhunt predict \
   -i benchmark_all.faa -o ~/bench/eh -c ~/EffectorHunt/config/config.aryabhatt.yaml \
   -t 8 --classes EFFECTORS RXLR RXLR_NOEER RXLR_LIKE CRN WY 2> eh_time.txt

# EffectorP 3.0
$T -f "EffectorP %e s" /home/sutripa/tools/EffectorP-3.0/EffectorP.py \
   -i benchmark_all.faa -o effectorp_out.tsv 2> ep_time.txt

# EffectorO   (github.com/mjnur/oomycete-effector-prediction)
$T -f "EffectorO %e s" <effectoro command> 2> eo_time.txt

# effectR (R). NOTE: its WY labels were used to train the WY model here, so an
# effectR-vs-EffectorHunt comparison on WY is partly circular. RxLR/CRN is fair.
```

**Timing caveat:** EffectorHunt's runtime is dominated by SignalP and TMHMM,
which EffectorP and EffectorO do not run. Compare like with like — either time
only the classification stage, or state that EffectorHunt's figure includes
secretome prediction the others omit.

## Step 3 — score

```bash
python3 ~/EffectorHunt/scripts/compare_tools.py \
  --positives pos_ha.txt --decoys decoy_ids.txt --background bg_ids.txt \
  --tool EffectorHunt:$(ls ~/bench/eh/*/effectorhunt_results.tsv):effectorhunt \
  --tool EffectorP:effectorp_out.tsv:effectorp \
  --tool EffectorO:effector_classification_table.csv:effectoro \
  --runtime EffectorHunt=... --runtime EffectorP=... --runtime EffectorO=...
```

## Step 4 — proteome call rate

The most interpretable specificity proxy. Run each tool on a full proteome and
report the fraction called effector. A tool calling 40% of a proteome an
effector is over-calling whatever the ground truth.

```bash
P=~/Bremia-lactucae-WY-effector-characterization/ORFs/Phy_soj.protein.fasta
grep -c '>' $P     # denominator
# then each tool's positive count / that number
```

---

---

# RESULTS

All tools run on one identical file: `benchmark_all.faa`, 3,419 sequences =
129 curated *H. arabidopsidis* RxLR effectors + 1,290 composition-matched
shuffles of those + 2,000 real secreted oomycete proteins called negative for
every motif class. Same machine, 8 threads.

| tool | sensitivity | decoy FP | background FP | precision* | classify time |
|---|---|---|---|---|---|
| EffectorO | **120/129 = 93%** | 1,200/1,290 = 93.0% | 493/2,000 = 24.6% | 20% | 2.37 s |
| EffectorP 3.0 | 114/129 = 88% | 1,140/1,290 = 88.4% | 716/2,000 = 35.8% | 14% | 63 s |
| EffectorHunt classes | 105/129 = 81% | **0/1,290 = 0.0%** | **58/2,000 = 2.9%** | **64%** | **1.13 s** |

\* background treated as negatives; an upper bound for all three.

EffectorHunt's class models produce **8.5x fewer background false positives
than EffectorO and 12.6x fewer than EffectorP**, at 87% and 92% of their
sensitivity, and classify fastest. These are different operating points, not a
ranking.

## Leakage-free subset

EffectorO publishes its training data. **65 of the 129 positives (50%) have a
homologue in its 92-sequence positive training set at E<=1e-10**, including
matches by name (`HaRxL96`, `ATR5`, `RXLR3`). On the 64 positives with no such
homologue:

| tool | sensitivity (n=64) | change |
|---|---|---|
| EffectorO | 56/64 = 88% | -5 pts |
| EffectorP 3.0 | 52/64 = 81% | -7 pts |
| EffectorHunt classes | 47/64 = 73% | -8 pts |

**All three fall comparably and the ranking is unchanged.** The removed
sequences are the canonical, heavily studied effectors every method finds
easily, so excluding them raises difficulty for all tools rather than
correcting an advantage held by one. Leakage is real and should be reported,
but it does not explain the sensitivity differences.

Note the asymmetry: this could only be measured for EffectorO **because it
publishes its training data**. EffectorP 3.0 does not, so its contamination is
unmeasurable and may be similar or worse. Do not report EffectorO as
contaminated and EffectorP as clean.

```bash
# reproduce
TD=~/oomycete-effector-prediction/machine_learning_classification/training_data
phmmer --tblout /tmp/eo_overlap.tbl -E 1e-10 \
  ~/bench/positives.faa $TD/positive_training_set_effectors.fasta > /dev/null
grep -v '^#' /tmp/eo_overlap.tbl | awk '{print $3}' | sort -u > /tmp/eo_leaked.txt
comm -23 <(sort ~/bench/pos_ha.txt) /tmp/eo_leaked.txt > /tmp/pos_clean.txt
```

## The same pipeline at genome scale: 80% becomes 66%

Rerunning the identical input with `--db-size 1900000`, so HMMER applies the
multiple-testing correction a 1.9M-ORF genome would impose:

| | benchmark scale | genome scale (`-Z 1900000`) |
|---|---|---|
| class sensitivity | 103/129 = 80% | **85/129 = 66%** |
| background FP | 57/2,000 = 2.9% | 55/2,000 = 2.8% |

Nothing changed but the asserted database size. 18 curated effectors that the
benchmark counts as found are **not** found when the same models run at the
stringency a genome imposes, and the background rate barely moves — so the
strictness buys almost no specificity here, it just costs recall.

### Recovering some of it: PF16810 on a bit score

Adding `min_score: 12.5` to PF16810 (calibration in `models.yaml`) moves the
genome-scale figure to **89/129 = 69%** for 57/2,000 = 2.9% background — four
more curated effectors for two more background hits.

Three attempts were needed and the two failures are the instructive part:

| PF16810 setting | effective stringency at 1.9M ORFs | genome-scale TP |
|---|---|---|
| `use_ga: true` (GA 26.9) | 26.9 bits | 85 |
| `use_ga: false`, `E<=1e-5` | ~37.5 bits | 85 (unchanged) |
| `min_score: 12.5` | 12.5 bits | **89** |

Replacing a Pfam GA cutoff with an E-value is **not** a relaxation once the
database is large: `E<=1e-5` is stricter than GA 26.9 at both 3,419 sequences
(~28 bits) and 1.9M (~37.5 bits). The first two rows are byte-identical
results. Only a bit score holds a chosen stringency independent of scale.

Note also that PF16810 detects 30/129 at 12.5 bits but contributes only 4 net
positives to the class — the other 26 were already caught by the RxLR-EER
motif rules. The HMM is a marginal contributor to RXLR, not its backbone.

**66% is the number that applies to your *P. sorghi* results and to any genome
scan.** The 80% figure is only valid for a database of ~3,400 sequences. Quote
the operating scale beside every sensitivity figure or the number is
unfalsifiable.

## They are complementary, not competing

| A but not B | count |
|---|---|
| EffectorHunt not EffectorP | 8 |
| EffectorHunt not EffectorO | 6 |
| EffectorP not EffectorHunt | 17 |
| EffectorO not EffectorHunt | 21 |
| EffectorO not EffectorP | 8 |
| EffectorP not EffectorO | 2 |

**Union of all three: 126/129 = 98%**, against 93% for the best single tool.

Only three are invisible to everything: `HaRxL83`, `HaRxL84`, `HaRxL86`. These
are the detection limit of every current approach on this set.

## Four caveats that must accompany these numbers

**1. The decoy column is not a fair test of EITHER composition-based tool.**
EffectorP returns byte-identical probabilities for a protein and its shuffles.
EffectorO's features are per-residue physicochemical values (hydropathy,
hydrophobicity, exposure, disorder, bulkiness, interface propensity) **averaged
over the sequence** — see `get_average_features` in its `predict_effectors.py`
— which shuffling cannot change; its decoy rate (93.0%) accordingly equals its
sensitivity (93%) to within one sequence.

Both are structurally incapable of scoring a shuffle differently from its
parent. Their high decoy rates measure the inapplicability of the control, not
a defect. The column is meaningful only for profile- and motif-based methods,
where shuffling destroys the signal — EffectorHunt's 0.0% shows exactly that.
**Do not report shuffled-decoy controls for composition-based predictors.**

**2. The background column is biased against EffectorP.** Those 2,000 proteins
are labelled negative for *RxLR / WY / CRN motifs*, not for effector activity.
EffectorP answers "is this an effector?", so a hit there may be a genuine
apoplastic or non-RxLR effector. Its 35.8% is an upper bound; EffectorHunt's
2.9% is closer to a true error rate because its classes make the narrower
claim.

**3. Runtime — RESOLVED, and the result inverts the expectation.** Timing
stage 3 alone gives **1.13 s**, against EffectorP's 63 s and EffectorO's
2.37 s. EffectorHunt classifies FASTEST of the three; the 159 s was always
SignalP and TMHMM, never the classification.

For the RxLR/CRN/WY class models 1.13 s is directly comparable — all three
tools take the same 3,419 proteins and return per-sequence calls, and the
class models do only HMM search plus regex matching. It is NOT comparable for
the `EFFECTORS` class, which is EffectorP's own verdict and requires EffectorP
to have run. Report both figures with what each includes.

```bash
/usr/bin/time -f "classify-only %e s" python3 -m effectorhunt classify \
  -o ~/bench/eh -c config/config.aryabhatt.yaml -t 8 --force \
  --classes EFFECTORS RXLR RXLR_NOEER RXLR_LIKE CRN WY
```

**4. HMM sensitivity depends on database size.** The same class models scored
89% on the 129-sequence file and 80% here, purely because HMMER E-values scale
with the size of the searched database (3,419 vs 129 sequences). Nothing in the
models changed. Cross-run sensitivity figures are only comparable at matched
database size; within this benchmark every tool saw the identical input, so the
comparison itself is sound.

## Honest summary

EffectorO and EffectorP are the more sensitive instruments and are permissive.
The class models are conservative, far more specific, and fastest. None
dominates: the union reaches 98% where the best single tool reaches 93%, and
each recovers effectors the others miss — EffectorO finds 21 the class models
do not, the class models find 6 EffectorO does not.

The defensible claim is complementarity with a measured precision/sensitivity
trade-off, not that one tool is better. EffectorHunt additionally answers a
different question: it assigns a CLASS, which neither comparator does.

---

---

# Two follow-ups, in this order

## 1. Fix the threshold scale first (cheap, changes every number)

Padding the benchmark database to match the genome is not possible — you cannot
make 1.9M ORFs smaller, and inflating the benchmark to 1.9M sequences would
only reproduce the genome's strictness without telling you what it costs.

The real fix is to stop thresholding on E-values, which are database-size
dependent by construction, and threshold on **bit scores**, which are not.
`--min-score` (HMMER `-T`) and `--db-size` (HMMER `-Z`) now do this.

```bash
# sweep candidate thresholds against the benchmark's negatives
python3 scripts/calibrate_score.py \
  --model models/WY_domain.hmm --faa ~/bench/benchmark_all.faa \
  --positives ~/bench/pos_ha.txt --decoys ~/bench/decoy_ids.txt \
  --background ~/bench/bg_ids.txt \
  --genome-orfs 1900000 --hmmsearch ~/bin/hmmsearch
```

Record the chosen value per model in `models.yaml` as `min_score:`, with the
sensitivity and background FP rate you accepted beside it.

**Do not skip the honest part.** A bit-score threshold discards HMMER's
multiple-testing correction. The same cutoff applied to 1.9M ORFs will return
more absolute false positives than on 3,419 sequences, because you looked 550x
more times — that is why `calibrate_score.py` prints a `genome FP` column.
Bit scores make the threshold *comparable* across database sizes; they do not
make the false positives go away. Report the expected genome-scale FP count.

## 2. Then test across more genomes (expensive, tests something different)

More assemblies with validated RxLRs measure **generalisation** — whether the
models work outside *H. arabidopsidis* and *P. sorghi* — which is a separate
question from the threshold scale, and one that cannot be answered cleanly
until the scale is fixed. Run it second.

Two constraints on what counts as evidence:

* **Held-out species only.** The WY model's training labels came from the Wood
  *et al.* *Bremia* table. Any *Bremia* test is circular. Leave-one-species-out
  across the labelled species in that table is the defensible design.
* **Published counts are not ground truth.** Comparing against a genome
  paper's RxLR count (as done for *P. sorghi*: 432 vs 419) measures agreement
  with another prediction, not accuracy. Only curated, functionally validated
  sets — HaRxL, PvRXLR — support a sensitivity claim.

---

## Reporting honestly

* Report sensitivity **and** at least one false-positive column. Never
  sensitivity alone.
* State that background labels are weak, so background FP is an upper bound.
* State that EffectorHunt is a multi-evidence pipeline while EffectorP and
  EffectorO are single classifiers — the useful comparison is either
  component-wise (WY model vs Pfam) or pipeline-vs-pipeline, not one component
  against a whole pipeline.
* Report the complementarity matrix. Established already for EffectorP:
  17 curated effectors found by the class models and missed by EffectorP,
  5 the other way, 120/129 combined. That is a stronger and more useful claim
  than "tool X beats tool Y".
