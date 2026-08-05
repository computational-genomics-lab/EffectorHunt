# Pre-submission checklist

Three results are missing from `MANUSCRIPT.md` and each is marked `[[PENDING]]`
there. None blocks writing; all block submission.

## 1. EffectorO benchmark row — DONE

Ran via `machine_learning_classification/scripts/predict_effectors.py`
(must be run from inside `scripts/`; relative paths to `FEAT.py` and
`../trained_models/RF_88_best.sav`). 2.37 s on 3,419 sequences.

Results are in `MANUSCRIPT.md` Section 3.5. Two findings beyond the row itself:

* EffectorO is order-invariant like EffectorP (per-residue values averaged over
  the sequence), so its decoy rate equals its sensitivity. The shuffled-decoy
  control is invalid for both.
* 65/129 positives have a homologue in EffectorO's published training set.
  Removing them drops all three tools by 5-8 points and does not change the
  ranking.

<details><summary>original instructions</summary>

## 1. EffectorO benchmark row — HIGH priority, ~30 min

The manuscript compares against EffectorP only. EffectorO is the other main
oomycete effector predictor and its absence is the most obvious reviewer
objection available.

```bash
cd ~/bench
# install/run per https://github.com/mjnur/oomycete-effector-prediction
/usr/bin/time -f "EffectorO %e s" <effectoro command> -i benchmark_all.faa \
    -o effectoro_out.csv 2> eo_time.txt

python3 ~/EffectorHunt/scripts/compare_tools.py \
  --positives pos_ha.txt --decoys decoy_ids.txt --background bg_ids.txt \
  --eh-classes RXLR,RXLR_LIKE,RXLR_NOEER,WY,WY_STRICT,CRN \
  --tool EffectorHunt:$(ls ~/bench/eh/*/effectorhunt_results.tsv):effectorhunt \
  --tool EffectorP:effectorp_out.tsv:effectorp \
  --tool EffectorO:effectoro_out.csv:effectoro
```

Note in the text that EffectorO, like EffectorP, is class-agnostic, so the
comparison is pipeline-versus-classifier and should be framed as such.

</details>

## 2. Stage-3-only runtime — DONE

**classification only: 1.13 s** (vs EffectorP 63 s, EffectorO 2.37 s).
EffectorHunt is the FASTEST of the three at classification, not the slowest.
The 159 s was always SignalP and TMHMM, never the classification itself.

Both figures are now in `MANUSCRIPT.md` 3.5.3 with what each includes.

<details><summary>original instructions</summary>

## 2. Stage-3-only runtime — HIGH priority, ~5 min

The 159 s figure includes SignalP and TMHMM, which neither comparator runs.
`BENCHMARK_PROTOCOL.md` already flags this as not like-for-like. Time stage 3
alone on a completed output directory:

```bash
cd ~/EffectorHunt
/usr/bin/time -f "classify-only %e s" python3 -m effectorhunt classify \
  -o ~/bench/eh_timing -c config/config.aryabhatt.yaml -t 8 --force \
  --classes EFFECTORS RXLR RXLR_NOEER RXLR_LIKE CRN WY
```

Report both numbers: full pipeline and classification only.

</details>

## 3. Second/third/fourth genome — DONE

Four genomes under one configuration: *P. sorghi*, *P. agathidicida*,
*P. melonis*, *P. infestans*. Written into `MANUSCRIPT.md` 3.7.

Headline: `CRN_nterm` returns 191 *P. infestans* CRN candidates against the
published 196 (Haas et al. 2009), while the uncalibrated models give 302-325.

*P. sorghi* secretome = 28,479 (1.51% of ORFs). Table complete.

Note the secretome fraction declines with ORF count (2.60% -> 1.51%), which is
spurious-ORF dilution, not biology. Reported as such in 3.7.

<details><summary>original instructions</summary>

## 3. Second and third genome — MEDIUM priority, hours of compute

Every result is *P. sorghi*. Available locally:

- `~/effector_prediction_pipeline-main/input_genome/Phyag_NZFS3770.fna`
- `~/effector_prediction_pipeline-main/input_genome/P_melonis.fa`
- `Pinf1306_UCR1.fna`

*P. infestans* is the most valuable: published CRN and RxLR catalogues exist for
comparison, as was done for *P. sorghi* against the G3 2023 paper.

```bash
nohup python3 -m effectorhunt predict \
  -i ~/effector_prediction_pipeline-main/input_genome/Phyag_NZFS3770.fna \
     ~/effector_prediction_pipeline-main/input_genome/P_melonis.fa \
  -o ~/eh_multigenome -c config/config.aryabhatt.yaml -t 8 \
  --classes EFFECTORS RXLR RXLR_NOEER RXLR_LIKE CRN WY \
  > ~/eh_multigenome.log 2>&1 &
```

Report per genome: ORFs, secretome size, effectors, per-class counts, runtime.

</details>

## 4. Code availability — REQUIRED by both journals

- [ ] Public repository (GitHub/GitLab)
- [ ] `LICENSE` file — MIT or similar, decide and add
- [ ] Tagged release
- [ ] Zenodo archive with DOI (GitHub–Zenodo integration)
- [ ] `README.md` install instructions verified from a clean checkout
- [ ] Small test dataset so reviewers can run the tool without SignalP licences
- [ ] Pin versions: HMMER 3.4, EMBOSS, SignalP 5.0, TMHMM 2.0, EffectorP 3.0

Note: models built with HMMER 3.2.1 while the current install is 3.4. Rebuild
everything with one version, or state the version per model.

## 5. Data availability

- [ ] `models/*.hmm` — can these be redistributed? Check the licence on any
      Pfam-derived or third-party-derived model.
- [ ] `crn_training_482.faa` and `CRN_nterm.training.faa` exist only on the
      server, outside the sync path. Back them up and deposit them.
- [ ] Benchmark sets (`benchmark_all.faa`, ID lists) — deposit so the
      comparison is reproducible.

## 6. Text to complete

- [ ] Author list, affiliations, corresponding author
- [ ] Funding and acknowledgements
- [ ] References in journal format
- [ ] Confirm the WY carriage rate (~44%) citation — used as an independent
      check in Section 3.2 and must be attributable
- [ ] Confirm *P. sorghi* published counts (419 RxLR, 24 CRN; G3 2023) against
      the paper itself before citing

## Optional strengthening

- MOESM8 from Midgley *et al.* contains architecture labels for 46 PcinCRNs
  (full-length / partial / not-a-CRN). That is a **labelled negative set** —
  the one thing this project has never had for CRN. Could yield a genuine
  specificity figure.
- `WY` still ships on an E-value with `min_score: 25.0` commented out. Decide
  before submission and state the shipped default in the manuscript.
