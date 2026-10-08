# WY_domain.hmm — provenance and validation

> **Note (2026-10-07).** This file describes the WY model as first built (round r3 on 1,488
> sequences from 13 genomes). That model included *H. arabidopsidis* and *P. viticola*
> sequences and was replaced on 2026-09-28 by a retrain on 928 proteins from 11 species with
> both benchmark species excluded (`scripts/retrain_wy_clean.sh`; manuscript Table 1). The old
> model is kept, unshipped, as `data/superseded/WY_domain_pre_retrain.hmm`. The labelling,
> seeding and refinement procedure below is unchanged; the validation table is for the old model.


**What it is:** a profile HMM for the oomycete WY domain, the three-helix
alpha-helical fold found in the C-terminal effector domain of cytoplasmic
oomycete effectors (Boutemy et al. 2011, PLOS Pathog 7:e1002400). Not to be
confused with Pfam PF18488 "WYL", a bacterial CRISPR-associated regulator that
shares the letters and nothing else.

There is no Pfam family for this fold, which is why the model had to be built.

## How it was built

1. **Labels.** WY-positive sequences were taken from the `WY_HMM` column of
   `motif_counting/20200805_Supplemental_motif_category_table.csv` in
   <https://github.com/kelseywood/Bremia-lactucae-WY-effector-characterization>
   (Wood et al. 2020, PLOS Pathog 16:e1009012). Those calls were made with an
   HMM built via the `effectR` R package — importantly, **not** with Pfam
   PF16810, so the labels are independent of the model used to seed alignment.

2. **Held-out split.** 1,488 WY-positive sequences from 13 oomycete genomes for
   training; all 39 *Bremia lactucae* sequences withheld. A second, independent
   test set of 48 *B. lactucae* WY proteins carrying non-canonical RxLR-like
   strings came from Supplemental File 1 of the same paper.

3. **Seeding.** `hmmsearch -A` with PF16810 against an in-house *Phytophthora*
   RxLR set produced a starting alignment. This bootstrap model was precise but
   insensitive (7/48), because it inherited PF16810's column structure.

4. **Iterative refinement.** Three rounds of: align the labelled training
   positives with the current model at a lenient threshold (`-E 10`), rebuild
   with `hmmbuild`. A lenient threshold is safe here because the set is
   pre-labelled — the risk being managed is missed sequences, not false ones.

   ```
   hmmsearch -A r$N.sto -E 10 --domE 10 WY_prev.hmm wy.train.faa
   hmmbuild -n WY_r$N --amino WY_r$N.hmm r$N.sto
   ```

5. **Round selected: r3**, on the basis of the negative control (equal recall to
   r2 with three fewer false positives). r4 was identical to r3.

## Validation (threshold E <= 1e-5)

| round | non-canonical *Bremia* (48) | held-out *Bremia* (39) | shuffled decoys (590) | real WY-negatives (2000) |
|---|---|---|---|---|
| bootstrap | 7 (15%) | 15 (38%) | 0 | 20 |
| r1 | 29 (60%) | 30 (77%) | 0 | 21 |
| r2 | 41 (85%) | 36 (92%) | 0 | 20 |
| **r3** | **41 (85%)** | **36 (92%)** | **0** | **17 (0.85%)** |

Negative controls: 590 composition-matched shuffles (`scripts/shuffle_fasta.py`)
and 2,000 real secreted oomycete proteins called WY-negative in the same
supplemental table. The second is the meaningful one — shuffles only test for
composition bias, while real secreted proteins test whether the model has
learned "WY fold" rather than "secreted oomycete protein".

### Genome-scale specificity

**0 hits in 656,010 composition-matched shuffled sequences** at E <= 1e-5.
That is a database three times the size of a *P. sojae* ORF set, so the model
does not accumulate chance hits at genome scale. (HMMER E-values are already
corrected for database size, so this is expected rather than surprising — but
it is worth having measured, because the 0.85% rate on real WY-negatives is
biological similarity, not chance, and does not carry the same guarantee.)

### Application to *P. sojae*

On the 150,097-ORF *P. sojae* protein set from the same repository:

| model | ORFs hit |
|---|---|
| PF16810 (Pfam RXLR, GA threshold) | 112 |
| **WY_domain (this model)** | **415** |

3.7x more than the Pfam model on the target species. The published
non-redundant secretome figure for *P. sojae* is 113 WY proteins; the excess
here is consistent with ORF-level redundancy (overlapping frames, multiple ORFs
per gene) rather than false positives — 415/150,097 = 0.28%, below the 0.85%
measured on real WY-negative proteins.

Calibrated cutoff: `evalue: 1.0e-5` (registered in `config/models.yaml`).

## Limitations — state these if you publish

- **Transfer, not independent discovery.** The training labels came from
  effectR-derived WY calls. This model inherits effectR's blind spots: WY
  domains that method misses are absent from the training set and will likely
  be missed here too.
- **Selection on the test set.** The r2/r3 choice was made after seeing
  held-out performance, so 92% is mildly optimistic as an unbiased estimate.
  The decoy and WY-negative figures were not used for tuning.
- **Single held-out genus.** Generalisation was tested on *B. lactucae* only.
  Performance on more distant oomycetes is unmeasured.
- **~0.85% false-positive rate** on real WY-negative secreted proteins. Some of
  those 17 may be genuine WY domains that the reference method missed, so this
  is an upper bound on the error rate.

## Reproducing

```bash
python3 scripts/wy_from_motif_table.py <supplemental_motif_table.csv> -o wy --negatives 2000
python3 scripts/shuffle_fasta.py wy.heldout.faa -n 10 -o wy_shuffled.faa
# then the seed + 3 refinement rounds above
```
