# Superseded per-genome run summaries (archived 2026-12-30)

These are the `summary.json` and `batch_summary.tsv` files that used to sit in `data/genomes/`.
They are **pre-retrain run artifacts and do not match the manuscript.** They are kept only so
that the earlier numbers can be traced, in the same spirit as `WY_domain_pre_retrain.hmm`
one directory up. Do not cite them and do not regenerate figures from them.

## Why they are wrong

Two separate changes landed after these runs:

1. **The WY retrain (2026-09-28).** Every file here was written on 2026-08-06 or 2026-09-24,
   before `models/WY_domain.hmm` was rebuilt on 928 sequences from 11 species with both
   benchmark species excluded. Every WY count here is therefore the old model's.

2. **The 0.8.0 rerun (`eh_rerun_20261030`).** The published tables come from one configuration
   run across all assemblies at version 0.8.0, commit 372713e.

The WY gap, this archive against the manuscript:

| run | WY here | WY published |
|---|---|---|
| *P. agathidicida* NZFS3770 v2, ORFs | 206 | 221 |
| *P. capsici* LT1534 v11, ORFs | 273 | 287 |
| *P. ramorum* Pr-102 v1, ORFs | 378 | 397 |
| *P. ramorum* Pr-102 v3, proteome | 322 | 328 |
| *P. sojae* P6497, proteome | 428 | 445 |
| *P. infestans* 1306, ORFs | 527 | 584 |
| *P. sorghi* P6, ORFs | 173 | 183 |

Every other class count in these files matches the published tables, WY excepted — with one
exception, below.

## `P_melonis.summary.json` is a different assembly

It differs from Table 4 in *every* column, not just WY, because it is not the same input.
It is a local 412,421-ORF *P. melonis* assembly; the manuscript reports isolate WB,
GCA_042257365.1, 374,380 ORFs.

| | archived local run | published (WB, GCA_042257365.1) |
|---|---|---|
| ORFs | 412,421 | 374,380 |
| secretome | 9,912 | 8,972 |
| EffectorP+ | 3,530 | 3,102 |
| RXLR | 382 | 341 |
| CRN | 163 | 145 |
| CRN_nterm | 25 | 24 |
| WY | 402 | 348 |

Both runs are recorded in `data/results_summary.tsv` as `P_melonis_orfs` (this one) and
`P_melonis_wb_orfs` (the published one). Note that the "157 min" wall-clock figure quoted for
*P. melonis* in the manuscript and README is from **this** 412 K-ORF run, not the WB assembly.

## What to use instead

`data/results_summary.tsv`, rows tagged `genomes2026`. That block carries all 17 published runs
(sequences, secretome, EffectorP+, RXLR, CRN, CRN_nterm, WY, WY_STRICT) and reproduces Tables 4,
5, 6 and S1a cell for cell. The raw run directory it was derived from, `eh_rerun_20261030`, is
archived with the Zenodo release rather than in this repository.
