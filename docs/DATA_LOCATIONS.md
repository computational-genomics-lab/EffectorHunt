# Where everything lives

The repository holds code, models, and small data. Large run outputs and genome
assemblies stay on the server and are cited by accession. This file records
what is where, so nothing is lost when the server is reprovisioned.

## In this repository

| path | contents |
|---|---|
| `effectorhunt/` | the package |
| `models/*.hmm` | the seven shipped HMMs |
| `config/` | `models.yaml`, `motifs.yaml`, machine configs |
| `data/benchmark/` | `benchmark_all.faa`, ID lists, comparator outputs, timings |
| `data/validation/` | curated sets: HaRxL, PvRXLR, Baxter annotations, WY and CRN holdouts |
| `data/provenance/` | model training inputs (RXLR seed set, CRN alignment) |
| `data/genomes/` | empty of run artifacts since 2026-12-30; see its README. Published genome counts are in `data/results_summary.tsv` (`genomes2026` rows) |
| `data/superseded/` | pre-retrain WY model and the pre-rerun genome summaries, kept for traceability only |
| `tests/` | 120+ tests including shipped-config and oversized-ORF regressions |
| `paper/` | manuscript draft and pre-submission checklist — **private only** |

## On the server, NOT in git

Excluded for size or licensing. Back these up independently of git.

| path | why excluded | recoverable? |
|---|---|---|
| `~/bench/eh*`, `~/eh_*` | run directories, GB-scale | yes — rerun; the published counts are aggregated in `data/results_summary.tsv` (`genomes2026` rows) |
| `~/*/all_orfs.faa` | 100s of MB per genome | yes — rerun `getorf` |
| `~/assemblies/*.fna` | large; public under accession | yes — `datasets download` |
| `~/genomes/oomycetes/` | genome store: NCBI packages (+ .zip), `local/` (MD5SUMS, PROVENANCE.tsv), `orfs/` (standalone getorf, MD5SUMS) | yes — accessions below; all assemblies in the paper are public; `local/P_melonis.fa` is an earlier draft of *P. melonis* WB, kept for provenance |
| `~/eh_runs/eh_rerun_20261030/` | 0.8.0 rerun: 10 ORF + 7 proteome runs (manuscript 3.7) | yes — copy in `~/eh_final/eh_rerun_20261030/` (Zenodo) |
| `~/eh_final/` | Zenodo deposit, 9.3 G | deposit, then it is the archive |
| `~/Bremia-lactucae-WY-effector-characterization/` | external repository | yes — clone from github.com/kelseywood |
| `~/oomycete-effector-prediction/` | EffectorO, external | yes — clone from github.com/mjnur |
| `~/hm_models/` | removed 2026-11-12; superseded model-building tree, verified archive in `~/eh_archive_superseded/hm_models_20261029/` (+ D:\EH_offsite) | archive only |
| `~/tools/EffectorP-3.0/`, SignalP, TMHMM | licensed, non-redistributable | yes — re-register |
| `~/eh-venv/` | removed 2026-11-10 (stale); 0.8.0 runs from `~/.local/bin/effectorhunt` | yes — `pip install -e .` |

### `~/hm_models/` (removed 2026-11-12; archive only)

The original model-building tree, including the intermediate clustering rounds
(`round_*.patmatdb`, `extracted_new_effectors_*.fasta`) that nothing in git can
reproduce. The inputs that matter are also in `data/provenance/`. (A 2025
clustering run there destroyed one training file by reusing the name `clustered_CRN`.)

**Archive** `~/eh_archive_superseded/hm_models_20261029/`: `core.tar.gz` (3.1 G, all
files except hmmsearch `.out`) + `out.tar.gz` (17 G, 78,329 `.out` files) +
`SHA256SUMS`. Verified 2026-10-29 (file counts, gzip test, SHA256). Off-server copy:
`D:\EH_offsite\hm_models_20261029\` (lab PC). The 2026-08-10 tarball was truncated
and deleted.

**Removal 2026-11-12** after a final audit (`eh_home_tidy.sh`): checksums matched,
every file then on disk was found in `core.tar.gz` or `out.tar.gz`, and nothing in
config, `models.yaml`, the runs, PATH or cron referenced the directory.

**Restore:** `tar xzf core.tar.gz -C ~` (add `out.tar.gz` for the hmmsearch outputs).

## Genome accessions used

Manuscript Section 3.7 (0.8.0 rerun, `eh_rerun_20261030`). ORF runs use the
assembly; proteome runs use the annotation of the same assembly.

| species, assembly | accession | ORF run | proteome source |
|---|---|---|---|
| *P. agathidicida* NZFS3770 v2 | GCA_001314445.1 (local copy sequence-identical) | yes | none exists |
| *P. agathidicida* 3770 chromosome-level | GCA_025722995.1 | yes | Cox et al. 2022 GFF (Zenodo 7996430); seqids CP106971.10 -> CP106980.1, Pag3770_9 -> CP106979.1 |
| *P. capsici* LT1534 v11 | GCA_000325885.1 | yes | JGI Phyca11 only (not run) |
| *P. capsici* LT1534 Pcap_4.1 | GCA_016618375.1 | yes | NCBI |
| *P. infestans* 1306 | GCA_026225685.1 (local Pinf1306_UCR1.fna sequence-identical) | yes | NCBI |
| *P. melonis* WB | GCA_042257365.1 (CSIR-IICB, PRJNA1095365, SPAdes, Illumina); earlier draft `local/P_melonis.fa` 99.74% identical over 77% aligned, not used in the paper | yes | none exists |
| *P. ramorum* Pr-102 v1 (2006) | GCA_000149735.1 | yes | JGI v1.1 models via Ensembl Protists (ASM14973v1) |
| *P. ramorum* Pr-102 v3 principal (2021) — formerly labelled "NA1" | GCA_020800215.1 | yes | NCBI |
| *P. sojae* P6497 | GCF_000149755.1 | yes | NCBI RefSeq |
| *P. sorghi* P6 | GCA_026184515.1 | yes | NCBI |

Not used: `GCA_003956735.1` (*P. ramorum* Pr102_V2) — NCBI flags it
`is_atypical: genome length too large`, consistent with uncollapsed haplotypes,
which would inflate every count.

## Before the repository goes public

- [ ] Remove `paper/`, or move to a separate private repository
- [x] `sync.sh` removed (2026-10-01); it hardcoded `sutripa@10.0.0.239`. Note it remains in git history
- [ ] Confirm `HaRxL_baxter129.faa` is redistributable; if not, cite Baxter
      *et al.* and drop the file
- [ ] Add `LICENSE` and `CITATION.cff`
- [ ] Rebuild all models under one HMMER version (currently 3.2.1 models,
      3.4 runtime) or state the version per model
- [ ] Deposit large data in Zenodo and cite the DOI

## External inputs used by the verification scripts (added 2026-10-01)

| input | where | used by |
|---|---|---|
| 212 benchmark positives | `data/benchmark/positives212.faa` (git; subset of `benchmark212.faa`) | `dbsize_rescale.py`, `recompute_after_wy.py`, `retrain_wy_clean.sh` |
| pre-retrain WY model | `data/superseded/WY_domain_pre_retrain.hmm` (git; never shipped) | old-model harness checks |
| genome runs (`eh_*` per-genome output) | `$EH_FINAL`, default `~/eh_final`; archived on Zenodo | `crn_architecture.py`, `recompute_after_wy.py`, `rerun_stage3.py` |

`recompute_after_wy.py` and `rerun_stage3.py` are one-off migration scripts for
the 2026-09-28 WY retrain; their stage-3 backup lives in
`~/eh_archive_superseded/` on the server and is not public.
