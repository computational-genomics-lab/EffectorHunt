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
| `data/genomes/` | per-genome `summary.json` and batch summaries |
| `tests/` | 120+ tests including shipped-config and oversized-ORF regressions |
| `paper/` | manuscript draft and pre-submission checklist — **private only** |

## On the server, NOT in git

Excluded for size or licensing. Back these up independently of git.

| path | why excluded | recoverable? |
|---|---|---|
| `~/bench/eh*`, `~/eh_*` | run directories, GB-scale | yes — rerun, summaries are in `data/genomes/` |
| `~/*/all_orfs.faa` | 100s of MB per genome | yes — rerun `getorf` |
| `~/assemblies/*.fna` | large; public under accession | yes — `datasets download` |
| `~/genomes/oomycetes/<name>/` (+ .zip) | NCBI download packages | yes — accessions in `data/genomes/` and manuscript 3.7.2 |
| `~/Bremia-lactucae-WY-effector-characterization/` | external repository | yes — clone from github.com/kelseywood |
| `~/oomycete-effector-prediction/` | EffectorO, external | yes — clone from github.com/mjnur |
| `~/hm_models/` | historical model-building workspace | **PARTIAL — see below** |
| `~/tools/EffectorP-3.0/`, SignalP, TMHMM | licensed, non-redistributable | yes — re-register |
| `~/eh-venv/` | virtualenv | yes — `pip install -e .` |

### The one irreplaceable directory

`~/hm_models/` is the only place the original model-building work exists. The
inputs now archived in `data/provenance/` are the pieces that matter, but the
directory also contains intermediate clustering rounds
(`round_*.patmatdb`, `extracted_new_effectors_*.fasta`) not reproducible from
anything in git.

A 2025 clustering run there already destroyed one training file by reusing the
name `clustered_CRN`. **Archived 2026-10-29, verified (file counts + gzip test + SHA256):**
`~/eh_archive_superseded/hm_models_20261029/` = `core.tar.gz` (3.1 G, all files except
hmmsearch `.out`) + `out.tar.gz` (17 G, 78,329 `.out` files) + `SHA256SUMS`.
Off-server copy: `D:\EH_offsite\hm_models_20261029\` (lab PC).
The `.out` files were then deleted from `~/hm_models/` (153 G -> 30 G remaining);
restore with `tar xzf out.tar.gz -C ~`. The 2026-08-10 tarball was truncated and deleted.

## Genome accessions used

| species | accession | input type |
|---|---|---|
| *P. sojae* P6497 | GCF_000149755.1 | proteome |
| *P. ramorum* NA1 (principal haplotype) | GCA_020800215.1 | proteome |
| *P. capsici* LT1534 | GCA_000325885.1 | ORFs |
| *P. ramorum* Pr-102 | GCA_000149735.1 | ORFs |
| *P. sorghi* P6 | GCA_026184515.1 | ORFs |
| *P. agathidicida* NZFS3770 | (local) | ORFs |
| *P. melonis* | (local) | ORFs |
| *P. infestans* 1306 | Pinf1306_UCR1 (local) | ORFs |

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
