# Changelog

Check the running version with `python3 -m effectorhunt --version`. If it does
not match the top entry here, that copy is not on the latest commit (`git pull`).

---

## 0.8.0 — 2026-12-15 — first tagged release, archived on Zenodo

Version submitted with the BMC Bioinformatics manuscript. It is the 0.8.0
calibration below plus everything committed since, previously listed as
"Unreleased":

| area | change |
|---|---|
| first run | test genome, `scripts/selftest.sh`, `scripts/eh_doctor.py`, EffectorP/WEKA installer; test fixtures that `.gitignore` was hiding are tracked; CI fixed |
| example | real *P. sojae* example region with expected output and a licence-free checker; source assemblies kept out of the repository |
| thresholds | HMM thresholds read from the model registry; measured soft reference recorded |
| ROC | full ROC curves with paired bootstrap 95% CIs (`scripts/roc_bootstrap.py`), Additional file 1, Fig. S8 |
| repository | MIT `LICENSE`, `CITATION.cff`, URLs point at computational-genomics-lab/EffectorHunt; internal reference-usage appendix removed from the manuscript source |

### Repository layout and ROC-space comparison (2026-10-07)

| area | change |
|---|---|
| layout | research and process notes moved to `docs/`; the iteration test to `analyses/iteration_test/`; one-off patch scripts to `scripts/patches/`; the frozen two-loop Fig. 2 to `paper/figures/frozen/`. Backup files (`*.pre_*`, `*.bak_*`) are ignored |
| benchmark | comparator curves from each tool's own probability (`scripts/roc_curve_check.py`, `data/benchmark/predictions/effector{o,p}_roc.tsv`); at EffectorHunt's background rate (51/2,000) EffectorO recovers 75/212 and EffectorP 3.0 35/212, against 155/212 |
| figures | Fig. 3a draws those curves; the two-panel ROC-space figure is Additional file 1, Fig. S8, in the main-figure colours. Fig. 3 is 170 mm wide (BMC full width) |
| manuscript | matched-rate result in Results and abstract; Table 2 background rates to two decimals; WY label provenance (Wood 2020 labels came from an effectR-built HMM); w/Y recovery difference stated as not significant; iteration paragraph and Discussion separate the in-sample WY gain from the held-out test |

### Calibration since 0.6.0

| area | change |
|---|---|
| version | one version string, read from the installed distribution (package, CLI and `twoloop` all report 0.8.0) |
| classes | default class list referenced a non-existent `WYL` model and failed on fresh installs; now `WY`. `CRN_NTERM` registered as its own class so the high-confidence CRN tier is counted in manifests |
| config/tools | config discovered without `-c`; configured tool paths honoured by the two-loop engine; absent tools warn instead of being skipped silently; versions of all external tools written into every manifest |
| `twoloop/bench.py` | FASTA sequence lines no longer counted as identifiers; p-values no longer rounded to zero; leakage pairs persisted |
| WY model | retrained 2026-09-28 on 928 proteins from 11 species with both benchmark species excluded (0/212 reuse); held-out *B. lactucae* recall unchanged at 35/39. The previous model is kept, unshipped, in `data/superseded/` for harness checks |
| verification | `scripts/benchmark_stats.py`, `eval_wy.py`, `dbsize_rescale.py`, `crn_architecture.py` and `check_readme.py` regenerate the paper's numbers and fail on mismatch; inputs are all in the repository except the genome runs (`$EH_FINAL`, Zenodo) |
| workflow | `sync.sh` removed: the server commits and pushes, other machines clone and pull |

Changes between 0.6.0 and 0.8.0 not listed above are in `git log`.

---

## 0.6.0 — chunk-level resume, RXLR_LIKE, log append

| file | change |
|---|---|
| `effectorhunt/predictors.py` | **chunk-level resume.** An interrupted run now skips chunks already completed by SignalP / TMHMM / EffectorP. Completeness is verified by parsing the output and requiring one result per input sequence, so a truncated file is redone rather than trusted. Previously a Ctrl-C at chunk 94/95 meant repeating all 95. |
| `effectorhunt/pipeline.py` | `--force` deletes the relevant intermediate directory first, so it still means "redo" rather than "resume". |
| `effectorhunt/utils.py` | log files are opened in **append** mode and stamped with the command line. A `classify` run was truncating the log of a `predict` job running against the same directory. |
| `config/motifs.yaml` | new `RXLR_LIKE` class: `[RQGHKN].LR` + `EER_like`, both with `require_anchor` / `require_sp`. A superset of `RXLR`. |
| `models/README.md` | why an in-house RxLR HMM was tried and abandoned (9% held-out recall — the RxLR signal is positional, not a conserved fold). |
| `models/WY_domain.provenance.md` | **new** — full derivation and validation of the WY model. |
| `scripts/` | `wy_from_supplement.py`, `wy_from_motif_table.py`, `shuffle_fasta.py`, `summarise_results.py`. |
| `sync.sh` | **new** — rsync from the Windows working copy, protecting `models/*.hmm`. |

## 0.5.0 — motif anchoring guards

Fixes the false positives seen on real data: 7 RxLR calls on ORFs with no
signal peptide.

| file | change |
|---|---|
| `effectorhunt/motifs.py` | `MotifSpec.require_anchor` — a `cleavage`-anchored motif with no cleavage site now does not match at all, instead of falling back to a fixed N-terminal window. `ClassRule.require_sp` — a class can require a signal peptide. `classify()` takes `has_sp`. |
| `config/motifs.yaml` | `RxLR` gets `require_anchor: true`; `RXLR` class gets `require_sp: true`. `RxLR_wide` keeps the old fallback as a diagnostic column. |
| `effectorhunt/pipeline.py` | passes `has_sp` into `classify()`; `--sp-tool none` yields `None` (unknown), which does not block `require_sp` classes. |
| `config/models.yaml` | new `WY` class (oomycete fold). `WYL` (PF18488) commented out — it is a bacterial CRISPR-associated domain, unrelated. CRN model descriptions corrected. |
| `models/README.md` | WY model routes; concrete E-value calibration procedure using `esl-shuffle`. |
| `tests/test_motifs.py` | +4 tests for `require_anchor` / `require_sp`. |

## 0.4.0 — user-defined motifs, iterative HMM search

| file | change |
|---|---|
| `effectorhunt/motifs.py` | rewritten as a generic engine: regex + anchor + window, class rules (`require_all` / `require_any` / `forbid`). Nothing about RxLR or CRN hard-coded. |
| `config/motifs.yaml` | **new** — the default motif registry. |
| `effectorhunt/hmm.py` | `--iterate N` (`hmmsearch -A` → `hmmbuild` → repeat) with a separate inclusion threshold, a growth cap, and `recruited_at_iter` on every hit. Missing model files became a warning rather than a fatal error. |
| `effectorhunt/report.py` | motif columns generated from the registry; `class_evidence` column (`hmm` / `motif` / `both`). |
| `effectorhunt/cli.py` | `--motif`, `--motif-class`, `--motifs`, `--list-motifs`, `--no-motif-assign`, `--iterate`, `--incl-evalue`, `--max-growth`. |
| `effectorhunt/utils.py` | `PATH_SENSITIVE_TOOLS` — SignalP is invoked by bare name, because it breaks when given an absolute path. Failures now report **stdout as well as stderr** (EffectorP writes errors to stdout). |
| `effectorhunt/predictors.py` | EffectorP checks for `weka*/weka.jar` beside the script and explains the fix; DeepTMHMM invocation no longer guesses a CLI flag. |
| `effectorhunt/config.py` | `hmmbuild` tool path; motif and iteration parameters. |

## 0.3.0 — three resumable stages

| file | change |
|---|---|
| `effectorhunt/stages.py` | **new** — JSON manifests per stage, per-stage parameter tracking, staleness detection. Changing `--evalue` does not invalidate the secretome; changing `--sp-tool` does. |
| `effectorhunt/pipeline.py` | split into `stage_secretome` / `stage_effectors` / `stage_classify`; per-sequence calls persisted as `calls_*.tsv` so stage 3 rebuilds reports without re-running SignalP. |
| `effectorhunt/cli.py` | subcommands `secretome`, `effectors`, `classify`, `predict`, `status`. `-o` is always a root; each genome gets `<root>/<sample>/`. |
| `effectorhunt/__main__.py` | **new** — `python3 -m effectorhunt` works without installing. |

## 0.2.0 — model training

| file | change |
|---|---|
| `effectorhunt/buildmodel.py` | **new** — `build-model`: CD-HIT → MSA → hmmbuild → hmmsearch → recruit → repeat. Requires a real `--db`; unions seeds with hits instead of replacing them; parses `--tblout` with an E-value cutoff. |
| `MIGRATION.md` | **new** — the two bugs in the original Snakemake (TM filter inverted; hmmsearch hits scraped from the human-readable report), plus command equivalents. |

## 0.1.0 — initial package

`utils`, `config`, `orf`, `predictors`, `hmm`, `motifs`, `pipeline`, `report`,
`cli`, `config/models.yaml`, `PREREQUISITES.md`, `README.md`, tests.
