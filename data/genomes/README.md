# Per-genome run outputs

**This directory is intentionally empty of run artifacts.**

The per-genome `summary.json` and `batch_summary.tsv` files that used to live here were written
before the 2026-09-28 WY retrain and before the 0.8.0 rerun (`eh_rerun_20261030`), so their WY
counts did not match the published tables, and the *P. melonis* file was a different assembly
altogether. They were moved to [`../superseded/genomes/`](../superseded/genomes/) on 2026-12-30,
with the discrepancies tabulated there.

## Where the published genome numbers are

`../results_summary.tsv`, rows tagged **`genomes2026`** — all 17 runs behind Tables 4, 5, 6 and
S1a, with `sequences`, `secretome`, `effectorp`, `rxlr`, `crn`, `crn_nterm`, `wy` and `wy_strict`
per run, each row citing EffectorHunt 0.8.0 commit 372713e and its source batch summary.

Regenerate the manuscript tables from it with:

```bash
python3 scripts/genome_class_table.py      # Tables 4-6, S1a
python3 scripts/rxlr_decompose_all.py      # Table S1b
```

## Repopulating this directory

`scripts/collect_release_data.sh` copies the real run summaries here from the run tree. Point it
at the 0.8.0 rerun, not at the older `~/eh_final/` paths it currently hard-codes, and check the WY
column against `results_summary.tsv` before committing anything into this directory again.

Note that `.gitignore` lists `summary.json` and `batch_summary.tsv` as per-run output; they are
tracked under `data/` only because of the `!data/**` negation at the end of that file.
