# Migrating from the Snakemake pipeline

This maps your existing workflow onto EffectorHunt and lists the behavioural
differences. Read the "Bugs" section before you re-run anything — two of them
change your published numbers.

---

## 1. Bugs in the current Snakemake

### 1a. The TM filter keeps transmembrane proteins instead of removing them

`Upstream/mult_effector_motif_prediction_user_io`, rule
`extract_proteinids_without_TM`:

```bash
grep "outside" {input.tmhmm} | awk '{print $1}' | sort | uniq > {output}
```

A protein with transmembrane helices has `inside`, `TMhelix` **and** `outside`
features in the TMHMM/DeepTMHMM GFF3. So this selects every protein that has
any extracellular loop — which is exactly the set of TM proteins you were
trying to discard, plus the genuinely soluble ones. The filter is close to a
no-op, and it is silently permissive rather than silently strict, so nothing
downstream looks broken.

Correct logic: keep IDs that have **no `TMhelix` line at all**.

```bash
# ids with at least one TM helix
grep -P "\tTMhelix\t|TMhelix" tmhmm_out.gff3 | awk '{print $1}' | sort -u > with_tm.txt
# all ids
grep "^##" tmhmm_out.gff3 | awk '{print $2}' | sort -u > all.txt
comm -23 all.txt with_tm.txt > without_tm.txt
```

EffectorHunt does this in `predictors.parse_tmhmm_short()` /
`parse_deeptmhmm_3line()` by counting `PredHel` and helix start positions
directly, and additionally ignores helices that start inside the signal
peptide (`--tm-ignore-first 60`), which the shell version had no way to do.

### 1b. hmmsearch results are parsed from the human-readable output

Rule `extract_motif_fastas`:

```bash
grep -v "^#" {input.rxlr} | awk '{print $1}' | sort | uniq > rxlr_ids.txt
```

`hmmsearch`'s default output is a report, not a table. Column 1 of the
non-`#` lines includes `Query:`, `Scores`, `Description`, E-values from the
score table, `Domain`, `>>`, alignment rows, `Internal` and the trailing
statistics block. Those all end up in `rxlr_ids.txt`, and `seqkit grep` then
quietly returns whatever happens to match.

Also: no `-E` is passed, so HMMER's default `E=10` applies. On a six-frame ORF
set that is not a threshold at all.

Correct: `hmmsearch -E 1e-5 --tblout hits.tbl model.hmm seqs.faa` and read
column 1 of `hits.tbl`. EffectorHunt uses `--domtblout` and keeps the best
domain per sequence (`hmm.parse_domtblout`).

### 1c. Iterative model training cannot recruit anything

`Downstream/config.yaml` sets `input_genome_fastafile:
all_128_effectors_fix.fa`, and `iteration.py` never changes it. So every
iteration builds HMMs from a subset of the 128 sequences and searches them
against those same 128 sequences. Convergence at iteration 2 is arithmetic,
not biology, and the resulting `128_CRN_model.hmm` has only ever seen its own
training data.

`iteration.py` also does `prev_fasta = out_fasta` — replacement, not union — so
any seed its own model fails to re-detect is dropped, and the family can drift
across iterations.

`effectorhunt build-model` requires a separate `--db` and unions seeds with
hits each round.

### 1d. Smaller things

| where | issue |
|---|---|
| `effector_prediction_user_io` line 37, 45 | `rule signal prediction:` / `rule signalP process:` — spaces in rule names; this file will not parse as Snakemake at all |
| `getorf -maxsize 1500` | caps ORFs at 500 aa. Several characterised CRNs exceed that. You asked for no cap — EffectorHunt defaults to unlimited |
| `transeq -frame 1` | appends `_1` to every ID, so IDs downstream no longer match the getorf headers |
| `signalp -fasta {input} -gff3` (upstream file) | no `-prefix`, so Snakemake's declared output filename is not what SignalP writes |
| hard-coded `/home/sutripa/...` paths | five of them across the two Snakefiles |

---

## 2. Command equivalents

| old | new |
|---|---|
| `snakemake -s effector_prediction_user_io` | `effectorhunt predict -i genome.fna -o results/ --classes EFFECTORS` |
| `snakemake -s mult_effector_motif_prediction_user_io` | `effectorhunt predict -i genomes/ -o results/` |
| `python3 iteration.py` | `effectorhunt build-model --seeds seeds.fa --db proteome.faa -o models/CRN --class CRN` |
| `io_config.yaml` / `io_motif_config.yaml` | `-i` / `-o` on the command line, or `config/config.example.yaml` |
| `config.yaml` (cdhit_c, min_cluster_size, ...) | `--identity`, `--min-cluster-size`, `--aligner`, `--evalue` |

To reproduce the old ORF settings exactly:

```bash
effectorhunt predict -i genome.fna -o out/ --minsize 150 --maxsize 1500 --find 3 --strict
```

`--find 3` triggers the `getorf` → `transeq` two-step you were using. The
default `--find 1` gets the protein directly from getorf and avoids the
`_1` ID suffix.

---

## 3. What changed by design

| | old | new |
|---|---|---|
| TargetP 2.0 | run after SignalP | removed (your call) |
| HMM search input | EffectorP-positive set only | full ORF set, with provenance columns; `--strict` restores the old behaviour |
| RxLR detection | PF16810 HMM only | PF16810 + positional RxLR-EER regex, reported separately |
| TM filter | any helix disqualifies | helices in the first 60 aa ignored (that's the signal peptide) |
| ID handling | `sed 's/ /_/g'`, TMHMM truncation | internal `EH0000001` IDs, original headers restored in the report via `id_map.tsv` |
| output | per-motif FASTA | master TSV with every piece of evidence per candidate + per-class FASTA + HTML |
| multi-genome | `expand()` over a genome dir | `-i dir/`, plus `batch_summary.tsv` |

---

## 4. Re-running your published analysis

If numbers from the old pipeline are already in a manuscript, run both and
diff. The expected direction of change:

- **secretome will shrink** (1a was letting TM proteins through)
- **RXLR/CRN/WYL counts will shrink** (1b was injecting junk IDs, and E=10)
- **CRN counts will then grow again** in default mode, because the HMM now runs
  on the full ORF set rather than only on signal-peptide-bearing sequences

Those effects go in opposite directions, so do not assume they cancel.
