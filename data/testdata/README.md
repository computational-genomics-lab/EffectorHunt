# Test data — installation self-test

A 10 kb synthetic contig pair that exercises every stage of the pipeline in
about two minutes, so that a new installation can be shown to work *before*
anyone commits hours to a real assembly.

```bash
bash scripts/selftest.sh                 # run it
bash scripts/selftest.sh -c config/config.yaml -t 8
bash scripts/selftest.sh -- --sp-tool deeptmhmm --tm-tool deeptmhmm   # no licence
```

Expected last line:

```
SELFTEST PASSED: every stage ran and produced the expected result
```

## Why this exists

The expensive stages come first. On a real genome, SignalP and TMHMM take
20–60 minutes before EffectorP is reached, so a misconfigured EffectorP is
discovered an hour into the run — which is exactly what happened on a fresh
server during independent testing. The test genome moves that discovery to
minute two, and names the component that is broken instead of printing a Java
error that mentions neither EffectorHunt nor the config file.

## What is in it

| file | what it is |
|---|---|
| `test_genome.fna` | 2 contigs, 9,991 bp, 9 proteins planted on both strands |
| `test_proteins.faa` | the 9 planted proteins, with provenance in each header |
| `expected.json` | the expected result, split into hard and soft checks |
| `layout.json` | where each protein was planted, and why it was chosen |
| `make_test_genome.py` | regenerates the genome; seeded, so output is byte-identical |

`getorf -minsize 90 -find 1 -table 0` calls **45 ORFs** on this genome and
recovers all 9 planted proteins byte-exact. Each planted coding block is
preceded by an in-frame stop so that the ORF starts at the intended ATG, and
the filler DNA has its `ATG`s removed so the junk-ORF count stays small.

### The planted set

| protein | aa | source | what it proves |
|---|---|---|---|
| PvRXLR15 | 136 | `positives212.faa` | RXLR by HMM (PF16810, 69.3 bits) and by motif |
| HaRxL75 | 115 | `positives212.faa` | RXLR just above the 12.5-bit cutoff (26.5) |
| HaRxL13 | 148 | `positives212.faa` | RxLR with no dEER → `RXLR_NOEER` |
| HaRxL6 | 171 | `positives212.faa` | WY and `WY_STRICT` with no RxLR motif |
| HaRxL106 | 285 | `positives212.faa` | `WY_STRICT` plus RxLR/dEER — multi-class provenance |
| PsG_134605 | 146 | `crn_pos_PsG.faa` | CRN, *P. sojae*, LxLFLAK at 47 |
| PITG_22968 | 139 | `crn_pos_PITG.faa` | CRN, *P. infestans* — same class, second species |
| scaffold_69_ORF437003_fr5 | 91 | `bg.negative.faa` | negative control: background secreted protein |
| shuffled_292_HaRxL29_rep2 | 175 | `decoys212.faa` | negative control: shuffled effector |

## Hard checks versus soft checks

**Hard** checks depend only on `getorf`, `hmmsearch` and the shipped models, so
they are asserted exactly and a miss fails the test:

- all 9 planted proteins recovered byte-exact, and `id_map.tsv` maps each one
  back to its original getorf header
- every planted protein carries exactly its expected HMM classes
- HMM class totals over the whole ORF set: `RXLR=3, CRN=2, CRN_NTERM=2, WY=5,
  WY_STRICT=2`
- no unplanted ORF hits any model — the filler DNA yields zero false positives
- both negative controls stay unclassified
- EffectorP scored at least 95% of the secretome **and returned more than one
  distinct call**, so a classifier that runs but does not discriminate fails too
- all three stage manifests exist and parse

**Soft** checks depend on SignalP, TMHMM and EffectorP versions and only warn:
how many planted effectors get a signal peptide (SignalP 5 gives no SP call to
a known minority of curated RxLRs — see `docs/VALIDATION.md`), how many are
called effectors, and whether the cleavage-anchored RxLR motif fires.

The expected values were produced with EMBOSS 6.6 and HMMER 3.4, using
EffectorHunt's own threshold flags from `effectorhunt/hmm.py` and the shipped
`config/models.yaml`, and were confirmed against a real run of
`effectorhunt predict`. A different EMBOSS version may change the junk-ORF
count; that is reported, not failed.

## This is not a benchmark

**No accuracy figure may be quoted from this file.** It is a plumbing test.
The nine sequences come from this repository's own curated sets and some are
members of EffectorHunt's *training* data, so recall measured here would be
meaningless. The construction is not biological either: the filler is random
DNA, reverse translation uses one fixed codon per residue, and the planted
proteins sit at a density no real genome has.

The leakage-controlled benchmark is `data/benchmark/`, documented in
`docs/BENCHMARK_PROTOCOL.md` and `docs/VALIDATION.md`: no benchmark positive
is within 90% identity of any EffectorHunt training sequence.

## Regenerating

```bash
python3 data/testdata/make_test_genome.py data/testdata
```

Seeded, so it reproduces byte-for-byte. If you change the planted set you must
also recompute `expected.json` — the HMM expectations are specific to these
sequences and these thresholds.
