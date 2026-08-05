# EffectorHunt

Genome assembly in, effector catalogue out. Plus a second subcommand that
trains new class HMMs.

Three resumable stages:

```bash
effectorhunt secretome -i genomes/ -o results/ -t 16   # 1. getorf -> SignalP -> TM
effectorhunt effectors             -o results/         # 2. EffectorP 3.0
effectorhunt classify              -o results/ --classes RXLR CRN WYL   # 3. classes
effectorhunt status                -o results/
```

Or all three at once, plus the model trainer:

```bash
effectorhunt predict      -i genome.fna -o results/
effectorhunt build-model  --seeds seeds.fa --db proteome.faa -o models/CRN --class CRN
```

Stage 1 is the expensive one (SignalP and TMHMM over every ORF). Stages 2 and
3 read its manifest and reuse it, so exploring cutoffs is cheap:

```bash
effectorhunt classify -o results/ --classes CRN --evalue 1e-10   # seconds
effectorhunt classify -o results/ --classes RXLR WYL             # seconds
```

Each stage records the parameters its result depends on. Changing `--evalue`
does not invalidate the secretome; changing `--sp-tool` does, and stage 2/3
will say so rather than silently mixing settings. `--force` redoes a stage
regardless. `-o` is always a root directory — each genome gets its own
subdirectory, and stages 2 and 3 process every sample they find under it.

> **Coming from the Snakemake pipeline? Read [MIGRATION.md](MIGRATION.md) first.**
> Two bugs in `mult_effector_motif_prediction_user_io` change the results:
> the TM filter keeps transmembrane proteins instead of discarding them, and
> the HMM hit list is scraped from `hmmsearch`'s human-readable report, so it
> contains report text rather than sequence IDs. Both are documented with fixes.

```
genome.fna
   │
   ├─ getorf ────────────────────────► all ORFs (protein)
   │                                      │
   │        ┌─────────────────────────────┴──────────────────────────┐
   │        │                                                        │
   │   SECRETION FUNNEL                                    CLASS HMM SEARCH
   │   SignalP 5/6 ──► TMHMM 2.0                       RXLR · CRN · WYL · custom
   │        │                                          (full ORF set by default)
   │   EffectorP 3.0                                              │
   │        │                                                     │
   │        └────────────────────┬────────────────────────────────┘
   │                             │
   └────────────────────►  one row per candidate, with
                           has_SP / n_TM / EffectorP call / HMM hit / motif
                           all kept as separate provenance columns
```

## Why the HMM search is not nested inside the funnel

The obvious design runs the class HMMs only on the EffectorP-positive set.
EffectorHunt does not do that by default, for one reason: **CRN effectors
frequently lack a canonical signal peptide**, and WYL-domain proteins are
largely intracellular and were never under selection to pass a secretion
filter at all. Nesting the search inside the funnel therefore systematically
undercounts both classes, and you cannot tell from the output that it happened.

So by default the class HMMs run over every ORF, and the report records which
filters each hit passed. You get the strict set by filtering the table:

```bash
awk -F'\t' '$16=="Y" && $22 ~ /CRN/' effectorhunt_results.tsv
```

If you need the nested behaviour for reproducibility, `--strict` gives it to
you exactly.

---

## Install

```bash
git clone <your repo> && cd EffectorHunt
conda env create -f environment.yml
conda activate effectorhunt
pip install -e .
```

Then obtain SignalP 5.0 and TMHMM 2.0 — both need a free academic
registration and cannot be installed automatically. See **PREREQUISITES.md**.
No licence? Use `--sp-tool deeptmhmm --tm-tool deeptmhmm`.

Copy your `.hmm` files into `models/` (see `models/README.md` for the expected
filenames), then verify everything:

```bash
effectorhunt --check-tools -i any.fna -o /tmp/check
effectorhunt --list-classes -i any.fna -o /tmp/check
```

---

## Usage

```bash
# everything: effectors + RXLR + CRN + WYL
effectorhunt -i genome.fna -o results/

# a whole directory of assemblies
effectorhunt -i assemblies/ -o results/ -t 16

# only RxLR
effectorhunt -i genome.fna -o results/ --classes RXLR

# effectors and CRN only
effectorhunt -i genome.fna -o results/ --classes EFFECTORS CRN

# your own trained model
effectorhunt -i genome.fna -o results/ --classes MYCLASS \
             --custom-model MYCLASS=/path/to/model.hmm:1e-8

# ORF size control (minsize is in NUCLEOTIDES; default 90 nt = 30 aa)
effectorhunt -i genome.fna -o results/ --minsize 90 --maxsize 6000

# start from a predicted proteome instead of an assembly (getorf is skipped
# automatically when the input is detected as protein)
effectorhunt -i proteome.faa -o results/
```

### Class selection

| value | what it does |
|---|---|
| `EFFECTORS` | SignalP → TM filter → EffectorP 3.0. No HMM needed. |
| `RXLR` | HMM search with PF16810 + your in-house RxLR model |
| `CRN` | HMM search with PF20147 + `128_CRN_model` + combined model |
| `WYL` | HMM search with PF18488 |
| anything else | whatever you register in `config/models.yaml` or `--custom-model` |

Combine freely: `--classes EFFECTORS RXLR CRN`.

---

## Output

```
results/<genome>/
├── stage1_secretome.json        manifest: params + artefacts + counts
├── stage2_effectors.json
├── stage3_classify.json
├── all_orfs.faa                 stage 1
├── secretome.faa                stage 1  <- "make secretome"
├── calls_signalp.tsv            stage 1  (per-sequence SP calls, reusable)
├── calls_tm.tsv                 stage 1
├── effectors.faa                stage 2  <- "find all the effectors"
├── calls_effectorp.tsv          stage 2
├── effectorhunt_results.tsv     master table, one row per candidate
├── RXLR_hits.tsv                per-class slices of the same table
├── CRN_hits.tsv
├── WYL_hits.tsv
├── EFFECTOR_hits.tsv
├── fasta/
│   ├── RXLR.faa
│   ├── CRN.faa
│   ├── WYL.faa
│   └── EFFECTOR.faa
├── report.html                  browsable summary
├── summary.json                 counts + the exact parameters used
├── id_map.tsv                   internal ID ↔ original getorf header
└── intermediate/                every raw tool output, kept by default
results/batch_summary.tsv        one line per genome
```

### Key columns

| column | meaning |
|---|---|
| `has_SP`, `SP_cleavage_site` | SignalP call and cleavage position |
| `n_TM_helices` | helices *outside* the first `--tm-ignore-first` aa |
| `passes_secretion_funnel` | `has_SP` AND TM filter passed |
| `EffectorP_call` | Cytoplasmic / Apoplastic / Both / Non-effector |
| `hmm_classes`, `hmm_best_evalue` | which class model hit, and how well |
| `motif_RxLR_EER`, `motif_CRN_canonical` | independent regex evidence |
| `evidence_level` | weak → very_strong, counting independent lines of evidence |

`evidence_level` is the column to sort on. A candidate that is secreted,
EffectorP-positive, hits the CRN HMM *and* carries LFLAK + HVLVxxP is a very
different object from one that only scrapes past the E-value cutoff.

---

## Things that will bite you

**Six-frame ORFs are not genes.** `getorf --minsize 90` on an oomycete genome
returns on the order of 10⁵–10⁶ ORFs, most of them spurious. That is fine if
you are deliberately hunting for effectors missed by gene annotation — which
is the point of the assembly-first design — but it means your false-discovery
rate is set almost entirely by the HMM cutoffs, not by the secretion funnel.
Feed the tool a predicted proteome (`-i proteome.faa`) when you want a
conservative catalogue, and the assembly when you want recall.

**PF16810 is a weak RxLR model.** It was built from 18 seed sequences. Treat
the `motif_RxLR_EER` column as a first-class result, not a footnote — for
RxLRs the positional regex often outperforms the Pfam HMM.

**Your in-house models have no GA line.** `128_CRN_model.hmm` and
`pfam_128_CRN_model.hmm` fall back to `--evalue` (default `1e-5`). Calibrate
that against a positive control set before quoting counts. See
`models/README.md`.

**A signal peptide looks like a TM helix.** TMHMM routinely calls one helix
inside the N-terminal signal peptide, which would throw away most true
effectors. EffectorHunt ignores helices starting within the first 60 aa
(`--tm-ignore-first`). If you set that to 0 your effector count will collapse.

---

## User-defined motifs

Motifs live in `config/motifs.yaml` and are fully user-definable — nothing
about RxLR or CRN is hard-coded. Each motif becomes its own column in the
output, and class rules say how motifs combine into a call.

```bash
effectorhunt classify -o results/ --list-motifs
```

Define one on the command line:

```bash
effectorhunt classify -o results/ --classes MYCLASS \
  --motif 'LxAR=L.AR@cleavage:0-40#MYCLASS' \
  --motif 'DEER2=[DE][DE][KR]@after:LxAR:0-60#MYCLASS' \
  --motif-class 'MYCLASS=LxAR+DEER2'
```

Anchors: `n_term`, `cleavage` (relative to the SignalP cleavage site),
`c_term`, `anywhere`, `after:<motif>`. In class rules `+` means all required
and `|` means any one required; `forbid:` in the YAML excludes matches.

A class can be defined by motifs alone, with no HMM at all. Motif scanning
runs over **every ORF**, not just the HMM/EffectorP candidates — that recall is
the point, since PF16810 misses many genuine RxLRs. Use `--no-motif-assign` if
you want motif columns recorded but only HMM evidence to assign a class.

---

## Iterative HMM search (higher recall, and how it goes wrong)

```bash
effectorhunt classify -o results/ --classes CRN --iterate 3
```

Each round runs `hmmsearch -A` to collect an alignment of the hits that pass
the **inclusion** threshold, rebuilds the profile with `hmmbuild`, and searches
again. This finds divergent family members a single pass misses.

It also drifts. Borderline hits widen the profile, the wider profile recruits
more borderline hits, and by round 4 you can be reporting recruited noise. On a
six-frame ORF set the feedback is much stronger than on a proteome. Three
guards, all visible in the output:

| flag | default | what it does |
|---|---|---|
| `--incl-evalue` | `1e-10` | what may **rebuild** the profile. Keep it far stricter than `--evalue`, which only controls what is **reported**. |
| `--max-growth` | `2.0` | stop if a round recruits more than 2x the current member count, and say so |
| — | — | every hit carries `recruited_at_iter` in the master table |

Sort by `recruited_at_iter` before you quote any count. Iteration-1 hits are
your curated model's. Anything from iteration 3+ should be eyeballed. If a run
stops early with a growth warning, that is the tool telling you the profile was
about to be corrupted — do not raise `--max-growth` to get past it.

Start with `--iterate 2`, compare the counts, and only go further if the new
hits look real.

---

## Training your own class model

`effectorhunt build-model` replaces `Downstream/newmotif_pred` +
`iteration.py`: CD-HIT → per-cluster MSA → `hmmbuild` → `hmmsearch` → recruit
new members → repeat until the member set stops growing.

```bash
effectorhunt build-model \
    --seeds 128_Phytophthora_CRN.fa \
    --db    all_proteomes.faa \
    -o models/CRN_trained --class CRN \
    --identity 0.9 --min-cluster-size 10 --aligner mafft --evalue 1e-5
```

Outputs `models/CRN_trained/CRN_model.hmm` (all cluster profiles concatenated,
`hmmpress`ed if HMMER is available) and `CRN_members.faa` (the converged
family). Register it:

```bash
effectorhunt predict -i genome.fna -o out/ --classes CRN \
    --custom-model CRN=models/CRN_trained/CRN_model.hmm:1e-8
```

**`--db` must be a real search space.** The original workflow searched the
cluster HMMs against the seed file itself, so no iteration could ever recruit
a new sequence and convergence was guaranteed by construction. Pass a proteome
or a full ORF set. EffectorHunt warns loudly if `--db` looks like the seeds.

**Seeds are unioned with hits each round**, not replaced. The original
replaced them, which let the family drift away from its own training set
whenever a model failed to re-detect one of its seeds.

---

## Testing

```bash
pip install -e ".[dev]"
pytest -q
```

The tests cover every external-tool output parser using recorded fixtures, so
they run without SignalP, TMHMM, EffectorP or HMMER installed.
