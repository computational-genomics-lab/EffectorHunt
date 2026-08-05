# Drop your HMM profiles here

`config/models.yaml` expects these filenames. Copy the files you already have
into this directory:

| file | class | notes |
|---|---|---|
| `RxLR_PF16810.hmm` | RXLR | Pfam PF16810.9, has a GA line (26.9) so `use_ga: true` works |
| `CRN_PF20147.hmm` | CRN | Pfam CRN model |
| `128_CRN_model.hmm` | CRN | your in-house `clustered_CRN`, 653 positions / 482 seqs, **no GA line** |
| `pfam_128_CRN_model.hmm` | CRN | combined Pfam + in-house |
| `WYL_PF18488.hmm` | WYL | Pfam PF18488 |
| `RXLR_inhouse.hmm` | RXLR | your in-house RxLR model (rename to this, or edit models.yaml) |

Anything not present is reported as a hard error at startup rather than
silently skipped — remove the entry from `config/models.yaml` if you do not
have that model.

## Do not let your sync overwrite this directory

The `.hmm` files live here but are not part of the package. If you copy the
whole `EffectorHunt/` tree from another machine, exclude `models/` or you will
delete them:

```bash
rsync -av --exclude 'models/*.hmm' src/EffectorHunt/ ~/EffectorHunt/
```

---

## The WY domain (class `WY`)

There is **no Pfam entry** for the oomycete WY fold. Two routes:

**1. Use the published HMM (preferred).** Wood et al. 2020 built a WY HMM from
WY sequences in three *Phytophthora* species and reported a low false-positive
rate. Their scripts and models are linked from the paper and from
<https://bremia.ucdavis.edu/effectorO.php>. Save it here as `WY_domain.hmm`.

**2. Bootstrap one from your own data (no external files needed).**

`hmmsearch -A` writes a Stockholm alignment of the *aligned domain regions* of
every hit, not the full-length sequences. That is exactly the input `hmmbuild`
needs for a domain-level model:

```bash
cd ~/EffectorHunt
SEEDS=/home/sutripa/hm_models/RXLR/128_Phytopthora_RXLR.fa

# 1. collect the aligned WY-repeat regions PF16810 matches (~3 per protein)
hmmsearch -A /tmp/wy_seed.sto --domE 1e-5 models/RxLR_PF16810.hmm "$SEEDS" > /tmp/wy_boot.out
grep -c "^[^#/]" /tmp/wy_seed.sto        # sanity: should be hundreds of rows

# 2. build a domain-level profile from them
hmmbuild -n WY_domain --amino models/WY_domain.hmm /tmp/wy_seed.sto

# 3. check it recovers the seeds, then look at what it adds
hmmsearch -E 1e-5 models/WY_domain.hmm "$SEEDS" | head -30
```

**Know the limitation before you use it.** A model bootstrapped from PF16810
hits is partly circular: it will find what PF16810 finds, plus near
neighbours. The WY-domain proteins that carry *no* RXLR motif — the ones Wood
et al. found to be host-recognised, and the main reason to want this class —
may still be missed, because they are not in the seed set. Route 1 avoids
this. Use the bootstrap to get moving, and swap in the published HMM when you
have it.

You can push the bootstrap outward with iteration, which is what
`build-model` is for:

```bash
effectorhunt build-model \
  --seeds /tmp/wy_hits.faa --db <a real proteome> \
  -o models/WY_trained --class WY \
  --identity 0.6 --min-cluster-size 5 --evalue 1e-5 --max-iters 3
```

**3. Build from full-length WY-containing RxLR effectors** (weaker — the
non-domain regions dominate the alignment):

```bash
effectorhunt build-model \
  --seeds /home/sutripa/hm_models/RXLR/128_Phytopthora_RXLR.fa \
  --db    <a real proteome, NOT the seeds> \
  -o models/WY_trained --class WY \
  --identity 0.6 --min-cluster-size 5 --evalue 1e-5
```

Note `--identity 0.6`, much lower than the 0.9 used for CRN. WY domains are
sequence-divergent — that is the entire point of the fold — so clustering at
90% identity produces many singleton clusters and no usable model. Expect to
tune this. Verify against a held-out set before trusting the counts.

Do **not** confuse this with PF18488 ("WYL_3"), which is a bacterial
CRISPR-associated regulator that happens to share the letters.

---

## Why there is no in-house RXLR HMM (tested, and it does not work)

We tried. Using the identical procedure that took the WY model from 15% to 92%
held-out recall — 6,787 RxLR-positive training sequences from 13 oomycete
genomes (`strict_RXLR_or_HMM` column of the Wood et al. motif table), *Bremia*
held out, three rounds of align-and-rebuild:

| round | held-out recall (298) | false positives (2000) |
|---|---|---|
| r2 | 25 (8.4%) | 20 |
| r3 | 28 (9.4%) | 25 |

Compare WY: 36/39 (92%). And only 1,175 of 6,787 training sequences could be
aligned at all (`nseq 1175`, E<=10).

**This is a property of the biology, not a tuning failure.** The RxLR label is
essentially a 4-residue string at a position relative to the signal peptide
cleavage site. A profile HMM models a conserved fold across a window; it cannot
represent "R.LR appears roughly 30-60 residues in". That is a positional regex,
which EffectorHunt already implements (`config/motifs.yaml`, motif `RxLR`, with
`require_anchor` so it only fires when a cleavage site is known).

This is also why PF16810 has only 18 seed sequences, and why the WY domain was
described at all — the conserved *structure* in cytoplasmic oomycete effectors
is the C-terminal WY fold, not the N-terminal motif.

**Correct RxLR strategy, in order of value:**

1. the positional RxLR-EER regex (motif engine) — the right tool for a motif
2. the WY domain HMM — catches the fold, including the ~81% of WY effectors
   that carry no canonical RxLR
3. PF16810 — weak, but free and specific; keep it with its GA threshold

Do not spend more time on an in-house RxLR profile.

---

## Calibrating cutoffs

### Concrete procedure for the two in-house CRN models

Neither `128_CRN_model.hmm` nor `pfam_128_CRN_model.hmm` carries a GA line, so
both run on `--evalue` (default `1e-5`), which is a guess until you check it.
Use a positive set and a shuffled negative set:

```bash
POS=/home/sutripa/hm_models/all_128_effectors_fix.fa

# negative control: same composition, no real domains (esl-shuffle ships with HMMER)
esl-shuffle --amino -N 2000 "$POS" > /tmp/shuffled.faa

for M in 128_CRN_model pfam_128_CRN_model CRN_PF20147; do
  hmmsearch -E 100 --tblout /tmp/${M}.pos.tbl models/${M}.hmm "$POS"      > /dev/null
  hmmsearch -E 100 --tblout /tmp/${M}.neg.tbl models/${M}.hmm /tmp/shuffled.faa > /dev/null
  echo "== $M"
  echo -n "  worst true positive E-value: "
  grep -v '^#' /tmp/${M}.pos.tbl | awk '{print $5}' | sort -g | tail -1
  echo -n "  best  shuffled  E-value: "
  grep -v '^#' /tmp/${M}.neg.tbl | awk '{print $5}' | sort -g | head -1
done
```

Set each model's `evalue:` in `config/models.yaml` between those two numbers.
If they overlap, the model cannot separate signal from composition bias at any
threshold and should not be used for counting.

The two in-house models have no gathering threshold, so they run on E-value
alone (`--evalue`, default `1e-5`). Before you quote counts in a paper,
benchmark them: run EffectorHunt over a proteome with a curated positive set
(e.g. the *P. infestans* T30-4 RxLR/CRN catalogue), then pick the E-value where
sensitivity and precision cross. `intermediate/05_hmm/*.domtbl` contains the
full score distribution you need for that.

## Adding a class

Either add a block to `config/models.yaml`, or pass it at runtime:

```bash
effectorhunt -i genome.fna -o out/ --classes MYCLASS \
  --custom-model MYCLASS=/path/to/my_model.hmm:1e-8
```
