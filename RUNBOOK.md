# RUNBOOK — from here to a frozen library and two discovered proteomes

Read step 0 before touching anything.

---

## 0. Nothing gets uploaded from the server

The direction of travel is **Windows → server**, one way. Your validation data,
proteomes and licensed tools already live on aryabhatt and should stay there —
`DATA_LOCATIONS.md` is explicit that they are deliberately out of git. The only
thing that moves is code, and `sync.sh` already does that correctly.

Two naming collisions to hold in your head, because they will bite:

| path | what it is |
|---|---|
| `~/validation/` | **your data** — HaRxL, PvRXLR, CRN sets, POOE. Not in git. |
| `~/EffectorHunt/validation/` | **scripts** — `run_validation.sh`, `secretome_e2e.sh` |
| `~/EffectorHunt/config/models.yaml` | the **0.6.0** registry (different schema) |
| `~/EffectorHunt/models.yaml` | the **two-loop** registry. Do not merge them. |

### The one thing that would invalidate the paper

`~/validation/HaRxL_baxter134.faa` and `~/validation/PvRXLR_functional_83.faa`
are your **truth sets**. They are the obvious thing to reach for as build
seeds, and they must never be. The same goes for `crn_test_JAAC.faa`,
`crn_test_XXXX.faa`, `crn_train_holdout.faa` and `pcin/crn_curated_213.faa`.
Seeds train the library; truth measures it. If they overlap, every recall
number in `BENCHMARK_PROTOCOL.md` is circular and a reviewer will find it.

Step 6 below runs `bench-leak` to prove they did not overlap. Do not skip it.

---

## 1. Sync the code up

From **MobaXterm on Windows**, not from the server:

```bash
cd /drives/c/Users/Lab-206/Downloads/EffectorHunt_new_/EffectorHunt
bash sync.sh            # dry run - read the file list
bash sync.sh --go       # actually sync, then runs the tests on the server
```

New files this carries across:

```
effectorhunt/twoloop/inflate.py          the shared loop
effectorhunt/twoloop/{build,genome,cli}.py   adapters + the verify fix
models.yaml                              two-loop class registry
TWOLOOP.md  RUNBOOK.md
scripts/eh_inventory.sh
tests/test_inflate.py  tests/test_secretome_formats.py  tests/fixtures/*
validation/secretome_e2e.sh
```

`sync.sh` excludes `*.faa`, `*.tsv` and `models/*.hmm` by design, so none of
your server-side data or HMMs can be overwritten by this.

---

## 2. Inventory the server — run this before anything else

```bash
cd ~/EffectorHunt
bash scripts/eh_inventory.sh
```

It changes nothing and answers the four questions that decide whether the
engine can run: which of the seven tools are on PATH, whether a frozen library
exists and verifies, where the seed / pool / truth FASTAs really are, and which
`models.yaml` paths are still unresolved.

**Paste the whole output back into the chat.** Steps 5 onward depend on it.

Expect at least these two to come back `MISSING`, because they are the
`# CHECK` lines nobody has resolved yet:

```
build.seeds  data/seeds/rxlr_PF16810_hits.faa   <-- MISSING
build.pool   data/pool/protein_pool.faa         <-- MISSING
```

`DATA_LOCATIONS.md` says the RXLR seed set lives in `data/provenance/`, not
`data/seeds/`. One of the two is wrong; the inventory tells you which.

My working hypothesis, to be confirmed by the inventory *(guess)*: the
`# CHECK: 131,202 proteins` pool is `~/proteomes/Psojae_P6497_v3.faa` plus
`~/proteomes/Pram_NA1_principal.faa` concatenated. If the counts add up, that
pool is also clean with respect to the truth sets — HaRxL is *H. arabidopsidis*
and PvRXLR is *P. viticola*, neither of which is in it.

---

## 3. Tests that need no external tools

These run anywhere and catch a broken sync immediately:

```bash
cd ~/EffectorHunt
python3 -m pytest tests/test_inflate.py tests/test_secretome_formats.py -q
```

Expect **25 passed**. If `test_secretome_formats.py` fails, the fixtures did not
arrive — check `tests/fixtures/` exists.

Then the full suite, which needs hmmer / cd-hit / mafft / getorf:

```bash
python3 -m pytest tests/ -q
```

---

## 4. Secretome wiring check — on a SMALL subset first

This is the step that has never run against the real SignalP 5 and TMHMM 2.
Do it on ~2,000 sequences first so a format surprise costs minutes, not a
whole proteome.

```bash
mkdir -p ~/eh_runs
head -c 2000000 ~/proteomes/Psojae_P6497_v3.faa > ~/eh_runs/subset.faa
grep -c '^>' ~/eh_runs/subset.faa

EFFECTORP=~/tools/EffectorP-3.0/EffectorP.py ORG=euk \
  bash validation/secretome_e2e.sh ~/eh_runs/subset.faa models.yaml ~/eh_runs/wiring
```

It prints which of the seven tools ran and flags any column that came back
all-`NA`. What you want to see:

```
signal_peptide  {'yes': ..., 'no': ...}
tm_helices      {'0': ..., '1': ...}
secreted        {'yes': ..., 'no': ...}
effectorp       {'Cytoplasmic effector': ..., 'Non-effector': ...}
```

Any column that is `{'NA': n}` means that tool's output was not parsed — send
me the first 5 lines of the offending file in `~/eh_runs/wiring/tools/` and I
will fix the parser. This is the most likely place for something to break,
because the SignalP 5 and TMHMM 2 parsers have only ever seen my fixtures.

**This step needs a frozen library to exist.** If the inventory said there is
none, do step 5 first and come back.

---

## 5. Build the RXLR library — loop 1

Fill the two paths the inventory flagged, then:

```bash
cd ~/EffectorHunt
python3 -m effectorhunt.twoloop build \
    --models models.yaml --cls RXLR \
    --outdir models --name rxlr_v1.1 \
    --species "P. sojae P6497" "P. ramorum NA1" \
    --threads 16
```

Watch `per_iteration` in the printed JSON. What each ending means:

| `stop_reason` | what to do |
|---|---|
| `converged: no new confirmed sequences` | good — this is the intended ending |
| `growth above cap` | a round more than doubled the seed set. Inspect that round before raising `growth_cap`; this is the drift brake doing its job |
| `decoy recruited` | a shuffled sequence passed the motif gate. **Stop.** The profiles are hitting noise — do not freeze this |
| `gate rate below floor` | precision drifting; the July 0.80 floor caught it |
| `max iterations reached` | not converged. Usable but not stable — say so if you report it |

---

## 6. Prove there is no leakage — do not skip

```bash
python3 -m effectorhunt.twoloop bench-leak \
    --truth-faa ~/validation/HaRxL_baxter134.faa \
    --train-faa models/rxlr_v1.1.train.faa \
    --workdir ~/eh_runs/leak_harxl --evalue 1e-10

python3 -m effectorhunt.twoloop bench-leak \
    --truth-faa ~/validation/PvRXLR_functional_83.faa \
    --train-faa models/rxlr_v1.1.train.faa \
    --workdir ~/eh_runs/leak_pvrxlr --evalue 1e-10
```

`0 truth sequences have a training hit` is what you want. A non-zero count is
not fatal — homology between a training set and a benchmark can be real
biology — but it must be **reported** in `VALIDATION.md`, per-sequence, not
quietly absorbed into a recall figure.

---

## 7. Freeze and verify

`build` already writes the library read-only with a manifest. Confirm:

```bash
python3 -m effectorhunt.twoloop verify --manifest models/rxlr_v1.1.manifest.json
ls -l models/rxlr_v1.1.hmmlib          # expect -r--r--r--
```

Then point `models.yaml` at it:

```yaml
  RXLR:
    library:  models/rxlr_v1.1.hmmlib
    manifest: models/rxlr_v1.1.manifest.json
```

Note the known limitation in `TWOLOOP.md`: `hmmbuild` stamps a `DATE` line, so
this hash proves the library has not been *edited since freezing*, not that it
can be rebuilt byte-identically. Decide before the paper whether you want the
three-line fix.

---

## 8. Discover — loop 2, once per proteome

```bash
for P in Psojae_P6497_v3 Pram_NA1_principal; do
  EFFECTORP=~/tools/EffectorP-3.0/EffectorP.py ORG=euk \
    bash validation/secretome_e2e.sh ~/proteomes/$P.faa models.yaml ~/eh_runs/$P
done
```

Per proteome you get `results_final.tsv`, `results_iter<N>.tsv`, `RXLR.faa`,
`EFFECTORS_unclassified.faa` and `summary.json`. The frozen library's sha256 is
checked before and after each run and the run aborts if it moved.

Sanity checks before you believe any of it:

- `summary.json` → `classes.RXLR.threshold_bits` is **> 0**. A `0.0` means
  decoy calibration silently disabled thresholding — that was the July bug.
- `stop_reason` is a `converged: …`, not `decoy recruited`.
- `n_calls` ≥ `n_recruited`; the gap is the motif-less effectors, which is the
  behaviour you wanted preserved.

---

## 9. Then, and only then, CRN

`models.yaml` still says CRN is disabled because *"seeds + truth set exist
(none as of Sept 2026)"*. That is now stale — `~/validation/crn/` has
`crn_training_482.faa`, `crn_decoys.faa` and three separate test splits.
Uncomment the CRN block, set

```yaml
    build: {seeds: <path to crn_training_482.faa>, pool: <same pool>, ...}
    motif: {regex: "L.LFLAK", window: [1, 90]}
```

and repeat steps 5–8. Keep `crn_test_JAAC.faa`, `crn_test_XXXX.faa` and
`pcin/crn_curated_213.faa` strictly for `bench-leak` and recall, never as seeds.

WY stays `iterate: false` until it has a benchmark — it has no string motif, so
recruitment would rest on the profile and the decoy guard alone.

---

## Where to start

**Step 1, then step 2, then paste me the inventory output.** Everything after
that is conditional on what it says.
