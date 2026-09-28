# EffectorHunt — two-loop architecture

Target state, gap analysis against the current tree, and build order.
Written against `EffectorHunt_new_/EffectorHunt` @ 2026-09-21.

---

## 0. Verdict first

You are not missing the loops. You have **three** of them, two of which
are the same loop and one of which silently breaks the freeze you want.

| # | Where | What it does | Verdict |
|---|-------|--------------|---------|
| 1 | `effectorhunt/buildmodel.py::build_model` | seeds → CD-HIT → MSA → hmmbuild → hmmsearch → union → converge | **This is Loop 1.** Keep, generalise. |
| 2 | `effectorhunt/hmm.py::search_model` (`hmm_iterations > 1`) | jackhmmer-style profile iteration *during classification* | **Delete from Loop 2.** This is the bug. |
| 3 | `Downstream/iteration.py` + `newmotif_pred` (Snakemake) | legacy version of #1 | Archive. `buildmodel.py`'s docstring already lists the three ways it was wrong. |

And motif search is **already implemented and already wired into
characterisation** — `effectorhunt/motifs.py` + `config/motifs.yaml`, called from
`pipeline.stage_classify`, with cleavage-anchored windows, `after:<motif>`
chaining, per-class rules, HMM-free classes, and user-defined motifs via
`--motif` / `--motif-class`. RXLR, RXLR_LIKE, CRN, WY rules ship in the default
registry.

So the actual work is not "add two loops and motif search". It is:

> **Draw a hard boundary between the loop that may write models and the loop
> that may only read them — and make Loop 1 emit a calibrated, hashed, frozen
> artifact so that boundary is enforceable.**

### The single defect that makes this urgent

`hmm.py::search_model` rebuilds the class profile *at discovery time*, per
genome, from that genome's own hits. Your own docstring records the
consequence: WY added 3–5 hits per round for seven rounds, 166 → 191, never
converging. That means the RXLR/CRN/WY model that classified *P. sojae* is not
the model that classified *P. infestans*. Every number in
`BENCHMARK_PROTOCOL.md` and `VALIDATION.md` is therefore conditional on a model
that no longer exists anywhere on disk. A reviewer who asks "which HMM produced
Table 2?" currently has no answer. *(certain — it follows directly from
`search_model` writing `sub/iter{N}.hmm` and using it for the next round.)*

---

## 1. The invariant

Say it once, enforce it everywhere:

> **The class set is OPEN during library preparation and CLOSED during
> discovery.**

- Loop 1 may create classes, mutate profiles, and set thresholds. It ends in a
  freeze.
- Loop 2 may create *candidates* and annotate them. It may never write to
  `models/`.
- The only path from Loop 2 back to Loop 1 is an explicit, versioned
  `library promote`, which re-enters Loop 1 and re-freezes.

Biology is unchanged. Only the write permissions change.

---

## 2. Loop 1 — library preparation (freezes)

```
config/library.yaml          training corpus + seed sets + decoy set
        │
        ▼
  ┌── for each class c in {RXLR, CRN, WY, …user-defined…} ────────────┐
  │                                                                   │
  │   seeds_c ──► CD-HIT (-c 0.90)                                    │
  │                 └─► clusters ≥ min_size                           │
  │                        └─► MAFFT ──► hmmbuild ──► profiles_c      │
  │                                          │                        │
  │                                          ▼                        │
  │                            hmmsearch vs TRAINING DB               │
  │                                          │                        │
  │                          ┌───────────────┴───────────────┐        │
  │                          ▼                               ▼        │
  │                 hmmsearch vs DECOY DB            new hits          │
  │                 (shuffled + negatives)                │           │
  │                          │                            │           │
  │                  FP > ceiling? ──► raise threshold    │           │
  │                                    or reject round    │           │
  │                                                       ▼           │
  │                             seeds_c := seeds_c ∪ hits ────► repeat │
  │                             until n_new == 0                      │
  └───────────────────────────────────────────────────────────────────┘
        │
        ▼
  unassigned pool = secreted/effector-like − ⋃ classes
        │
        ├─► CD-HIT ──► clusters ≥ min_size ──► hmmbuild ──► search
        │                                                     │
        │        cluster with no overlap against any existing  │
        │        class member set  ──►  register NOVEL_00n  ───┘
        │
        └─► any new class registered?  ──YES──► back to the class loop
                                       ──NO───► outer convergence
        │
        ▼
  calibrate_score.py per profile → min_score, recall, decoy FP, bg FP
        │
        ▼
  FREEZE → models/<library>/v1/   (hashed, read-only, manifest)
```

Two loops are nested here and both must terminate:

- **inner** (per class): converges on sequence recruitment — `n_new == 0`.
  Already implemented, already unions instead of replacing.
- **outer** (across classes): converges on *class* creation — no novel class
  registered in a full pass. This is the "inflates until no new effector class"
  behaviour you described, and it is the part that does not exist yet.

### What Loop 1 is missing today

| Missing | Where it goes | Why it matters |
|---|---|---|
| Multi-class driver | new `effectorhunt/library.py` | `build-model` handles one class per invocation |
| Novel-class pass | `library.py` | this is the outer loop |
| Decoy guard per iteration | `buildmodel.build_model` | iterative HMM inflation is PSI-BLAST; without negatives it drifts and you cannot see it |
| Threshold calibration as a *build step* | fold `scripts/calibrate_score.py` into build | `_finalise()` currently ends with `"The combined model has NO gathering threshold"` — an uncalibrated model cannot be meaningfully frozen |
| Freeze / manifest / hashes | `library.py` | nothing currently pins which bytes produced which table |

### Threshold policy — already settled by your own data, so encode it

`hmm.py`'s docstring and `config/models.yaml`'s RXLR block both show that
E-values do not transfer across database sizes (89% → 80% → genome scale), and
that `min_score` does. **The frozen library stores `min_score` per profile, not
`evalue`.** E-value stays as a fallback only for Pfam models with a GA line.
Do not let a run-time `--evalue` override a frozen threshold; make it an error.

---

## 3. Loop 2 — discovery & characterisation (reads only)

Current stages 1–3 stay exactly as they are, including the deliberate topology
choice that stage 3 searches the **full ORF set**, not just EffectorP positives
(CRNs lack signal peptides; WY proteins are largely intracellular). A new
stage 4 carries the per-run inflation.

```
genome / proteome
   │
   ├─ stage 1  secretome    getorf → SignalP → TM filter
   ├─ stage 2  effectors    EffectorP 3.0
   │
   ├─ stage 3  classify     ── FROZEN LIBRARY (read-only) ──┐
   │                        hmmsearch, single pass,          │
   │                        library thresholds               │
   │                              +                          │
   │                        MOTIF SCAN (motifs.yaml +        │
   │                        user --motif), cleavage-anchored │
   │                              ↓                          │
   │                        class call = HMM ⊕ motif rule    │
   │                        characterisation columns:        │
   │                          RxLR position, dEER offset,    │
   │                          LFLAK/HVLVxxP, WY unit count   │
   │                                                          │
   └─ stage 4  discover  ◄───────────────────────────────────┘
        │
        │   unclassified = candidates with no library class
        │        │
        │        ▼
        │   ┌─ CD-HIT ─► clusters ≥ min_size ─► MAFFT ─► hmmbuild ─┐
        │   │                                                      │
        │   │        hmmsearch vs THIS RUN's ORF set only          │
        │   │                      │                               │
        │   │            new members? ──YES──► union ──────────────┘
        │   │                      │
        │   │                     NO
        │   │                      ▼
        │   │   motif enrichment scan on each new cluster
        │   │   (recurrent positional pattern → proposed motif)
        │   │                      ▼
        │   └──► runs/<g>/discovery/candidates/NOVEL_00n.hmm
        │        runs/<g>/discovery/candidate_motifs.yaml
        │        runs/<g>/discovery/provenance.json
        │
        ▼
   report.html + effectorhunt_results.tsv
   (library classes = final; novel candidates = clearly flagged, separate table)
```

**Stage 4 writes nothing into `models/`.** Ever. That is the whole point.

### Motif search in characterisation — what to add

The engine exists; these are the gaps:

1. **Motif evidence must be a column, not a verdict** — already true
   (`motif_assign` / `--no-motif-assign`). Keep it that way and make the
   frozen library carry the *combination rule* per class (HMM-only,
   motif-only, HMM∧motif, HMM∨motif) so it cannot change between runs.
2. **WY unit counting.** WY is a repeat fold; a protein with 4 WY units is
   biologically different from one with 1. Iterate the WY profile along the
   sequence and report `wy_units` + spans. This is a legitimate per-protein
   iteration inside Loop 2 — it does not modify the model. *(likely — I have
   not read `report.py`; if a `wy_units` column already exists, skip this.)*
3. **User-defined motifs** stay a `motifs.yaml` edit plus `--motif`. Unless the
   user names classes explicitly, the default class set remains exactly
   `RXLR, CRN, WY`.
4. **Motif-seeded novel classes.** In stage 4, a candidate cluster whose
   members share a recurrent cleavage-anchored pattern gets that pattern
   written to `candidate_motifs.yaml` for human review — never auto-adopted.

---

## 4. The bridge (the only way loop 2 feeds loop 1)

```
effectorhunt library promote \
    --from runs/Psojae_P6497/discovery/candidates \
    --into models/oomycete \
    --bump minor
```

This copies the candidate seeds into `config/library.yaml`, **re-runs Loop 1
from the start** (so the new class is calibrated and decoy-checked like every
other), and freezes `v1.1`. Runs pinned to `v1` keep reproducing `v1` numbers.

Rationale, stated plainly: if stage 4's candidates joined the library
automatically, the classifier would change on every genome you process, no two
runs would be comparable, and the benchmark would be unfalsifiable. You would
also have no defence when a reviewer asks whether "novel class NOVEL_007" is
anything other than a cluster of six-frame ORF artefacts.

---

## 5. Frozen library artifact

```
models/oomycete/v1/
├── library.json              ← manifest, hashes, thresholds, provenance
├── classes/
│   ├── RXLR/RXLR.hmm         (+ .h3{f,i,m,p})
│   ├── CRN/CRN.hmm
│   ├── WY/WY.hmm
│   └── NOVEL_001/…
├── motifs.yaml               ← frozen copy of the registry used
├── members/<CLASS>.faa       ← converged member sets (for promote + audit)
├── calibration/<CLASS>.tsv   ← score sweep: recall / decoy FP / bg FP
└── convergence.log           ← per-iteration counts, both loops
```

```json
{
  "library": "oomycete",
  "version": "1.0.0",
  "frozen_at": "2026-09-21T11:40:00+05:30",
  "training_corpus": [{"name": "Psojae_P6497_v3", "sha256": "…", "n_seq": 82623}],
  "decoy_set": {"path": "…", "sha256": "…", "n_seq": 2000},
  "tools": {"cd-hit": "4.8.1", "mafft": "7.520", "hmmer": "3.4"},
  "classes": {
    "RXLR": {
      "profiles": [{"name": "RXLR_c0", "sha256": "…", "min_score": 12.5}],
      "motif_rule": "HMM or (RxLR and EER)",
      "calibration": {"recall": 0.27, "decoy_fp": 0.0, "bg_fp": 0.009},
      "n_members": 431,
      "iterations": 4,
      "converged": true
    }
  }
}
```

`load_library()` recomputes every hash on open. Mismatch → hard error, not a
warning. `stage_classify` refuses to run against an unfrozen directory.

---

## 6. Module and CLI changes

```
effectorhunt/
  library.py      NEW   multi-class Loop 1 driver, novel-class pass,
                        freeze/load/verify, promote
  buildmodel.py   EDIT  + decoy guard, + calibration call, + per-iteration
                        purity stats into convergence.log
  discover.py     NEW   stage 4 (Loop 2 inflation) — reuses buildmodel's
                        cdhit/align/hmmbuild helpers, run-local outputs only
  hmm.py          EDIT  remove the model-rebuilding branch of search_model;
                        keep single-pass + threshold_flags (which is good).
                        The iteration machinery moves to discover.py.
  pipeline.py     EDIT  stage_classify reads a Library object, not
                        config/models.yaml; + stage_discover
  stages.py       EDIT  add DISCOVER = "discover" as stage 4; STAGE_PARAMS
                        entry: library_version, discover_identity,
                        discover_min_cluster, discover_max_iters
  config.py       EDIT  library_path + library_version; models.yaml becomes
                        a *generated* file inside the library
  report.py       EDIT  separate "library classes" and "novel candidates"
                        tables; characterisation columns
cli.py            EDIT  new: library build | freeze | verify | promote | show
                        new: discover
                        classify gains --library
```

CLI shape:

```bash
# Loop 1 — once, then frozen
effectorhunt library build   --config config/library.yaml --out models/oomycete/v1
effectorhunt library freeze  models/oomycete/v1
effectorhunt library show    models/oomycete/v1

# Loop 2 — per genome, reproducible
effectorhunt predict  -i Psojae_P6497_v3.faa -o runs/Psojae \
                      --library models/oomycete/v1 --classes RXLR,CRN,WY
effectorhunt discover -o runs/Psojae --max-iters 10

# bridge — deliberate, versioned
effectorhunt library promote --from runs/Psojae/discovery/candidates \
                             --into models/oomycete --bump minor
```

---

## 7. Build order

Do these in order. Each step leaves the tree working.

| # | Step | Effort | Why here |
|---|------|--------|----------|
| 1 | `library.py`: `Library`, `load_library()`, `freeze()`, `verify()`. Wrap the **existing** `models/*.hmm` + `config/models.yaml` as `models/oomycete/v0` by hand. | ~1 day | Gives you the artifact type before any science changes. Nothing else can be enforced until this exists. |
| 2 | `stage_classify` takes `--library`; hash check on open. | ~half day | Boundary now enforceable. |
| 3 | **Hard-set `hmm_iterations = 1` in classify.** Move the iteration code to `discover.py`. | ~half day | Stops the silent drift. Re-run one genome and diff against the old result — that diff is your evidence that it mattered. |
| 4 | Fold `calibrate_score.py` into `build-model`; emit `calibration/<CLASS>.tsv` + `min_score`. Fail the build if no threshold could be set. | ~1–2 days | Highest-value single change. Kills the "NO gathering threshold" warning and makes v1 defensible. |
| 5 | Decoy guard inside `build_model`'s iteration (you already have `shuffle_fasta.py` and a 2,000-seq background). | ~1 day | Without this the outer loop inflates into noise and you cannot tell. |
| 6 | `library.py`: multi-class driver + novel-class pass + outer convergence. | ~2–3 days | Loop 1 complete. |
| 7 | Build and freeze `models/oomycete/v1`. Re-run `BENCHMARK_PROTOCOL.md` against it. | ~1 day + compute | This is the number that goes in the paper. |
| 8 | `discover.py` (stage 4) + motif enrichment on candidate clusters + report split. | ~2–3 days | Loop 2 complete. |
| 9 | `library promote`. | ~half day | Bridge. |

Steps 1–4 are the ones that change what your manuscript can claim. Steps 6–9
are what make it a pipeline other people can run.

---

## 8. Risks / caveats

- **Step 3 will change your numbers.** Removing classification-time iteration
  lowers recall on divergent members. That is correct — the recall it was
  buying was unreproducible. Report both, once, in `FINDINGS.md`.
- **Novel-class discovery on six-frame ORFs will produce garbage clusters.**
  `pipeline.py` already warns above 1M ORFs. Gate stage 4 behind a minimum
  cluster size (≥10) *and* a requirement that ≥50% of members are
  SignalP-positive or EffectorP-positive, or you will be curating translation
  artefacts.
- **`Downstream/nohup.out` is 408 MB.** Keep it out of the repo and out of any
  archive you ship.
- I have not read `motifs.py`, `report.py`, `config.py` or `predictors.py` in
  full — items marked *(likely)* above may already be handled.
