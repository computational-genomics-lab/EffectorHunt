<div align="center">

# 🧬 EffectorHunt

### Calibrated, class-aware prediction of oomycete effectors

**RxLR · Crinkler · WY · and whatever class you define yourself**

[![version](https://img.shields.io/badge/version-0.8.0-0b7285)](https://github.com/computational-genomics-lab/EffectorHunt/releases)
[![license](https://img.shields.io/badge/license-MIT-2b8a3e)](LICENSE)
[![python](https://img.shields.io/badge/python-%E2%89%A5%203.8-3572A5)](https://www.python.org/)
[![platform](https://img.shields.io/badge/platform-Linux-343a40)](#-requirements)
[![tests](https://img.shields.io/badge/tests-150%20passing-2b8a3e)](#-reproducibility)
[![paper](https://img.shields.io/badge/paper-BMC%20Bioinformatics-c92a2a)](#-citation)

<samp>genome or proteome&nbsp;&nbsp;→&nbsp;&nbsp;class-labelled candidates&nbsp;&nbsp;→&nbsp;&nbsp;a threshold you can defend</samp>

</div>

---

## The one-paragraph version

Most effector tools answer **"is this an effector?"** EffectorHunt answers **"which class is it, and how sure can you be at that threshold?"** It searches profile HMMs and motif rules **in parallel with** the secretome instead of nested inside it — which on *Phytophthora sorghi* is the difference between recovering **29 of 30** Crinkler candidates and recovering **1**. Every threshold it ships is either measured against a held-out set or explicitly flagged as uncalibrated. Nothing is inherited from Pfam and left unexamined.

---

## 🎯 Is this the right tool for you?

| You want to… | Use | Why |
|---|---|---|
| Assign RxLR / CRN / WY **class** with a stated threshold | **EffectorHunt** | The only class-aware tool with calibrated, held-out-validated cutoffs |
| Find CRNs in a **genome assembly** (not a curated proteome) | **EffectorHunt** | Secretome-first pipelines discard almost the entire CRN repertoire |
| Define your **own** motif class without writing code | **EffectorHunt** | YAML motif engine: pattern, anchor, window, class rule |
| Maximise raw effector **recall**, class irrelevant | EffectorO / EffectorP 3.0 | They recover 89.2% / 87.3% vs our 73.1% — we say so up front |
| Get the **most complete** candidate set | **All four** | Their union recovers 95.8%; no single tool reaches 90% |

> [!IMPORTANT]
> **We state the deficit before the trade.** At their default cutoffs EffectorO and EffectorP 3.0 recover significantly more curated effectors than EffectorHunt (exact McNemar *p* = 3.4 × 10⁻⁶ and 3.6 × 10⁻⁵). They also call **24.6%** and **35.8%** of real background proteins as effectors, against our **2.5%**. Pick the operating point your question needs — [the full comparison is below](#-benchmark).

---

## ⚡ Quickstart

```bash
# 1 · install
git clone https://github.com/computational-genomics-lab/EffectorHunt.git
cd EffectorHunt
pip install -e .
effectorhunt --version          # → 0.8.0

# 2 · point it at your third-party tools (see PREREQUISITES.md)
cp config/config.example.yaml config/config.yaml
python3 scripts/eh_doctor.py --fix     # finds them and fills the file in for you
$EDITOR config/config.yaml             # check what it wrote; see the block below

# 3 · check it works, on the example genome shipped with the repo
bash scripts/selftest.sh -c config/config.yaml

# 4 · run it on your own assembly
effectorhunt predict \
  -i /path/to/your_assembly.fna \
  -o results/ \
  -c config/config.yaml \
  -t 16 \
  --classes EFFECTORS RXLR RXLR_NOEER RXLR_LIKE CRN CRN_NTERM WY WY_STRICT
```

<details>
<summary><b>What step 2 has to fill in — every key, with a real value</b></summary>

Leaving a key blank is not neutral: EffectorHunt falls back to `PATH`, and for EffectorP that fallback is what fails. Find each path with `which <tool>`, or let `eh_doctor.py --fix` do it.

```yaml
tools:
  # free, from conda — absolute paths
  getorf:    /home/you/miniconda3/envs/effectorhunt/bin/getorf
  hmmsearch: /home/you/miniconda3/envs/effectorhunt/bin/hmmsearch
  transeq:                                  # only with params.find 2 or 3

  # academic licence (PREREQUISITES.md)
  tmhmm:     /opt/tmhmm-2.0c/bin/tmhmm
  signalp:                                  # LEAVE BLANK — see below

  # EffectorP: the script INSIDE its install directory, never a copy on PATH
  effectorp: /home/you/tools/EffectorP-3.0/EffectorP.py

  mafft:     /usr/bin/mafft                 # build-model only
  cd-hit:    /usr/bin/cd-hit                # build-model only
```

Two keys behave unlike the rest, and both have bitten people:

- **`signalp` must stay blank.** SignalP 5.0 locates its own data files relative to how it was invoked, so an absolute path makes it search `<dir><dir>/signalp` and fail. EffectorHunt calls it by bare name, which is correct. Just make sure `signalp` is on your `PATH`.
- **`effectorp` must be the script inside its own install directory.** EffectorP resolves `functions.py`, its `TrainingData_*` folders and `weka-3-8-4/weka.jar` beside its own file. A copy at `/usr/local/bin/EffectorP.py` passes the tool probe, runs, and then dies in stage 2 with:

  ```
  Path to WEKA software does not exist!
  ```

  That message names neither EffectorHunt nor your config file, and it appears only after SignalP and TMHMM have already run — 20–60 minutes into a real genome. Locate the right path with `find $HOME -name weka.jar 2>/dev/null`, or run `bash scripts/install_effectorp.sh --write-config`.

Verify before trusting it — this runs EffectorP for real on two sequences rather than checking that a file exists:

```bash
python3 scripts/eh_doctor.py
```
</details>

> [!IMPORTANT]
> **Run step 3 before your first real genome.** `scripts/selftest.sh` runs all three stages on [`data/testdata/test_genome.fna`](data/testdata/README.md) — an example assembly of 2 contigs and 9,991 bp carrying 9 known proteins — and checks the output against a stored expectation. It takes about two minutes and ends in `SELFTEST PASSED`, or a table naming the component that failed.
>
> The reason is the cost ordering: on a real genome SignalP and TMHMM run for 20–60 minutes *before* EffectorP is reached, so a misconfigured EffectorP surfaces an hour into the run. The example genome surfaces it in minute two. If anything is missing or broken, `python3 scripts/eh_doctor.py` reports every tool with its path and its problem, and `--fix` repairs what it can.
>
> The example genome is a plumbing check, **not** a benchmark — some of its planted sequences are in EffectorHunt's own training data, so no accuracy figure may be quoted from it. The leakage-controlled benchmark is `data/benchmark/`.

> [!TIP]
> **File extensions are the switch.** `.fna` / `.fa` → treated as a genome, six-frame ORFs called with `getorf`. `.faa` → treated as a proteome, `getorf` skipped. A protein FASTA named `.fa` will be translated as nucleotide and give you hundreds of thousands of nonsense "ORFs" — symlink it to `.faa` first.

---

## 🔁 How it works: two loops

EffectorHunt separates **building models** from **using them**. Loop 1 runs once, is calibrated, and is then frozen into a versioned registry. Loop 2 is what you run on every genome, and it only ever *reads* the registry.

```mermaid
flowchart TB
    subgraph L1["🔒 LOOP 1 · Model library — built once, calibrated, frozen"]
        direction LR
        A1[Curated seeds] --> A2[CD-HIT<br/>cluster] --> A3[MAFFT +<br/>hmmbuild] --> A4[hmmsearch<br/>pool]
        A4 --> A5{Motif gate<br/>hit AND class motif}
        A5 -->|recruits| A3
        A5 -->|converged| A6[Calibrate on held-out<br/>species · decoys · background]
        A6 --> A7[(FROZEN<br/>REGISTRY)]
    end

    A7 -.read-only.-> L2

    subgraph L2["🔬 LOOP 2 · Discovery — every run, three resumable stages"]
        direction TB
        B0[genome .fna / proteome .faa]
        B0 --> S1["<b>Stage 1 · Secretome</b><br/>getorf → SignalP → TMHMM"]
        S1 --> S2["<b>Stage 2 · Effectors</b><br/>EffectorP 3.0"]
        B0 ==>|<b>all ORFs</b>| S3
        S2 -.->|--strict only| S3
        S3["<b>Stage 3 · Classify</b><br/>profile HMMs + YAML motif rules"]
        S3 --> OUT[Class call + provenance<br/>master table · per-class FASTA · HTML report]
    end

    style A7 fill:#0b7285,stroke:#0b7285,color:#fff
    style S3 fill:#e7f5ff,stroke:#0b7285,stroke-width:2px
    style OUT fill:#ebfbee,stroke:#2b8a3e,stroke-width:2px
    style L1 fill:#f8f9fa,stroke:#adb5bd
    style L2 fill:#fff,stroke:#0b7285,stroke-width:2px
```

**The thick arrow is the whole argument.** Class models search the complete ORF set. The secretome is computed alongside and kept as an annotation column, not used as a gate. `--strict` restores the conventional nested behaviour if you want it — and lets you measure what that gate costs you.

### Each stage writes a manifest

A manifest records the parameters that stage's output depends on, so a re-run only recomputes what actually changed:

| You change | Re-runs | Cost on 1.88 M ORFs |
|---|---|---|
| A threshold in `models.yaml`, or `--classes` | Stage 3 only | **105 s** |
| A motif in `motifs.yaml`, `--motif`, `--strict` | Stage 3 only | **105 s** |
| EffectorP path or version | Stages 2–3 | minutes |
| `sp_tool` / `tm_tool`, getorf `-minsize`, the input | Stages 1–3 | **~11 h** |

Chunk-level resume with completeness verification means an interrupted run continues where it stopped — just re-issue the identical command.

---

## 📊 Benchmark

One identical file of **4,332 sequences** given to all four tools: 212 curated RxLR effectors (129 *H. arabidopsidis* HaRxL + 83 functionally characterised *P. viticola* PvRXLR), 2,120 composition-matched shuffles, 2,000 real secreted oomycete proteins absent from every curated list.

| Tool | Class-aware | Recall [95% CI] | Decoy FP | Background FP | Precision | Classify time |
|---|:---:|---|---|---|---|---|
| EffectorO | ✖ | 89.2% [84.2–92.7] | 89.2% ⚠ | 24.6% | 27.7% | 2.8 s |
| EffectorP 3.0 | ✖ | 87.3% [82.1–91.1] | 87.3% ⚠ | 35.8% | 20.5% | 70.4 s |
| **EffectorHunt** | **✔** | **73.1% [66.8–78.6]** | **0.0%** | **2.5%** | **75.2%** | **1.4 s** |
| effectR (regex+HMM) | ✔ | 53.8% [47.1–60.4] | 0.1% | 1.6% | 78.6% | 13.6 s |
| effectR (regex only) | ✔ | 34.4% [28.4–41.1] | 0.1% | 0.8% | 82.0% | — |

<details>
<summary><b>⚠ Why the two composition-based tools score 89.2% and 87.3% on shuffled decoys</b></summary>

<br>

Their decoy rate **equals their recall exactly** — 1,890/2,120 and 189/212 are both 89.2%; 1,850/2,120 and 185/212 are both 87.3%. This is not approximate and not coincidental. EffectorP 3.0 returns byte-identical probabilities for a protein and its shuffled copies; EffectorO's features are per-residue physicochemical values averaged over the sequence, which shuffling cannot change.

Both tools are *structurally incapable* of scoring a shuffled sequence differently from its parent. The high decoy rate measures the **inapplicability of the control**, not a defect in the tool.

**Recommendation from the paper: do not report shuffled-decoy controls for composition-based effector predictors.** The control is meaningful only for motif- and profile-based methods, whose signal shuffling destroys.

</details>

### At a matched background rate, the gap reverses

Raise each competitor's own probability cutoff until it makes no more than the 51 background calls (2.55%) that EffectorHunt makes:

```
EffectorHunt   ███████████████████████████████████████  73.1%  (155/212)
EffectorO      ███████████████████                      35.4%  ( 75/212)   p = 2.1 × 10⁻¹⁵
EffectorP 3.0  █████████                                16.5%  ( 35/212)   p = 4.4 × 10⁻³¹
```

### Full ROC, with paired bootstrap intervals

| Tool | AUC (95% CI) | pAUC to 5% background (95% CI) |
|---|---|---|
| **EffectorHunt** | **0.932 (0.907–0.954)** | **0.591 (0.503–0.674)** |
| EffectorO | 0.892 (0.868–0.914) | 0.326 (0.261–0.396) |
| EffectorP 3.0 | 0.824 (0.795–0.851) | 0.168 (0.116–0.226) |
| effectR | *points only* ᵃ | *points only* ᵃ |

Partial AUC up to 5% background was fixed as the primary metric **before** the curves were drawn — it is the only region that matters when the input is a genome with a million ORFs. Every paired difference excludes zero (2,000 stratified bootstrap replicates, fixed seed).

ᵃ effectR rebuilds its HMM from its own regex hits on every run and keeps no score. A deterministic single-threaded rebuild on identical input found 112 of 212 where the reported run found 114, so it is shown at its reported operating points rather than as a curve.

> [!NOTE]
> The bootstrap treats the 212 effectors as independent, but many belong to homologous families, so the intervals are probably somewhat narrow. This does not threaten the pAUC result; it is why the full-AUC lead over EffectorO is quoted as a difference with its interval (0.040, 0.018–0.062) rather than as a general claim.

---

## 🎚 Calibration — every threshold, and what backs it

This is the table most tools don't publish.

| Model | Registry name | Threshold | Calibrated against |
|---|---|---|---|
| RxLR | `RXLR_PF16810` | `-T 12.5` bits | *H. arabidopsidis* annotation; Pfam GA cutoff shown to be a threshold artefact ᵇ |
| CRN | `CRN_PF20147` | Pfam `--cut_ga` | Haas 2009 catalogue, leakage-free: **88.2%** (240/272) |
| CRN | `CRN_128_sharp` | `-E 1e-5` | Haas 2009 catalogue, leakage-free: **87.6%** (163/186) |
| CRN | `CRN_nterm` | `-T 57.5` bits | Leave-one-species-out: **95%** *P. cinnamomi*, **82%** *P. megakarya* |
| WY | `WY_domain` | `-E 1e-5` | Held-out *B. lactucae*: **90%** (35/39); 0/390 decoys; 0.95% background |
| WY | `WY_domain_strict` | `E ≤ 1e-10` | High-confidence subset of the above |

ᵇ PF16810 at its Pfam gathering cutoff recovers 2/129 curated RxLRs; relaxed to 12.5 bits the *same model* recovers 30/129. The long-standing belief that PF16810 is blind to RxLR effectors is a threshold artefact.

<details>
<summary><b>🔬 The WY model: built here, because no Pfam family exists for the oomycete fold</b></summary>

<br>

Trained on 928 WY proteins from 11 oomycete species. **Both benchmark species were excluded from training** — a 90% identity check finds zero reuse (0/212).

| Measure | Value |
|---|---|
| Recall, 39 held-out *B. lactucae* WY sequences | **90%** (35/39) |
| Composition-matched shuffled decoys | **0.0%** (0/390) |
| WY-negative background proteins | 0.95% (19/2,000) |
| Carriage among curated *H. arabidopsidis* RxLRs | 43.4% (56/129) |
| Carriage among curated *P. viticola* RxLRs | 12.0% |

On the *P. sojae* proteome it recovers 445 sequences, against 330 for Pfam PF16810 at its shipped threshold and 123 at the Pfam gathering cutoff.

**Known limitation, stated plainly.** Carriage is species-dependent, and the training set contains only 35 *Plasmopara* sequences (all *Pl. halstedii*). The best background-safe cutoff lifts *P. viticola* WY recall only from 12.0% to 16.9%, so the shipped threshold stays. The fix is retraining with more *Plasmopara* species — never *P. viticola* itself, which must stay out of every training set.

</details>

<details>
<summary><b>🧪 The CRN family, and an honest negative result</b></summary>

<br>

Every CRN is homologous to every other through the LFLAK domain, which breaks conventional validation. Three holdout designs failed: homology holdout removes the family itself; realign-and-rebuild does not reproduce the original model; an assembly holdout returned a flat 100% at all thresholds, measuring redundancy rather than recall.

So **leakage is defined as sequence reuse (≥ 90% identity), not homology.** The result is unchanged at a 95% criterion (88.6%, 86.8%).

`CRN_nterm` was then trained on 85 unique, motif-verified, species-labelled sequences, permitting leave-one-species-out validation (82–95%).

**This model does not improve CRN detection and we do not claim that it does.** On *P. sorghi* the three models are strictly nested — `CRN_nterm` (14) ⊂ `PF20147` (23) ⊂ `CRN_128_sharp` (30) — arrived at from entirely independent training sequences and unrelated calibration criteria. It ships as a high-confidence tier, not an additive one.

Of 315 curated CRNs, 26 are missed by every model: 10 carry no LFLAK domain and are invisible to an N-terminal model by construction; 13 belong to one diverged tandem subfamily at *PITG_047xx*.

</details>

---

## ⚠️ Two numbers you must report with every count

### 1 · Sensitivity depends on the size of the database searched

Identical models, identical thresholds, identical input sequences:

```
     129 sequences  ████████████████████████████████████████████  86%  (111/129)
   3,419 sequences  ███████████████████████████████████████       79%  (102/129)
1,882,961 ORFs      ██████████████████████████████████            69%
```

Nothing changes but the number of sequences searched. HMMER multiplies the per-sequence p-value by the database size, so a fixed E-value becomes progressively stricter as the database grows. The entire effect is carried by the WY model — the one component thresholded by E-value — which falls 67% → 44% → 21% alone, while motif rules and PF16810's bit-score threshold are unaffected.

**→ We report 69% as the genome-scale figure. Always quote class sensitivity with its operating scale.**

### 2 · Counts depend on input type, and on what the assembly contains

Same isolate (*P. ramorum* Pr-102), two annotations and two assemblies:

| Input | 2006 assembly | 2021 assembly | Change |
|---|---|---|---|
| **Annotated proteome** | 166 RxLR | 329 RxLR | **+98%** ⚠ |
| **Six-frame ORFs** | 392 RxLR | 383 RxLR | −2% ✔ |

ORF-mode counts come within ±5% of published genome-wide scans; proteome-mode counts fall 6% to 72% short, tracking the age and completeness of the annotation. Jiang et al. found 327 of 755 RxLR-family genes absent from the automated annotation — our proteome numbers measure that omission genome by genome.

**→ Report the input type with every count, and compare counts only within an input type.**

---

## 🌍 Eight assemblies, one configuration

Six-frame ORFs throughout; nothing tuned per genome.

| Species (assembly) | Accession | ORFs | RXLR | CRN | WY | Δ vs published RxLR |
|---|---|---:|---:|---:|---:|---:|
| *P. agathidicida* NZFS3770 v2 | GCA_001314445.1 | 237,993 | 212 | 49 | 221 | +172% ᶜ |
| *P. capsici* LT1534 v11 | GCA_000325885.1 | 339,835 | 289 | 189 | 287 | −19.0% ᵈ |
| *P. ramorum* Pr-102 v1 | GCA_000149735.1 | 351,658 | 392 | 59 | 397 | **+4.8%** |
| *P. ramorum* Pr-102 v3 | GCA_020800215.1 | 362,800 | 383 | 50 | 372 | **+2.4%** |
| *P. melonis* WB | GCA_042257365.1 | 374,380 | 341 | 145 | 348 | — |
| *P. sojae* P6497 | GCF_000149755.1 | 489,670 | 412 | 207 | 435 | **+4.0%** |
| *P. infestans* 1306 | GCA_026225685.1 | 1,523,490 | 653 | 351 | 584 | +16.0% ᵉ |
| *P. sorghi* P6 | GCA_026184515.1 | 1,882,961 | 181 | 30 | 183 | — |

ᶜ Published count used gene models and required three independent RxLR predictors to agree — the strictest definition in use. ᵈ Published count is a motif-only rule on ORFs; see `RXLR_NOEER` below. ᵉ Published count is from isolate T30-4, not 1306.

Where the published method is comparable, we land within 5%. WY tracks RxLR closely across all eight (Pearson *r* = 0.99), consistent with the WY fold being carried *within* the RxLR repertoire rather than forming an independent class.

---

## 🏷 Classes

| Class | Evidence | Status |
|---|---|---|
| `EFFECTORS` | EffectorP 3.0 positive within the secretome | pass-through |
| `RXLR` | PF16810 ≥ 12.5 bits **and/or** canonical RxLR + dEER in the 40-aa cleavage window | **reportable** |
| `CRN` | Union of PF20147 (GA), CRN_128_sharp (E ≤ 1e-5), CRN_nterm (≥ 57.5 bits) | **reportable** |
| `WY` | WY_domain HMM, E ≤ 1e-5 | **reportable** |
| `CRN_NTERM` | CRN_nterm only — high-confidence tier, strict subset of `CRN` | diagnostic |
| `WY_STRICT` | WY at E ≤ 1e-10 — subset of `WY` | diagnostic |
| `RXLR_NOEER` | RxLR motif in the canonical window, no dEER | diagnostic |
| `RXLR_LIKE` | Degenerate RxLR-like motif variants | diagnostic |
| `RXLR_W100` | RxLR within a 100-residue window | diagnostic ⚠ |

<details>
<summary><b>⚠ Why the RxLR window stays at 40 residues — and why we measured rather than assumed</b></summary>

<br>

Three curated effectors carry `R.LR` at 43, 60 and 80 residues past the cleavage site, which is an obvious invitation to widen the window. So we measured it.

**On the benchmark it looks fine.** Widening 40 → 100 residues raises motif recall from 53.3% to 59.0%, with background false positives rising from 42 to 53 of 2,000. Composition-matched decoys stay at **zero** at every width, confirming an anchored `R.LR` is not a compositional artefact. Roughly one true positive per one background protein — arguable either way.

**At genome scale it is not arguable.** On 1,882,961 *P. sorghi* ORFs, `RXLR_W100` returns 648 candidates against the shipped family's 579. Of the 167 it adds, **0 of 167** carry HMM corroboration. For comparison, on the same genome `RXLR` is 65.2% corroborated, `RXLR_NOEER` 13.5%, and the family as a whole 23.8%. Under even the weakest of those rates, observing zero of 167 has probability of order **10⁻¹¹**.

**The general lesson: a window width cannot be calibrated on a curated set.** A benchmark of two thousand background proteins cannot represent two million ORFs, and a parameter tuned to recover sequences from the set used to evaluate it is not evidence of anything. `RXLR_W100` ships as a diagnostic column so you can inspect the trade for your own species.

</details>

### Defining your own class

Motifs are declared in YAML — pattern, anchor, positional window, optional class assignment. Class rules combine them with `require_all`, `require_any`, `forbid`, `require_sp`, `require_hmm`. No code changes.

```yaml
motifs:
  MY_MOTIF:
    pattern: "W[ILV].{2,4}Y"
    anchor: cleavage        # n_term | cleavage | c_term | anywhere | after:<motif>
    window: [1, 60]

classes:
  MY_CLASS:
    require_all: [MY_MOTIF]
    require_sp: true
```

Or straight from the command line: `--motif PATTERN --motif-class NAME`.

---

## 🖥 CLI reference

```
effectorhunt predict    -i IN... -o DIR -c CONFIG [-t N] [--classes ...]   # stages 1–3
effectorhunt secretome  -i IN... -o DIR -c CONFIG [-t N]                   # stage 1
effectorhunt effectors  -i IN... -o DIR -c CONFIG [-t N]                   # stage 2
effectorhunt classify   -i IN... -o DIR -c CONFIG [-t N] [--classes ...]   # stage 3
```

| Flag | Effect |
|---|---|
| `-i FILE [FILE …]` | Inputs. `.fna`/`.fa` → genome (getorf runs); `.faa` → proteome. Globs allowed |
| `-o DIR` | Run directory; one subdirectory per input |
| `-c FILE` | Config with third-party tool paths |
| `-t N` | Threads passed to SignalP, TMHMM, hmmsearch |
| `--classes A B C` | Classes to report |
| `--strict` | Nested mode: classify only EffectorP-positive secreted sequences, as published pipelines do. **Loses 29 of 30 CRNs on *P. sorghi*** |
| `--no-effectorp` | Skip stage 2 |
| `--iterate N` | Profile iteration, N rounds. **Default 1 = off.** Tested and rejected — see below |
| `--motif` / `--motif-class` | User-defined motif and class |

<details>
<summary><b>🔄 Why <code>--iterate</code> is off by default</b></summary>

<br>

"Iterate until no new hits are found" is intuitive and it does not work. We pre-registered five criteria before running anything, then tested at both benchmark and genome scale.

| Test | Result |
|---|---|
| WY, held-out *P. viticola* | shipped 10/83 → iterated **5/83** (lost 6, gained 1) |
| PF16810, genome scale | 126 → **33,526** hits, not converged after 30 rounds |
| *P. sorghi*, corroboration of added hits | **16.7%** (6/36) vs **58.5%** (220/376) for round-1 hits, Fisher *p* = 1 × 10⁻⁶ |

The benchmark gain was real and entirely in-sample: iteration was learning the test set. Every model stays single-pass, and the flag remains available for anyone who wants to repeat the test.

</details>

---

## 🧰 Requirements

| Software | Version tested | Required for |
|---|---|---|
| Python | ≥ 3.8 | — |
| HMMER 3 | 3.4 | all runs |
| EMBOSS `getorf` | 6.6.0.0 | genome input |
| SignalP **or** Phobius | SignalP 5.0b | stage 1 |
| TMHMM **or** DeepTMHMM | TMHMM 2.0 | stage 1 |
| EffectorP | 3.0 | stage 2 |
| **Java runtime** | OpenJDK 11 | stage 2 — EffectorP calls `java` |
| MAFFT | 7.490 | model building only |
| CD-HIT | — | model building only |
| PyYAML | — | — |

> [!WARNING]
> **EffectorP needs two things that are easy to miss.** It resolves its WEKA classifier jar relative to its own file — `<directory of EffectorP.py>/weka-3-8-4/weka.jar` — and ships that jar zipped, so `unzip weka-3-8-4.zip` inside the install directory is a required step. It also invokes `java`, which no conda recipe here installs for you. A copy of `EffectorP.py` placed on `PATH` is found by the tool probe, runs, and then fails in stage 2, because `functions.py`, the `TrainingData_*` directories and the jar all live beside the real script. `bash scripts/install_effectorp.sh --write-config` does the whole job and verifies it classifies; `python3 scripts/eh_doctor.py` diagnoses an existing install. There is no `effectorp` package in bioconda.

> [!WARNING]
> **SignalP 5.0, TMHMM 2.0 and Phobius are distributed under academic licences and require a separate licence for commercial use.** They are not redistributed here. EffectorHunt itself is MIT with no restrictions. See [`PREREQUISITES.md`](PREREQUISITES.md).
>
> Leave `signalp` **unpinned** in your config — SignalP 5.0 resolves its data files relative to the invoked name, and an absolute path breaks it.

### Where the time goes

On *P. agathidicida* (237,993 ORFs): `getorf` 3 s · SignalP **44 min** · TMHMM **36 min** · EffectorP 83 s · **classification 13 s**.

**97% of wall-clock time is third-party signal-peptide and transmembrane prediction. Classification is 0.3%.** Full runs: 82 min (238 K ORFs), 157 min (412 K), 8.2 h (1.5 M), on eight threads.

---

## ♻️ Reproducibility

Every headline number in the paper regenerates from a script that **fails loudly** rather than silently producing a different value.

| Result | Script |
|---|---|
| Table 2 statistics, McNemar tests, Fig. 4 | `scripts/benchmark_stats.py` |
| Table 1 — WY model validation | `scripts/eval_wy.py` |
| Fig. 3c — sensitivity vs database size | `scripts/dbsize_rescale.py` (first reproduces Table 2) |
| Table S3 — CRN architecture | `scripts/crn_architecture.py` |
| ROC curves, AUC, bootstrap intervals | `scripts/make_full_roc.sh` |
| Per-genome class tables | `scripts/genome_class_table.py` |
| Figures 1, 3, 4 and S1–S8 | `scripts/make_figures.py`, `make_figures_bmc.py` |

```bash
python -m pytest -q          # full test suite
```

Each run directory carries a manifest recording the versions of all eight external tools in the stack, so a run can be **reconstructed**, not approximately repeated.

The complete benchmark, the curated validation sets, the HMM models, the motif registry, the training data and every run manifest are distributed with the software. Leakage can be measured against our training sets because we ship them — a check that is impossible for tools that do not.

---

## 📁 Repository layout

```
EffectorHunt/
├── effectorhunt/            # package: pipeline, stages, CLI, motif engine
├── config/
│   ├── models.yaml          # model registry — thresholds + calibration data
│   ├── motifs.yaml          # motif and class-rule definitions
│   └── config.example.yaml  # third-party tool paths
├── models/                  # frozen HMMs + PROVENANCE.md
├── data/
│   ├── benchmark/           # positives212 · decoys212 · background · predictions
│   ├── testdata/            # example genome + expected result for the self-test
│   └── validation/          # WY and CRN calibration sets
├── docs/                    # RUNBOOK · BENCHMARK_PROTOCOL · TWO_LOOP_ARCHITECTURE · VALIDATION
├── scripts/                 # every figure, table and statistic
│   ├── install.sh           # clone → verified installation, one command
│   ├── install_effectorp.sh # EffectorP 3.0 with its WEKA unpacked, verified
│   ├── eh_doctor.py         # what is installed, what is broken, how to fix it
│   └── selftest.sh          # the whole pipeline on the example genome
├── analyses/iteration_test/ # the pre-registered iteration experiment
├── tests/                   # 161 tests
└── PREREQUISITES.md
```

---

## 🩺 Troubleshooting

**First, run `python3 scripts/eh_doctor.py`.** It reports every external tool with its path and its problem, runs EffectorP on two probe sequences rather than trusting `which`, and `--fix` repairs what it can and writes a config from the paths it verified. Then `bash scripts/selftest.sh` tells you which stage is at fault, on the example genome, in two minutes.

| Symptom | Cause | Fix |
|---|---|---|
| `effectorhunt: command not found` | `~/.local/bin` not on `PATH`, or `PYTHONNOUSERSITE=1` is set | `export PATH=$HOME/.local/bin:$PATH` |
| `Path to WEKA software does not exist!` in stage 2 | EffectorP's bundled `weka-3-8-4.zip` was never unzipped, or `EffectorP.py` was copied onto `PATH` away from its install directory | `bash scripts/install_effectorp.sh --write-config` |
| Stage 2 fails mentioning Java | No JRE — EffectorP classifies by calling `java` | `conda install -c conda-forge openjdk`, or `apt-get install default-jre` |
| `conda env create` stops with `ResolvePackageNotFound` | A dependency is missing from your channels | The message lists them; EffectorP is deliberately not in `environment.yml` — see `PREREQUISITES.md` |
| Stage 2 fails mentioning WEKA or Java | Config not passed, or the EffectorP path moved | Add `-c`; check the `effectorp:` path exists |
| `MISS <tool>` in the probe block | Binary not on `PATH` in a non-interactive shell | Put its absolute path in the config under `tools:` — except `signalp` |
| Proteome run reports hundreds of thousands of "ORFs" | File ended `.fa`/`.fasta`, treated as nucleotide | Symlink it as `.faa`, re-run into a fresh `-o` |
| Genome run silent for 40+ min | Normal — SignalP is quiet until a 20,000-sequence chunk completes | Watch `.done` markers accumulate in `stage1/` |
| `hmmsearch` aborts after stage 1 | A six-frame ORF over 100,000 aa (long N-runs translate to X, not stop) | 0.8.0 drops these at ORF-remapping time and reports them |
| Counts differ from a previous run | Environment drift, never the data | Compare commit, `models.yaml` md5 and `models/*.hmm` md5; each run manifest lists tool versions |

---

## 📖 Citation

> Das D, *et al.* **EffectorHunt: staged, independently validated prediction of oomycete effector classes from genome assemblies.** *BMC Bioinformatics* (to be submitted).

<!-- Add the Zenodo DOI badge and BibTeX entry on release. -->

---

## 📜 License

[MIT](LICENSE) for EffectorHunt. Third-party dependencies carry their own licences — SignalP, TMHMM and Phobius require a separate licence for commercial use.

---

<div align="center">

**Structural Biology & Bioinformatics Division**
CSIR–Indian Institute of Chemical Biology, Kolkata, India

<sub>Issues and pull requests welcome · <a href="https://github.com/computational-genomics-lab/EffectorHunt/issues">Report a bug</a></sub>

</div>
