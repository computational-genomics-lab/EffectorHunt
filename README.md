# EffectorHunt

**Predict oomycete effector classes — RxLR, Crinkler (CRN), WY and your own motif classes — from a genome assembly or proteome, with detection thresholds that were measured, not assumed.**

EffectorHunt is a three-stage, resumable pipeline: it predicts the secretome, runs EffectorP 3.0, and independently assigns effector classes with profile HMMs and a user-definable motif engine. Every shipped threshold is either calibrated on a held-out set or explicitly marked uncalibrated in `config/models.yaml`, and every run records the parameters and tool versions its output depends on.

> Manuscript: *EffectorHunt: staged, independently validated prediction of oomycete effector classes from genome assemblies* (submitted to BMC Bioinformatics). Version 0.8.0.

---

## Why use it

| | |
|---|---|
| **Class-aware** | Assigns RxLR, CRN and WY — not just "effector / non-effector". |
| **Parallel, not nested** | Class models search *every* ORF, not only the secretome. On *Phytophthora sorghi*, 29 of 30 CRN candidates lie outside the predicted secretome; a secretome-first pipeline finds one. |
| **Calibrated thresholds** | WY model: 90% recall (35/39) on held-out *Bremia lactucae*. CRN N-terminal model: 82–95% on two held-out species. Full-length CRN models: 87.6–88.2% on leakage-free curated CRNs. |
| **Specific** | 0 of 2,120 composition-matched shuffled decoys called; 2.5% of 2,000 real secreted non-effectors. |
| **Fast to re-run** | Changing a threshold re-runs only stage 3: 1.88 M ORFs re-classified in 105 s instead of ~11 h. |
| **Extensible** | New motif classes in YAML, new HMM classes with `build-model` — no code changes. |

### Benchmark (212 curated RxLR effectors, 2,000 background proteins, 2,120 decoys)

| tool | class-aware | recall [95% CI] | background FP | precision | classify time |
|---|---|---|---|---|---|
| EffectorO | no | 89.2% [84.2–92.7] | 24.6% | 27.7% | 2.8 s |
| EffectorP 3.0 | no | 87.3% [82.1–91.1] | 35.8% | 20.5% | 70.4 s |
| **EffectorHunt** | **yes** | **73.1% [66.8–78.6]** | **2.5%** | **75.2%** | **1.4 s** |
| effectR (regex+HMM) | yes | 53.8% [47.1–60.4] | 1.6% | 78.6% | 13.6 s |

The trade is explicit: the class-agnostic predictors recover more curated effectors, and EffectorHunt makes 9.7–14.0× fewer background false positives. If RxLRs are 5% of the proteins searched, about 60% of EffectorHunt's calls are expected to be real, against 16% for EffectorO and 11% for EffectorP. Among class-aware tools, EffectorHunt recovers 19 points more than effectR (exact McNemar p = 6.9 × 10⁻⁷). The full benchmark, the leakage controls and the per-species results are in the manuscript and in `data/`.

---

## Install

```bash
git clone https://github.com/computational-genomics-lab/EffectorHunt.git
cd EffectorHunt
conda env create -f environment.yml
conda activate effectorhunt
pip install -e .
```

SignalP 5.0 and TMHMM 2.0 require a free academic licence and cannot be installed automatically — see [PREREQUISITES.md](PREREQUISITES.md). Without them, use DeepTMHMM: `--sp-tool deeptmhmm --tm-tool deeptmhmm`.

Check that every external tool is found and see which classes are registered:

```bash
effectorhunt predict --check-tools -i any.fna -o /tmp/eh_check
effectorhunt classify --list-classes -o /tmp/eh_check
```

Requirements: Linux or macOS, Python ≥ 3.8, HMMER ≥ 3.3, EMBOSS (`getorf`), EffectorP 3.0, MAFFT and CD-HIT (for `build-model`).

---

## Quick start

```bash
# everything: secretome, EffectorP, and all registered classes
effectorhunt predict -i genome.fna -o results/ -t 16

# a whole directory of assemblies
effectorhunt predict -i assemblies/ -o results/ -t 16

# a predicted proteome (ORF calling is skipped automatically for protein input)
effectorhunt predict -i proteome.faa -o results/
```

Or stage by stage — the expensive part (signal-peptide and transmembrane prediction, ~97% of run time) runs once:

```bash
effectorhunt secretome -i genome.fna -o results/ -t 16   # 1. getorf -> SignalP -> TMHMM
effectorhunt effectors -o results/                       # 2. EffectorP 3.0
effectorhunt classify  -o results/ --classes RXLR CRN WY # 3. class assignment
effectorhunt status    -o results/
```

Each stage writes a manifest (`stage1_secretome.json`, `stage2_effectors.json`, `stage3_classify.json`) recording its parameters, artefacts and tool versions. Changing `--evalue` re-runs only stage 3; changing `--sp-tool` invalidates all three, and the later stages say so rather than silently mixing settings. `--force` re-runs a stage regardless.

---

## Classes

| class | evidence | threshold and how it was set |
|---|---|---|
| `RXLR` | RxLR within 40 aa of the signal-peptide cleavage site + dEER; Pfam PF16810 | PF16810 at 12.5 bits (30/129 curated vs 2/129 at its Pfam GA) |
| `RXLR_LIKE`, `RXLR_NOEER` | motif-only variants (degenerate RxLR; RxLR without dEER) | motif rules, no fitted threshold |
| `CRN` | PF20147 (Pfam GA), `CRN_128_sharp` (E ≤ 1e-5), `CRN_nterm` (≥ 57.5 bits) | 87.6–88.2% on leakage-free curated CRNs; `CRN_nterm` 82–95% on two species holdouts |
| `WY` | WY-domain HMM built for this tool (no Pfam family exists) | E ≤ 1e-5; 90% on held-out *B. lactucae* |
| `WY_STRICT` | same model, E ≤ 1e-10 | high-confidence subset |
| `EFFECTORS` | EffectorP 3.0 | EffectorP's own |
| `RXLR_W100` | diagnostic: RxLR anywhere in 100 aa | **not** a recommended class — 0 of 167 extra genome-scale candidates had HMM support |

Motif classes are assigned from `config/motifs.yaml`; HMM classes are registered in `config/models.yaml`, where each model's calibration data are documented next to its threshold.

---

## Output

```
results/<genome>/
├── effectorhunt_results.tsv   master table: one row per candidate, all evidence as columns
├── <CLASS>_hits.tsv           per-class slices of the master table
├── all_orfs.faa               stage 1 ORFs (or the input proteome)
├── id_map.tsv                 internal ID <-> original sequence header
└── stage{1,2,3}_*.json        manifests: parameters, artefacts, counts, tool versions
```

Every candidate keeps its evidence separate — signal peptide, transmembrane helices, EffectorP call, which HMM hit and how strongly, which motifs matched — so the strict, nested set is a filter on the table rather than a separate run. `--strict` reproduces the nested, secretome-first behaviour exactly when you need comparability with a published pipeline.

---

## Choosing thresholds and inputs

**Quote sensitivity with its scale.** An E-value scales with the number of sequences searched: the same models recover 86% of a curated set in a 129-sequence file and 69% in 1.88 M ORFs. Bit-score thresholds (`--min-score`) are independent of database size; `--db-size` fixes the E-value scale explicitly.

```bash
effectorhunt classify -o results/ --classes WY --min-score 25
effectorhunt classify -o results/ --classes RXLR --evalue 1e-5 --db-size 100000
```

**Report the input type with every count.** Annotated proteomes miss effectors that six-frame ORF calling finds (for *P. sojae* and *P. ramorum*, 43% of published RxLR-family genes were absent from the automated annotation), while six-frame ORFs include spurious reading frames. Counts from the two inputs are not comparable.

**Iterative search drifts.** `--iterate N` rebuilds the profile from its own hits each round. Three guards are visible in the output: `--incl-evalue` (what may rebuild the model; keep it far stricter than `--evalue`), `--max-growth` (stop if a round more than doubles the member set) and a `recruited_at_iter` column on every hit. Start with `--iterate 2` and inspect late recruits before quoting counts.

```bash
effectorhunt classify -o results/ --classes CRN --iterate 2 --incl-evalue 1e-10
```

---

## Your own classes

**Motif classes** — define motifs with a pattern, an anchor (`n_term`, `cleavage`, `c_term`, `anywhere`, `after:<motif>`) and a window, then combine them:

```bash
effectorhunt classify -o results/ --list-motifs
effectorhunt classify -o results/ --classes MYCLASS \
  --motif 'LxAR=L.AR@cleavage:0-40#MYCLASS' \
  --motif 'DEER2=[DE][DE][KR]@after:LxAR:0-60#MYCLASS' \
  --motif-class 'MYCLASS=LxAR+DEER2'
```

`+` requires all motifs, `|` any one. Persistent definitions go in `config/motifs.yaml`. `--no-motif-assign` records motif columns without letting motifs assign a class.

**HMM classes** — train a model from seeds against a real search space, then register it:

```bash
effectorhunt build-model --seeds my_seeds.faa --db proteome.faa \
    -o models/MYCLASS --class MYCLASS --identity 0.9 --aligner mafft

effectorhunt classify -o results/ --classes MYCLASS \
    --custom-model MYCLASS=models/MYCLASS/MYCLASS_model.hmm:1e-8
```

`--db` must be a proteome or ORF set, not the seed file; seeds are unioned with new members each round rather than replaced. Calibrate the threshold on held-out positives, shuffled decoys and real negatives before quoting counts — `scripts/calibrate_score.py` does this.

---

## Reproducing the manuscript

Every number in the paper traces to `data/results_summary.tsv` and the benchmark call lists in `data/benchmark/`.

```bash
python3 scripts/benchmark_stats.py        # recomputes Table 2 and Fig. 4 from the call lists; fails on any mismatch
python3 scripts/make_figures.py           # all figures from the data files
bash paper/build_bmc.sh                   # manuscript, Additional file 1 and figures
```

The ROC-space comparison (Fig. 3a, Additional file 1 Fig. S8) uses each comparator's own probabilities. `scripts/roc_curve_check.py` builds the curves in `data/benchmark/predictions/effector{o,p}_roc.tsv` only after reproducing that tool's shipped calls, and `scripts/roc_space_figure.py` refuses to draw unless Table 2 and the matched-rate recalls (75 and 35 of 212 at 51 background calls) are reproduced.

Profile iteration is off by default (`--iterate 1`). The test behind that decision, iteration to convergence on every shipped model with pass criteria fixed in advance, is in `analyses/iteration_test/` (see its `README.txt`); no model passed.

`docs/VALIDATION.md` documents each calibration and holdout, including the designs that failed. The benchmark sequences, the curated validation sets and each model's training data are distributed so that leakage can be checked by anyone: no benchmark positive is within 90% identity of any EffectorHunt training sequence.

---

## Repository layout

| path | contents |
|---|---|
| `effectorhunt/` | the package: pipeline stages, motif engine, HMM search, two-loop engine (`twoloop/`) |
| `config/` | `models.yaml` (shipped HMM registry with calibration notes), `motifs.yaml`, example machine configs |
| `models/` | shipped profile HMMs and their provenance |
| `models.yaml`, `models.pilot.yaml` | two-loop (library build) class registries |
| `data/` | benchmark sets and call lists, validation sets, seeds, `results_summary.tsv` (every number in the paper) |
| `scripts/` | figure, benchmark and verification scripts; `scripts/patches/` holds one-off manuscript and config patches, kept as an audit trail (already applied; do not rerun) |
| `analyses/iteration_test/` | iterate-to-convergence test of every shipped model (manuscript, "Iterative recruitment does not improve the models") |
| `validation/` | end-to-end validation runners |
| `paper/` | manuscript source (`EffectorHunt_manuscript.md`), BMC build (`build_bmc.sh`, `to_bmc.py`), figure sources (`paper/figures/`; the two-loop Fig. 2 is drawn outside matplotlib and kept in `paper/figures/frozen/`) |
| `docs/` | runbook, validation and benchmark protocols, two-loop design, findings logs, data locations, migration notes |
| `tests/` | pytest suite with recorded tool outputs |

Generated output (the BMC build in paper/bmc and the stand-alone ROC figure in paper/figures/roc_space) and run logs are not tracked.

---

## Testing

```bash
pip install -e ".[dev]"
pytest -q
```

Parsers for every external tool are tested against recorded outputs, so the suite runs without SignalP, TMHMM, EffectorP or HMMER installed.

---

## Coming from the Snakemake workflow?

Read [docs/MIGRATION.md](docs/MIGRATION.md). Two defects in `mult_effector_motif_prediction_user_io` change results: the TM filter kept transmembrane proteins instead of removing them, and HMM hits were scraped from `hmmsearch`'s human-readable report. Both are documented with fixes.

---

## Citation

If you use EffectorHunt, please cite the manuscript (details will be added on publication) and the archived release: [[Zenodo DOI]].

## Licence and contact

MIT licence. SignalP, TMHMM and EffectorP are third-party tools under their own licences and are not redistributed.

Computational Genomics Lab, CSIR–Indian Institute of Chemical Biology, Kolkata. Issues and questions: <https://github.com/computational-genomics-lab/EffectorHunt/issues>.
