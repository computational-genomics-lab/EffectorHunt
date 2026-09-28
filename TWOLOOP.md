# EffectorHunt v0.7.1 — two-loop engine (`effectorhunt/twoloop/`)

Implements `Pipeline_Figure_Scaffold-selection` panels (a) and (b). Self-contained subpackage:
drop it into the repo next to the 0.6.0 code; nothing in 0.6.0 is modified.

**0.7.1 is a behaviour-preserving refactor of 0.7.0.** The loop that both panels run is now
written once, in `inflate.py`. See "One loop, two policies" below.

## Figure box → code

| Figure box | Code |
|---|---|
| (a)+(b) the loop itself: cluster → align → hmmbuild → hmmsearch → motif gate → guards → merge | `inflate.inflate()` |
| (a) Seeds → CD-HIT c=0.9 → keep ≥3 → align → hmmbuild | `inflate._rebuild`, `tools.cdhit_clusters`, `tools.build_profiles` |
| (a) hmmsearch pool E≤1e-5; AND(E, motif, NOT seed) | `inflate.inflate()` recruit rule; decoys excluded |
| (a) continue = new>0 AND NOT decoy AND NOT growth>cap AND NOT max | `inflate._library_guards`; tripped rounds are **not merged** |
| (a) Frozen library + manifest | `build.build_library` → `<name>.hmmlib` (chmod 444), `.manifest.json` (sha256, species, per-iteration counts, params), `.report.json`, `.train.faa` |
| (b) genome .fna or proteome .faa; getorf -find 1 | `genome.py` + `tools.getorf` (no `-maxsize` cap) |
| (b) SignalP OR Phobius, AND NOT TM → secreted | `secretome.annotate` (TM helices inside the SP are ignored) |
| (b) EffectorP 3.0 flag, removes nothing | `secretome.annotate` → `effectorp` column |
| (b) Stage 3 loop over ALL ORFs; recruit = hit AND motif AND not yet recruited | `genome.py` per-class call into `inflate()` |
| (b) continue = new>0 AND NOT decoy recruited AND NOT max | `inflate._discovery_guards`; a decoy-tripped round is rolled back |
| (b) working library per run; frozen never modified | `inflate(frozen_profiles=…, members={})`; frozen sha256 checked before+after |
| (b) results_iter<N>.tsv, results_final.tsv (recruit_iteration), per-class FASTA, EFFECTORS_unclassified.faa | `genome.py` outputs |
| iterate true/false in models.yaml | `classes.<CLASS>.iterate` → `Guards.single_pass`; `--single-pass` forces baseline |

## One loop, two policies

`build.py` and `genome.py` previously carried two copies of the same cycle. They are now
adapters around `inflate.inflate()`. The recruitment rule is identical on both sides and is
written once:

    recruit = real hit AND passes the class motif AND not already a member

Everything that legitimately differs is a parameter or a declared policy:

| | library (panel a) | discovery (panel b) |
|---|---|---|
| starting members | the seed FASTA | `{}` — fills with this run's recruits |
| frozen profiles searched alongside | none | the class `.hmmlib`, read-only |
| threshold | `('evalue', 1e-5)` | `('bits', T)`, decoy-calibrated |
| decoy shuffle seed | 101 | 202 (independent on purpose) |
| growth cap | on (1.0) | **available, off by default** |
| gate-rate floor | on (0.80) | off |
| decoy trip | round not merged | round not merged **and calls rolled back** |
| identical-cluster shortcut | off — runs one more search to prove 0 new | on |
| result | frozen artefact | discarded at end of run |

The two guard policies live side by side in `inflate._library_guards` and
`inflate._discovery_guards`, so a divergence between them is now a visible edit rather than
an accident of duplication.

## Changes in 0.7.1

1. **`inflate.py` added**; `build.py` and `genome.py` reduced to adapters. Verified
   behaviour-preserving: 20 artefacts (reports, manifests, per-iteration counters,
   `results_final.tsv`, per-class FASTA, unclassified FASTA, file listings, and the
   DATE-normalised `.hmmlib` content hash) are byte-identical to 0.7.0 across build-converges,
   build-growth-cap, discover-iterative, discover-single-pass and discover-from-genome.
2. **Discovery gains a growth cap**, `classes.<CLASS>.growth_cap`, `null` by default so
   nothing changes until you set it. Panel (a) always had this brake; panel (b) did not, so
   slow creep — a handful of recruits per round, indefinitely — was invisible on that side.
   This is the failure mode recorded for WY (166 → 191 over seven non-converging rounds).
3. **Rollback is now explicit on both sides.** In 0.7.0 the library loop was *incidentally*
   correct — it assigned `final_lib` before evaluating guards, so a tripped round froze the
   previous round's clean profiles. That was one edit away from breaking silently.
4. `tests/test_inflate.py` added: 12 tool-free unit tests pinning both guard policies and the
   stop-reason contract. `tests/test_twoloop.py` passes unchanged — that was the acceptance
   test for the refactor.
5. Dead imports (`random`, `shutil`) dropped from `genome.py`.

## Known issue: the frozen library's sha256 is a tamper-check, not a build check

`hmmbuild` writes a `DATE` line into every profile, so **two builds of the same alignment
produce different bytes**. Confirmed by running unmodified 0.7.0 twice on identical input:

    run 1  183874bf2bbe58e7444a15afd00ac09879fd74bb714b817c000357a3a2f138e9
    run 2  f04266f8804a702f60a4d6cdae74518a7f469ed055f3765570e0786992fe12b0

`verify` still does its job — it detects a library that changed after freezing — but the
manifest hash cannot be used to prove that a library was rebuilt from the recorded inputs.
If the paper claims build reproducibility, strip the stamp in `tools.build_profiles` before
concatenation:

```python
out.write("".join(l for l in h.read_text().splitlines(keepends=True)
                  if not l.startswith("DATE ")))
```

That changes the bytes of newly built libraries only; existing manifests keep verifying.
It is deliberately **not** applied here, because it belongs with a library version bump
rather than inside a behaviour-preserving refactor.

## Decisions the figure leaves open (made here, change in models.yaml if you disagree)

1. **Called ≠ recruited.** A sequence is *called* on bitscore ≥ T alone (motif gate stays OFF,
   so motif-less effectors like the 17 *P. viticola* clones are still reported). Only
   motif-confirmed calls are *recruited* into working profiles. This is the only way the
   figure's "profile hit AND class motif required for recruitment" is compatible with the
   July finding that the gate deletes real effectors.
2. **T is calibrated once per class per genome and held fixed across iterations.** The
   independent discovery decoy (seed 202) is the guard against working profiles drifting.
3. **Calibration bug fixed.** July `calibrate_threshold` returned 0.0 when the shuffled
   decoys produced ≤ max_expected_fp hits at -E 10, which silently disables thresholding on
   small targets. Now: report decoys to E=1000, retry with `--max`, else raise.
4. **No esl-shuffle ⇒ Python shuffle.** Distribution-equivalent, not bit-identical. Hpa T=21.3
   is only expected with `esl-shuffle` on PATH (bioconda hmmer ships it; Ubuntu's does not).
5. `growth_cap` = new confirmed / current seeds per round (default 1.0 for the library loop,
   `null` for discovery). `min_gate_rate` 0.80 reproduces the July precision-drift floor; it
   is not in the figure.
6. **Cluster member order differs between the two loops** — discovery sorts cluster members
   before aligning, the library loop uses CD-HIT order. MAFFT output can depend on input
   order, so unifying this changes trained profiles. Preserved as
   `Guards.sort_cluster_members`; unify only behind a library version bump.

## Commands

```bash
python -m effectorhunt.twoloop build    --models models.yaml --cls RXLR --outdir models --name rxlr_v1.1 --species "P. infestans" ...
python -m effectorhunt.twoloop discover genome.fna|proteome.faa --models models.yaml --outdir run \
       [--signalp-out x.signalp5] [--phobius-out x.short] [--tm-out x.tmhmm] [--effectorp-out x.txt] [--single-pass]
python -m effectorhunt.twoloop verify   --manifest models/rxlr_v1.1.manifest.json
bash validation/run_validation.sh       # every number for the paper
bash validation/secretome_e2e.sh <proteome|genome> models.yaml <outdir>
                                        # seven-tool wiring check: getorf -> SignalP 5 ->
                                        # TMHMM 2 -> EffectorP 3 -> CD-HIT -> MAFFT ->
                                        # hmmbuild -> hmmsearch. Set EFFECTORP=/path/EffectorP.py
                                        # and ORG=euk. Reports which tools ran.
```

## Integration into the 0.6.0 repo

```bash
cd ~/EffectorHunt && git checkout -b twoloop
cp -r <zip>/effectorhunt/twoloop effectorhunt/ && cp <zip>/models.yaml <zip>/TWOLOOP.md .
cp -r <zip>/tests/* tests/ && cp -r <zip>/validation .
# pyproject/setup: add dependency "PyYAML>=5.4" and optionally
#   [project.scripts] effectorhunt-twoloop = "effectorhunt.twoloop.cli:main"
python3 -m pytest -q tests/                # 31 tests; only test_twoloop.py needs external tools
```

Note the repo already has `config/models.yaml` for the 0.6.0 arm. The two-loop engine reads
its own `models.yaml` at the repo root — different schema, different file. Do not merge them.

Then, in 0.6.0 `cli.py`, route the RxLR arm to `twoloop.genome.discover` (or register
`RXLR_inhouse` → `models/rxlr_v1.0-pilot.hmmlib`) so the paper's default is the iterative library.

## Tool provenance — what was actually executed

| Tool | Version run | How it was exercised |
|---|---|---|
| **CD-HIT** | 4.8.1 | executed — clustering in both loops, every test and the e2e run |
| **hmmbuild** | HMMER 3.4 | executed — profile training in both loops |
| **hmmsearch** | HMMER 3.4 | executed — search + decoy calibration in both loops |
| **getorf** | EMBOSS 6.6.0.0 | executed — `-find 1`, 6/6 embedded ORFs recovered on both strands |
| MAFFT | 7.505 | executed — alignment before every `hmmbuild` |
| **EffectorP 3.0** | 3.0 + WEKA 3.8.4 | executed — on its own `Effectors.fasta` (AVR3a → cytoplasmic, INF1 → apoplastic, both *P. infestans*) and on a 63-sequence synthetic secretome (40 called effectors). Its real output is the parser fixture. |
| **SignalP 5.0** | *not executable here* | licence-gated (DTU academic registration), cannot be installed in a container. Parser exercised against `tests/fixtures/signalp5_*.signalp5`, written to the real short-format spec — two comment lines, eukarya 5 columns and gram- 7 columns, `CS pos: n-m. XXX-YY. Pr: p`. CLI contract (`-fasta -org -format short -prefix` → `<prefix>_summary.signalp5`) exercised through a faithful stub in `validation/secretome_e2e.sh`. |
| **TMHMM 2.0** | *not executable here* | licence-gated, same. Parser exercised against `tests/fixtures/tmhmm2_short.tmhmm` (`len= ExpAA= First60= PredHel= Topology=`), plus DeepTMHMM gff3. CLI contract (`tmhmm -short` → stdout) exercised through a stub. |

Both licence-gated tools are already installed on aryabhatt. Run
`bash validation/secretome_e2e.sh <proteome|genome> models.yaml <outdir>` there to execute
the real binaries end to end; the script reports which of the seven ran and flags any column
that came back all-`NA`.

### Biology confirmed by the end-to-end run (1,563 sequences, all seven tools wired)

| Check | Result |
|---|---|
| A TM helix *inside* the signal peptide is ignored | 63 sequences carried `PredHel=1 Topology=i5-27o`; 57 scored `tm_helices=0` |
| A genuine helix *after* the SP is counted | the 7 with a second helix scored `tm_helices=1` and dropped out of `secreted` |
| secreted = SP AND NOT TM | 63 SP⁺ − 7 with a real helix = **56 secreted** |
| TAT/SPI and Sec/SPII are not classical secretion | `tat_sp`, `lipo_sp` → `signal_peptide: no` |
| EffectorP annotates, never removes | 23 `Non-effector` rows still present in `results_final.tsv` |
| called ≠ recruited | 64 called, 54 recruited; `*_nomotif*` called at 267 bits, never recruited |
| stage 3 searches ALL ORFs, not just the secretome | `bg_tgt726` called with `signal_peptide: no` |
| the frozen library is never written | sha256 identical before and after every run |

## Tested here vs. not
- Tested, 31 cases: guard policies for both loops and the stop-reason contract (12 tool-free
  unit tests); SignalP 5 / TMHMM 2 / DeepTMHMM / EffectorP 3 format parsing and the secretome
  verdict (13 tests); build convergence + merge-not-replace, growth-cap stop, frozen-library
  immutability, single vs iterative discovery, motif-less called-but-not-recruited, genome
  input through getorf, secretome logic, McNemar (6 tests).
- Not exercised: decoy-recruited stop (never triggered on synthetic data); the real SignalP 5
  and TMHMM 2 binaries (format fixtures and CLI stubs only — run
  `validation/secretome_e2e.sh` on aryabhatt to close this); Phobius; ClustalW path.
