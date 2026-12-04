# Prerequisites

EffectorHunt itself is `pip install`-able. Three of its dependencies are not,
because DTU and SBC distribute them under an academic licence that requires you
to fill in a registration form. You only need to do this once.

Run `python3 scripts/eh_doctor.py` at any point to see exactly which pieces are
reachable, what is wrong with the ones that are not, and how to fix each. It
runs EffectorP for real on two sequences rather than trusting `which`, because
the commonest EffectorP problem is a broken layout rather than a missing file.
`effectorhunt --check-tools -i dummy.fna -o /tmp/x` is the lower-level version.

---

## 1. Free, installable automatically

```bash
conda env create -f environment.yml
conda activate effectorhunt
```

| tool | used for | comes from |
|---|---|---|
| EMBOSS `getorf` / `transeq` | ORF calling + translation | `bioconda::emboss` |
| HMMER 3 `hmmsearch` | RXLR / CRN / WYL / custom classification | `bioconda::hmmer` |
| EffectorP 3.0 | effector vs non-effector | `scripts/install_effectorp.sh` — **not in bioconda** |
| a Java runtime | EffectorP's WEKA classifier | `conda-forge::openjdk` |
| pybiolib (DeepTMHMM) | free SP + TM fallback | `pip install pybiolib` |

### EffectorP 3.0 — read this before installing it by hand

There is no `effectorp` package in bioconda, so EffectorP is not part of
`environment.yml` and `conda env create` will not supply it. The only conda
build of 3.0 is `predector::effectorp3`, which arranges the tool differently
from the upstream release. Install it from upstream instead:

```bash
bash scripts/install_effectorp.sh --write-config
```

That does the whole job: fetches EffectorP 3.0, unzips its bundled WEKA, checks
the layout, runs it on two sequences to prove it classifies, and writes the
path into your config. Use it unless you have a reason not to.

Installing EffectorP by hand goes wrong in three ways, and none of them
produces a message that names EffectorP, EffectorHunt or your config file:

1. **The bundled WEKA is never unzipped.** EffectorP resolves its classifier
   jar relative to its own file — `<directory of EffectorP.py>/weka-3-8-4/weka.jar`
   — and ships it as `weka-3-8-4.zip`. Unzipping it *in that same directory* is
   a required install step:

   ```bash
   cd /path/to/EffectorP-3.0 && unzip weka-3-8-4.zip
   ```

   Skip it and every run dies in stage 2 with
   `Path to WEKA software does not exist!`

2. **`EffectorP.py` is copied or symlinked onto `PATH`.** It resolves
   `functions.py`, 18 `TrainingData_*` directories and the WEKA jar beside its
   own file, so a lone copy in `/usr/local/bin` is found by `--check-tools`,
   runs, and then fails. Point `tools.effectorp` at the script **inside its own
   install directory**:

   ```yaml
   tools:
     effectorp: /home/you/tools/EffectorP-3.0/EffectorP.py
   ```

   Do not try to fix this with a symlink — whether that works depends on your
   Python version, because it turns on whether `sys.path[0]` is resolved
   through symlinks.

3. **Java is missing.** EffectorP classifies by calling
   `java -cp .../weka.jar`. A conda environment built before `openjdk` was
   added to `environment.yml` can satisfy every other dependency and still
   fail here:

   ```bash
   conda install -c conda-forge openjdk     # inside your environment
   sudo apt-get install default-jre         # system-wide
   ```

Find an existing install with `find $HOME -name weka.jar 2>/dev/null`, or run
`python3 scripts/eh_doctor.py`, which searches for EffectorP, reports which of
the three you have, repairs the first with `--fix`, and proves the result works
by running it.

---

## 2. Academic licence required

### SignalP 5.0 (default `--sp-tool signalp5`)

1. Go to <https://services.healthtech.dtu.dk/services/SignalP-5.0/>
2. Click **Downloads**, choose your platform, complete the academic
   registration form. Download arrives by email as `signalp-5.0b.Linux.tar.gz`.
3. Unpack and expose it:

```bash
tar -xzf signalp-5.0b.Linux.tar.gz -C /opt
export PATH=$PATH:/opt/signalp-5.0b/bin
signalp -version
```

4. Either leave it on `PATH`, or set `tools.signalp` in `config.yaml`.

SignalP 6.0 works too (`--sp-tool signalp6`); it ships as a pip wheel after
you download it from <https://services.healthtech.dtu.dk/services/SignalP-6.0/>.
Use `--mode fast` territory: EffectorHunt already passes `--mode fast`, because
slow mode on 10^5–10^6 ORFs is not practical.

### TMHMM 2.0 (default `--tm-tool tmhmm2`)

1. <https://services.healthtech.dtu.dk/services/TMHMM-2.0/> → Downloads →
   academic registration.
2. Unpack, then **edit the two shebang lines** — this trips up almost everyone:

```bash
tar -xzf tmhmm-2.0c.Linux.tar.gz -C /opt
cd /opt/tmhmm-2.0c
sed -i "1s|.*|#!/usr/bin/perl|" bin/tmhmm bin/tmhmmformat.pl
export PATH=$PATH:/opt/tmhmm-2.0c/bin
```

TMHMM 2.0 truncates sequence identifiers. EffectorHunt works around this by
renaming everything to `EH0000001`-style IDs internally and restoring the
original headers in the report, so you do not need to worry about it.

### Phobius (optional, `--sp-tool phobius --tm-tool phobius`)

<https://software.sbc.su.se/cgi-bin/request.cgi?project=phobius> — one tool
that does SP and TM in a single pass, which is convenient but somewhat less
sensitive than SignalP 5 for signal peptides.

---

## 3. No licence? Use the free tier

DeepTMHMM predicts both signal peptides and transmembrane topology and needs no
registration:

```bash
pip install pybiolib
effectorhunt -i genome.fna -o out/ --sp-tool deeptmhmm --tm-tool deeptmhmm
```

Caveat worth knowing before you publish: DeepTMHMM and SignalP 5 do not agree
perfectly. Expect the secretome size to shift by roughly 5–15% between the two.
If your results will go into a manuscript, get the SignalP licence — reviewers
in this field expect it.

---

## 4. TargetP

Not used. SignalP already provides the secretory signal-peptide call, and
chaining TargetP 2.0 behind it removes true positives without contributing
independent evidence. If you specifically need TargetP output for a
manuscript's methods section, run it separately on `fasta/EFFECTOR.faa`.
