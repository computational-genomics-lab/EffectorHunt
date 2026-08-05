# Prerequisites

EffectorHunt itself is `pip install`-able. Three of its dependencies are not,
because DTU and SBC distribute them under an academic licence that requires you
to fill in a registration form. You only need to do this once.

Run `effectorhunt --check-tools -i dummy.fna -o /tmp/x` at any point to see
exactly which pieces are reachable.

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
| EffectorP 3.0 | effector vs non-effector | `bioconda::effectorp` |
| pybiolib (DeepTMHMM) | free SP + TM fallback | `pip install pybiolib` |

If `bioconda::effectorp` is unavailable for your platform, install manually
from <https://github.com/JanaSperschneider/EffectorP-3.0> and point
`tools.effectorp` in `config.yaml` at `EffectorP.py`.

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
