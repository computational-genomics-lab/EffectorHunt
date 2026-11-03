#!/usr/bin/env python3
"""Docs update after the 0.8.0 genome rerun (manuscript commit b35d215).
 - docs/FINDINGS.md: replace section 3 (input type vs published counts).
 - docs/DATA_LOCATIONS.md: server table rows for the genome store and the rerun;
   replace "Genome accessions used".
Stops without writing anything if an anchor is missing. Run from ~/EffectorHunt.
"""
import re, shutil, datetime, sys

FD, DL = "docs/FINDINGS.md", "docs/DATA_LOCATIONS.md"
fd = open(FD, encoding="utf-8").read()
dl = open(DL, encoding="utf-8").read()

def section(text, head, what):
    i = text.find(head)
    if i < 0 or text.count(head) != 1:
        sys.exit(f"ANCHOR {what}: heading not found once -- nothing written")
    m = re.search(r"\n## ", text[i + len(head):])
    j = i + len(head) + m.start() + 1 if m else len(text)
    return i, j

def swap_line(text, start, new, what):
    lines = text.split("\n")
    hits = [k for k, l in enumerate(lines) if l.startswith(start)]
    if len(hits) != 1:
        sys.exit(f"ANCHOR {what}: {len(hits)} lines start with {start!r} -- nothing written")
    lines[hits[0]] = new
    return "\n".join(lines)

FINDINGS_3 = """## 3. Input type, not threshold choice, explains disagreement with published counts

*Rewritten 2026-11-02 from the 0.8.0 rerun (`$EH_FINAL/eh_rerun_20261030`,
commit 372713e); supersedes the 0.6.0 table, which compared against a
superseded *P. sojae* figure (374) and Tyler 2006 for *P. ramorum* (~282).
Manuscript Section 3.7, BMC Tables 4-6.*

**ORF counts track published genome-wide scans; proteome counts track the
annotation.** On the same assembly, six-frame ORFs give more RxLRs than the
annotated proteome in all 7 paired genomes (1.11-4.08x). Same isolate, two
annotations: *P. ramorum* Pr-102 gives 166 (2006 JGI models) and 329 (2021
annotation) as proteomes, but 392 and 383 as ORFs.

| genome | ORFs | proteome | published | ORF diff | proteome diff |
|---|---|---|---|---|---|
| *P. sojae* P6497 | 412 | 371 | 396 (Jiang 2008) | +4.0% | -6.3% |
| *P. ramorum* Pr-102 v1 (2006) | 392 | 166 | 374 (Jiang 2008) | +4.8% | -55.6% |
| *P. ramorum* Pr-102 v3 (2021) | 383 | 329 | 374 (counted on v1) | +2.4% | -12.0% |
| *P. infestans* 1306 | 653 | 160 | 563 (Haas 2009, strain T30-4) | +16.0% | -71.6% |
| *P. capsici* LT1534 v11 | 289 | - | 357 (Lamour 2012) | -19.0% | - |

*P. capsici*: Lamour's 357 is an ORF + motif rule (RXLR at residues 30-60,
SignalP > 0.9). Our comparable `RXLR_NOEER` gives 361; `RXLR` keeps 212 of
those and adds 77 HMM-only calls (289). The 149 excluded sit at background for
EffectorP (32% vs 39% of secreted ORFs) and carry WY in 0%. Across all 10 ORF
runs: excluded motif-only candidates 22-42% EffectorP, 0-4% WY; HMM-only calls
WY 26-74% (5-14x all candidates). Evidence table: manuscript S1b;
`scripts/rxlr_decompose_all.py`.

Assembly matters only when one is fragmented: *P. agathidicida* 3770 v2
(37 Mb, 3,689 scaffolds) gives 49 CRNs, the chromosome-level assembly 228.

Secretome fraction: 1.5-2.6% for ORF sets, 3.6-9.0% for annotated proteomes;
ORF sets are diluted by spurious frames, which the class models tolerate.

**Rule: use six-frame ORFs for counts; report input type and assembly with
every count. A proteome count measures the annotation as much as the genome.**

"""

SERVER_ROWS = """| `~/genomes/oomycetes/` | genome store: NCBI packages (+ .zip), `local/` (MD5SUMS, PROVENANCE.tsv), `orfs/` (standalone getorf, MD5SUMS) | yes — accessions below; `local/P_melonis.fa` is the only unpublished file, **back it up** |
| `~/eh_runs/eh_rerun_20261030/` | 0.8.0 rerun: 10 ORF + 7 proteome runs (manuscript 3.7) | yes — copy in `~/eh_final/eh_rerun_20261030/` (Zenodo) |
| `~/eh_final/` | Zenodo deposit, 9.3 G | deposit, then it is the archive |"""

ACCESSIONS = """## Genome accessions used

Manuscript Section 3.7 (0.8.0 rerun, `eh_rerun_20261030`). ORF runs use the
assembly; proteome runs use the annotation of the same assembly.

| species, assembly | accession | ORF run | proteome source |
|---|---|---|---|
| *P. agathidicida* NZFS3770 v2 | GCA_001314445.1 (local copy sequence-identical) | yes | none exists |
| *P. agathidicida* 3770 chromosome-level | GCA_025722995.1 | yes | Cox et al. 2022 GFF (Zenodo 7996430); seqids CP106971.10 -> CP106980.1, Pag3770_9 -> CP106979.1 |
| *P. capsici* LT1534 v11 | GCA_000325885.1 | yes | JGI Phyca11 only (not run) |
| *P. capsici* LT1534 Pcap_4.1 | GCA_016618375.1 | yes | NCBI |
| *P. infestans* 1306 | GCA_026225685.1 (local Pinf1306_UCR1.fna sequence-identical) | yes | NCBI |
| *P. melonis* | local, unpublished (matches none of 5 NCBI assemblies) | yes | none exists |
| *P. ramorum* Pr-102 v1 (2006) | GCA_000149735.1 | yes | JGI v1.1 models via Ensembl Protists (ASM14973v1) |
| *P. ramorum* Pr-102 v3 principal (2021) — formerly labelled "NA1" | GCA_020800215.1 | yes | NCBI |
| *P. sojae* P6497 | GCF_000149755.1 | yes | NCBI RefSeq |
| *P. sorghi* P6 | GCA_026184515.1 | yes | NCBI |

"""

i, j = section(fd, "## 3. Input type, not threshold choice", "FINDINGS section 3")
fd = fd[:i] + FINDINGS_3 + fd[j:]
print("== FINDINGS.md: section 3 replaced")

dl = swap_line(dl, "| `~/genomes/oomycetes/<name>/`", SERVER_ROWS, "DATA_LOCATIONS genome-store row")
dl = swap_line(dl, "| `~/eh-venv/`",
               "| `~/eh-venv/` | stale, not a working venv; 0.8.0 runs from `~/.local/bin/effectorhunt` | yes — `pip install -e .` |",
               "DATA_LOCATIONS venv row")
a = dl.find("## Genome accessions used"); b = dl.find("Not used: `GCA_003956735.1`")
if a < 0 or b < a:
    sys.exit("ANCHOR accessions section: not found -- nothing written")
dl = dl[:a] + ACCESSIONS + dl[b:]
print("== DATA_LOCATIONS.md: server rows + accessions replaced")

stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
for p, t in ((FD, fd), (DL, dl)):
    shutil.copy(p, f"{p}.bak_docs_{stamp}")
    open(p, "w", encoding="utf-8").write(t)
print(f"PATCHED {FD}, {DL} (backups .bak_docs_{stamp})")
