"""Step 1 - ORF calling and translation from a genome assembly (EMBOSS)."""
from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, Optional, Tuple

from .config import Config
from .utils import LOG, Record, count_fasta, read_fasta, resolve_tool, run, write_fasta

# getorf writes headers like:  >contig1_1 [23 - 460] Description
#                              >contig1_2 [900 - 500] (REVERSE SENSE) ...
_COORD = re.compile(r"\[(\d+)\s*-\s*(\d+)\]")
# Style used by six-frame ORF sets from other pipelines, e.g.
#   >Supercontig_1_ORF11_fr5 Supercontig_1:6927468..6927740
_COORD_COLON = re.compile(r"^(\S+):(\d+)\.\.(\d+)")
# ..._fr1 to _fr6 : frames 1-3 forward, 4-6 reverse
_FRAME = re.compile(r"_fr([1-6])\b", re.IGNORECASE)


def parse_getorf_header(rec: Record) -> Dict[str, object]:
    """Pull contig / coordinates / strand out of an ORF header.

    Handles two conventions:
      EMBOSS getorf   >contig_12 [233 - 601] ...      (REVERSE SENSE)
      colon/frame     >Supercontig_1_ORF11_fr5 Supercontig_1:6927468..6927740

    The second is emitted by several published oomycete ORF sets. Parsing it
    means locus collapsing works on those files too, which matters because
    six-frame sets contain many overlapping ORFs per gene.
    """
    contig = rec.id.rsplit("_", 1)[0] if "_" in rec.id else rec.id
    start = end = None
    reverse = "REVERSE SENSE" in rec.desc.upper()

    m2 = _COORD_COLON.match(rec.desc.strip())
    if m2:
        contig = m2.group(1)
        start, end = int(m2.group(2)), int(m2.group(3))
        fr = _FRAME.search(rec.id)
        if fr:
            reverse = int(fr.group(1)) > 3
    else:
        m = _COORD.search(rec.desc)
        if m:
            start, end = int(m.group(1)), int(m.group(2))

    if start is not None and end is not None and start > end:
        reverse = True
        start, end = end, start
    return {
        "contig": contig,
        "orf_start": start,
        "orf_end": end,
        "strand": "-" if reverse else "+",
    }


def call_orfs(genome: Path, outdir: Path, cfg: Config) -> Path:
    """Run EMBOSS getorf on a genome assembly, returning a protein FASTA.

    getorf -find 1 emits the *protein* translation of regions between a START
    and a STOP codon, so no separate `transeq` call is needed. If you prefer
    the two-step nucleotide route (getorf -find 3 | transeq), set
    params.find = 3 and the transeq step below is used instead.
    """
    outdir.mkdir(parents=True, exist_ok=True)
    p = cfg.params
    getorf = resolve_tool("getorf", cfg.tools.getorf)

    raw = outdir / "orfs_raw.fasta"
    cmd = [getorf,
           "-sequence", str(genome),
           "-outseq", str(raw),
           "-minsize", str(p.minsize),
           "-find", str(p.find),
           "-table", str(p.table),
           "-auto"]
    if p.maxsize is not None:
        cmd += ["-maxsize", str(p.maxsize)]
    LOG.info("getorf: minsize=%s nt, maxsize=%s, find=%s",
             p.minsize, p.maxsize if p.maxsize is not None else "unlimited", p.find)
    run(cmd)

    if p.find in (2, 3):  # nucleotide output -> translate
        transeq = resolve_tool("transeq", cfg.tools.transeq)
        prot = outdir / "orfs_prot.fasta"
        run([transeq, "-sequence", str(raw), "-outseq", str(prot),
             "-table", str(p.table), "-auto"])
    else:
        prot = raw

    n = count_fasta(prot)
    LOG.info("getorf produced %s ORFs (%s)", f"{n:,}", prot.name)
    if n == 0:
        raise RuntimeError(
            f"getorf produced no ORFs from {genome.name}. "
            f"Check the file is nucleotide FASTA and that --minsize ({p.minsize} nt) "
            f"is not larger than your contigs."
        )

    if p.min_aa:
        filtered = outdir / "orfs_prot_filtered.fasta"
        kept = write_fasta(filtered,
                           (r for r in read_fasta(prot)
                            if len(r.seq.replace("*", "")) >= p.min_aa))
        LOG.info("aa-length filter (>=%d aa): %s -> %s", p.min_aa, f"{n:,}", f"{kept:,}")
        prot = filtered

    return prot


def orf_coordinates(prot_fasta: Path) -> Dict[str, Dict[str, object]]:
    """Map original getorf ID -> contig/coords, for the final report."""
    return {rec.id: parse_getorf_header(rec) for rec in read_fasta(prot_fasta)}


def is_nucleotide(path: Path, sample: int = 5) -> bool:
    """Cheap heuristic: is this FASTA nucleotide (assembly) or protein?"""
    n, acgtn, total = 0, 0, 0
    for rec in read_fasta(path):
        s = rec.seq.upper()[:2000]
        acgtn += sum(1 for c in s if c in "ACGTUN")
        total += len(s)
        n += 1
        if n >= sample:
            break
    return total > 0 and (acgtn / total) > 0.85
