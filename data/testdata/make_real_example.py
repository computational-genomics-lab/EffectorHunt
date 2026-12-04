#!/usr/bin/env python3
"""Cut a small, effector-rich region out of a real Phytophthora assembly, for
use as a realistic example input.

    python3 data/testdata/make_real_example.py \
        /path/to/GCF_000149755.1_P.sojae_V3.0_genomic.fna \
        data/testdata/real

Why not ship the whole assembly: P. sojae V3.0 is ~82 Mb, which has no place
in a git repository, and a full run takes hours. Why not cut an arbitrary
window: most of the genome carries no effectors, so an arbitrary window makes
a demonstration in which EffectorHunt correctly finds nothing.

So the region is chosen by evidence. This script locates the repository's own
curated P. sojae CRN proteins (data/validation/crn_haas2009/crn_pos_PsG.faa,
from Haas et al. 2009 Supplementary Table 10) inside the assembly by exact
peptide matching against all six translation frames, then keeps the window
holding the most distinct curated proteins. The result is a real genomic
sequence, with real gene density, repeats and intergenic DNA, that provably
contains published effectors.

Pure standard library, so it runs anywhere the assembly is. It needs no
EffectorHunt tools: it does not predict anything, it only finds and cuts.

Output in OUTDIR:
    psojae_region.fna        the extracted region, one record
    psojae_region.json       provenance: source md5, accession, scaffold,
                             coordinates, and every anchor found with its
                             offset inside the region

Peptides are matched exactly, so a protein whose coding sequence is split by
an intron is simply not found; that costs nothing here, because only a handful
of anchors are needed to choose the window.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent.parent
DEFAULT_ANCHORS = REPO / "data" / "validation" / "crn_haas2009" / "crn_pos_PsG.faa"

CODONS = {}
_B = "TCAG"
_AA = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
for _i, _a in enumerate(_AA):
    CODONS[_B[_i // 16] + _B[_i // 4 % 4] + _B[_i % 4]] = _a


def translate(dna: str) -> str:
    c = CODONS
    return "".join(c.get(dna[i:i + 3], "X") for i in range(0, len(dna) - 2, 3))


def revcomp(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))


def read_fasta(path: Path):
    """Yield (name, description, sequence) one record at a time."""
    name = desc = None
    chunks: list[str] = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, desc, "".join(chunks)
                head = line[1:].strip().split(None, 1)
                name = head[0]
                desc = head[1] if len(head) > 1 else ""
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, desc, "".join(chunks)


def md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("genome", type=Path)
    ap.add_argument("outdir", type=Path)
    ap.add_argument("--anchors", type=Path, default=DEFAULT_ANCHORS,
                    help="curated proteins to locate (default: the repo's P. sojae CRNs)")
    ap.add_argument("--window", type=int, default=300_000,
                    help="region length in bp (default 300000)")
    ap.add_argument("--seed-len", type=int, default=24,
                    help="peptide seed length (default 24)")
    ap.add_argument("--seeds-per-protein", type=int, default=2)
    a = ap.parse_args()

    if not a.genome.exists():
        sys.exit(f"!! no such file: {a.genome}")
    if not a.anchors.exists():
        sys.exit(f"!! no anchor file: {a.anchors}\n"
                 f"   run this from a full checkout, or pass --anchors")
    a.outdir.mkdir(parents=True, exist_ok=True)

    # ---------------------------------------------------------------- anchors
    seed_owner: dict[str, str] = {}
    n_prot = 0
    for name, _d, seq in read_fasta(a.anchors):
        seq = seq.strip().rstrip("*")
        if len(seq) < a.seed_len * 2:
            continue
        n_prot += 1
        # seeds from the middle and the C-terminal third: an oomycete effector's
        # N-terminus is the part most often interrupted by an intron
        for frac in (0.45, 0.72)[:a.seeds_per_protein]:
            i = int(len(seq) * frac)
            s = seq[i:i + a.seed_len]
            if len(s) == a.seed_len and "X" not in s and "*" not in s:
                seed_owner.setdefault(s, name)
    if not seed_owner:
        sys.exit("!! no usable seeds from the anchor file")
    print(f"anchors: {n_prot} proteins -> {len(seed_owner)} peptide seeds "
          f"of {a.seed_len} aa", flush=True)

    pattern = re.compile("|".join(re.escape(s) for s in seed_owner))

    # ------------------------------------------------- scan the six frames
    # hits[scaffold] = list of (nt_offset, protein, strand, frame)
    hits: dict[str, list[tuple[int, str, str, int]]] = {}
    lengths: dict[str, int] = {}
    n_scaf = 0
    for name, _desc, seq in read_fasta(a.genome):
        n_scaf += 1
        seq = seq.upper()
        lengths[name] = len(seq)
        if len(seq) < a.seed_len * 3:
            continue
        rc = revcomp(seq)
        for strand, s in (("+", seq), ("-", rc)):
            for frame in range(3):
                prot = translate(s[frame:])
                for m in pattern.finditer(prot):
                    aa_i = m.start()
                    nt = frame + aa_i * 3
                    if strand == "-":
                        nt = len(seq) - nt - a.seed_len * 3
                    hits.setdefault(name, []).append(
                        (max(0, nt), seed_owner[m.group(0)], strand, frame))
        if n_scaf % 500 == 0:
            print(f"  scanned {n_scaf} scaffolds, "
                  f"{sum(len(v) for v in hits.values())} seed hits so far",
                  flush=True)

    total = sum(len(v) for v in hits.values())
    print(f"scanned {n_scaf} scaffolds; {total} seed hits on "
          f"{len(hits)} scaffolds")
    if not hits:
        sys.exit("!! no curated protein was found in this assembly. Check that "
                 "the anchors and the assembly are the same organism, and that "
                 "the assembly is nucleotide FASTA.")

    # ------------------------------------------------------ choose the window
    best = None   # (n_distinct_proteins, scaffold, start, end, members)
    for scaf, hv in hits.items():
        hv = sorted(hv)
        for i, (pos, _p, _s, _f) in enumerate(hv):
            start = max(0, pos - a.window // 10)
            end = min(lengths[scaf], start + a.window)
            members = {p: q for q, p, _s, _f in hv if start <= q < end}
            key = (len(members), -start)
            if best is None or key > (best[0], -best[2]):
                best = (len(members), scaf, start, end, members)
    n, scaf, start, end, members = best
    print(f"\nbest window: {scaf}:{start:,}-{end:,} "
          f"({end - start:,} bp) with {n} distinct curated proteins")
    for p, q in sorted(members.items(), key=lambda kv: kv[1]):
        print(f"    {p:14s} at +{q - start:,} in the region")

    # ------------------------------------------------------------- extract
    seq = None
    for name, _d, s in read_fasta(a.genome):
        if name == scaf:
            seq = s.upper()[start:end]
            break
    assert seq is not None

    src_md5 = md5(a.genome)
    acc = a.genome.name.split("_genomic")[0]
    out_fna = a.outdir / "psojae_region.fna"
    header = (f"{scaf}_{start + 1}_{end} Phytophthora sojae "
              f"{acc} | region {scaf}:{start + 1}-{end} | "
              f"{n} curated CRN effectors from Haas 2009 | "
              f"real genomic sequence, example input for EffectorHunt")
    with open(out_fna, "w") as fh:
        fh.write(f">{header}\n")
        for i in range(0, len(seq), 70):
            fh.write(seq[i:i + 70] + "\n")

    prov = {
        "source_file": a.genome.name,
        "source_md5": src_md5,
        "assembly_accession_from_filename": acc,
        "scaffold": scaf,
        "scaffold_length": lengths[scaf],
        "region_start_1based": start + 1,
        "region_end": end,
        "region_length": len(seq),
        "region_md5": hashlib.md5(seq.encode()).hexdigest(),
        "gc_percent": round(100 * sum(seq.count(c) for c in "GC") / max(1, len(seq)), 2),
        "n_percent": round(100 * seq.count("N") / max(1, len(seq)), 2),
        "anchor_file": str(a.anchors.relative_to(REPO)) if a.anchors.is_relative_to(REPO) else str(a.anchors),
        "anchor_seed_len_aa": a.seed_len,
        "curated_proteins_in_region": {p: q - start for p, q in sorted(members.items(), key=lambda kv: kv[1])},
        "record_name": header.split()[0],
        "note": ("Region chosen as the window containing the most distinct "
                 "curated P. sojae CRN proteins, located by exact peptide "
                 "match in all six frames. Expected EffectorHunt output is "
                 "NOT in this file: generate it with getorf and hmmsearch on "
                 "this region."),
    }
    (a.outdir / "psojae_region.json").write_text(json.dumps(prov, indent=1) + "\n")

    print(f"\nwrote {out_fna}  ({len(seq):,} bp, "
          f"GC {prov['gc_percent']}%, N {prov['n_percent']}%)")
    print(f"wrote {a.outdir / 'psojae_region.json'}")
    print("\nNext: this region is the input; the expected result still has to be\n"
          "computed from it with getorf and hmmsearch before it can be checked\n"
          "automatically.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
