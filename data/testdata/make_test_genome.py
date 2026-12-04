#!/usr/bin/env python3
"""Rebuild data/testdata/test_genome.fna and test_proteins.faa.

    python3 data/testdata/make_test_genome.py data/testdata

The test genome is a SMOKE TEST, not a benchmark. It exists so that a new
installation can be shown to work end to end - getorf, SignalP, TMHMM,
EffectorP/WEKA, hmmsearch, the motif engine and the report writer - before
anyone spends hours on a real assembly.

How it is built
---------------
Nine curated proteins (seven published effectors, two negative controls) are
reverse-translated with a fixed one-codon-per-residue table, each flanked by an
in-frame stop so that `getorf -find 1` recovers exactly the planted protein and
nothing longer, and embedded in deterministic filler DNA on two contigs and on
both strands.

Everything here is seeded, so the output is byte-identical on every machine.
Nothing about the construction is biological: the filler is random DNA, the
codon choice ignores species codon bias, and the planted proteins sit next to
each other at a density no real genome has.

Provenance of the planted proteins, and why that matters
--------------------------------------------------------
All nine come from this repository's own curated sets (data/benchmark/,
data/validation/). Some are members of EffectorHunt's TRAINING data. That is
deliberate and harmless for a smoke test - the question being asked is "did
every stage run and did the plumbing connect", not "how accurate is this
tool". NO performance figure may be quoted from this file. The benchmark that
is leakage-controlled is data/benchmark/ and it is documented in
docs/BENCHMARK_PROTOCOL.md and docs/VALIDATION.md.
"""
from __future__ import annotations

import json
import random
import sys
from pathlib import Path

# --------------------------------------------------------------------------
# the planted set. Sequences are pulled from the repository's curated files so
# that this script never carries a second copy of a sequence that already
# lives in the repo.
# --------------------------------------------------------------------------
REPO = Path(__file__).resolve().parent.parent.parent

PLANTED = [
    # name,                 source file (relative to repo root),                      role
    ("PvRXLR15",  "data/benchmark/positives212.faa",
     "RXLR: PF16810 69.3 bits + RxLR and dEER motifs"),
    ("HaRxL75",   "data/benchmark/positives212.faa",
     "RXLR: weakest PF16810 hit kept above the 12.5-bit cutoff (26.5 bits)"),
    ("HaRxL13",   "data/benchmark/positives212.faa",
     "RXLR with no dEER: exercises RXLR_NOEER"),
    ("HaRxL6",    "data/benchmark/positives212.faa",
     "WY and WY_STRICT, no RxLR motif: WY must stand on its own"),
    ("HaRxL106",  "data/benchmark/positives212.faa",
     "WY_STRICT plus RxLR/dEER motifs: multi-class provenance in one row"),
    ("PsG_134605", "data/validation/crn_haas2009/crn_pos_PsG.faa",
     "CRN: P. sojae, LxLFLAK at 47, CRN_nterm 90.4 bits"),
    ("PITG_22968", "data/validation/crn_haas2009/crn_pos_PITG.faa",
     "CRN: P. infestans, second species for the same class"),
    ("scaffold_69_ORF437003_fr5", "data/benchmark/bg.negative.faa",
     "NEGATIVE CONTROL: background secreted protein, no class expected"),
    ("shuffled_292_HaRxL29_rep2", "data/benchmark/decoys212.faa",
     "NEGATIVE CONTROL: shuffled effector, no class expected"),
]

# One codon per residue. Deliberately fixed, not species-weighted: this is a
# plumbing test and a stable file is worth more than realistic codon bias.
CODON = dict(zip(
    "ACDEFGHIKLMNPQRSTVWY",
    ["GCT", "TGT", "GAT", "GAA", "TTT", "GGT", "CAT", "ATT", "AAA", "CTG",
     "ATG", "AAT", "CCG", "CAG", "CGT", "AGC", "ACC", "GTG", "TGG", "TAT"]))
STOPS = ("TAA", "TAG", "TGA")


def read_fasta(path: Path):
    name, seq, out = None, [], []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                out.append((name, "".join(seq)))
            name, seq = line[1:].strip(), []
        elif line.strip():
            seq.append(line.strip())
    if name is not None:
        out.append((name, "".join(seq)))
    return out


def lookup(name: str, rel: str) -> str:
    src = REPO / rel
    if not src.exists():
        sys.exit(f"!! missing source file {rel} - run this from a full checkout")
    for header, seq in read_fasta(src):
        if header.split()[0] == name:
            s = seq.strip().rstrip("*")
            if "*" in s:
                sys.exit(f"!! {name} contains an internal stop")
            if not s.startswith("M"):
                sys.exit(f"!! {name} does not start with M; getorf -find 1 "
                         f"would not recover it from its true start")
            bad = set(s) - set(CODON)
            if bad:
                sys.exit(f"!! {name} has non-standard residues {sorted(bad)}")
            return s
    sys.exit(f"!! {name} not found in {rel}")


def revcomp(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def back_translate(prot: str) -> str:
    """Protein -> DNA, with a stop in front and behind.

    The leading in-frame TAA is load-bearing. Without it an in-frame ATG
    anywhere upstream in the filler would make getorf report a longer ORF that
    merely ends with our protein, and the exact-recovery check would fail for a
    reason that has nothing to do with the installation.
    """
    return "TAA" + "".join(CODON[a] for a in prot) + "TAA"


def filler(rng: random.Random, n: int) -> str:
    """Deterministic filler DNA with start and stop codons suppressed.

    Removing ATG keeps getorf from calling hundreds of junk ORFs out of the
    spacers, which keeps the ORF count small and the run fast. Removing stops
    is not needed and not done.
    """
    s = "".join(rng.choice("ACGT") for _ in range(n))
    for cod in ("ATG",):
        s = s.replace(cod, "ACG")
    return s


def main() -> int:
    outdir = Path(sys.argv[1] if len(sys.argv) > 1 else ".")
    outdir.mkdir(parents=True, exist_ok=True)
    rng = random.Random(20261127)

    proteins = [(name, lookup(name, rel), rel, role) for name, rel, role in PLANTED]

    # two contigs, alternating strands, so both the forward and the
    # "(REVERSE SENSE)" getorf header styles are exercised.
    contigs: dict[str, list[str]] = {"testcontig_1": [], "testcontig_2": []}
    layout = []
    for i, (name, prot, rel, role) in enumerate(proteins):
        contig = "testcontig_1" if i < 5 else "testcontig_2"
        block = back_translate(prot)
        strand = "+" if i % 2 == 0 else "-"
        contigs[contig].append(filler(rng, rng.randint(400, 700)))
        contigs[contig].append(block if strand == "+" else revcomp(block))
        layout.append(dict(protein=name, contig=contig, strand=strand,
                           length_aa=len(prot), source=rel, role=role))
    for parts in contigs.values():
        parts.append(filler(rng, 400))

    # The contig NAME (first token) must stay stable: getorf derives every ORF
    # identifier from it, and data/testdata/expected.json stores those.
    DESC = {
        "testcontig_1": ("EffectorHunt example contig 1 | 5 curated oomycete RxLR/WY "
                         "effectors (Phytophthora, Hyaloperonospora, Plasmopara) "
                         "in synthetic flanking DNA | smoke test, not a real assembly"),
        "testcontig_2": ("EffectorHunt example contig 2 | 2 Phytophthora CRN effectors "
                         "(P. sojae, P. infestans) + 2 negative controls "
                         "in synthetic flanking DNA | smoke test, not a real assembly"),
    }
    genome = outdir / "test_genome.fna"
    with open(genome, "w") as fh:
        for cname, parts in contigs.items():
            dna = "".join(parts)
            fh.write(f">{cname} {DESC[cname]}\n")
            for i in range(0, len(dna), 70):
                fh.write(dna[i:i + 70] + "\n")

    faa = outdir / "test_proteins.faa"
    with open(faa, "w") as fh:
        for name, prot, rel, role in proteins:
            fh.write(f">{name} src={rel} role={role}\n")
            for i in range(0, len(prot), 60):
                fh.write(prot[i:i + 60] + "\n")

    (outdir / "layout.json").write_text(json.dumps(layout, indent=1) + "\n")

    total = sum(len("".join(p)) for p in contigs.values())
    print(f"wrote {genome}  ({len(contigs)} contigs, {total:,} bp)")
    print(f"wrote {faa}     ({len(proteins)} proteins, "
          f"{sum(len(p) for _, p, _, _ in proteins):,} aa)")
    print(f"wrote {outdir / 'layout.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
