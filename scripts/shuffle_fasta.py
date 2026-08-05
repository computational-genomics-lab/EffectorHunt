#!/usr/bin/env python3
"""Composition-matched negative control for HMM validation.

Stand-in for `esl-shuffle` when the Easel binaries were not installed alongside
HMMER (common when hmmsearch/hmmbuild were copied into ~/bin by hand).

Shuffling each sequence preserves its exact amino-acid composition and length
while destroying every motif and fold. A profile that still scores hits against
shuffled sequences is matching composition bias, not structure - which is the
failure mode you cannot see from recovery numbers alone.

Usage
-----
    # 10 shuffles of each input sequence
    python3 scripts/shuffle_fasta.py in.faa -n 10 -o shuffled.faa

    # mononucleotide-style shuffle within a sliding window, preserving some
    # local composition structure (stricter negative control)
    python3 scripts/shuffle_fasta.py in.faa -n 10 -w 20 -o shuffled.faa

Then:
    hmmsearch -E 1e-5 --tblout neg.tbl model.hmm shuffled.faa > /dev/null
    grep -vc '^#' neg.tbl        # want 0, or vanishingly few
"""
from __future__ import annotations

import argparse
import random
import sys
from pathlib import Path


def read_fasta(path: Path):
    rid, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if rid is not None:
                    yield rid, "".join(chunks)
                rid, chunks = line[1:].strip(), []
            elif line.strip():
                chunks.append(line.strip())
    if rid is not None:
        yield rid, "".join(chunks)


def shuffle_seq(seq: str, rng: random.Random, window: int = 0) -> str:
    chars = list(seq)
    if window and window > 1:
        out = []
        for i in range(0, len(chars), window):
            block = chars[i:i + window]
            rng.shuffle(block)
            out.extend(block)
        return "".join(out)
    rng.shuffle(chars)
    return "".join(chars)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fasta")
    ap.add_argument("-o", "--out", default="shuffled.faa")
    ap.add_argument("-n", "--n-shuffles", type=int, default=10,
                    help="shuffled copies per input sequence (default 10)")
    ap.add_argument("-w", "--window", type=int, default=0,
                    help="shuffle within windows of this size instead of globally; "
                         "preserves local composition, a stricter control")
    ap.add_argument("--seed", type=int, default=1, help="RNG seed, for reproducibility")
    a = ap.parse_args()

    rng = random.Random(a.seed)
    n_in = n_out = 0
    with open(a.out, "w") as out:
        for rid, seq in read_fasta(Path(a.fasta)):
            seq = "".join(c for c in seq.upper() if c.isalpha())
            if not seq:
                continue
            n_in += 1
            for k in range(1, a.n_shuffles + 1):
                s = shuffle_seq(seq, rng, a.window)
                out.write(f">shuffled_{n_out + 1}_{rid.split()[0]}_rep{k}\n")
                for i in range(0, len(s), 60):
                    out.write(s[i:i + 60] + "\n")
                n_out += 1
    print(f"{n_in} input sequences -> {n_out} shuffled decoys -> {a.out}")
    if n_out == 0:
        print("WARNING: no decoys written. Any 'zero hits' result from this file "
              "is meaningless.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
