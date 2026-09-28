#!/usr/bin/env python3
"""Did the new library DISCOVER anything, or only FILTER the old one?

    python3 scripts/compare_train.py --seeds data/seeds/rxlr_PF16810_hits.faa \\
        --a models/rxlr_v1.2.train.faa --b models/rxlr_v1.3.train.faa

Two builds from the same seeds differ only in what they recruited. A recruit
count alone cannot distinguish two very different outcomes:

  B's recruits are a SUBSET of A's
      the new rule discovered nothing. It removed recruits A had made and
      found no replacements. That is still a result - a cleaner library - but
      it must not be described as the loop finding new effectors, and any
      recall gain over A is impossible by construction.

  B's recruits OVERLAP A's
      the new rule changed WHICH sequences are recruited, not merely how many.
      Then the two libraries are genuinely different hypotheses and the
      benchmark decides between them.

The distinction is one set operation and it is cheap. Get it before writing
any sentence about what the rebuild achieved.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from effectorhunt.twoloop.seqio import read_fasta  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", required=True)
    ap.add_argument("--a", required=True, help="older library's .train.faa")
    ap.add_argument("--b", required=True, help="newer library's .train.faa")
    ap.add_argument("--write-prefix", help="write the differing id lists here")
    x = ap.parse_args()

    seeds = set(read_fasta(x.seeds))
    A, B = set(read_fasta(x.a)), set(read_fasta(x.b))
    ra, rb = A - seeds, B - seeds

    print(f"  {'seeds':<28}{len(seeds):>7,}")
    print(f"  {'A members':<28}{len(A):>7,}  {Path(x.a).name}")
    print(f"  {'B members':<28}{len(B):>7,}  {Path(x.b).name}")
    print()
    print(f"  {'A recruits':<28}{len(ra):>7,}")
    print(f"  {'B recruits':<28}{len(rb):>7,}")
    print(f"  {'in both':<28}{len(ra & rb):>7,}")
    print(f"  {'A only (B dropped these)':<28}{len(ra - rb):>7,}")
    print(f"  {'B only (B found these)':<28}{len(rb - ra):>7,}")
    print()

    if not rb:
        print("  B recruited nothing. It is the seed set with profiles rebuilt.")
    elif rb <= ra:
        print("  B's recruits are a strict SUBSET of A's.")
        print("  The new rule DISCOVERED NOTHING - it only removed recruits.")
        print("  Report this as a precision change, never as new effectors found,")
        print("  and do not expect a recall gain over A: B trained on less.")
    elif not (rb & ra):
        print("  B's recruits are DISJOINT from A's - the two rules disagree")
        print("  completely about what belongs in this class. Check the gate")
        print("  wiring before trusting either.")
    else:
        j = len(ra & rb) / len(ra | rb)
        print(f"  Overlapping but not nested (Jaccard {j:.2f}). The rules select")
        print(f"  genuinely different member sets; {len(rb - ra)} sequences are new to B.")
        print( "  The benchmark now has something real to decide.")

    if x.write_prefix:
        for name, s in (("a_only", ra - rb), ("b_only", rb - ra), ("both", ra & rb)):
            p = Path(f"{x.write_prefix}.{name}.ids")
            p.write_text("\n".join(sorted(s)) + "\n" if s else "")
            print(f"  -> {p} ({len(s)})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
