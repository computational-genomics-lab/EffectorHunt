#!/usr/bin/env python3
"""Turn a bench-leak hit list into a decision.

    python3 scripts/leak_identity.py <leak.tbl> <truth.faa> <train.faa> [--threads N]

`bench-leak` reports truth sequences with a phmmer hit in the training set at
E <= 1e-10. That is a homology bar, not an identity bar, and the two mean very
different things for a benchmark:

  * A truth sequence that is the SAME sequence as a training one (>=95% id, or
    a near-exact fragment) is leakage. Recall measured on it is circular and
    the sequence must be dropped before quoting a figure.

  * A truth sequence that is a cross-species ORTHOLOG of a training one
    (say 40-70% id) is not leakage - it is the homology a profile method is
    supposed to detect. Dropping those would understate the method and bias
    the benchmark toward the divergent tail.

This script aligns each flagged pair with MAFFT and reports percent identity,
so the two populations can be separated rather than lumped together.

Identity is computed over the aligned columns where BOTH sequences have a
residue, divided by the length of the SHORTER sequence - so a short truth
fragment embedded verbatim in a long training sequence scores ~100%, which is
what you want a leakage check to say.
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from effectorhunt.twoloop.seqio import read_fasta  # noqa: E402


def parse_leak_tbl(path: Path):
    """phmmer --tblout: target(train) ... query(truth) ... E-value.

    Column layout matches tools.hmmsearch_best / bench.leakage: field 0 is the
    target name, field 2 the query name, field 4 the full-sequence E-value.
    """
    pairs = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        if len(f) < 5:
            continue
        tgt, q, ev = f[0], f[2], float(f[4])
        if tgt == q:
            continue
        if q not in pairs or ev < pairs[q][1]:
            pairs[q] = (tgt, ev)
    return pairs


def identity(a: str, b: str, threads: int = 1) -> float:
    """Percent identity of the MAFFT pairwise alignment, over the shorter seq."""
    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "pair.fa"
        fa.write_text(f">a\n{a}\n>b\n{b}\n")
        r = subprocess.run(["mafft", "--auto", "--anysymbol", "--quiet",
                            "--thread", str(threads), str(fa)],
                           capture_output=True, text=True)
        if r.returncode != 0:
            return float("nan")
        aln, name, buf = {}, None, []
        for line in r.stdout.splitlines():
            if line.startswith(">"):
                if name:
                    aln[name] = "".join(buf)
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
        if name:
            aln[name] = "".join(buf)
    if len(aln) != 2:
        return float("nan")
    x, y = aln["a"].upper(), aln["b"].upper()
    same = sum(1 for p, q in zip(x, y) if p != "-" and q != "-" and p == q)
    return 100.0 * same / max(1, min(len(a), len(b)))


BANDS = [(95, "LEAKAGE - drop before quoting recall"),
         (90, "near-identical - treat as leakage"),
         (70, "close paralog/ortholog - judgement call"),
         (50, "ortholog - legitimate homology"),
         (0,  "remote - legitimate homology")]


def band(pid: float) -> str:
    for cut, label in BANDS:
        if pid >= cut:
            return label
    return BANDS[-1][1]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("leak_tbl")
    ap.add_argument("truth_faa")
    ap.add_argument("train_faa")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--cutoff", type=float, default=90.0,
                    help="identity %% at or above which a pair counts as leakage "
                         "(default 90). Report at two cutoffs when a large share "
                         "of pairs sit in the 70-90 band: 90 removes near-copies, "
                         "70 also removes close paralogs whose detection is "
                         "near-trivial for a profile trained on their sibling.")
    ap.add_argument("--drop-list", help="write truth IDs at >= --cutoff identity here")
    a = ap.parse_args()

    pairs = parse_leak_tbl(Path(a.leak_tbl))
    truth = read_fasta(a.truth_faa)
    train = read_fasta(a.train_faa)
    if not pairs:
        print("no leaked pairs in that table")
        return 0

    print(f"{'TRUTH':<32} {'TRAINING MATCH':<32} {'E-VALUE':>10} {'%ID':>6}  VERDICT")
    rows, counts = [], Counter()
    for q, (tgt, ev) in sorted(pairs.items()):
        if q not in truth or tgt not in train:
            print(f"{q:<32} {tgt:<32} {ev:>10.1e} {'?':>6}  sequence not found - check the FASTAs")
            continue
        pid = identity(truth[q], train[tgt], a.threads)
        v = band(pid)
        counts[v] += 1
        rows.append((q, pid))
        print(f"{q:<32} {tgt:<32} {ev:>10.1e} {pid:>6.1f}  {v}")

    n_truth = len(truth)
    print()
    print(f"=== {len(rows)} flagged of {n_truth} truth sequences ===")
    for _, label in BANDS:
        if counts[label]:
            print(f"  {counts[label]:>4}  {label}")
    hard = sum(1 for _, p in rows if p >= a.cutoff)
    print()
    print(f"  Leakage at >={a.cutoff:g}% id : {hard}/{n_truth} = {100*hard/n_truth:.1f}%")
    print(f"  Usable held-out truth  : {n_truth - hard}")
    band_70_90 = sum(1 for _, p in rows if 70 <= p < 90)
    if band_70_90 >= 0.2 * n_truth:
        print(f"  NOTE: {band_70_90} truth sequences sit in the 70-90% band. A profile")
        print( "        trained on an 85%-identical sibling finds its partner almost")
        print( "        trivially, so report this benchmark at BOTH --cutoff 90 and 70.")
    if hard:
        print("  Quote recall on the usable set, and state the exclusion in docs/VALIDATION.md.")
    else:
        print("  Every flagged pair is homology, not leakage. The benchmark stands.")

    if a.drop_list:
        Path(a.drop_list).write_text("\n".join(q for q, p in rows if p >= a.cutoff) + "\n")
        print(f"\n  wrote {hard} IDs to {a.drop_list}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
