#!/usr/bin/env python3
"""Where is the recall being lost - the threshold, or the profiles?

    python3 scripts/miss_profile.py <sweep_workdir> <truth.ids> <threshold> <lib> [lib ...]

    python3 scripts/miss_profile.py ~/eh_runs/sweep_rxlr_clean \\
        ~/eh_runs/bench_rxlr/truth.ids 26.9 rxlr_v1.2 PF16810

A recall figure says how many you found. It does not say whether the ones you
missed were NEARLY found or INVISIBLE, and those imply completely different
next steps:

  NEAR MISS  scored, but under the threshold. The profiles do cover this
             sequence. More training diversity, a better-calibrated cutoff, or
             a larger pool moves these across. Headroom is real and cheap.

  WEAK       scored far below the threshold. Marginal coverage. Better seeds
             or a different modelling unit (e.g. N-terminal-only profiles)
             might reach them.

  INVISIBLE  no hit reported at all, even at the sweep's permissive E<=10.
             The profiles do not model this sequence in any degree. Nothing
             about thresholds or pool size will help; these need a different
             instrument - for RxLR, the positional motif rather than a profile.

The split tells you whether to tune, to retrain, or to stop expecting a profile
method to find them.
"""
from __future__ import annotations

import sys
from pathlib import Path


def best_scores(tbl: Path) -> dict:
    """hmmsearch --tblout -> {target: best full-sequence bitscore}."""
    best = {}
    with open(tbl) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split()
            if len(f) < 6:
                continue
            try:
                tid, sc = f[0], float(f[5])
            except ValueError:
                continue
            if tid not in best or sc > best[tid]:
                best[tid] = sc
    return best


def main() -> int:
    if len(sys.argv) < 5:
        print(__doc__)
        return 2
    wd, truth_ids, thr = Path(sys.argv[1]), Path(sys.argv[2]), float(sys.argv[3])
    libs = sys.argv[4:]
    truth = {l.split()[0].lstrip(">") for l in open(truth_ids)
             if l.strip() and not l.startswith("#")}
    if not truth:
        print(f"no IDs in {truth_ids}")
        return 1

    for lib in libs:
        tbl = wd / f"{lib}.tbl"
        if not tbl.exists():
            print(f"\n=== {lib}: no {tbl} ===")
            continue
        scores = best_scores(tbl)
        found = {t: scores[t] for t in truth if t in scores}
        invisible = len(truth) - len(found)

        hit = sum(1 for s in found.values() if s >= thr)
        near = sum(1 for s in found.values() if thr - 10 <= s < thr)
        weak = sum(1 for s in found.values() if s < thr - 10)

        print(f"\n=== {lib}, threshold {thr} bits, {len(truth)} truth sequences ===")
        print(f"  {'FOUND':<12} {hit:>5}  ({100*hit/len(truth):4.1f}%)  at or above threshold")
        print(f"  {'NEAR MISS':<12} {near:>5}  ({100*near/len(truth):4.1f}%)  within 10 bits below"
              f"   <- reachable headroom")
        print(f"  {'WEAK':<12} {weak:>5}  ({100*weak/len(truth):4.1f}%)  scored, but >10 bits below")
        print(f"  {'INVISIBLE':<12} {invisible:>5}  ({100*invisible/len(truth):4.1f}%)  no hit at all"
              f"        <- a profile will never find these")

        if found:
            xs = sorted(found.values(), reverse=True)
            qs = [("max", xs[0]), ("p75", xs[len(xs)//4]), ("median", xs[len(xs)//2]),
                  ("p25", xs[3*len(xs)//4]), ("min", xs[-1])]
            print("  score distribution of the ones that scored at all:")
            print("   " + "  ".join(f"{k}={v:.1f}" for k, v in qs))

        ceiling = hit + near
        print(f"  Best case from threshold/calibration work alone: "
              f"{ceiling}/{len(truth)} = {100*ceiling/len(truth):.1f}%")
        if invisible > len(truth) * 0.4:
            print(f"  {invisible} of {len(truth)} are invisible to this library. That is the")
            print( "  binding constraint, and it is a seed/model problem, not a cutoff one.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
