#!/usr/bin/env python3
"""Can the loop still inflate under the new gate? Ask before paying for a build.

    python3 scripts/gate_headroom.py --models models.yaml --cls RXLR \\
        [--pool ...] [--seeds ...] --signalp-out pool.signalp5

0.8.0 made the RXLR recruitment gate cleavage-anchored, which is a large
tightening: a sequence must now have a predicted signal peptide AND carry the
motif in a 40-residue window after its cleavage site. Only ~9% of a proteome has
a cleavage site at all.

The loop can only inflate by recruiting pool sequences that (a) score above
threshold and (b) pass that gate and (c) are not already seeds. (a) needs a
build to evaluate, but (b) and (c) are free, and they are an upper bound: if
almost no non-seed pool sequence can pass the gate, no threshold will help and
the build will converge at round 1 having learned nothing.

This prints that bound. Read it as:

    RECRUITABLE CEILING  the most sequences the loop could ever add from this
                         pool. Small means the pool, not the loop, is the
                         constraint - inflate needs a bigger or more diverse
                         pool before a stricter gate can do anything.

A build is worth running when the ceiling is comfortably larger than the number
of recruits you would consider a result. It is not worth running when the
ceiling is a handful.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from effectorhunt.twoloop.motifs import (motif_label, motif_needs_cleavage,  # noqa: E402
                                         motif_ok)
from effectorhunt.twoloop.secretome import parse_signalp5  # noqa: E402
from effectorhunt.twoloop.seqio import read_fasta  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", required=True)
    ap.add_argument("--cls", required=True)
    ap.add_argument("--pool")
    ap.add_argument("--seeds")
    ap.add_argument("--members",
                    help="the EXISTING library's training set (<name>.train.faa). "
                         "A rebuild starts from the seeds, but if you are asking "
                         "whether a new build can find anything the CURRENT library "
                         "does not already contain, the members are what to subtract "
                         "- they include everything the previous loop recruited. "
                         "Defaults to the class's library path with .train.faa "
                         "substituted, when that file exists.")
    ap.add_argument("--signalp-out")
    ap.add_argument("--rule", default="motif", choices=["motif", "report_motif"],
                    help="which rule to price; the gate is 'motif'")
    a = ap.parse_args()

    base = Path(a.models).parent
    cfg = yaml.safe_load(open(a.models))["classes"][a.cls]
    bc = cfg.get("build", {})
    pool_p = a.pool or (base / bc["pool"])
    seeds_p = a.seeds or (base / bc["seeds"])
    sp_p = a.signalp_out or (bc.get("signalp_out") and base / bc["signalp_out"])
    rule = cfg.get(a.rule)

    print(f"=== {a.cls}, rule '{a.rule}' ===")
    print(f"  {motif_label(rule)}")
    print()

    pool = read_fasta(pool_p)
    seeds = read_fasta(seeds_p)
    print(f"  {'pool':<34}{len(pool):>8,}  {pool_p}")
    print(f"  {'seeds (already members)':<34}{len(seeds):>8,}  {seeds_p}")

    cs = {}
    if motif_needs_cleavage(rule):
        if not sp_p or not Path(sp_p).exists():
            print(f"\n  This rule is cleavage-anchored and needs SignalP over the pool.")
            print(f"  Missing: {sp_p}")
            print( "  Run SignalP 5.0 over the pool once and pass --signalp-out.")
            return 1
        cs = {k: v for k, v in parse_signalp5(sp_p).items() if v is not None}
        n_cs = len(set(cs) & set(pool))
        print(f"  {'pool with a cleavage site':<34}{n_cs:>8,}  "
              f"({100*n_cs/len(pool):.1f}%)")

    # The CURRENT library's training set, if there is one. Subtracting the seeds
    # alone overstates the ceiling by everything the previous loop already
    # recruited - those are not new sequences, they are sequences the library
    # has had since its last build.
    members = {}
    mem_p = a.members
    if mem_p is None and cfg.get("library"):
        guess = Path(str(base / cfg["library"]).replace(".hmmlib", ".train.faa"))
        if guess.exists():
            mem_p = guess
    if mem_p and Path(mem_p).exists():
        members = read_fasta(mem_p)
        print(f"  {'current library members':<34}{len(members):>8,}  {mem_p}")

    passing = {k for k, v in pool.items() if motif_ok(v, rule, cs.get(k))}
    seed_pass = {k for k, v in seeds.items() if motif_ok(v, rule, cs.get(k))}
    novel_seeds = passing - set(seeds)
    novel = passing - set(seeds) - set(members)

    print(f"  {'pool passing the rule':<34}{len(passing):>8,}  "
          f"({100*len(passing)/len(pool):.2f}%)")
    print(f"  {'seeds passing the rule':<34}{len(seed_pass):>8,}  "
          f"({100*len(seed_pass)/len(seeds):.1f}%)   <- the gate-rate floor")
    print(f"  {'not a seed':<34}{len(novel_seeds):>8,}")
    if members:
        already = len(novel_seeds) - len(novel)
        print(f"  {'  of which already recruited':<34}{already:>8,}  "
              f"(in {Path(mem_p).name})")
    print(f"  {'RECRUITABLE CEILING':<34}{len(novel):>8,}  "
          f"(passing, and new to the CURRENT library)")
    print()
    if not members:
        print("  No .train.faa found, so this ceiling is measured against the SEEDS")
        print("  and OVERSTATES what a rebuild can add: it counts sequences the")
        print("  existing library already recruited. Pass --members to correct it.")
        print()

    if len(seed_pass) < len(seeds) * 0.2:
        print(f"  WARNING: only {100*len(seed_pass)/len(seeds):.0f}% of the SEEDS pass")
        print( "  their own class rule. min_gate_rate must sit below that or the")
        print( "  build aborts at iteration 1. A very low figure also means the")
        print( "  seed set and the rule disagree about what this class is.")
        print()

    if len(novel) < 25:
        print(f"  The loop can add at most {len(novel)} sequences from this pool, ever.")
        print( "  That is a POOL problem, not a threshold problem: no calibration")
        print( "  will create candidates that cannot pass the gate. Widen the pool")
        print( "  (more species) before spending a build cycle here.")
    elif len(novel) < 100:
        print(f"  {len(novel)} recruitable in principle - enough to run, but expect")
        print( "  a short inflation. Compare against the previous build's total")
        print( "  recruits before concluding the gate change caused the difference.")
    else:
        print(f"  {len(novel)} recruitable in principle. The gate is not the binding")
        print( "  constraint; run the build.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
