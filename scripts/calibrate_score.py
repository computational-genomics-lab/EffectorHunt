#!/usr/bin/env python3
"""Calibrate a database-size-independent bit-score threshold for one HMM.

Why this exists
---------------
HMMER E-values are p-values multiplied by the number of sequences searched, so
the same model at the same -E is stricter on a bigger database. Measured on
this project: identical class models recovered 89% of the curated set in a
129-sequence file and 80% in a 3,419-sequence file. A 1.9M-ORF genome is
another ~2.7 orders of magnitude stricter again. Sensitivity measured on a
benchmark therefore does NOT transfer to a genome.

Bit scores do not have that problem: a score of 25 means the same thing
whatever you search. That is why Pfam ships gathering cutoffs as scores. But a
score threshold also throws away HMMER's multiple-testing correction, so it
must be chosen against real negatives and its genome-scale cost stated up
front. Guessing a round number is worse than the E-value it replaces.

What it does
------------
Runs hmmsearch ONCE per model with a deliberately permissive threshold, reads
every hit's bit score, then sweeps candidate thresholds and reports, at each:

    sensitivity   fraction of positives recovered
    decoy FP      hits on composition-matched shuffles
    bg FP         hits on real non-curated proteins (weak labels; upper bound)
    genome FP     bg rate extrapolated to a stated ORF count

The last column is the point. A threshold with a 1% background rate sounds
excellent until you multiply it by 1.9M ORFs and get 19,000 predicted
effectors. Read the table, do not let the script pick for you - there is no
single correct operating point, only a trade-off you should choose knowingly.

The positive set must match the MODEL, not the pipeline
-------------------------------------------------------
This is the easiest way to get a meaningless table. HaRxL is a set of RxLR
effectors. Only ~44% of RxLRs carry a WY domain, so a WY model SHOULD miss
most of them. Calibrating WY_domain.hmm against HaRxL and reading the
sensitivity column as "recall" rewards exactly the over-calling the threshold
is supposed to prevent: the loose end of the sweep recovered 79% of HaRxL,
which is not 79% recall, it is a WY model firing on ~1.8x as many sequences as
carry the domain.

Use:
  * WY_domain.hmm      -> WY-annotated sequences (Wood et al. motif table),
                          held out from training. NOT HaRxL.
  * RXLR / PF16810     -> HaRxL, PvRXLR_functional.
  * CRN models         -> curated CRNs. A CRN-only positive set does not exist
                          in this repo yet; that gap is why CRN still runs on
                          an E-value.

If the only positive set you have is the wrong one, the sensitivity column is
uninterpretable and only the FP columns mean anything.

Usage
-----
    python3 scripts/calibrate_score.py \\
        --model models/WY_domain.hmm \\
        --faa ~/bench/benchmark_all.faa \\
        --positives ~/bench/pos_ha.txt \\
        --decoys ~/bench/decoy_ids.txt \\
        --background ~/bench/bg_ids.txt \\
        --genome-orfs 1900000 \\
        --hmmsearch ~/bin/hmmsearch
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path


def _p(x):
    return Path(str(x)).expanduser()


def read_ids(path, label="ids"):
    ids = {l.strip().split()[0] for l in open(_p(path)) if l.strip()}
    if not ids:
        # An empty negative file used to sail through and print "0 (0.0%)" in
        # every row, which reads like a perfect specificity result rather than
        # a missing input. Refuse instead.
        sys.exit(f"ERROR: {label} file is empty: {_p(path)}\n"
                 f"       An empty negative set would print 0 (0.0%) at every\n"
                 f"       threshold, which looks like a result and is not one.")
    return ids


def run_search(hmmsearch, model, faa, threads, permissive_E):
    """One permissive search; we threshold afterwards on the scores it reports.

    Searching once and sweeping in Python is not just faster than re-running
    hmmsearch per candidate threshold - it is also the only way to get a
    consistent sweep, because -T changes which hits are reported but not the
    scores of the hits that survive.
    """
    with tempfile.TemporaryDirectory() as td:
        tbl = Path(td) / "hits.tbl"
        cmd = [str(hmmsearch), "--cpu", str(threads),
               "-E", str(permissive_E), "--domE", str(permissive_E),
               "--tblout", str(tbl), "-o", "/dev/null",
               str(_p(model)), str(_p(faa))]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            sys.exit(f"hmmsearch failed:\n{r.stdout}\n{r.stderr}")
        best = {}
        for line in open(tbl):
            if line.startswith("#"):
                continue
            f = line.split()
            if len(f) < 6:
                continue
            sid, score = f[0], float(f[5])
            # A sequence can hit the model more than once; keep its best score,
            # which is what -T would compare against.
            if score > best.get(sid, float("-inf")):
                best[sid] = score
        return best


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", required=True)
    ap.add_argument("--faa", required=True,
                    help="the combined benchmark FASTA (positives+decoys+background)")
    ap.add_argument("--positives", required=True)
    ap.add_argument("--decoys")
    ap.add_argument("--background")
    ap.add_argument("--hmmsearch", default="hmmsearch")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--permissive-evalue", type=float, default=10.0,
                    help="threshold for the single underlying search. Must be "
                         "loose enough that no candidate cutoff is censored by "
                         "it (default 10 = HMMER's own default).")
    ap.add_argument("--genome-orfs", type=int, default=None, metavar="N",
                    help="extrapolate the background FP rate to a genome of N "
                         "ORFs. Strongly recommended: a rate that looks tiny on "
                         "3,000 sequences may be unusable on 1.9M.")
    ap.add_argument("--min", type=float, default=0.0)
    ap.add_argument("--max", type=float, default=60.0)
    ap.add_argument("--step", type=float, default=2.5)
    a = ap.parse_args()

    pos = read_ids(a.positives, "positives")
    dec = read_ids(a.decoys, "decoys") if a.decoys else set()
    bg = read_ids(a.background, "background") if a.background else set()

    # Every ID must actually be in the searched FASTA, or its absence is
    # silently scored as a miss. A positive set that does not intersect the
    # database at all yields 0% sensitivity at every threshold and looks like
    # a broken model rather than a broken command line.
    if a.faa:
        in_db = set()
        for line in open(_p(a.faa)):
            if line.startswith(">"):
                in_db.add(line[1:].strip().split()[0])
        for name, s in (("positives", pos), ("decoys", dec), ("background", bg)):
            if not s:
                continue
            missing = s - in_db
            if len(missing) == len(s):
                sys.exit(f"ERROR: none of the {len(s):,} {name} IDs appear in "
                         f"{a.faa}.\n       Wrong file, or the IDs were derived "
                         f"with a different naming rule.")
            if missing:
                print(f"  !! {len(missing):,}/{len(s):,} {name} IDs are not in "
                      f"the FASTA and count as misses "
                      f"(e.g. {sorted(missing)[0]})", file=sys.stderr)

    if not dec and not bg:
        print("!! No negatives supplied. This script cannot calibrate anything\n"
              "   useful from positives alone - every threshold below the lowest\n"
              "   true-positive score would score 100% and look perfect.\n",
              file=sys.stderr)

    print(f"model      : {a.model}")
    print(f"positives  : {len(pos):,}   decoys: {len(dec):,}   background: {len(bg):,}")
    scores = run_search(a.hmmsearch, a.model, a.faa, a.threads, a.permissive_evalue)
    print(f"hits at E<={a.permissive_evalue}: {len(scores):,}\n")

    hdr = f"{'score>=':>8}{'sens':>9}{'TP':>7}{'decoy FP':>12}{'bg FP':>13}"
    if a.genome_orfs:
        hdr += f"{'genome FP':>12}"
    print(hdr)
    print("-" * len(hdr))

    t = a.min
    rows = []
    while t <= a.max + 1e-9:
        called = {s for s, sc in scores.items() if sc >= t}
        tp = len(called & pos)
        sens = 100.0 * tp / max(1, len(pos))
        fd = len(called & dec)
        fb = len(called & bg)
        rate_b = fb / max(1, len(bg))
        line = (f"{t:>8.1f}{sens:>8.0f}%{tp:>7}"
                f"{f'{fd} ({100*fd/max(1,len(dec)):.1f}%)':>12}"
                f"{f'{fb} ({100*rate_b:.1f}%)':>13}")
        if a.genome_orfs:
            line += f"{round(rate_b * a.genome_orfs):>12,}"
        print(line)
        rows.append((t, sens, rate_b))
        t += a.step

    print("\nHow to read this table")
    print("  * Background labels are weak, so 'bg FP' is an UPPER bound - some")
    print("    of those are probably real uncharacterised effectors.")
    print("  * 'genome FP' is an OVERESTIMATE, and measurably so. The")
    print("    background here is real secreted oomycete protein - far more")
    print("    likely to resemble an effector model than the short spurious")
    print("    sequences six-frame ORF calling actually produces. Checked on")
    print("    this project: the extrapolation predicted thousands of WY hits")
    print("    at a threshold where the real P. sorghi run returned 173.")
    print("    Use it to rank thresholds against each other, never as a")
    print("    predicted count.")
    print("  * Prefer the knee - the threshold above which sensitivity falls")
    print("    fast - over any target FP rate picked in advance.")
    print("  * Record whatever you choose in models.yaml as min_score, with the")
    print("    sensitivity and FP rate you accepted. A threshold without its")
    print("    calibration data is a magic number.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
