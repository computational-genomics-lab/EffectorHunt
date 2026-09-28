#!/usr/bin/env bash
# Build a benchmark target that can actually measure false positives.
#
#   bash scripts/make_bench_target.sh <truth.faa> <train.faa[,train2.faa,...]> \
#        <pool.faa> <outdir> [drop.ids]
#
# e.g.
#   bash scripts/make_bench_target.sh ~/eh_runs/rxlr_truth.faa \
#        models/rxlr_v1.2.train.faa data/pool/protein_pool.faa ~/eh_runs/bench_rxlr
#
# COMPARING TWO LIBRARIES: pass BOTH training sets, comma-separated. Two
# libraries trained on different member sets cannot be compared on a target
# built from one of them - the one whose members were not removed is scored
# against a background containing its own training data, and looks better for
# it. Removing the UNION gives both libraries the same, clean background:
#
#   bash scripts/make_bench_target.sh ~/eh_runs/rxlr_truth.faa \
#        models/rxlr_v1.2.train.faa,models/rxlr_v1.3.train.faa \
#        data/pool/protein_pool.faa ~/eh_runs/bench_rxlr_v13
#
# Why this exists: a sweep target of truth + the raw pool cannot separate
# discovery from memorisation, because the library's OWN TRAINING SEQUENCES are
# in the pool. The `called` column then counts them as hits and the model looks
# like it is finding hundreds of proteins when it is mostly re-finding itself.
#
# This writes:
#   target.faa   truth + (pool MINUS every training sequence)
#   truth.ids    the truth identifiers, minus anything in <drop.ids>
#
# so `called - tp` is background the library was never trained on.
set -euo pipefail

TRUTH="${1:?truth.faa}"
TRAIN="${2:?train.faa (comma-separated for several)}"
POOL="${3:?pool.faa}"
OUT="${4:?output directory}"
DROP="${5:-}"

mkdir -p "$OUT"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

python3 - "$TRUTH" "$TRAIN" "$POOL" "$OUT" "$DROP" "$ROOT" <<'PY'
import sys, pathlib
truth_p, train_p, pool_p, out, drop_p, root = sys.argv[1:7]
sys.path.insert(0, root)
from effectorhunt.twoloop.seqio import read_fasta, write_fasta

out = pathlib.Path(out)
truth = read_fasta(truth_p)
train_files = [t for t in train_p.split(",") if t]
train = {}
per_file = []
for t in train_files:
    d = read_fasta(t)
    per_file.append((t, len(d)))
    train.update(d)
pool = read_fasta(pool_p)

drop = set()
if drop_p:
    p = pathlib.Path(drop_p)
    if p.exists():
        drop = {l.strip() for l in open(p) if l.strip()}
    else:
        sys.exit(f"drop list {drop_p} does not exist - "
                 f"produce it with scripts/leak_identity.py --drop-list, or omit the argument")

train_ids = set(train)
kept_truth = {k: v for k, v in truth.items() if k not in drop}
if not kept_truth:
    sys.exit(f"every truth sequence was dropped - check {drop_p}")

# Background = the pool minus the library's own members minus the truth itself.
bg = {k: v for k, v in pool.items() if k not in train_ids and k not in kept_truth}

write_fasta(out / "target.faa", list(kept_truth.items()) + list(bg.items()))
(out / "truth.ids").write_text("\n".join(sorted(kept_truth)) + "\n")

print(f"  truth in            {len(truth)}")
if drop:
    print(f"  dropped (leakage)   {len(truth) - len(kept_truth)}")
print(f"  truth kept          {len(kept_truth)}")
print(f"  pool                {len(pool)}")
for t, n in per_file:
    print(f"    train set         {n:>6}  {t}")
if len(per_file) > 1:
    print(f"    union             {len(train_ids):>6}  "
          f"(removed from the background for ALL libraries, so the")
    print(f"    {'':<18}        comparison is not biased toward either one)")
print(f"  training removed    {len(set(pool) & train_ids)}")
print(f"  background kept     {len(bg)}")
print(f"  target.faa          {len(kept_truth) + len(bg)}")
print()
print(f"  -> {out}/target.faa")
print(f"  -> {out}/truth.ids")
print()
print("  In the sweep, `called - tp` is now background the library never saw.")
PY
