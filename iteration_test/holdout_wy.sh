#!/usr/bin/env bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
EH=${EH:-$HOME/EffectorHunt}
POS=${POS:-$EH/data/benchmark/positives212.faa}
DECOY=${DECOY:-$EH/data/benchmark/decoys212.faa}
BG=${BG:-$EH/data/benchmark/bg.negative.faa}
HMM=${HMM:-$EH/models/WY_domain.hmm}
TEST_PAT=${TEST_PAT:-PvRXLR}
Z=${Z:-4332}
CPU=${CPU:-8}
OUT=${OUT:-$HOME/eh_runs/iterate_test_$(date +%Y%m%d)/holdout_wy}
mkdir -p "$OUT"; cd "$OUT"
python3 - "$POS" "$DECOY" "$BG" "$TEST_PAT" <<'EOF'
import random, sys
def fa(p):
    d, k = {}, None
    for l in open(p):
        l = l.strip()
        if l.startswith('>'): k = l[1:].split()[0]; d[k] = []
        elif k: d[k].append(l)
    return {k: ''.join(v) for k, v in d.items()}
pos, dec, bg, pat = fa(sys.argv[1]), fa(sys.argv[2]), fa(sys.argv[3]), sys.argv[4]
test_pos = {k: v for k, v in pos.items() if pat in k}
train_pos = {k: v for k, v in pos.items() if pat not in k}
if not test_pos or not train_pos: sys.exit(f'!! pattern {pat!r} splits positives into {len(train_pos)} / {len(test_pos)}')
bgk = sorted(bg); random.Random(1).shuffle(bgk); half = len(bgk) // 2
rng = random.Random(2)
test_dec = {f'hodecoy_{k}_{i}': ''.join(rng.sample(v, len(v))) for k, v in test_pos.items() for i in range(10)}
def w(fn, *ds):
    with open(fn, 'w') as f:
        for d in ds:
            for k, v in d.items(): f.write(f'>{k}\n{v}\n')
w('train_pos.faa', train_pos); w('test_pos.faa', test_pos); w('test_decoy.faa', test_dec)
w('train_bg.faa', {k: bg[k] for k in bgk[:half]}); w('test_bg.faa', {k: bg[k] for k in bgk[half:]})
w('train.faa', train_pos, dec, {k: bg[k] for k in bgk[:half]})
w('test.faa', test_pos, test_dec, {k: bg[k] for k in bgk[half:]})
print(f'train: {len(train_pos)} positives + {len(dec)} decoys + {half} bg | test (never seen): {len(test_pos)} positives + {len(test_dec)} shuffles + {len(bgk) - half} bg')
EOF
python3 "$HERE/iterate_convergence.py" --hmm "$HMM" --E 1e-5 --Z "$Z" --target train.faa \
  --pos train_pos.faa --decoy "$DECOY" --bg train_bg.faa --guards off --cumulative --inc-at-threshold \
  --max-rounds 30 --cpu "$CPU" --name WY_holdout --out iterate > iterate.log
tail -12 iterate/report.md
FINAL=$(grep '^\$ hmmsearch' iterate/commands.log | tail -1 | awk '{print $(NF-1)}')
cp "$FINAL" WY_final_iterated.hmm
score() {
  hmmsearch --cpu "$CPU" --noali -o /dev/null --tblout "$2.tbl" -E 1e-5 -Z "$Z" "$1" test.faa
  python3 - "$2.tbl" <<'EOF'
import sys
ids = {l.split()[0] for l in open(sys.argv[1]) if not l.startswith('#')}
tp = len(ids & {l[1:].split()[0] for l in open('test_pos.faa') if l.startswith('>')})
dc = len(ids & {l[1:].split()[0] for l in open('test_decoy.faa') if l.startswith('>')})
bg = len(ids & {l[1:].split()[0] for l in open('test_bg.faa') if l.startswith('>')})
print(tp, dc, bg)
EOF
}
read -r t0 d0 b0 < <(score "$HMM" shipped)
read -r t1 d1 b1 < <(score WY_final_iterated.hmm iterated)
NP=$(grep -c '^>' test_pos.faa); ND=$(grep -c '^>' test_decoy.faa); NB=$(grep -c '^>' test_bg.faa)
python3 - shipped.tbl iterated.tbl test_pos.faa > mcnemar.txt <<'EOF'
import math, sys
hit = lambda f: {l.split()[0] for l in open(f) if not l.startswith('#')}
pos = {l[1:].split()[0] for l in open(sys.argv[3]) if l.startswith('>')}
a, b = hit(sys.argv[1]) & pos, hit(sys.argv[2]) & pos
g, l = len(b - a), len(a - b); n = g + l
p = 1.0 if n == 0 else min(1.0, 2 * sum(math.comb(n, i) for i in range(min(g, l) + 1)) / 2 ** n)
print(f'gained {g}, lost {l}, exact McNemar p = {p:.3g}')
EOF
{
echo "## WY held-out test (never-seen $TEST_PAT positives)"
echo
echo "| model | TP of $NP | shuffles hit of $ND | background hit of $NB |"
echo "|---|---|---|---|"
echo "| shipped WY_domain | $t0 | $d0 | $b0 |"
echo "| after inflate iteration | $t1 | $d1 | $b1 |"
echo
echo "$(cat mcnemar.txt)"
} | tee RESULT_holdout_wy.md
