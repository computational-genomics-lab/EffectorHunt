#!/usr/bin/env bash
# Retrain the WY profile without Hyaloperonospora arabidopsidis or
# Plasmopara viticola - the two species that form the 212-effector benchmark.
#
#   bash scripts/retrain_wy_clean.sh            # everything, ~10-30 min
#
# Why: data/validation/wy/wy_train.faa (1,488 seqs, 13 genomes) contains both
# benchmark species; 23 of the 212 benchmark positives are in it at >= 90%
# identity. That violates the rule that neither species enters any training
# pool, and it makes Table 1's WY carriage and the per-species WY gap
# non-independent.
#
# What it does (writes only under $OUT; models/ is NOT touched):
#   0. evaluates the CURRENT model with scripts/eval_wy.py (harness check)
#   1. drops every sequence whose header says H. arabidopsidis / P. viticola
#      (species= tag, plus Plvit*/MBPM* (P. viticola assembly) IDs as a backstop)
#   2. drops anything still within 90% identity of a benchmark positive,
#      repeating the phmmer + leak_identity check until it reports 0
#   3. rebuilds exactly as models/WY_domain.provenance.md: a PF16810 bootstrap
#      alignment, then refinement rounds (hmmsearch -A -E 10 --domE 10;
#      hmmbuild). r3 is the released round, fixed in advance as before - rounds
#      r1, r2 and r4 are reported for transparency, not used to choose.
#   4. evaluates r1-r4 with the same harness, and re-runs the leakage check on
#      the clean training set
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

OUT="${OUT:-$HOME/eh_runs/wy_clean}"
TRUTH="${TRUTH:-data/benchmark/positives212.faa}"
W=data/validation/wy/wy_train.faa
SEED_HMM=models/RxLR_PF16810.hmm
CUR_HMM="${CUR_HMM:-data/superseded/WY_domain_pre_retrain.hmm}"   # harness: the model before the retrain
CPU="${CPU:-8}"
ROUNDS=4
RELEASED=3
mkdir -p "$OUT"
for f in "$W" "$TRUTH" "$SEED_HMM" "$CUR_HMM" scripts/eval_wy.py scripts/leak_identity.py; do
  [[ -f "$f" ]] || { echo "!! missing $f"; exit 1; }
done
for t in hmmsearch hmmbuild phmmer python3; do
  command -v "$t" >/dev/null || { echo "!! $t not on PATH"; exit 1; }
done
echo "HMMER: $(hmmsearch -h | sed -n 2p)"

echo; echo "== 0. harness check on the current model ($CUR_HMM)"
echo "   expect: held-out 35/39, decoys 0, background 17; WY Hpa 60/129, Pv 8/83; union 159/212"
python3 scripts/eval_wy.py "$CUR_HMM" --label current --cpu "$CPU" --json "$OUT/eval_current.json"

echo; echo "== 1. species composition of $W"
{ grep '>' "$W" | grep -o 'species=[^ ]*' || true; } | sort | uniq -c | sort -rn
nospec=$(grep '>' "$W" | grep -vc 'species=' || true)
echo "   headers without species= tag: $nospec"

python3 - "$W" "$OUT/train_nospecies.faa" <<'PY'
import re, sys
src, dst = sys.argv[1], sys.argv[2]
drop = re.compile(r"arabidopsidis|viticola", re.I)
kept = dropped = 0
with open(dst, "w") as out:
    keep = False
    for line in open(src):
        if line.startswith(">"):
            hid = line[1:].split()[0]
            keep = not (drop.search(line) or hid.startswith(("Plvit", "MBPM", "Hpa", "HaRxL", "PvRXLR")))
            kept += keep; dropped += (not keep)
        if keep:
            out.write(line)
print(f"   kept {kept}, dropped {dropped} (H. arabidopsidis / P. viticola)")
PY

echo; echo "== 2. remove residual >=90%-identity reuse of benchmark positives"
cp "$OUT/train_nospecies.faa" "$OUT/train_clean.faa"
for pass in 1 2 3; do
  phmmer -o /dev/null --tblout "$OUT/leak_pass$pass.tbl" --noali -E 1e-10 --cpu "$CPU" \
         "$TRUTH" "$OUT/train_clean.faa"
  python3 scripts/leak_identity.py "$OUT/leak_pass$pass.tbl" "$TRUTH" "$OUT/train_clean.faa" \
      > "$OUT/leak_pass$pass.txt" 2>&1 || true
  { grep 'LEAKAGE -' "$OUT/leak_pass$pass.txt" || true; } | awk '{print $2}' | sort -u > "$OUT/leak_pass$pass.ids"
  n=$(wc -l < "$OUT/leak_pass$pass.ids")
  echo "   pass $pass: $n training sequence(s) reused at >=90% identity"
  [[ "$n" -eq 0 ]] && break
  python3 - "$OUT/train_clean.faa" "$OUT/leak_pass$pass.ids" <<'PY'
import sys
fa, bad = sys.argv[1], set(open(sys.argv[2]).read().split())
lines, keep = [], True
for line in open(fa):
    if line.startswith(">"):
        keep = line[1:].split()[0] not in bad
    if keep:
        lines.append(line)
open(fa, "w").writelines(lines)
PY
done
[[ "$n" -eq 0 ]] || { echo "!! reuse remains after 3 passes - inspect $OUT/leak_pass3.txt"; exit 1; }
echo "   clean training set: $(grep -c '>' "$OUT/train_clean.faa") sequences -> $OUT/train_clean.faa"
echo "   leakage summary for the clean set (homology-only pairs are legitimate):"
tail -8 "$OUT/leak_pass$pass.txt" | sed 's/^/     /'

echo; echo "== 3. rebuild: PF16810 bootstrap + $ROUNDS refinement rounds"
cd "$OUT"
hmmsearch -A r0.sto -E 10 --domE 10 --cpu "$CPU" -o /dev/null "$OLDPWD/$SEED_HMM" train_clean.faa
hmmbuild -n WY_r0 --amino WY_r0.hmm r0.sto > /dev/null
prev=WY_r0.hmm
for N in $(seq 1 $ROUNDS); do
  hmmsearch -A r$N.sto -E 10 --domE 10 --cpu "$CPU" -o /dev/null "$prev" train_clean.faa
  hmmbuild -n WY_r$N --amino WY_r$N.hmm r$N.sto > /dev/null
  echo "   r$N: $(grep -v '^#' r$N.sto | grep -v '^//' | awk 'NF' | awk '{print $1}' | sort -u | wc -l) aligned domains"
  prev=WY_r$N.hmm
done
cd "$OLDPWD"

echo; echo "== 4. evaluate every round with the same harness"
for N in $(seq 1 $ROUNDS); do
  tag="r$N"; [[ $N -eq $RELEASED ]] && tag="r$N (RELEASED)"
  python3 scripts/eval_wy.py "$OUT/WY_r$N.hmm" --label "$tag" --cpu "$CPU" --json "$OUT/eval_r$N.json"
done
cmp -s "$OUT/WY_r3.hmm" "$OUT/WY_r4.hmm" 2>/dev/null && echo "   note: r4 model file identical to r3" || true

echo; echo "== done. Released candidate: $OUT/WY_r$RELEASED.hmm"
echo "   Nothing in models/ or config/ was changed. Paste this whole log back."
