#!/usr/bin/env bash
# Assemble a multi-species training pool, with the contamination check built in.
#
#   bash scripts/make_pool.sh <out.faa> <truth.faa> <tag>=<proteome.faa> [<tag>=<faa> ...]
#
#   bash scripts/make_pool.sh data/pool/pool_multi.faa ~/eh_runs/bench_rxlr/truth.faa \
#        Psoj=~/proteomes/P_sojae.faa  Pram=~/proteomes/P_ramorum.faa \
#        Pinf=~/proteomes/P_infestans.faa  Hara=~/proteomes/H_arabidopsidis.faa
#
# WHY THE TRUTH FILE IS A REQUIRED ARGUMENT, not an option.
#
# The 212 curated positives are 129 HaRxL (Hyaloperonospora arabidopsidis) and
# 83 PvRXLR (Plasmopara viticola). With only P. sojae and P. ramorum in the pool
# that benchmark was cross-genus and contamination measured at zero. The moment
# H. arabidopsidis or Pl. viticola proteomes enter the pool, the truth sequences
# themselves are in it - the loop can recruit a benchmark positive directly into
# the training set, and the recall that follows is memorisation.
#
# This is a different failure from the cross-genus orthology already documented
# in docs/FINDINGS_twoloop.md (18-44% identity, which a profile method SHOULD find).
# This is 100% identity: the same protein.
#
# So the pool is filtered against the truth set at 98% identity before it is
# written, and the count removed is reported. Paralogues of curated effectors
# stay - they are legitimate training material and are what a wider pool is for.
# Only near-identical copies of the benchmark itself are dropped.
#
# IDs are prefixed with <tag>| so two proteomes cannot collide on an identifier,
# and so per-species composition can be recovered from the pool afterwards.
#
# After this, run SignalP over the new pool (the anchored gate needs it) and
# re-run scripts/gate_headroom.py before building.
set -euo pipefail

OUT="${1:?output pool .faa}"
TRUTH="${2:?truth .faa - required, see the header}"
shift 2
[ "$#" -gt 0 ] || { echo "give at least one <tag>=<proteome.faa>" >&2; exit 1; }

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
mkdir -p "$(dirname "$OUT")"

echo "=== inputs ==="
ARGS=()
for spec in "$@"; do
    tag="${spec%%=*}"; faa="${spec#*=}"
    [ "$tag" != "$spec" ] || { echo "expected <tag>=<path>, got '$spec'" >&2; exit 1; }
    [ -f "$faa" ] || { echo "no such file: $faa" >&2; exit 1; }
    printf '  %-10s %8s  %s\n' "$tag" "$(grep -c '^>' "$faa")" "$faa"
    ARGS+=("$tag=$faa")
done
printf '  %-10s %8s  %s\n' "truth" "$(grep -c '^>' "$TRUTH")" "$TRUTH"
echo

python3 - "$WORK/raw.faa" "$ROOT" "${ARGS[@]}" <<'PY'
import sys
out, root = sys.argv[1:3]
sys.path.insert(0, root)
from effectorhunt.twoloop.seqio import read_fasta, write_fasta

recs, seen_seq, dup = [], {}, 0
for spec in sys.argv[3:]:
    tag, faa = spec.split("=", 1)
    for k, v in read_fasta(faa).items():
        key = v.upper().rstrip("*")
        if key in seen_seq:          # identical protein in two proteomes
            dup += 1
            continue
        seen_seq[key] = 1
        recs.append((f"{tag}|{k}", v))
write_fasta(out, recs)
print(f"  {'concatenated':<24} {len(recs):>8,}")
print(f"  {'exact duplicates removed':<24} {dup:>8,}   (same protein in >1 proteome)")
PY

# --- drop near-identical copies of the benchmark itself --------------------
if command -v cd-hit-2d >/dev/null; then
    cd-hit-2d -i "$TRUTH" -i2 "$WORK/raw.faa" -o "$WORK/clean.faa" \
              -c 0.98 -n 5 -M 0 -T 4 >"$WORK/cdhit.log" 2>&1 || {
        echo "cd-hit-2d failed; see below" >&2; tail -20 "$WORK/cdhit.log" >&2; exit 1; }
    before=$(grep -c '^>' "$WORK/raw.faa")
    after=$(grep -c '^>' "$WORK/clean.faa")
    printf '  %-24s %8s   (>=98%% identical to a curated positive)\n' \
           "benchmark copies removed" "$((before - after))"
    cp "$WORK/clean.faa" "$OUT"
else
    echo "  cd-hit-2d NOT FOUND - falling back to exact-sequence matching only." >&2
    echo "  That catches identical copies but NOT 98%-identical ones, so the" >&2
    echo "  benchmark may still be contaminated. Install cd-hit and re-run." >&2
    python3 - "$WORK/raw.faa" "$TRUTH" "$OUT" "$ROOT" <<'PY'
import sys
raw, truth_p, out, root = sys.argv[1:5]
sys.path.insert(0, root)
from effectorhunt.twoloop.seqio import read_fasta, write_fasta
truth = {v.upper().rstrip("*") for v in read_fasta(truth_p).values()}
keep = [(k, v) for k, v in read_fasta(raw).items()
        if v.upper().rstrip("*") not in truth]
n = len(read_fasta(raw)) - len(keep)
write_fasta(out, keep)
print(f"  {'exact benchmark copies':<24} {n:>8,}")
PY
fi

echo
echo "=== pool ==="
printf '  %-24s %8s  %s\n' "sequences" "$(grep -c '^>' "$OUT")" "$OUT"
echo "  per-species composition:"
grep '^>' "$OUT" | sed 's/^>//; s/|.*//' | sort | uniq -c | sort -rn | \
    awk '{printf "    %-10s %8d\n", $2, $1}'
echo
echo "  NEXT, in order - the anchored gate needs SignalP, and the headroom"
echo "  check tells you whether the bigger pool actually helped before you"
echo "  spend a build on it:"
echo
echo "    signalp -fasta $OUT -org euk -format short -prefix ${OUT%.faa}"
echo "    mv ${OUT%.faa}_summary.signalp5 ${OUT%.faa}.signalp5"
echo "    python3 scripts/gate_headroom.py --models models.yaml --cls RXLR \\"
echo "        --pool $OUT --signalp-out ${OUT%.faa}.signalp5 \\"
echo "        --members models/rxlr_v1.3.train.faa"
echo
echo "  The recruitable ceiling was 95 on the two-species pool. If the new pool"
echo "  does not raise it substantially, more species is not the answer either"
echo "  and the seeding strategy is what needs to change."
