#!/usr/bin/env bash
# Survey a seed set BEFORE spending a library build on it.
#
#     bash scripts/cluster_survey.sh data/seeds/rxlr_PF16810_hits.faa [motif] [threads]
#     bash scripts/cluster_survey.sh ~/validation/crn/crn_training_482.faa 'L.LFLAK'
#
# Two numbers decide whether the library loop can do anything useful with a
# seed set, and both are cheap to measure:
#
#  1. COVERAGE. `inflate()` trains one profile per CD-HIT cluster that reaches
#     min_cluster_size. Sequences in smaller clusters contribute NOTHING - they
#     are neither trained on nor represented. If CD-HIT at your chosen identity
#     leaves most seeds as singletons, the library is built from a small
#     fraction of the material you gave it, and no amount of iterating fixes
#     that. Coverage is the percentage that actually reaches a profile.
#
#  2. GATE CEILING. The library loop stops when `gate_rate` - the fraction of
#     hits carrying the class motif - falls below `min_gate_rate`. At iteration
#     1 that rate is bounded above by the seed set's own motif content. If the
#     seeds cannot reach the floor, the build aborts on round 1 every time,
#     whatever the biology. Set min_gate_rate below the "anywhere" figure or
#     turn it off.
set -euo pipefail

FAA="${1:?usage: cluster_survey.sh <seeds.faa> [motif-regex] [threads]}"
MOTIF="${2:-}"
THREADS="${3:-8}"
WORK="${WORK:-$(mktemp -d)}"
command -v cd-hit >/dev/null || { echo "cd-hit not on PATH" >&2; exit 1; }

N=$(grep -c '^>' "$FAA")
echo "=== $FAA  ($N sequences) ==="
echo
printf '  %-6s %9s %s\n' 'CD-HIT' 'CLUSTERS' 'profiles / seqs covered, by min_cluster_size'
printf '  %-6s %9s %10s %10s %10s %10s\n' '-c' 'total' '>=3' '>=5' '>=10' '>=20'

for c in 0.95 0.90 0.80 0.70 0.60 0.50; do
    case "$c" in
        0.95|0.90|0.80|0.70) w=5 ;;
        0.60) w=4 ;;
        0.50) w=3 ;;
    esac
    cd-hit -i "$FAA" -o "$WORK/c$c" -c "$c" -n "$w" -T "$THREADS" -M 0 -d 0 >/dev/null 2>&1
    python3 - "$WORK/c$c.clstr" "$c" "$N" <<'PY'
import sys
path, c, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
sizes, cur = [], None
for line in open(path):
    if line.startswith(">Cluster"):
        cur = 0; sizes.append(0)
    else:
        sizes[-1] += 1
cells = []
for m in (3, 5, 10, 20):
    keep = [s for s in sizes if s >= m]
    cov = sum(keep)
    cells.append(f"{len(keep)}/{100*cov/n:.0f}%")
print(f"  {c:<6} {len(sizes):>9} " + " ".join(f"{x:>10}" for x in cells))
PY
done
echo
echo "  cells are: <profiles trained> / <% of seeds covered by them>"
echo "  Coverage, not cluster count, is what limits the library."

if [ -n "$MOTIF" ]; then
    echo
    echo "=== gate ceiling for motif /$MOTIF/ ==="
    python3 - "$FAA" "$MOTIF" <<'PY'
import re, sys
faa, pat = sys.argv[1], sys.argv[2]
seqs, name, buf = {}, None, []
for line in open(faa):
    if line.startswith(">"):
        if name: seqs[name] = "".join(buf)
        name, buf = line[1:].split()[0], []
    else: buf.append(line.strip())
if name: seqs[name] = "".join(buf)
rx = re.compile(pat)
n = len(seqs)
best = 0.0
for w in (40, 60, 80, 100, 130, 160, 10**9):
    k = sum(1 for v in seqs.values() if any(m.start()+1 <= w for m in rx.finditer(v.upper())))
    best = max(best, k / n)
    lab = "anywhere" if w > 10**8 else f"1-{w}"
    print(f"  window {lab:<9} {k:>5}/{n} = {100*k/n:5.1f}%")
print()
print(f"  CEILING = {100*best:.1f}%. min_gate_rate must be BELOW this or the")
print(f"  build aborts at iteration 1 regardless of biology -")
print(f"  at iteration 1 there is no earlier round for the rate to have drifted from.")
PY
fi
rm -rf "$WORK"
