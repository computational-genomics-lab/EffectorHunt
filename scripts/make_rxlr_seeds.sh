#!/usr/bin/env bash
# Rebuild the two inputs models.yaml needs for the RXLR library build, from
# material that IS on aryabhatt:
#
#   data/pool/protein_pool.faa        = ~/proteomes/*.faa concatenated
#   data/seeds/rxlr_PF16810_hits.faa  = PF16810 hits in that pool
#
# The original `data/seeds/rxlr_PF16810_hits.faa` (# CHECK: 19,269 seeds) is
# not on this server, but `models/RxLR_PF16810.hmm` is - and the seed set is by
# definition its hits, so it is reproducible rather than lost.
#
#   bash scripts/make_rxlr_seeds.sh              # survey thresholds, write nothing
#   bash scripts/make_rxlr_seeds.sh --write 12.5 # write the pool + seeds at -T 12.5
#
# Why 12.5 bits is the default: that is the operating point your own
# calibration established for PF16810 (config/models.yaml, 129 curated HaRxL
# positives, 1,290 shuffles, 2,000 background) - 30/129 recall at 0.8%
# background, against 2/129 at the Pfam GA of 26.9. Bit scores are used rather
# than E-values because they do not move with database size.
#
# This does NOT filter seeds by the RxLR motif. The library loop applies the
# motif gate itself when it decides what to RECRUIT; pre-filtering the seeds
# would apply it twice and silently narrow the family.
set -euo pipefail

EH="${EH:-$HOME/EffectorHunt}"
PROT="${PROT:-$HOME/proteomes}"
VAL="${VAL:-$HOME/validation}"
THREADS="${THREADS:-16}"
HMM="$EH/models/RxLR_PF16810.hmm"

WRITE=""; T_WRITE=""
if [ "${1:-}" = "--write" ]; then WRITE=1; T_WRITE="${2:?usage: --write <bitscore>}"; fi

command -v hmmsearch >/dev/null || { echo "hmmsearch not on PATH" >&2; exit 1; }
[ -f "$HMM" ] || { echo "missing $HMM" >&2; exit 1; }

WORK="${WORK:-$HOME/eh_runs/seeds}"; mkdir -p "$WORK"
POOL="$WORK/protein_pool.faa"

echo "=== pool ==="
cat "$PROT"/*.faa > "$POOL"
NPOOL=$(grep -c '^>' "$POOL")
for f in "$PROT"/*.faa; do printf '  %-40s %7s\n' "$(basename "$f")" "$(grep -c '^>' "$f")"; done
printf '  %-40s %7s\n' TOTAL "$NPOOL"
if [ "$NPOOL" -ne 131202 ]; then
  echo "  NOTE: models.yaml says '# CHECK: 131,202 proteins'. This pool is $NPOOL."
  echo "        The comment is stale or refers to an ORF-level pool. Record the"
  echo "        number you actually use - it sets the E-value denominator."
fi

# Duplicate IDs across the two proteomes would make hmmsearch hits ambiguous
# and silently collapse in every id->sequence dict downstream.
DUP=$(grep '^>' "$POOL" | awk '{print $1}' | sort | uniq -d | wc -l)
echo "  duplicate IDs across proteomes: $DUP"
[ "$DUP" -gt 0 ] && echo "  ^ resolve these before building; ids must be unique"

echo
echo "=== leakage pre-check: are any TRUTH sequences in the pool? ==="
for t in "$VAL/HaRxL_baxter134.faa" "$VAL/PvRXLR_functional_83.faa" \
         "$EH/data/validation/HaRxL_baxter129.faa" \
         "$EH/data/validation/PvRXLR_functional_83.faa"; do
    [ -f "$t" ] || continue
    n=$(grep '^>' "$t" | awk '{print substr($1,2)}' | sort -u > "$WORK/.t.ids"
        grep '^>' "$POOL" | awk '{print substr($1,2)}' | sort -u > "$WORK/.p.ids"
        comm -12 "$WORK/.t.ids" "$WORK/.p.ids" | wc -l)
    printf '  %-46s %s shared IDs\n' "$(basename "$t")" "$n"
    [ "$n" -gt 0 ] && echo "      ^ by ID only. Run bench-leak after the build for homology."
done
rm -f "$WORK/.t.ids" "$WORK/.p.ids"

echo
echo "=== PF16810 hits at each threshold ==="
hmmsearch --cpu "$THREADS" -T 0 --domT 0 --tblout "$WORK/pf16810.tbl" \
          -o /dev/null "$HMM" "$POOL"
printf '  %-10s %8s %8s\n' BITSCORE HITS 'PCT POOL'
for t in 0 6 12.5 15 20 26.9 30; do
    n=$(awk -v t="$t" '!/^#/ && $6+0 >= t {print $1}' "$WORK/pf16810.tbl" | sort -u | wc -l)
    printf '  %-10s %8s %7.2f%%\n' "$t" "$n" "$(echo "$n $NPOOL" | awk '{print 100*$1/$2}')"
done
echo "  (26.9 = the Pfam GA carried by PF16810; 12.5 = your calibrated point)"

if [ -z "$WRITE" ]; then
    echo
    echo "Nothing written. Choose a threshold and re-run:"
    echo "    bash scripts/make_rxlr_seeds.sh --write 12.5"
    exit 0
fi

echo
echo "=== writing at -T $T_WRITE ==="
mkdir -p "$EH/data/pool" "$EH/data/seeds"
cp "$POOL" "$EH/data/pool/protein_pool.faa"
awk -v t="$T_WRITE" '!/^#/ && $6+0 >= t {print $1}' "$WORK/pf16810.tbl" | sort -u > "$WORK/seed.ids"

python3 - "$EH/data/pool/protein_pool.faa" "$WORK/seed.ids" "$EH/data/seeds/rxlr_PF16810_hits.faa" <<'PY'
import sys
pool, ids, out = sys.argv[1:4]
keep = {l.strip() for l in open(ids) if l.strip()}
w = open(out, "w"); name = None; buf = []
def flush():
    if name in keep:
        w.write(f">{name}\n" + "".join(buf))
for line in open(pool):
    if line.startswith(">"):
        if name is not None: flush()
        name, buf = line[1:].split()[0], []
    else:
        buf.append(line)
if name is not None: flush()
w.close()
PY

echo "  data/pool/protein_pool.faa        $(grep -c '^>' "$EH/data/pool/protein_pool.faa") sequences"
echo "  data/seeds/rxlr_PF16810_hits.faa  $(grep -c '^>' "$EH/data/seeds/rxlr_PF16810_hits.faa") sequences"
echo
echo "Record in docs/VALIDATION.md: seeds = PF16810 hits at >= $T_WRITE bits over a"
echo "$NPOOL-protein pool ($(basename "$(ls "$PROT"/*.faa | head -1)") + others), $(date +%Y-%m-%d)."
echo
echo "Next:  python3 -m effectorhunt.twoloop build --models models.yaml --cls RXLR \\"
echo "           --outdir models --name rxlr_v1.1 --threads $THREADS \\"
echo "           --species 'P. sojae P6497' 'P. ramorum NA1'"
