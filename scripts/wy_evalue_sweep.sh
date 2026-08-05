#!/usr/bin/env bash
# Calibrate the WY model's E-value against the curators' own WY annotation.
#
#     bash scripts/wy_evalue_sweep.sh ~/validation/HaRxL_baxter134.faa \
#          ~/validation/Baxter_set_all.csv
#
# The WY class currently runs at E<=1e-5, a threshold I chose before any
# curated WY annotation was available. The Baxter/Tyler spreadsheet records
# w-motif / Y-motif per gene, so the cutoff can be set on evidence instead.
#
# For each threshold this prints how many curator-WY-annotated sequences the
# model recovers (sensitivity) and how many non-annotated ones it also hits
# (upper bound on over-calling). Pick the knee: the strictest threshold that
# still recovers the annotated set.
#
# Caveat worth keeping in mind: the 2008 w-motif column was compiled manually
# and is probably incomplete, so some "over-calls" are likely real WY domains
# the curators did not record. Treat the second column as an upper bound.

set -uo pipefail

FASTA="${1:?usage: wy_evalue_sweep.sh <curated.faa> <curated.csv> [model.hmm]}"
CSV="${2:?}"
MODEL="${3:-models/WY_domain.hmm}"
EH_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT

# which sequences did the curators annotate with a w- or Y-motif?
python3 - "$CSV" > "$TMP/wy_yes.txt" <<'EOF'
import csv, re, sys
csv.field_size_limit(10_000_000)
rows=list(csv.reader(open(sys.argv[1], newline='', encoding='utf-8-sig', errors='replace')))
h=next(i for i,r in enumerate(rows) if any(c.strip()=='classification' for c in r))
hdr=[c.strip() for c in rows[h]]
def idxs(name): return [i for i,c in enumerate(hdr) if c==name]
name_i = idxs('New Standardized name')[0]
wy_i   = idxs('w-motif') + idxs('Y-motif') + idxs('Y-motif number')
for r in rows[h+1:]:
    if not any(c.strip() for c in r): continue
    nm = r[name_i].strip() if name_i < len(r) else ''
    if not nm: continue
    if any(i < len(r) and r[i].strip() for i in wy_i):
        print(nm)
EOF

grep '>' "$FASTA" | sed 's/^>//; s/ .*//' | sort -u > "$TMP/all.txt"
sort -u "$TMP/wy_yes.txt" > "$TMP/yes.txt"
comm -23 "$TMP/all.txt" "$TMP/yes.txt" > "$TMP/no.txt"

N_YES=$(comm -12 "$TMP/all.txt" "$TMP/yes.txt" | wc -l)
N_NO=$(wc -l < "$TMP/no.txt")
echo "curated set: $N_YES with w/Y annotation, $N_NO without"
echo
printf '%-12s %-22s %-22s\n' E-value "recovered (of $N_YES)" "also hit (of $N_NO)"

for E in 1e-2 1e-5 1e-10 1e-15 1e-20 1e-30 1e-40; do
  hmmsearch --cpu 2 -E "$E" --tblout "$TMP/h.tbl" "$EH_DIR/$MODEL" "$FASTA" > /dev/null 2>&1
  grep -v '^#' "$TMP/h.tbl" | awk '{print $1}' | sort -u > "$TMP/hits.txt"
  A=$(comm -12 "$TMP/hits.txt" "$TMP/yes.txt" | wc -l)
  B=$(comm -12 "$TMP/hits.txt" "$TMP/no.txt"  | wc -l)
  printf '%-12s %-22s %-22s\n' "$E" \
     "$A ($((100*A/(N_YES>0?N_YES:1)))%)" "$B ($((100*B/(N_NO>0?N_NO:1)))%)"
done

cat <<'EOF'

Choosing: take the strictest E-value that still recovers the curator-annotated
set. If sensitivity holds flat while the second column falls, the current
1e-5 default is too permissive and should be tightened in config/models.yaml.
If both fall together, the model is not over-calling and 1e-5 stands.
EOF
