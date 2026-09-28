#!/usr/bin/env bash
# Report each effector class at three levels of deduplication.
#
#     bash scripts/dedupe_classes.sh ~/eh_bench/Phy_inf/*/
#     bash scripts/dedupe_classes.sh ~/eh_final/eh_psorp6/*/  0.9
#
# The three numbers mean different things and a paper should give at least two:
#
#   ORFs      raw hits. Inflated by six-frame redundancy AND by paralogy.
#   loci      distinct genomic positions (overlapping ORFs merged). Removes
#             fragmentation; keeps duplicated genes.
#   clusters  distinct sequence types at the given identity. Removes paralogy
#             too, so it is the most conservative and the closest analogue to a
#             curated gene count.
#
# Measured on P. infestans CRN: 337 ORFs -> 326 loci -> 163 clusters at 90%.
# Coordinate collapse changed almost nothing while sequence clustering halved
# the count, which shows the redundancy is duplicated genes at separate loci,
# not one gene split across frames. Published figure: ~196.

set -uo pipefail

DIR="${1:?usage: dedupe_classes.sh <sample_dir> [identity, default 0.9]}"
ID="${2:-0.9}"
DIR="${DIR%/}"

CDHIT="$(command -v cd-hit || echo "$HOME/miniconda3/envs/mamba_env/bin/cd-hit")"
if [[ ! -x "$CDHIT" ]]; then
  echo "cd-hit not found. Install it, or edit CDHIT in this script."
  echo "  conda install -c bioconda cd-hit"
  exit 1
fi

RESULTS="$DIR/effectorhunt_results.tsv"
[[ -f "$RESULTS" ]] || { echo "no effectorhunt_results.tsv in $DIR"; exit 1; }

EH_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

echo
echo "== $DIR   (identity $ID)"
python3 "$EH_DIR/scripts/collapse_loci.py" "$RESULTS" -o "$TMP/loci.tsv" > "$TMP/loci.log" 2>&1

printf '%-14s %10s %10s %10s   %s\n' class ORFs loci clusters "ORFs/cluster"
for FA in "$DIR"/fasta/*.faa; do
  [[ -e "$FA" ]] || continue
  CLS="$(basename "$FA" .faa)"
  N_ORF=$(grep -c '>' "$FA")
  N_LOCI=$(awk -F'\t' -v c="$CLS" 'NR>1 && $7 ~ c' "$TMP/loci.tsv" | wc -l)
  "$CDHIT" -i "$FA" -o "$TMP/$CLS.nr" -c "$ID" -d 0 -T 4 > /dev/null 2>&1
  N_NR=$(grep -c '>' "$TMP/$CLS.nr" 2>/dev/null || echo 0)
  RATIO=$(awk -v a="$N_ORF" -v b="$N_NR" 'BEGIN{ if (b>0) printf "%.2f", a/b; else print "-" }')
  printf '%-14s %10s %10s %10s   %s\n' "$CLS" "$N_ORF" "$N_LOCI" "$N_NR" "$RATIO"
done

cat <<'EOF'

  ORFs/cluster near 1.0  -> little redundancy; the count is what it looks like
  ORFs/cluster near 2+   -> a duplicated gene family. Check whether the loci
                            count is also high: loci ~ ORFs with clusters much
                            lower means real paralogy at separate positions,
                            not fragmentation.
EOF
