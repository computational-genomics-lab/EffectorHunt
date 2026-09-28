#!/usr/bin/env bash
# Re-run the motif-vs-profile measurement WITHOUT anyone having to remember
# what the benchmark files were called.
#
#   bash scripts/rerun_motif_vs_profile.sh [bench_dir] [sweep_dir] [lib] [threshold]
#   bash scripts/rerun_motif_vs_profile.sh          # defaults below
#
# It finds, or reconstructs, the four inputs:
#
#   truth FASTA       $BENCH/truth.faa, else built from truth.ids + target.faa
#   background FASTA  $BENCH/background.faa, else target.faa minus truth.ids
#   truth SignalP     the *.signalp5 under $SEARCH whose record count is closest
#                     to the truth set's size
#   background SignalP  the *.signalp5 with the largest record count
#
# The SignalP files are matched BY RECORD COUNT rather than by name, because
# naming conventions drift and a wrong pairing here silently produces a
# plausible-looking table. If the two it picks are not the two you meant, pass
# them explicitly with TRUTH_SP= and BG_SP= in the environment.
set -euo pipefail

BENCH="${1:-$HOME/eh_runs/bench_rxlr}"
SWEEP="${2:-$HOME/eh_runs/sweep_rxlr_clean}"
LIB="${3:-rxlr_v1.2}"
THR="${4:-26.9}"
SEARCH="${SEARCH:-$HOME/eh_runs}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

say() { printf '  %-26s %s\n' "$1" "$2"; }

# Refuse to run against a stale copy of the measurement script. A run that
# silently omits the offset sweep produces a table that looks complete and
# answers a question nobody asked - which has already happened three times.
if ! grep -q -- '--cs-offsets' scripts/motif_vs_profile.py 2>/dev/null; then
    cat >&2 <<'EOF'
#############################################################################
#  STALE CHECKOUT - scripts/motif_vs_profile.py has no --cs-offsets support.
#  This run would silently reproduce the offset-0 table you already have.
#  Sync the repo, then run this script again. Nothing was measured.
#############################################################################
EOF
    exit 1
fi

echo "=== locating inputs ==="
[ -d "$BENCH" ] || { echo "no bench dir $BENCH - pass it as \$1" >&2
                     echo "candidates:" >&2; ls -d "$SEARCH"/*/ 2>/dev/null >&2; exit 1; }
[ -f "$SWEEP/$LIB.tbl" ] || { echo "no $SWEEP/$LIB.tbl - pass the sweep dir as \$2" >&2
                              echo "tbl files found:" >&2
                              find "$SEARCH" -name '*.tbl' 2>/dev/null | head >&2; exit 1; }
say "bench dir" "$BENCH"
say "sweep tbl" "$SWEEP/$LIB.tbl"

TARGET=""
for c in "$BENCH/target.faa" "$BENCH/bench_target.faa"; do
    [ -f "$c" ] && { TARGET="$c"; break; }
done
IDS=""
for c in "$BENCH/truth.ids" "$BENCH/truth.sorted"; do
    [ -f "$c" ] && { IDS="$c"; break; }
done

TRUTH="$BENCH/truth.faa"
if [ ! -f "$TRUTH" ]; then
    [ -n "$TARGET" ] && [ -n "$IDS" ] || {
        echo "no truth.faa, and cannot rebuild it: need target.faa + truth.ids in $BENCH" >&2
        ls -la "$BENCH" >&2; exit 1; }
    python3 - "$TARGET" "$IDS" "$TRUTH" "$ROOT" <<'PY'
import sys
target, ids, out, root = sys.argv[1:5]
sys.path.insert(0, root)
from effectorhunt.twoloop.seqio import read_fasta, write_fasta
keep = {l.split()[0].lstrip(">") for l in open(ids) if l.strip() and not l.startswith("#")}
seqs = read_fasta(target)
write_fasta(out, ((k, v) for k, v in seqs.items() if k in keep))
print(f"  rebuilt truth.faa from target.faa + truth.ids: "
      f"{sum(1 for k in seqs if k in keep)}/{len(keep)} ids found")
PY
fi
say "truth FASTA" "$TRUTH ($(grep -c '^>' "$TRUTH"))"

BG="$BENCH/background.faa"
if [ ! -f "$BG" ]; then
    [ -n "$TARGET" ] && [ -n "$IDS" ] || {
        echo "no background.faa and cannot rebuild it: need target.faa + truth.ids" >&2
        exit 1; }
    python3 - "$TARGET" "$IDS" "$BG" "$ROOT" <<'PY'
import sys
target, ids, out, root = sys.argv[1:5]
sys.path.insert(0, root)
from effectorhunt.twoloop.seqio import read_fasta, write_fasta
drop = {l.split()[0].lstrip(">") for l in open(ids) if l.strip() and not l.startswith("#")}
seqs = read_fasta(target)
write_fasta(out, ((k, v) for k, v in seqs.items() if k not in drop))
PY
fi
say "background FASTA" "$BG ($(grep -c '^>' "$BG"))"

# --- SignalP outputs, matched by record count -----------------------------
NT=$(grep -c '^>' "$TRUTH")
if [ -z "${TRUTH_SP:-}" ] || [ -z "${BG_SP:-}" ]; then
    # tests/fixtures holds tiny synthetic SignalP files; they must never be
    # matched as a real run just because their record count happens to be close.
    mapfile -t SPS < <(find "$SEARCH" "$ROOT" -name '*.signalp5' -type f 2>/dev/null \
                       | grep -v '/tests/fixtures/' | sort -u)
    [ "${#SPS[@]}" -gt 0 ] || { echo "no *.signalp5 found under $SEARCH or $ROOT." >&2
                                echo "Run SignalP over the truth set and the background, " \
                                     "or set TRUTH_SP= and BG_SP=." >&2; exit 1; }
    echo "  signalp files found:"
    best_t=""; best_d=999999999; best_b=""; best_n=-1
    for f in "${SPS[@]}"; do
        n=$(grep -vc '^#' "$f" || true)
        printf '    %-8s %s\n' "$n" "$f"
        d=$(( n > NT ? n - NT : NT - n ))
        [ "$d" -lt "$best_d" ] && { best_d=$d; best_t="$f"; }
        [ "$n" -gt "$best_n" ] && { best_n=$n; best_b="$f"; }
    done
    TRUTH_SP="${TRUTH_SP:-$best_t}"
    BG_SP="${BG_SP:-$best_b}"
fi
[ "$TRUTH_SP" != "$BG_SP" ] || {
    echo "  only one signalp file found ($TRUTH_SP); the truth and background sets" >&2
    echo "  need separate runs. Set TRUTH_SP= and BG_SP= explicitly." >&2; exit 1; }
say "truth SignalP" "$TRUTH_SP"
say "background SignalP" "$BG_SP"

# MOTIFS and CS_WINDOWS are overridable, because the interesting question is
# usually "the same pattern at a different window" rather than a new pattern.
# Two rules can only be compared at MATCHED RECALL: a looser pattern at a narrow
# window and a stricter pattern at a wide one often land on the same recall for
# very different background costs, and whichever you sweep first looks better.
IFS=$'\n' read -r -d '' -a MOTIF_LIST < <(printf '%s\n' "${MOTIFS:-R.LR
[RQGHKN].LR}" && printf '\0')

for M in "${MOTIF_LIST[@]}"; do
    [ -n "$M" ] || continue
    echo
    echo "##### $M"
    python3 scripts/motif_vs_profile.py \
        --truth-faa "$TRUTH" --sweep-wd "$SWEEP" --lib "$LIB" --threshold "$THR" \
        --motif "$M" --signalp-out "$TRUTH_SP" \
        --cs-windows "${CS_WINDOWS:-20,30,40,60,80}" \
        --cs-offsets "${CS_OFFSETS:-0,-5,-10,-15,-20,-30}" \
        --cs-window "${CS_WINDOW:-40}" --cs-offset "${CS_OFFSET:-0}" \
        --background-faa "$BG" --background-signalp-out "$BG_SP"
done
