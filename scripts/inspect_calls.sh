#!/usr/bin/env bash
# What ARE the non-truth calls? Pull them out and characterise them.
#
#   bash scripts/inspect_calls.sh <sweep_workdir> <lib_name> <threshold> \
#        <target.faa> <truth.ids> <outdir> [motif_regex] [motif_window]
#
#   bash scripts/inspect_calls.sh ~/eh_runs/sweep_rxlr_clean rxlr_v1.2 26.9 \
#        ~/eh_runs/bench_rxlr/target.faa ~/eh_runs/bench_rxlr/truth.ids \
#        ~/eh_runs/calls_rxlr 'R.LR' 100
#
# A `called - tp` count is not a false-positive count until you know what those
# sequences are. For an effector library searched against its own organism's
# proteome they are more likely to be unlabelled members of the family than
# errors - the "called but not recruited" population the design deliberately
# reports. This pulls them out and asks two questions of each:
#
#   does it carry the class motif?      (profile-positive AND motif-positive
#                                        = a candidate the motif gate missed)
#   does it have a signal peptide?      (secreted = plausible effector;
#                                        not secreted = more likely noise,
#                                        except for CRNs, which often lack one)
#
# It does NOT decide. It gives you the two columns you need to decide.
set -euo pipefail

WD="${1:?sweep workdir}"
LIB="${2:?library name as given to --lib}"
T="${3:?bitscore threshold}"
TARGET="${4:?target.faa}"
TRUTH="${5:?truth.ids}"
OUT="${6:?output directory}"
MOTIF="${7:-}"
WINDOW="${8:-100}"

TBL="$WD/$LIB.tbl"
[ -f "$TBL" ] || { echo "no $TBL - check the sweep workdir and library name" >&2; exit 1; }
mkdir -p "$OUT"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# hmmsearch --tblout: field 0 target, field 5 full-sequence bitscore.
awk -v t="$T" '!/^#/ && NF>5 && $6+0 >= t {print $1}' "$TBL" | sort -u > "$OUT/called.ids"
sort -u "$TRUTH" > "$OUT/truth.sorted"
comm -23 "$OUT/called.ids" "$OUT/truth.sorted" > "$OUT/nontruth.ids"

echo "=== $LIB at >= $T bits ==="
printf '  %-28s %s\n' "called"        "$(wc -l < "$OUT/called.ids")"
printf '  %-28s %s\n' "of which truth" "$(comm -12 "$OUT/called.ids" "$OUT/truth.sorted" | wc -l)"
printf '  %-28s %s\n' "non-truth"     "$(wc -l < "$OUT/nontruth.ids")"

python3 - "$TARGET" "$OUT/nontruth.ids" "$OUT/candidates.faa" "$MOTIF" "$WINDOW" "$ROOT" <<'PY'
import re, sys
target, ids, out, motif, window, root = sys.argv[1:7]
sys.path.insert(0, root)
from effectorhunt.twoloop.seqio import read_fasta, write_fasta
keep = {l.strip() for l in open(ids) if l.strip()}
seqs = read_fasta(target)
sel = {k: v for k, v in seqs.items() if k in keep}
write_fasta(out, sel.items())
missing = keep - set(sel)
if missing:
    print(f"  {'NOT IN TARGET':<28} {len(missing)}   <- id mismatch, check the FASTA")
if motif and sel:
    rx = re.compile(motif)
    w = int(window)
    hit = sum(1 for v in sel.values()
              if any(m.start() + 1 <= w for m in rx.finditer(v.upper())))
    print(f"  motif /{motif}/ in 1-{w}:")
    print(f"  {'  carries it':<28} {hit} ({100*hit/len(sel):.0f}%)")
    print(f"  {'  does not':<28} {len(sel)-hit} ({100*(len(sel)-hit)/len(sel):.0f}%)")
    print()
    print("  Motif-positive here means the PROFILE found it but the build's motif")
    print("  gate did not recruit it - inspect those first, they are the most")
    print("  likely genuine misses. Motif-negative are either motif-less family")
    print("  members or noise; the signal-peptide column below separates them.")
PY

echo "  -> $OUT/candidates.faa"

if command -v signalp >/dev/null && [ -s "$OUT/candidates.faa" ]; then
    echo
    echo "  --- SignalP 5.0 on the candidates ---"
    signalp -fasta "$OUT/candidates.faa" -org "${ORG:-euk}" -format short \
            -prefix "$OUT/sp" >/dev/null 2>&1
    S="$OUT/sp_summary.signalp5"
    n=$(grep -c '^>' "$OUT/candidates.faa")
    sp=$(awk -F'\t' '!/^#/ && $2 ~ /^SP\(/' "$S" | wc -l)
    printf '  %-28s %s / %s (%.0f%%)\n' "with a signal peptide" "$sp" "$n" "$(echo "$sp $n" | awk '{print 100*$1/$2}')"
    echo
    echo "  A high secreted fraction argues these are unlabelled family members."
    echo "  A low one argues noise - except for CRN, where absent SPs are normal."
else
    echo
    echo "  signalp not on PATH (or no candidates) - skipping the secretion check."
fi
