#!/usr/bin/env bash
# Train/test separation check for every frozen library, before any recall
# number is quoted anywhere.
#
#     cd ~/EffectorHunt && bash scripts/leak_check.sh
#
# For each (library, truth set) pair it phmmers the truth sequences against
# that library's training set and counts how many have a near-identical match.
# A non-zero count is not automatically fatal - homology between a training set
# and a benchmark can be real biology - but it must be REPORTED per sequence in
# docs/VALIDATION.md, never absorbed into a recall figure.
#
# Env overrides: EH, VAL, EVALUE, THREADS
set -uo pipefail

EH="${EH:-$HOME/EffectorHunt}"
VAL="${VAL:-$HOME/validation}"
EVALUE="${EVALUE:-1e-10}"
THREADS="${THREADS:-8}"
OUT="${OUT:-$HOME/eh_runs/leak}"

command -v phmmer >/dev/null || {
  echo "phmmer not on PATH. It ships with HMMER - look next to hmmsearch:" >&2
  echo "  ls \"\$(dirname \"\$(command -v hmmsearch)\")\"/phmmer" >&2
  exit 1; }
mkdir -p "$OUT"
cd "$EH"

n_seq () { [ -r "$1" ] || { echo 0; return; }; local n; n=$(grep -c '^>' "$1" 2>/dev/null); echo "${n:-0}"; }

check () {   # <label> <train.faa> <truth.faa>
    local label="$1" train="$2" truth="$3"
    [ -f "$train" ] || { printf '  %-42s %s\n' "$label" "SKIP - no $train"; return; }
    [ -f "$truth" ] || { printf '  %-42s %s\n' "$label" "SKIP - no truth file"; return; }
    local nt; nt=$(n_seq "$truth")
    local wd="$OUT/$(echo "$label" | tr ' /' '__')"
    local n
    n=$(python3 -m effectorhunt.twoloop bench-leak --truth-faa "$truth" \
            --train-faa "$train" --workdir "$wd" --evalue "$EVALUE" 2>/dev/null \
        | awk '/^# /{print $2; exit}')
    n="${n:-ERR}"
    if [ "$n" = "ERR" ]; then
        printf '  %-42s %6s   %s\n' "$label" "$nt" "FAILED - run the command directly to see why"
    elif [ "$n" = "0" ]; then
        printf '  %-42s %6s   clean\n' "$label" "$nt"
    else
        printf '  %-42s %6s   *** %s leaked (%.0f%%) -> %s/leak.tbl\n' \
               "$label" "$nt" "$n" "$(echo "$n $nt" | awk '{print 100*$1/$2}')" "$wd"
    fi
}

echo "=== train/test separation, phmmer E<=$EVALUE ==="
printf '  %-42s %6s   %s\n' 'TRUTH SET' 'N' 'RESULT'

RX="models/rxlr_v1.2.train.faa"
echo "  -- RXLR library: $RX ($(n_seq "$RX") training seqs)"
check "HaRxL_baxter134"            "$RX" "$VAL/HaRxL_baxter134.faa"
check "PvRXLR_functional_83"       "$RX" "$VAL/PvRXLR_functional_83.faa"
check "data/validation HaRxL_129"  "$RX" "$EH/data/validation/HaRxL_baxter129.faa"

CR="models/crn_v1.0.train.faa"
echo "  -- CRN library: $CR ($(n_seq "$CR") training seqs)"
check "crn_test_JAAC"              "$CR" "$VAL/crn/crn_test_JAAC.faa"
check "crn_train_holdout"          "$CR" "$VAL/crn/crn_train_holdout.faa"
check "pcin crn_curated_213"       "$CR" "$VAL/crn/pcin/crn_curated_213.faa"
check "pcin crn_curated_full"      "$CR" "$VAL/crn/pcin/crn_curated_full.faa"
check "pcin mega_test"             "$CR" "$VAL/crn/pcin/mega_test.faa"

echo
echo "  Any non-zero count: open <workdir>/leak.tbl, list the pairs in"
echo "  docs/VALIDATION.md, and either drop those truth sequences before quoting"
echo "  recall or report the figure both ways."
