#!/usr/bin/env bash
# Gather the SMALL, ESSENTIAL data scattered across the server into data/,
# so a single git push captures everything needed to reproduce the paper.
#
# WHAT THIS DOES NOT DO: it does not copy ORF sets, hmmsearch outputs, genome
# assemblies or run directories. Those are hundreds of megabytes and belong in
# a Zenodo deposit, not in git history - once committed, a large file is in the
# history permanently even after deletion.
#
# It also does not touch SignalP, TMHMM or EffectorP. Those are licensed and
# must never enter the repository.
#
#   bash scripts/collect_release_data.sh           # dry run, prints sizes
#   bash scripts/collect_release_data.sh --go      # actually copy

set -uo pipefail
GO=0
[[ "${1:-}" == "--go" ]] && GO=1

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEST="$REPO/data"

say()  { printf '%s\n' "$*"; }
copy() {   # copy SRC DESTSUBDIR [newname]
  local src="$1" sub="$2" name="${3:-}"
  [[ -e "$src" ]] || { say "  MISSING  $src"; return; }
  local sz; sz=$(du -h "$src" 2>/dev/null | cut -f1)
  local out="$DEST/$sub/${name:-$(basename "$src")}"
  say "  $sz  $src  ->  data/$sub/${name:-$(basename "$src")}"
  if [[ $GO -eq 1 ]]; then
    mkdir -p "$(dirname "$out")"
    cp -a "$src" "$out"
  fi
}

say "=== curated reference sets (the irreplaceable ones) ==="
# These are the sets every sensitivity figure in the paper rests on. Two came
# from a collaborator and exist nowhere else on this machine.
copy ~/validation/HaRxL_baxter134.faa      validation  HaRxL_baxter129.faa
copy ~/validation/PvRXLR_functional_83.faa validation
copy ~/validation/Baxter_set_all.csv       validation

say ""
say "=== benchmark: curated positives and ID lists ==="
copy ~/bench/positives.faa            benchmark
copy ~/bench/pos_ha.txt               benchmark
copy ~/bench/decoy_ids.txt            benchmark
copy ~/bench/bg_ids.txt               benchmark
copy ~/bench/decoys.faa               benchmark
copy ~/bench/bg.negative.faa          benchmark
# benchmark_all.faa is ~860 KB - small enough to keep, and it is THE file every
# tool was run on, so reproducibility depends on the exact copy.
copy ~/bench/benchmark_all.faa        benchmark

say ""
say "=== comparator outputs (small tables, needed to re-score) ==="
copy ~/bench/effectorp_out.tsv        benchmark/comparators
copy ~/bench/effectoro_out.csv        benchmark/comparators
copy ~/bench/effectr                  benchmark/comparators/effectr

say ""
say "=== WY validation (held-out design) ==="
copy ~/bench/bg.heldout.faa           validation/wy   wy_heldout_blactucae.faa
copy ~/bench/bg.train.faa             validation/wy   wy_train.faa
copy ~/bench/wy_cal.faa               validation/wy
copy ~/bench/wy_pos.txt               validation/wy
copy ~/bench/wy_decoy_ids.txt         validation/wy
copy ~/bench/wy_decoys.faa            validation/wy

say ""
say "=== timing records (tiny, and the runtime table depends on them) ==="
for t in ~/bench/*_time.txt; do copy "$t" benchmark/timing; done
copy ~/bench/effectr.log              benchmark/timing

say ""
say "=== CRN validation and training provenance ==="
# crn_training_482.faa was nearly lost when a 2025 clustering run overwrote the
# original file. It exists only on this server. This is the highest-priority
# item in the whole script.
copy ~/validation/crn/crn_training_482.faa        validation/crn
copy ~/validation/crn/pcin/crn_curated_213.faa    validation/crn  crn_curated_nterm85.faa
copy ~/validation/crn/pcin/pcin_crns.faa          validation/crn
copy ~/validation/crn/pcin/crn_nterm_156.faa      validation/crn
copy ~/validation/crn/crn_candidates.faa          validation/crn
copy ~/validation/crn/exclude_ids.txt             validation/crn

say ""
say "=== HMM models (small, and the core of the tool) ==="
for m in ~/EffectorHunt/models/*.hmm; do copy "$m" ../models; done

say ""
if [[ $GO -eq 0 ]]; then
  say ">>> DRY RUN. Nothing copied. Re-run with: bash $0 --go"
else
  say ">>> copied. Now check total size before committing:"
  say "    du -sh $DEST && find $DEST -size +5M -exec ls -lh {} \\;"
  say "    Anything over ~5 MB should go to Zenodo instead."
fi
