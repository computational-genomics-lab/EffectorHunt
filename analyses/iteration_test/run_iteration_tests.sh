#!/usr/bin/env bash
# run_iteration_tests.sh - "iterate until no new effectors are found", tested on the lab server.
#
#   cd ~/EffectorHunt/iterate_test && bash run_iteration_tests.sh            # test A (benchmark), ~minutes
#   PSORGHI_ORFS=/path/orfs.faa CORROB=psorghi_corroborate.ids \
#       bash run_iteration_tests.sh genome                                    # test B (1.88 M ORFs)
#   bash run_iteration_tests.sh find                                          # locate the P. sorghi ORF FASTA
#
# Every model runs twice: guards ON (shipped --iterate behaviour) and guards OFF
# (the original plan: keep going until a round adds nothing). Round 1 of each run is the
# single-pass result, so the comparison is built in. Paths below are the ones recorded in the
# project notes; override any of them with an environment variable of the same name.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
EH=${EH:-$HOME/EffectorHunt}
MODELS=${MODELS:-$EH/models}
POS=${POS:-$EH/data/benchmark/positives212.faa}         # 212 curated RxLR (129 HaRxL + 83 PvRXLR)
DECOY=${DECOY:-$EH/data/benchmark/decoys212.faa}         # 2,120 shuffles
BG=${BG:-$EH/data/benchmark/bg.negative.faa}             # 2,000 background
ARMS=${ARMS:-"on off inflate"}
OUT=${OUT:-$HOME/eh_runs/iterate_test_$(date +%Y%m%d)}
CPU=${CPU:-16}
ROUNDS=${ROUNDS:-30}
MODE=${1:-bench}
PY="python3 $HERE/iterate_convergence.py"

# model file | threshold | label  (thresholds as shipped in models.yaml)
MODEL_TABLE="RxLR_PF16810.hmm|--T 12.5|PF16810_RXLR
CRN_PF20147.hmm|--cut-ga|PF20147_CRN
pfam_128_CRN_model.hmm|--E 1e-5|CRN_128_sharp
CRN_nterm.hmm|--T 57.5|CRN_nterm
WY_domain.hmm|--E 1e-5|WY_domain"

# on      = shipped --iterate behaviour: guards on, rebuild from last round's hits at E <= 1e-10
# off     = no guards, stop only when a round adds nothing
# inflate = no guards, rebuild from EVERY hit ever reported (cumulative): the "inflate the dataset" plan,
#           and the most generous test possible - no hit is ever thrown away
arm_args() {
  case $1 in
    on) echo "--guards on" ;;
    off) echo "--guards off" ;;
    inflate) echo "--guards off --cumulative --inc-at-threshold" ;;
    *) echo "!! unknown arm $1" >&2; exit 2 ;;
  esac
}

need() { [[ -s "$1" ]] || { echo "!! missing: $1  (set $2=...)"; exit 1; }; }
nseq() { grep -c '^>' "$1"; }

preflight() {
  command -v hmmsearch >/dev/null || { echo '!! hmmsearch not on PATH'; exit 1; }
  echo "HMMER: $(hmmsearch -h | sed -n 2p)"
  command -v streme >/dev/null && echo "STREME: found (new-motif check ON)" || echo "STREME: not found (new-motif check skipped; install MEME suite to enable)"
  while IFS='|' read -r f _ _; do need "$MODELS/$f" MODELS; done <<< "$MODEL_TABLE"
  # warn if a shipped model has changed since the 2026-09-23 registry table
  for f in RxLR_PF16810 CRN_PF20147 pfam_128_CRN_model CRN_nterm WY_domain; do
    printf '  %-20s NSEQ %s\n' "$f" "$(awk '/^NSEQ/{print $2}' "$MODELS/$f.hmm")"
  done
}

if [[ $MODE == find ]]; then
  echo "FASTA files over 100 MB under ~/eh_final (P. sorghi has 1,882,961 ORFs):"
  find "$HOME/eh_final" "$HOME/eh_archive_superseded" -type f \( -name '*.fa' -o -name '*.faa' -o -name '*.fasta' -o -name '*.pep' \) -size +50M 2>/dev/null |
    while read -r f; do printf '%10s  %s\n' "$(grep -c '^>' "$f")" "$f"; done
  exit 0
fi

preflight
mkdir -p "$OUT"
SEFF=$(cat <<EOF
started  $(date -Is)
host     $(hostname)
mode     $MODE
models   $MODELS
EOF
); echo "$SEFF" > "$OUT/RUN_INFO.txt"

STREME_FLAG=""; command -v streme >/dev/null && STREME_FLAG="--streme"

if [[ $MODE == bench ]]; then
  need "$POS" POS; need "$DECOY" DECOY; need "$BG" BG
  TARGET="$OUT/bench_target.faa"
  cat "$POS" "$DECOY" "$BG" | awk '/^>/{k=$1; keep=!(k in seen); seen[k]=1} keep' > "$TARGET"
  echo "benchmark: $(nseq "$POS") positives + $(nseq "$DECOY") decoys + $(nseq "$BG") background = $(nseq "$TARGET")" | tee -a "$OUT/RUN_INFO.txt"
  while IFS='|' read -r f thr lab; do
    for arm in $ARMS; do
      echo; echo "### $lab  arm=$arm"
      $PY --hmm "$MODELS/$f" $thr --target "$TARGET" --pos "$POS" --decoy "$DECOY" --bg "$BG" \
          $(arm_args "$arm") --max-rounds "$ROUNDS" --cpu "$CPU" --name "$lab" $STREME_FLAG \
          --out "$OUT/bench/$lab/arm_$arm"
    done
  done <<< "$MODEL_TABLE"

elif [[ $MODE == genome ]]; then
  : "${PSORGHI_ORFS:?set PSORGHI_ORFS to the P. sorghi ORF FASTA (run: bash run_iteration_tests.sh find)}"
  need "$PSORGHI_ORFS" PSORGHI_ORFS
  CORARG=()
  if [[ -n "${CORROB:-}" ]]; then need "$CORROB" CORROB; CORARG=(--corroborate "$CORROB"); else
    echo "!! CORROB not set: genome runs will report counts but not corroboration (criterion C4)."
    echo "   Build it with: python3 $HERE/make_corroborate.py <master_table.tsv> --cols <SignalP,EffectorP,motif columns> > psorghi_corroborate.ids"
  fi
  echo "genome: $(nseq "$PSORGHI_ORFS") ORFs in $PSORGHI_ORFS" | tee -a "$OUT/RUN_INFO.txt"
  while IFS='|' read -r f thr lab; do
    for arm in $ARMS; do
      echo; echo "### $lab  arm=$arm  (P. sorghi)"
      $PY --hmm "$MODELS/$f" $thr --target "$PSORGHI_ORFS" "${CORARG[@]}" \
          $(arm_args "$arm") --max-rounds "$ROUNDS" --cpu "$CPU" --name "$lab" $STREME_FLAG \
          --out "$OUT/genome/$lab/arm_$arm"
    done
  done <<< "$MODEL_TABLE"
else
  echo "usage: bash run_iteration_tests.sh [bench|genome|find]"; exit 2
fi

echo "finished $(date -Is)" >> "$OUT/RUN_INFO.txt"
python3 "$HERE/collate_results.py" "$OUT" | tee "$OUT/RESULTS_$MODE.md"
echo; echo "Per-run detail: $OUT/<bench|genome>/<model>/guards_<on|off>/report.md"
