#!/usr/bin/env bash
# Benchmark EffectorHunt against species with published effector counts.
#
# Launch (survives logout; re-runnable after a crash or power cut):
#     cd ~/EffectorHunt
#     nohup bash scripts/run_benchmark.sh > ~/eh_bench.log 2>&1 &
#     disown
#     tail -f ~/eh_bench.log
#
# Progress:   bash scripts/run_benchmark.sh --status
# Summaries:  bash scripts/run_benchmark.sh --report
#
# SAFE TO RE-RUN. Completed SignalP / TMHMM / EffectorP chunks are detected and
# skipped, and finished stages are read from their manifests. After an
# interruption just launch it again with the same command.
#
# Published reference counts (annotated proteomes, not ORF sets - see the
# caveat in --report output):
#   P. infestans T30-4     563 RxLR, ~196 CRN   (Haas et al. 2009)
#   H. arabidopsidis Emoy2 >=134 RxLR, few CRN  (Baxter et al. 2010)
#   P. sojae P6497         ~370-400 RxLR        (Tyler et al. 2006)

set -uo pipefail   # NOT -e: one species failing must not abort the rest

EH_DIR="${EH_DIR:-$HOME/EffectorHunt}"
CONFIG="${CONFIG:-$EH_DIR/config/config.aryabhatt.yaml}"
REPO="${REPO:-$HOME/Bremia-lactucae-WY-effector-characterization/ORFs}"
OUT="${OUT:-$HOME/eh_bench}"
THREADS="${THREADS:-8}"
CLASSES="${CLASSES:-EFFECTORS RXLR RXLR_LIKE CRN WY}"
SPECIES=(Phy_inf Hya_arab Phy_soj)

cd "$EH_DIR" || { echo "cannot cd to $EH_DIR"; exit 1; }

status() {
  for SP in "${SPECIES[@]}"; do
    printf '%-10s ' "$SP"
    if [[ -d "$OUT/$SP" ]]; then
      python3 -m effectorhunt status -o "$OUT/$SP" 2>/dev/null | tail -n +2 | tr '\n' ' '
      echo
    else
      echo "not started"
    fi
  done
}

report() {
  for SP in "${SPECIES[@]}"; do
    echo
    echo "=============================================================="
    echo "== $SP"
    echo "=============================================================="
    R=$(ls "$OUT/$SP"/*/effectorhunt_results.tsv 2>/dev/null | head -1)
    if [[ -z "$R" ]]; then echo "  no results yet"; continue; fi
    python3 scripts/summarise_results.py "$R" --min-length 100
  done
  cat <<'EOF'

--------------------------------------------------------------------
INTERPRETING THIS
--------------------------------------------------------------------
Published counts come from ANNOTATED PROTEOMES with gene models. The
input files here are ORF sets (Phy_soj.protein.fasta has 150,097
sequences vs ~19,000 real genes), so counts are NOT directly
comparable - expect inflation from fragments and redundancy.

What IS comparable is the ratio between species and the relative
ranking:
  * P. infestans should have by far the largest RxLR and CRN sets
  * H. arabidopsidis (obligate biotroph) should be much smaller,
    with almost no CRNs
  * If P. infestans returns far fewer RxLRs than H. arabidopsidis,
    the pipeline has a sensitivity problem - not the biology.

For a like-for-like comparison with published numbers, download the
curated proteomes (FungiDB / EnsemblProtists) and run those instead.
EOF
}

case "${1:-}" in
  --status) status; exit 0 ;;
  --report) report; exit 0 ;;
esac

mkdir -p "$OUT"
echo "### EffectorHunt benchmark started $(date)"
echo "### config=$CONFIG threads=$THREADS classes='$CLASSES'"
python3 -m effectorhunt --version

for SP in "${SPECIES[@]}"; do
  IN="$REPO/$SP.protein.fasta"
  echo
  echo "=============================================================="
  echo "== $SP   $(date)"
  echo "=============================================================="
  if [[ ! -f "$IN" ]]; then
    echo "!! input not found, skipping: $IN"
    continue
  fi
  python3 -m effectorhunt predict -i "$IN" -o "$OUT/$SP" -c "$CONFIG" \
      -t "$THREADS" --classes $CLASSES -v
  echo "== $SP finished with exit $? at $(date)"
done

echo
echo "### all species done $(date)"
report
