#!/usr/bin/env bash
# EffectorHunt installation self-test.
#
#   bash scripts/selftest.sh                       # uses the default config search
#   bash scripts/selftest.sh -c config/config.yaml # explicit config
#   bash scripts/selftest.sh -t 4 -o ~/eh_selftest --keep
#
# Without a SignalP / TMHMM licence, pass the free alternative through after --:
#   bash scripts/selftest.sh -- --sp-tool deeptmhmm --tm-tool deeptmhmm
#
# Runs the whole pipeline on the bundled 10 kb test contig
# (data/testdata/test_genome.fna, 9 planted proteins, 45 ORFs) and checks the
# result against data/testdata/expected.json. Takes a few minutes, almost all
# of it EffectorP's JVM startup.
#
# Do this before any real assembly. A real genome spends 20-60 minutes in
# SignalP and TMHMM before it reaches EffectorP, so a misconfigured EffectorP
# is discovered an hour in; here it is discovered in two minutes.
set -uo pipefail

CONFIG=""
OUTDIR=""
THREADS=4
KEEP=0

EXTRA=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    -c|--config)  CONFIG="$2"; shift 2 ;;
    -o|--outdir)  OUTDIR="$2"; shift 2 ;;
    -t|--threads) THREADS="$2"; shift 2 ;;
    --keep)       KEEP=1; shift ;;
    -h|--help)    sed -n '2,15p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    --)           shift; EXTRA=("$@"); break ;;
    *)            echo "!! unknown argument: $1"; exit 2 ;;
  esac
done

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
GENOME="$REPO/data/testdata/test_genome.fna"
CLASSES="EFFECTORS RXLR RXLR_NOEER RXLR_LIKE CRN CRN_NTERM WY WY_STRICT"

[[ -f "$GENOME" ]] || { echo "!! missing $GENOME"; exit 2; }

if [[ -z "$OUTDIR" ]]; then
  OUTDIR="$(mktemp -d "${TMPDIR:-/tmp}/eh_selftest_XXXXXX")"
  CLEANUP=1
else
  mkdir -p "$OUTDIR"; CLEANUP=0
fi
[[ $KEEP == 1 ]] && CLEANUP=0

CFG_ARGS=()
[[ -n "$CONFIG" ]] && CFG_ARGS=(-c "$CONFIG")

echo "=================================================================="
echo "EffectorHunt self-test"
echo "  version : $(effectorhunt --version 2>/dev/null || echo 'NOT INSTALLED')"
echo "  genome  : $GENOME (9,991 bp, 2 contigs, 9 planted proteins)"
echo "  config  : ${CONFIG:-<default search: ./config.yaml, config/config.yaml, ~/.config/effectorhunt/config.yaml>}"
echo "  outdir  : $OUTDIR"
echo "=================================================================="

if ! command -v effectorhunt >/dev/null 2>&1; then
  echo "!! effectorhunt is not on PATH. Install it with:  pip install -e ."
  exit 2
fi

echo
echo "--- 1/3 external tools ---------------------------------------------"
if ! effectorhunt predict --check-tools -i "$GENOME" -o "$OUTDIR/_check" \
        "${CFG_ARGS[@]}" --classes $CLASSES "${EXTRA[@]+"${EXTRA[@]}"}"; then
  echo
  echo "!! a required tool is missing or unreachable."
  echo "   Run:  python3 scripts/eh_doctor.py --fix"
  echo "   EffectorP specifically:  bash scripts/install_effectorp.sh"
  exit 2
fi

echo
echo "--- 2/3 pipeline ---------------------------------------------------"
LOG="$OUTDIR/selftest_run.log"
if ! effectorhunt predict -i "$GENOME" -o "$OUTDIR" "${CFG_ARGS[@]}" \
        -t "$THREADS" --classes $CLASSES "${EXTRA[@]+"${EXTRA[@]}"}" \
        2>&1 | tee "$LOG"; then
  echo
  echo "!! the run failed. Full log: $LOG"
  exit 1
fi

echo
echo "--- 3/3 checking results against data/testdata/expected.json -------"
RUNDIR="$OUTDIR/test_genome"
if ! python3 "$REPO/scripts/selftest_check.py" "$RUNDIR"; then
  echo "   run directory kept for inspection: $RUNDIR"
  exit 1
fi

if [[ $CLEANUP == 1 ]]; then
  rm -rf "$OUTDIR"
else
  echo "   results kept in: $OUTDIR"
fi
