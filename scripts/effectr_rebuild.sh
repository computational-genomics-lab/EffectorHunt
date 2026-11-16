#!/usr/bin/env bash
# Rebuild effectR's RxLR HMM with effectR's own commands (effectR::hmm.search source), but with
# MAFFT single-threaded so the result is repeatable, then score EVERY benchmark protein with it.
#
# effectR::hmm.search runs, in a temp folder that it deletes afterwards:
#   mafft --legacygappenalty --genafpair --maxiterate 1000 --thread <num.threads> --quiet REGEX.fasta > MAFFT.fasta
#   hmmbuild --amino --seed 12345 hmmbuild.hmm MAFFT.fasta
#   hmmsearch --seed 12345 -T 0 --tblout hmmsearch.txt hmmbuild.hmm <input fasta>
# and calls every hmmsearch.txt hit. Iterative MAFFT (E-INS-i) over several threads is not guaranteed
# to repeat, which is the likely reason a re-run changed 23 of its 148 calls.
#
# This script builds the model twice to prove it is repeatable, then reports whether it reproduces
# the September call set (the one in Table 2). Usage:  bash scripts/effectr_rebuild.sh
set -euo pipefail

# ============================== PATHS ==============================
BENCH=~/eh_final/bench212
FASTA=$BENCH/benchmark212.faa
REGEX_IDS=$BENCH/effectr/RxLR_regex.ids     # September regex calls (the re-run's are identical)
SEPT_HMM_IDS=$BENCH/effectr/RxLR_hmm.ids    # September regex + HMM calls (Table 2: 114 / 31)
OUT=$BENCH/effectr_rebuild
THREADS=1
# ===================================================================

for t in mafft hmmbuild hmmsearch; do command -v $t >/dev/null || { echo "$t not on PATH"; exit 1; }; done
mkdir -p "$OUT"; cd "$OUT"

# effectR writes the regex hits with seqinr: input order, lower case
python3 - "$FASTA" "$REGEX_IDS" > REGEX.fasta <<'EOF'
import sys
want = {l.strip().lstrip(">").split()[0] for l in open(sys.argv[2]) if l.strip()}
keep, n = False, 0
for line in open(sys.argv[1]):
    if line.startswith(">"):
        keep = line[1:].split()[0] in want
        if keep:
            n += 1
            print(">" + line[1:].split()[0])
    elif keep:
        print(line.strip().lower())
if n != len(want):
    sys.exit(f"found {n} of {len(want)} regex ids in the fasta")
EOF
echo "regex sequences: $(grep -c '>' REGEX.fasta)"

build() {   # $1 = folder
  mkdir -p "$1"
  mafft --legacygappenalty --genafpair --maxiterate 1000 --thread $THREADS --quiet REGEX.fasta > "$1/MAFFT.fasta"
  (cd "$1" && hmmbuild --amino --seed 12345 hmmbuild.hmm MAFFT.fasta > /dev/null)
}
build run1
build run2
if cmp -s run1/MAFFT.fasta run2/MAFFT.fasta; then echo "repeatable: two builds gave the same alignment"
else echo "NOT repeatable: the two alignments differ even single-threaded; stop here"; exit 1; fi
cp run1/MAFFT.fasta run1/hmmbuild.hmm .

# effectR's own call (-T 0), and every protein scored (reporting thresholds off) for the curve
hmmsearch --seed 12345 -T 0 --tblout hmmsearch.txt hmmbuild.hmm "$FASTA" > /dev/null
hmmsearch --seed 12345 --max -E 1e10 --domE 1e10 --tblout full.tbl hmmbuild.hmm "$FASTA" > /dev/null
grep -v '^#' hmmsearch.txt | awk '{print $1}' | sort -u > HMM.ids

tp=$(grep -cxFf "$BENCH/pos212.ids" HMM.ids); bg=$(grep -cxFf "$BENCH/bg212.ids" HMM.ids)
lost=$(comm -23 <(sort "$SEPT_HMM_IDS") HMM.ids | wc -l); new=$(comm -13 <(sort "$SEPT_HMM_IDS") HMM.ids | wc -l)
echo "rebuilt effectR: $(wc -l < HMM.ids) calls, tp $tp, bg $bg   vs September: $lost lost, $new new"
if [ "$lost" = 0 ] && [ "$new" = 0 ]; then
  echo "VERDICT: reproduces the September (Table 2) call set exactly -> curve can go in the figure"
else
  echo "VERDICT: differs from September -> effectR stays a point unless Table 2 is re-run with this build"
  comm -3 <(sort "$SEPT_HMM_IDS") HMM.ids | head -30
fi
