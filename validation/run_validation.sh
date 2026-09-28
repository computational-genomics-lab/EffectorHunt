#!/usr/bin/env bash
# EffectorHunt v0.7.0 validation. Produces every number the paper needs; invents none.
# Run on the lab server:  bash validation/run_validation.sh 2>&1 | tee validation/out/run.log
set -euo pipefail
cd "$(dirname "$0")/.."

# ---------------- EDIT THESE (# CHECK against the server) ----------------------------
MODELS=models.yaml
V1_LIB=models/rxlr_v1.0-pilot.hmmlib
V1_TRAIN=models/rxlr_v1.0-pilot.train.faa            # training seeds (written by `build`)
PFAM=models/PF16810.hmm                              # hmmfetch Pfam-A.hmm PF16810.<ver>
HPA_PROTEOME=data/targets/Hpa_Emoy2_ensembl.faa      # CHECK path
HPA_TRUTH=truthset/HaRxL_rxlr_LABELED.ids            # Baxter class 1+2, n=54
PVIT_83=truthset/PvRXLR_functional_83.faa            # Yin 2017 clones
PVIT_PROTEOME=""                                     # set when a P. viticola proteome exists
GENOME_FNA=""                                        # optional: an assembly for runtime/Stage 1
THREADS=16
# -------------------------------------------------------------------------------------
OUT=validation/out; mkdir -p $OUT
EH="python3 -m effectorhunt.twoloop"
cat $V1_LIB $PFAM > $OUT/v1_plus_pfam.hmm

echo "== V0 frozen library integrity"
$EH verify --manifest ${V1_LIB%.hmmlib}.manifest.json | tee $OUT/V0_verify.txt || true

echo "== V1 Hpa: matched-threshold recall, v1 vs PF16810 vs combined (+decoy hits)"
$EH bench-sweep --lib v1=$V1_LIB --lib pfam=$PFAM --lib combined=$OUT/v1_plus_pfam.hmm \
    --target $HPA_PROTEOME --truth $HPA_TRUTH --workdir $OUT/V1 --threads $THREADS \
    > $OUT/V1_hpa_sweep.tsv
# expect to reproduce July: v1 0.722/0.444/0.352/0.204 and pfam 0.444/0.389/0.296/0.130 at T=14/18/21/25

echo "== V2 Hpa: single pass vs per-genome iteration (auto-calibrated T)"
$EH discover $HPA_PROTEOME --models $MODELS --classes RXLR --outdir $OUT/V2_single --threads $THREADS --single-pass
$EH discover $HPA_PROTEOME --models $MODELS --classes RXLR --outdir $OUT/V2_iter   --threads $THREADS
for m in single iter; do
  $EH bench-iter --results $OUT/V2_$m/results_final.tsv --truth $HPA_TRUTH --cls RXLR \
      --summary $OUT/V2_$m/summary.json > $OUT/V2_hpa_$m.tsv
  cut -f1 $OUT/V2_$m/results_final.tsv | tail -n +2 > $OUT/V2_$m.ids
done
$EH bench-mcnemar --a $OUT/V2_iter.ids --b $OUT/V2_single.ids --truth $HPA_TRUTH > $OUT/V2_mcnemar.json
# expect single-pass calibrated T to reproduce 21.3 ONLY if esl-shuffle is on PATH

echo "== V3 P. viticola 83 clones: recall sweep, all / canonical / motif-less"
python3 - "$PVIT_83" $OUT <<'PY'
import re, sys
seqs, name = {}, None
for l in open(sys.argv[1]):
    l = l.strip()
    if l.startswith(">"): name = l[1:].split()[0]; seqs[name] = ""
    elif l: seqs[name] += l
out = sys.argv[2]
open(f"{out}/pv_all.ids", "w").write("\n".join(seqs) + "\n")
open(f"{out}/pv_canon.ids", "w").write("\n".join(k for k, v in seqs.items() if re.search("R.LR", v)) + "\n")
open(f"{out}/pv_motifless.ids", "w").write("\n".join(k for k, v in seqs.items() if not re.search("R.LR", v)) + "\n")
PY
for s in all canon motifless; do
  $EH bench-sweep --lib v1=$V1_LIB --lib pfam=$PFAM --target $PVIT_83 --truth $OUT/pv_$s.ids \
      --thresholds 8,10,12,14,16,18,21 --workdir $OUT/V3_$s --threads $THREADS > $OUT/V3_pv_$s.tsv
done
# NOTE: target == truth set here, so recall is meaningful but precision/decoy FP are NOT,
# and auto-calibration / per-genome iteration are not applicable (July log, section 3).

if [[ -n "$PVIT_PROTEOME" ]]; then
  echo "== V3b P. viticola proteome-level run (map clones to proteome IDs first)"
  $EH discover $PVIT_PROTEOME --models $MODELS --classes RXLR --outdir $OUT/V3b_iter --threads $THREADS
  $EH discover $PVIT_PROTEOME --models $MODELS --classes RXLR --outdir $OUT/V3b_single --threads $THREADS --single-pass
fi

echo "== V4 training/test leakage (truth vs library training seeds)"
if [[ -f $V1_TRAIN ]]; then
  $EH bench-leak --truth-faa $PVIT_83 --train-faa $V1_TRAIN --workdir $OUT/V4 > $OUT/V4_leak_pv.tsv
  python3 - $HPA_PROTEOME $HPA_TRUTH $OUT/hpa_truth.faa <<'PY'
import sys
ids = {l.split()[0] for l in open(sys.argv[2]) if l.strip()}
keep, out = False, open(sys.argv[3], "w")
for l in open(sys.argv[1]):
    if l.startswith(">"): keep = l[1:].split()[0] in ids
    if keep: out.write(l)
PY
  $EH bench-leak --truth-faa $OUT/hpa_truth.faa --train-faa $V1_TRAIN --workdir $OUT/V4h > $OUT/V4_leak_hpa.tsv
else
  echo "no training FASTA at $V1_TRAIN: leakage check SKIPPED (report this, do not claim held-out)" | tee $OUT/V4_SKIPPED
fi

echo "== V5 determinism: repeat the iterative Hpa run, compare"
$EH discover $HPA_PROTEOME --models $MODELS --classes RXLR --outdir $OUT/V5_repeat --threads $THREADS
cmp <(cut -f1-8 $OUT/V2_iter/results_final.tsv) <(cut -f1-8 $OUT/V5_repeat/results_final.tsv) \
  && echo "IDENTICAL" | tee $OUT/V5_determinism.txt || echo "DIFFERENT" | tee $OUT/V5_determinism.txt

if [[ -n "$GENOME_FNA" ]]; then
  echo "== V6 runtime from a genome assembly (Stage 1 getorf path)"
  /usr/bin/time -v $EH discover $GENOME_FNA --models $MODELS --outdir $OUT/V6_genome --threads $THREADS \
      2> $OUT/V6_time.txt
fi
echo "done. Tables in $OUT/*.tsv"
