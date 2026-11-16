#!/usr/bin/env bash
# Build full ROC curves for every scored tool on the 212-effector benchmark, then draw roc_full.{pdf,png,tif}.
# Every step checks itself: a curve is written only if it reproduces that tool's shipped Table 2 calls.
#
# Usage:  bash scripts/make_full_roc.sh            (from ~/EffectorHunt)
# To change paths later, edit only the block below.
set -euo pipefail

# ============================== PATHS ==============================
REPO=~/EffectorHunt
BENCH=~/eh_final/bench212                                   # benchmark inputs and comparator outputs
PRED=$REPO/data/benchmark/predictions                       # current EffectorHunt call sets (155, not the stale 159)
OUT=$REPO/paper/figures/roc_full                            # figure output (not committed)
CURVES=$PRED/roc_curves                                     # curve TSVs + auc_table (committed)
FASTA=$BENCH/benchmark212.faa
WY_HMM=$(find $REPO/models $REPO/library $REPO/data -iname 'WY*.hmm' 2>/dev/null | head -1 || true)
EH_STRICT=$PRED/eh212_strict.ids; [ -s "$EH_STRICT" ] || EH_STRICT=$BENCH/eh212_strict.ids   # RXLR motif alone (93 / 27)
EH_RXLR=$PRED/eh212_rxlr.ids                                # RxLR-family motif rules (121 / 48)
EFFECTR_SCORES=$BENCH/effectr_rebuild/full.tbl              # from scripts/effectr_rebuild.sh
EFFECTR_REGEX_IDS=$BENCH/effectr/RxLR_regex.ids             # effectR regex calls (73 / 16)
EFFECTR_HMM_IDS=$BENCH/effectr/RxLR_hmm.ids                 # effectR regex + HMM calls in Table 2 (114 / 31)
EFFECTR_TP=114; EFFECTR_BG=31                               # change only if Table 2 is re-run with the rebuild
# ===================================================================

S="python3 $REPO/scripts/roc_curve_check.py"
COMMON="--pos $BENCH/pos212.ids --bg $BENCH/bg212.ids --eh $PRED/eh212_rxlrwy.ids"
mkdir -p "$CURVES" "$OUT"
cd "$BENCH"

echo "== 0. inputs"
for f in "$FASTA" pos212.ids bg212.ids effectoro212.csv effectorp212.tsv effectoro212.ids effectorp212.ids \
         "$EH_STRICT" "$EH_RXLR" "$PRED/eh212_rxlrwy.ids"; do
  [ -s "$f" ] || { echo "MISSING: $f"; exit 1; }
done
[ -n "$WY_HMM" ] || { echo "WY model not found: set WY_HMM in the PATHS block"; exit 1; }
echo "WY model: $WY_HMM"
command -v hmmsearch >/dev/null || { echo "hmmsearch not on PATH (conda activate the EffectorHunt env)"; exit 1; }

echo "== 1. EffectorO (own probability; every protein scored)"
$S --scores effectoro212.csv --id-col 2 --score-col 5 --called effectoro212.ids \
   --expect-tp 189 --expect-bg 493 $COMMON --out "$CURVES/effectoro_roc.tsv" --scores-out "$CURVES/effectoro_scores.tsv"

echo "== 2. EffectorP 3.0 (effector probability; 1 - non-effector probability where none is printed)"
$S --scores effectorp212.tsv --score-col 2 --score-col 3 --complement-col 4 --called effectorp212.ids \
   --expect-tp 185 --expect-bg 716 $COMMON --out "$CURVES/effectorp_roc.tsv" --scores-out "$CURVES/effectorp_scores.tsv"

echo "== 3. EffectorHunt (strict RxLR, then RxLR family, each ordered by WY score; then WY swept)"
hmmsearch --noali --max -E 1e10 --domE 1e10 --cpu 8 --tblout "$CURVES/wy212.tbl" "$WY_HMM" "$FASTA" > /dev/null
$S --scores "$CURVES/wy212.tbl" --hmmer-tblout --allow-unscored --fixed "$EH_STRICT" --fixed "$EH_RXLR" \
   --called "$PRED/eh212_rxlrwy.ids" --expect-tp 155 --expect-bg 51 $COMMON --out "$CURVES/effectorhunt_roc.tsv" --scores-out "$CURVES/effectorhunt_scores.tsv"

echo "== 4. effectR regex + HMM (regex calls first, ordered by its own HMM score; then HMM swept)"
rm -f "$CURVES/effectr_roc.tsv"
if [ -s "$EFFECTR_SCORES" ]; then
  $S --scores "$EFFECTR_SCORES" --hmmer-tblout --allow-unscored --fixed "$EFFECTR_REGEX_IDS" \
     --called "$EFFECTR_HMM_IDS" --expect-tp $EFFECTR_TP --expect-bg $EFFECTR_BG $COMMON \
     --out "$CURVES/effectr_roc.tsv" \
  || { rm -f "$CURVES/effectr_roc.tsv"; echo "effectR curve refused (the rebuilt HMM does not reproduce the"
       echo "Table 2 calls); effectR regex + HMM stays a point."; }
else
  echo "skipped: run scripts/effectr_rebuild.sh first; effectR regex + HMM stays a point."
fi

echo "== 5. figure"
python3 "$REPO/scripts/roc_full_curves.py" "$CURVES" "$OUT"
cp "$OUT/auc_table.tsv" "$CURVES/"
echo "== 6. paired bootstrap: 95% CIs for AUC, pAUC and the differences"
python3 "$REPO/scripts/roc_bootstrap.py" --check "$CURVES/auc_table.tsv" --out "$CURVES/auc_ci.tsv" \
  "EffectorHunt=$CURVES/effectorhunt_scores.tsv" "EffectorO=$CURVES/effectoro_scores.tsv" \
  "EffectorP 3.0=$CURVES/effectorp_scores.tsv"
echo "== 7. figure again, with the bootstrap CIs"
python3 "$REPO/scripts/roc_full_curves.py" "$CURVES" "$OUT"
echo "done: $OUT/roc_full.png, $CURVES/auc_ci.tsv"
