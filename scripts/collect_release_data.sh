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
say "=== benchmark (212 positives, 4,332 sequences) - the one the paper reports ==="
B=~/eh_final/bench212
for f in benchmark212.faa decoys212.faa bg.negative.faa pos212.ids pos212_clean.ids \
         decoy212.ids bg212.ids; do copy "$B/$f" benchmark; done
say ""

say "=== tool predictions on the benchmark (re-scorable) ==="
for f in eh212_strict.ids eh212_rxlr.ids eh212_rxlrwy.ids effectorp212.tsv effectorp212.ids \
         effectoro212.csv effectoro212.ids; do copy "$B/$f" benchmark/predictions; done
copy "$B/effectr"          benchmark/predictions
copy ~/eh_final/bench212_out/benchmark212/effectorhunt_results.tsv benchmark/predictions eh212_results.tsv
say ""

say "=== paired tests and leakage ==="
for f in "$B"/mcnemar/*.json; do copy "$f" benchmark/mcnemar; done
for f in ~/eh_runs/leak212_v2/leak_pairs.tsv ~/eh_runs/leak212_v2/leaked_ids.txt; do copy "$f" benchmark/leakage; done
say ""

say "=== the nine sequences no tool recovers ==="
for f in ~/eh_final/invisible/{ids.txt,invisible9.faa,sp9_summary.signalp5,pf16810.tbl,wy.tbl}; do
  copy "$f" benchmark/invisible9; done
say ""

say "=== CRN sensitivity on the Haas 2009 catalogue (Section 3.6) ==="
H=~/eh_final/crn_haas
for f in MOESM282.xls crn_pos_PITG.faa crn_pos_PsG.faa crn_pos_PrG.faa \
         pf.tbl sharp.tbl nt.tbl id_pf.tsv id_sharp.tsv id_nt.tsv pf20147_seed.faa pep.name; do
  copy "$H/$f" validation/crn_haas2009; done
say ""

say "=== WY validation (held-out design) ==="
copy ~/bench/bg.heldout.faa           validation/wy   wy_heldout_blactucae.faa
copy ~/bench/bg.train.faa             validation/wy   wy_train.faa
copy ~/bench/wy_cal.faa               validation/wy
copy ~/bench/wy_pos.txt               validation/wy
copy ~/bench/wy_decoy_ids.txt         validation/wy
copy ~/bench/wy_decoys.faa            validation/wy

say ""
say "=== timing records at 212 (Figure S3; three replicates per tool) ==="
for t in ~/eh_final/bench212/timing/*.txt; do copy "$t" benchmark/timing; done
copy ~/eh_final/bench212/effectr212.log benchmark/timing
say ""

say "=== CRN validation and training provenance ==="
# The repository copies under data/validation/crn/ are authoritative: they carry
# Fix 8's rename (crn_nterm_156.faa -> crn_nterm_79.faa, which holds 79 sequences).
# Copying from ~/validation/crn/ would silently undo it, so nothing is copied here.
say "  data/validation/crn/ is tracked in the repository - nothing to collect"
say ""

say "=== model training provenance ==="
# Where each shipped HMM came from. The CRN 482-sequence alignment was nearly
# destroyed when a 2025 clustering run reused the name 'clustered_CRN' and
# overwrote the original; archiving the inputs is how that stops recurring.
#
# NOTE on the RXLR set: 128_Phytopthora_RXLR.fa is the in-house RxLR seed data.
# The model built from it (RXLR_inhouse.hmm) is NOT currently enabled in
# models.yaml - the shipped RXLR model is Pfam PF16810. It is archived anyway,
# because unrecorded training data is how the CRN provenance was almost lost.
copy ~/hm_models/RXLR/128_Phytopthora_RXLR.fa    provenance/rxlr
copy ~/hm_models/RXLR/clustered_seq.fasta        provenance/rxlr  rxlr_clustered.fasta
copy ~/hm_models/RXLR/clustered_seq.fasta.clstr  provenance/rxlr  rxlr_clustered.fasta.clstr
copy ~/hm_models/CRN/pfam_128_CRN.aln            provenance/crn
copy ~/hm_models/CRN/128_Phytopthora_CRN.fa      provenance/crn

say ""
say "=== per-genome result summaries (small; the 3.7 table depends on them) ==="
copy ~/eh_final/eh_psorp6/GCA_026184515.1_PsorP6_UCD_v1_genomic/summary.json \
     genomes  P_sorghi_P6.summary.json
copy ~/eh_final/eh_pinf/Pinf1306_UCR1/summary.json        genomes  P_infestans_1306.summary.json
copy ~/eh_final/eh_multigenome/batch_summary.tsv          genomes  agathidicida_melonis.batch_summary.tsv
for f in ~/eh_final/eh_multigenome/*/summary.json; do
  copy "$f" genomes "$(basename "$(dirname "$f")").summary.json"
done

say ""
say "=== HMM models: already in models/, nothing to collect ==="
# models/*.hmm live in the repo and are tracked directly. An earlier version of
# this script copied them to data/../models -> models/, i.e. onto themselves.
say "  $(ls "$REPO"/models/*.hmm 2>/dev/null | wc -l) model(s) tracked in models/"
ls "$REPO"/models/*.hmm 2>/dev/null | while read -r m; do
  say "    $(basename "$m")"
done

say ""
if [[ $GO -eq 0 ]]; then
  say ">>> DRY RUN. Nothing copied. Re-run with: bash $0 --go"
else
  say ">>> copied. Now check total size before committing:"
  say "    du -sh $DEST && find $DEST -size +5M -exec ls -lh {} \\;"
  say "    Anything over ~5 MB should go to Zenodo instead."
fi
