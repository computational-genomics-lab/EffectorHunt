#!/usr/bin/env bash
# Build the BMC Bioinformatics submission set from the live manuscript.
#
#   bash paper/build_bmc.sh            # manuscript + Additional file 1 + figures
#   NOFIG=1 bash paper/build_bmc.sh    # skip figure regeneration
#
# Produces, under paper/bmc/:
#   EffectorHunt_BMC.docx      main manuscript - upload as "Manuscript"
#   AdditionalFile1.docx       Figs S1-S8, Tables S1-S3 - upload as "Additional file"
#   figures/Fig1.tif .. Fig4.tif (+ .pdf) - upload each as "Figure"
#
# The markdown source stays paper/EffectorHunt_manuscript.md. Edit that, never
# the files in paper/bmc/ - they are regenerated on every run.
set -euo pipefail
# python-docx may live in a private target dir (user site can be disabled by PYTHONNOUSERSITE)
[[ -d "$HOME/eh_pylib" ]] && export PYTHONPATH="$HOME/eh_pylib${PYTHONPATH:+:$PYTHONPATH}"
cd "$(dirname "${BASH_SOURCE[0]}")/.."

PANDOC="${PANDOC:-$(command -v pandoc || true)}"
[[ -z "$PANDOC" ]] && { echo "pandoc not found; set PANDOC=/path/to/pandoc"; exit 1; }
echo "pandoc: $("$PANDOC" --version | head -1)"

if [[ -z "${NOFIG:-}" ]]; then
  echo "== benchmark statistics"
  python3 scripts/benchmark_stats.py || { echo "!! benchmark harness failed"; exit 1; }
  echo "== figures"
  python3 scripts/make_figures_bmc.py
fi

echo "== manuscript"
python3 paper/to_bmc.py || { echo "!! fix the problems above, then rerun"; exit 1; }

[[ -f paper/bmc/reference-bmc.docx ]] || python3 paper/make_reference_bmc.py

cd paper/bmc
CSL=../biomed-central.csl
[[ -f "$CSL" ]] || { echo "!! $CSL missing"; exit 1; }

"$PANDOC" EffectorHunt_BMC.md -o EffectorHunt_BMC.docx \
  --from markdown+pipe_tables+yaml_metadata_block+superscript \
  --citeproc --bibliography=../references.bib --csl="$CSL" \
  --reference-doc=reference-bmc.docx
"$PANDOC" AdditionalFile1.md -o AdditionalFile1.docx \
  --from markdown+pipe_tables+yaml_metadata_block+raw_attribute \
  --reference-doc=reference-bmc.docx --resource-path=.

python3 ../fix_docx_tables.py EffectorHunt_BMC.docx AdditionalFile1.docx

echo
ls -la EffectorHunt_BMC.docx AdditionalFile1.docx figures/Fig*.tif 2>/dev/null
echo
echo "Upload to BMC: EffectorHunt_BMC.docx (Manuscript), figures/Fig1-4.tif"
echo "(Figure, one file each), AdditionalFile1.docx (Additional file)."
