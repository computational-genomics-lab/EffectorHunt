#!/usr/bin/env bash
# Build the submission .docx from the markdown manuscript.
#
#   bash paper/build_docx.sh
#
# Produces paper/EffectorHunt_manuscript.docx with:
#   - numbered sections and a title block
#   - tables rendered as Word tables
#   - figures embedded at the points marked in the markdown
#   - numbered citations and a formatted reference list from references.bib
#
# Requires pandoc. If pandoc-crossref is unavailable the build still succeeds;
# figure and table numbers are already written literally in the text.

set -uo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

# Locate pandoc. `conda install` can report success while leaving the binary
# off PATH, because it lands in an environment that is not active - so search
# the usual conda prefixes before giving up.
PANDOC="${PANDOC:-}"
if [[ -z "$PANDOC" ]]; then
  PANDOC="$(command -v pandoc 2>/dev/null || true)"
fi
if [[ -z "$PANDOC" ]]; then
  # ${CONDA_PREFIX:-} - the script runs under `set -u`, and CONDA_PREFIX is
  # unset whenever no environment is active, which would abort here.
  # Also search envs/*, since conda commonly installs pandoc into a named
  # environment rather than base.
  for c in "$HOME"/miniconda3/bin/pandoc "$HOME"/anaconda3/bin/pandoc \
           "$HOME"/miniforge3/bin/pandoc "$HOME"/mambaforge/bin/pandoc \
           "${CONDA_PREFIX:-/nonexistent}"/bin/pandoc /opt/conda/bin/pandoc \
           "$HOME"/miniconda3/envs/*/bin/pandoc \
           "$HOME"/anaconda3/envs/*/bin/pandoc \
           "$HOME"/.conda/envs/*/bin/pandoc; do
    [[ -x "$c" ]] && { PANDOC="$c"; break; }
  done
fi
if [[ -z "$PANDOC" ]]; then
  PANDOC="$(find "$HOME" -maxdepth 5 -name pandoc -type f -perm -u+x 2>/dev/null | head -1)"
fi
if [[ -z "$PANDOC" ]]; then
  echo "pandoc not found on PATH or in any conda prefix." >&2
  echo "  find it:   find ~ -name pandoc -type f 2>/dev/null" >&2
  echo "  or set it: PANDOC=/full/path/to/pandoc bash paper/build_docx.sh" >&2
  echo "  or fetch a static build: https://github.com/jgm/pandoc/releases" >&2
  exit 1
fi
echo "pandoc: $PANDOC"
echo "        $("$PANDOC" --version | head -1)"

MD=EffectorHunt_manuscript.md
OUT=EffectorHunt_manuscript.docx

# Figures are inserted here rather than in the markdown so the markdown stays
# readable and the figure paths live in one place.
FIGDIR=figures
if [[ ! -f "$FIGDIR/figure1_summary.png" ]]; then
  echo "!! $FIGDIR/figure1_summary.png missing - run:"
  echo "   python3 scripts/make_figures.py --outdir paper/figures"
  exit 1
fi

# Build a copy with figures spliced in after the figure-legend markers.
TMP=$(mktemp /tmp/ehms.XXXXXX.md)
python3 - "$MD" "$TMP" "$FIGDIR" <<'PY'
import re, sys
src, dst, figdir = sys.argv[1], sys.argv[2], sys.argv[3]
text = open(src).read()

# Insert each figure image immediately before its legend paragraph.
figs = {
    "**Figure 1.**":                  ("figure1_summary.png",          "Figure 1"),
    "**Figure 2.**":                  ("figure2_design.png",           "Figure 2"),
    "**Figure 3.**":                  ("figure3_validation.png",       "Figure 3"),
    "**Supplementary Figure S1.**":   ("figureS1_database_size.png",   "Figure S1"),
    "**Supplementary Figure S2.**":   ("figureS2_input_type.png",      "Figure S2"),
    "**Supplementary Figure S3.**":   ("figureS3_runtime.png",         "Figure S3"),
    "**Supplementary Figure S4.**":   ("figureS4_complementarity.png", "Figure S4"),
    "**Supplementary Figure S5.**":   ("figureS5_species_counts.png",  "Figure S5"),
    "**Supplementary Figure S6.**":   ("figureS6_leakage.png",         "Figure S6"),
    "**Supplementary Figure S7.**":   ("figureS7_window_width.png",    "Figure S7"),
}
for marker, (fn, alt) in figs.items():
    img = f"![{alt}]({figdir}/{fn})\n\n"
    text = text.replace(marker, img + marker, 1)

open(dst, "w").write(text)
print(f"  spliced {len(figs)} figures")
PY

CSL_ARG=()
[[ -f bioinformatics.csl ]] && CSL_ARG=(--csl bioinformatics.csl)

# A reference document controls page margins, body font and - critically for
# this manuscript - table style. Pandoc's default reference.docx uses 1-inch
# margins, which leaves too little width for the eight-column tables.
#
# Generate it once, widen the text block, and pandoc uses it thereafter.
REF_ARG=()
if [[ -f reference.docx ]]; then
  REF_ARG=(--reference-doc reference.docx)
  echo "reference doc: reference.docx"
else
  "$PANDOC" -o reference_default.docx --print-default-data-file reference.docx \
      2>/dev/null && {
    echo "NOTE: wrote reference_default.docx"
    echo "      To control margins and table width:"
    echo "        1. open it in Word"
    echo "        2. Layout > Margins > Narrow (0.5in)"
    echo "        3. save as paper/reference.docx"
    echo "        4. rerun this script"
  }
fi

"$PANDOC" "$TMP" \
  -o "$OUT" \
  --from markdown+pipe_tables+yaml_metadata_block+tex_math_dollars \
  --citeproc \
  --bibliography=references.bib \
  "${CSL_ARG[@]}" \
  "${REF_ARG[@]}" \
  --number-sections \
  --toc --toc-depth=2 \
  --resource-path=".:$FIGDIR" \
  --metadata link-citations=true

rm -f "$TMP"

if [[ -f "$OUT" ]]; then
  echo ">>> wrote $(pwd)/$OUT  ($(du -h "$OUT" | cut -f1))"
  echo
  echo "Before submitting:"
  echo "  1. Replace every [[placeholder]] - authors, affiliations, funding, DOI"
  echo "  2. VERIFY jiang2008 (374 vs 385) and tyler2006 (~282) against the papers"
  echo "  3. Download the journal CSL to paper/bioinformatics.csl for exact"
  echo "     reference formatting, then rerun this script"
  echo "  4. Check figure placement and table widths in Word"
else
  echo "!! build failed"; exit 1
fi
