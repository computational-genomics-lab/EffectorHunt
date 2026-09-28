#!/bin/bash
# End-to-end wiring check for the full seven-tool stack:
#
#   getorf -> SignalP 5.0 -> TMHMM 2.0 -> EffectorP 3.0 -> CD-HIT -> MAFFT
#          -> hmmbuild -> hmmsearch
#
# This proves the PLUMBING: that every tool's real output is parsed, that the
# secretome columns populate, and that the annotations land on the right rows.
# It is NOT biological validation - that is validation/run_validation.sh.
#
# usage: bash validation/secretome_e2e.sh <proteome.faa|genome.fna> <models.yaml> <outdir>
#
# Tools are used where present and skipped where absent; the script reports
# which of the seven actually ran, so a result is never quietly half-annotated.
set -euo pipefail

IN="${1:?proteome .faa or genome .fna}"
MODELS="${2:?models.yaml}"
OUT="${3:?output directory}"
THREADS="${THREADS:-8}"
ORG="${ORG:-euk}"                  # SignalP -org: euk for oomycetes
EFFECTORP="${EFFECTORP:-EffectorP.py}"   # e.g. /opt/EffectorP-3.0/EffectorP.py

have () { command -v "$1" >/dev/null 2>&1; }
say  () { printf '%-14s %s\n' "$1" "$2"; }
have_effectorp () { [ -f "$EFFECTORP" ] || have "$EFFECTORP"; }

# Resolve every path BEFORE changing directory: the run happens from the package
# root so `python3 -m effectorhunt.twoloop` resolves, and a relative argument
# given on the command line would otherwise be interpreted from there.
mkdir -p "$OUT/tools"
IN="$(cd "$(dirname "$IN")" && pwd)/$(basename "$IN")"
MODELS="$(cd "$(dirname "$MODELS")" && pwd)/$(basename "$MODELS")"
OUT="$(cd "$OUT" && pwd)"
[ -f "$EFFECTORP" ] && EFFECTORP="$(cd "$(dirname "$EFFECTORP")" && pwd)/$(basename "$EFFECTORP")"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

echo "=== tool availability ==="
for t in getorf cd-hit mafft hmmbuild hmmsearch; do
    have "$t" && say "$t" "$(command -v "$t")" || { say "$t" "MISSING - required"; exit 1; }
done
have signalp && say signalp "$(command -v signalp)" || say signalp "absent - SP column will be NA"
have tmhmm   && say tmhmm   "$(command -v tmhmm)"   || say tmhmm   "absent - TM column will be NA"
if have_effectorp; then say EffectorP "$EFFECTORP"
else say EffectorP "absent - effectorp column will be NA (set EFFECTORP=/path/EffectorP.py)"; fi
echo

# ---------------------------------------------------------------- stage 1 input
# discover() calls getorf itself for a nucleotide input, but the secretome tools
# have to see the SAME identifiers, so we materialise the ORF set up front.
case "$IN" in
  *.fna|*.fa|*.fasta)
      echo "--- getorf -find 1 (no -maxsize cap) ---"
      getorf -sequence "$IN" -outseq "$OUT/tools/orfs.faa" -find 1 \
             -minsize "${MINSIZE:-210}" -maxsize 10000000 -auto
      PROT="$OUT/tools/orfs.faa" ;;
  *)  PROT="$IN" ;;
esac
echo "protein sequences: $(grep -c '^>' "$PROT")"

ARGS=()

# ---------------------------------------------------------------- SignalP 5.0
if have signalp; then
    echo "--- SignalP 5.0 (-org $ORG -format short) ---"
    signalp -fasta "$PROT" -org "$ORG" -format short -prefix "$OUT/tools/signalp"
    SP="$OUT/tools/signalp_summary.signalp5"
    ARGS+=(--signalp-out "$SP")
    echo "SP(Sec/SPI) calls: $(awk -F'\t' '$2 ~ /^SP\(/' "$SP" | wc -l)"
fi

# ---------------------------------------------------------------- TMHMM 2.0
if have tmhmm; then
    echo "--- TMHMM 2.0 (-short) ---"
    tmhmm -short "$PROT" > "$OUT/tools/tmhmm.short"
    ARGS+=(--tm-out "$OUT/tools/tmhmm.short" --tm-format tmhmm)
    echo "PredHel>0: $(awk '/PredHel=[1-9]/' "$OUT/tools/tmhmm.short" | wc -l)"
fi

# ---------------------------------------------------------------- EffectorP 3.0
# EffectorP must see the SECRETOME, not the whole ORF set - that is its own
# documented requirement, and running it on unsecreted sequence is meaningless.
if [ -n "${SP:-}" ] && have_effectorp; then
    echo "--- EffectorP 3.0 (on the secretome only) ---"
    python3 - "$SP" "$PROT" "$OUT/tools/secretome.faa" <<'PY'
import re, sys
sp_path, prot, out = sys.argv[1:4]
keep = set()
for line in open(sp_path):
    if line.startswith("#") or not line.strip():
        continue
    f = line.split("\t")
    if len(f) > 1 and f[1].startswith("SP("):
        keep.add(f[0].split()[0])
w = open(out, "w"); name = None; buf = []
def flush():
    if name in keep:
        w.write(f">{name}\n" + "".join(buf))
for line in open(prot):
    if line.startswith(">"):
        if name is not None: flush()
        name, buf = line[1:].split()[0], []
    else:
        buf.append(line)
if name is not None: flush()
w.close()
PY
    echo "secretome: $(grep -c '^>' "$OUT/tools/secretome.faa") sequences"
    python3 "$EFFECTORP" -i "$OUT/tools/secretome.faa" -o "$OUT/tools/effectorp.txt" >/dev/null
    ARGS+=(--effectorp-out "$OUT/tools/effectorp.txt")
fi

# ------------------------------------------- CD-HIT / MAFFT / hmmbuild / hmmsearch
echo
echo "--- discover: CD-HIT + MAFFT + hmmbuild + hmmsearch, iterating to convergence ---"
python3 -m effectorhunt.twoloop discover "$IN" --models "$MODELS" \
        --outdir "$OUT" --threads "$THREADS" "${ARGS[@]}"

# ---------------------------------------------------------------- report
echo
python3 - "$OUT" <<'PY'
import collections, json, sys, pathlib
out = pathlib.Path(sys.argv[1])
rows = [l.rstrip("\n").split("\t") for l in open(out / "results_final.tsv")]
h, rows = rows[0], rows[1:]
i = {k: h.index(k) for k in h}
print(f"=== {len(rows)} called sequences ===")
for col in ("signal_peptide", "tm_helices", "secreted", "effectorp", "motif"):
    c = collections.Counter(r[i[col]] for r in rows)
    print(f"  {col:<15}", dict(sorted(c.items(), key=lambda kv: -kv[1])))
    if set(c) == {"NA"}:
        print(f"  {'':<15}  ^ all NA - that tool's output was not wired in")
s = json.load(open(out / "summary.json"))
print("\n  searched      :", s["n_sequences_searched"])
print("  secreted      :", s["secretome"]["n_secreted"])
print("  unclassified  :", s["n_unclassified"])
for cls, v in s["classes"].items():
    print(f"  {cls}: T={v['threshold_bits']} calls={v['n_calls']} "
          f"recruited={v['n_recruited']} ({v['stop_reason']})")
PY
