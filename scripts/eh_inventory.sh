#!/usr/bin/env bash
# Run this ON aryabhatt, from ~/EffectorHunt, BEFORE running anything else:
#
#     cd ~/EffectorHunt && bash scripts/eh_inventory.sh
#
# It changes nothing. It answers the four questions that decide whether the
# two-loop engine can run at all, and that nobody can answer from the Windows
# side:
#
#   1. which of the seven tools are actually on PATH here
#   2. whether a frozen class library already exists, and whether it verifies
#   3. where the seed / pool / truth FASTAs really are, and how big they are
#   4. which models.yaml paths are still unresolved (# CHECK lines)
#
# Paste the whole output back into the chat; every following step depends on it.
set -uo pipefail

EH="${EH:-$HOME/EffectorHunt}"
VAL="${VAL:-$HOME/validation}"
PROT="${PROT:-$HOME/proteomes}"

hr () { printf '\n=== %s %s\n' "$1" "$(printf '=%.0s' $(seq 1 $((66 - ${#1}))))"; }
# grep -c prints 0 AND exits 1 on an empty file, so a bare `|| echo "?"` fires
# too and an empty file reads as a formatting glitch instead of the finding it
# is. Capture the count and ignore the exit status.
n_seq () {
    [ -r "$1" ] || { echo "?"; return; }
    local n; n=$(grep -c '^>' "$1" 2>/dev/null); echo "${n:-0}"
}

hr "1. host"
echo "host    : $(hostname)"
echo "date    : $(date -Is)"
echo "repo    : $EH"
echo "python  : $(python3 --version 2>&1)"
python3 -c "import yaml" 2>/dev/null && echo "pyyaml  : ok" || echo "pyyaml  : MISSING  -> pip install --user PyYAML"

hr "2. tools on PATH"
for t in cd-hit mafft clustalw hmmbuild hmmsearch hmmpress phmmer getorf esl-shuffle \
         signalp tmhmm phobius.pl java; do
    p="$(command -v "$t" 2>/dev/null)"
    printf '  %-12s %s\n' "$t" "${p:-MISSING}"
done
EP=""
for c in "${EFFECTORP:-}" "$HOME/tools/EffectorP-3.0/EffectorP.py" \
         "$HOME/EffectorP-3.0/EffectorP.py" "$(command -v EffectorP.py 2>/dev/null)"; do
    [ -n "$c" ] && [ -f "$c" ] && { EP="$c"; break; }
done
printf '  %-12s %s\n' "EffectorP.py" "${EP:-MISSING  -> set EFFECTORP=/path/to/EffectorP.py}"
[ -n "$EP" ] && { [ -f "$(dirname "$EP")/weka-3-8-4/weka.jar" ] \
    && echo "               weka: ok" || echo "               weka: MISSING (unzip weka-3-8-4.zip)"; }

hr "3. two-loop engine present?"
for f in effectorhunt/twoloop/inflate.py effectorhunt/twoloop/build.py \
         effectorhunt/twoloop/genome.py models.yaml docs/TWOLOOP.md \
         tests/test_inflate.py tests/test_secretome_formats.py \
         tests/fixtures/effectorp3_real_output.txt \
         validation/secretome_e2e.sh; do
    [ -e "$EH/$f" ] && printf '  OK      %s\n' "$f" || printf '  MISSING %s   <- sync did not arrive\n' "$f"
done

hr "4. frozen libraries"
shopt -s nullglob
libs=("$EH"/models/*.hmmlib)
if [ ${#libs[@]} -eq 0 ]; then
    echo "  NONE. Nothing to discover with - the library loop must be run first."
    echo "  (models/ currently holds: $(ls "$EH"/models 2>/dev/null | tr '\n' ' ' | cut -c1-200))"
else
    for l in "${libs[@]}"; do
        m="${l%.hmmlib}.manifest.json"
        printf '  %s  profiles=%s\n' "$(basename "$l")" "$(grep -c '^NAME ' "$l")"
        if [ -f "$m" ]; then
            ( cd "$EH" && python3 -m effectorhunt.twoloop verify --manifest "$m" 2>&1 | sed 's/^/      /' )
        else
            echo "      no manifest - cannot verify"
        fi
    done
fi

hr "5. candidate FASTAs (seeds / pool / truth)"
printf '  %-50s %8s  %s\n' FILE SEQS ROLE
for f in "$VAL"/*.faa "$VAL"/crn/*.faa "$VAL"/crn/pcin/*.faa "$PROT"/*.faa \
         "$EH"/data/provenance/*.faa "$EH"/data/validation/*.faa "$EH"/data/seeds/*.faa \
         "$EH"/data/pool/*.faa; do
    [ -f "$f" ] || continue
    case "$(basename "$f")" in
        HaRxL*|PvRXLR*|*test*|*holdout*|*_curated_*) role="TRUTH - never a build seed" ;;
        *train*|*_482*|*seeds*|*nterm_156*)          role="candidate SEED" ;;
        *decoy*)                                     role="decoy set" ;;
        *)                                           role="" ;;
    esac
    [ "$(n_seq "$f")" = "0" ] && role="*** EMPTY FILE *** $role"
    printf '  %-50s %8s  %s\n' "$(echo "$f" | sed "s|^$HOME|~|")" "$(n_seq "$f")" "$role"
done
echo
echo "  proteome total (candidate --pool):"
tot=0; for f in "$PROT"/*.faa; do [ -f "$f" ] && tot=$((tot + $(n_seq "$f"))); done
echo "    cat $PROT/*.faa  ->  $tot sequences"

hr "6. models.yaml - unresolved paths"
if [ -f "$EH/models.yaml" ]; then
    python3 - "$EH" <<'PY'
import sys, pathlib, yaml
eh = pathlib.Path(sys.argv[1])
cfg = yaml.safe_load(open(eh / "models.yaml"))
bad = 0
for cls, c in (cfg.get("classes") or {}).items():
    print(f"  [{cls}]")
    for key in ("library", "manifest"):
        v = c.get(key)
        if v:
            p = (eh / v)
            ok = p.exists()
            bad += not ok
            print(f"    {key:<10} {v}  {'OK' if ok else '<-- MISSING'}")
    b = c.get("build") or {}
    for key in ("seeds", "pool"):
        v = b.get(key)
        if v:
            p = (eh / v)
            ok = p.exists()
            bad += not ok
            print(f"    build.{key:<4} {v}  {'OK' if ok else '<-- MISSING'}")
    print(f"    motif      {c.get('motif')}")
    print(f"    bitscore   {c.get('bitscore')}   iterate {c.get('iterate')}   "
          f"growth_cap {c.get('growth_cap')}")
commented = [l.rstrip() for l in open(eh / "models.yaml")
             if l.lstrip().startswith("#") and "CHECK" in l]
if commented:
    print("\n  # CHECK lines still in the file:")
    for l in commented: print("   ", l.strip())
print(f"\n  unresolved paths: {bad}")
PY
else
    echo "  models.yaml not present at repo root - sync it first."
fi

hr "7. disk + verdict"
df -h "$HOME" | tail -1 | awk '{print "  home free: "$4" of "$2}'
echo
echo "  NEXT: paste everything above into the chat."
