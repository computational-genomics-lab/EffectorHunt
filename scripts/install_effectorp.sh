#!/usr/bin/env bash
# Install EffectorP 3.0 correctly, with its bundled WEKA unpacked.
#
#   bash scripts/install_effectorp.sh                  # into $HOME/tools
#   bash scripts/install_effectorp.sh /opt             # into /opt
#   bash scripts/install_effectorp.sh --write-config   # and set tools.effectorp
#
# Why this script exists
# ----------------------
# EffectorP 3.0 resolves its classifier jar RELATIVE TO ITS OWN FILE:
#
#     WEKA_PATH = <directory of EffectorP.py>/weka-3-8-4/weka.jar
#
# and that jar ships zipped inside the distribution. Two consequences trip up
# almost every first installation:
#
#   1. If weka-3-8-4.zip is never unzipped, EffectorP exits 1 with
#      "Path to WEKA software does not exist!" - a message that names neither
#      EffectorP nor your config file.
#   2. Copying EffectorP.py onto PATH (/usr/local/bin/EffectorP.py) breaks it,
#      because functions.py, the 18 TrainingData_* directories and the WEKA jar
#      are all resolved beside the script. The copy is found, runs, and dies.
#
# Do not copy or symlink EffectorP.py onto PATH. Point tools.effectorp in
# config.yaml at the script inside its own install directory.
#
# EffectorP also needs Java at run time (it calls `java -cp .../weka.jar`),
# which conda's environment.yml does not install. This script checks for it.
set -uo pipefail

PREFIX="$HOME/tools"
WRITE_CONFIG=0
for arg in "$@"; do
  case "$arg" in
    --write-config) WRITE_CONFIG=1 ;;
    -h|--help)      sed -n '2,10p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *)              PREFIX="$arg" ;;
  esac
done

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
URL="https://github.com/JanaSperschneider/EffectorP-3.0"
DEST="$PREFIX/EffectorP-3.0"

say()  { printf '%s\n' "$*"; }
fail() { printf '!! %s\n' "$*" >&2; exit 1; }

say "== 1. prerequisites"
command -v python3 >/dev/null || fail "python3 not found"
say "   python3   $(python3 -V 2>&1)"

if command -v java >/dev/null 2>&1; then
  say "   java      $(java -version 2>&1 | head -1)"
else
  say "!! java NOT found. EffectorP runs its WEKA classifier with"
  say "   'java -cp .../weka.jar', so it cannot work without a JRE."
  say "   Install one, then re-run this script:"
  say "     conda install -c conda-forge openjdk      # inside your env"
  say "     sudo apt-get install default-jre          # system-wide (needs root)"
  fail "java is required"
fi

command -v unzip >/dev/null || fail "unzip not found (needed for weka-3-8-4.zip)"

say
say "== 2. fetch EffectorP 3.0 into $DEST"
mkdir -p "$PREFIX" || fail "cannot write to $PREFIX"
if [[ -f "$DEST/EffectorP.py" ]]; then
  say "   already present, leaving the checkout alone"
elif command -v git >/dev/null 2>&1; then
  git clone --depth 1 "$URL.git" "$DEST" || fail "git clone failed"
elif command -v curl >/dev/null 2>&1; then
  TMP="$(mktemp -d)"
  curl -fsSL "$URL/archive/refs/heads/master.tar.gz" -o "$TMP/ep.tgz" \
    || curl -fsSL "$URL/archive/refs/heads/main.tar.gz" -o "$TMP/ep.tgz" \
    || fail "download failed - fetch $URL by hand and unpack it into $PREFIX"
  tar -xzf "$TMP/ep.tgz" -C "$TMP"
  SRC="$(find "$TMP" -maxdepth 2 -name EffectorP.py -printf '%h\n' | head -1)"
  [[ -n "$SRC" ]] || fail "no EffectorP.py in the downloaded archive"
  mkdir -p "$DEST" && cp -a "$SRC/." "$DEST/"
  rm -rf "$TMP"
else
  fail "neither git nor curl is available - fetch $URL by hand"
fi
[[ -f "$DEST/EffectorP.py" ]] || fail "$DEST/EffectorP.py is missing after fetch"

say
say "== 3. unpack the bundled WEKA (the step everyone misses)"
if [[ -f "$DEST/weka-3-8-4/weka.jar" ]]; then
  say "   weka-3-8-4/weka.jar already in place"
elif [[ -f "$DEST/weka-3-8-4.zip" ]]; then
  ( cd "$DEST" && unzip -q -o weka-3-8-4.zip ) || fail "unzip failed"
  [[ -f "$DEST/weka-3-8-4/weka.jar" ]] || fail "unzipped, but weka.jar is still not there"
  say "   unzipped weka-3-8-4.zip -> weka-3-8-4/weka.jar"
else
  fail "no weka-3-8-4/weka.jar and no weka-3-8-4.zip in $DEST"
fi

say
say "== 4. check the layout EffectorP needs beside its own script"
for item in functions.py weka-3-8-4/weka.jar; do
  [[ -e "$DEST/$item" ]] || fail "missing $DEST/$item"
  say "   OK  $item"
done
N_TRAIN=$(find "$DEST" -maxdepth 1 -type d -name 'TrainingData_*' | wc -l)
[[ "$N_TRAIN" -ge 1 ]] || fail "no TrainingData_* directories in $DEST"
say "   OK  $N_TRAIN TrainingData_* directories"
chmod -R u+rX "$DEST" 2>/dev/null || true

say
say "== 5. prove it actually classifies"
TESTFA="$DEST/Effectors.fasta"
TMPOUT="$(mktemp -d)"
if [[ ! -f "$TESTFA" ]]; then
  TESTFA="$TMPOUT/probe.faa"
  printf '>probe1\nMKLSTILASVFLFAVSTQAFAARSLRNHDEERGLSTAKDLVNSKWFNRWVNSGKSPEEVFKMLKLDTSGNALLNNPAYSTWVKYVDDFNKKNPSQKVSMLSTLQSQYGDDGLSKMLDAAKKVPSTEKLATKLQTAQLQLWLKSGKSPDDVFAVLKLNKAGDSLFSNPQLSTWLKYVDDYNRANPSQKVTMLGALTKHYSDEQLAKMLQAAKKDASTKEIATRLQTAQLQSWLSAGKSADEVFKLLKLDKAGDDLLGNPQYQVWVNYVNNYNEQHGSEKVSILAALQSHYGDDALAKMLTAAKKVPGTRKVAEKLETEQLKKWLEAGKTPDQVFTLLKLDKAGEDLLNSPLFTIWTKYLDDYNSKNPTQRTTMVNTLTQLFGDEALSKMLQAAKKVPSTKDIATKLQNEQFKQWVTYGKSPSEVFAMLKLNKAGDDLFANPIFQTWLKYTDDYNRMHPDEKVSILNALSKHFGDDAMSEMLSKAKSNVSTETIATRLQTEQLKQWLSEGKSVDEVFKLLKLDKADDSLLNNPLFKTWSTYLDHYNRVNPGKKMTIFDQLQKAYSDEELSKMLDAARKVKSTKDVAEKLQKEQLEQWVAAGKSPEEVFKQLKLDKAGDSLFSNPQYNTWSAYLKRYNEMNPGKKITILSELKKHYSDEELAKMLSAAKK\n' > "$TESTFA"
  printf '>probe2\nMRSLLLLLLAALASASAQDTCSGKWDEHCAKKWSDSECAKHCGSKGGSCSYSKDGKCVCSYC\n' >> "$TESTFA"
fi
if python3 "$DEST/EffectorP.py" -i "$TESTFA" -o "$TMPOUT/out.tsv" >"$TMPOUT/log" 2>&1; then
  say "   EffectorP ran and wrote $(wc -l < "$TMPOUT/out.tsv") lines"
  sed -n '1,4p' "$TMPOUT/out.tsv" | sed 's/^/     /'
else
  say "!! EffectorP still fails. Its own output:"
  sed -n '1,25p' "$TMPOUT/log" | sed 's/^/     /'
  rm -rf "$TMPOUT"
  fail "EffectorP is installed but not working"
fi
rm -rf "$TMPOUT"

say
say "=================================================================="
say "EffectorP 3.0 is working at:"
say "  $DEST/EffectorP.py"
say
if [[ $WRITE_CONFIG == 1 ]]; then
  python3 "$REPO/scripts/eh_doctor.py" --fix --effectorp "$DEST/EffectorP.py"
else
  say "Put this in your config file (config/config.yaml):"
  say
  say "  tools:"
  say "    effectorp: $DEST/EffectorP.py"
  say
  say "or let the doctor write the whole config for you:"
  say "  python3 scripts/eh_doctor.py --fix"
fi
say
say "Then confirm the whole pipeline:"
say "  bash scripts/selftest.sh"
say "=================================================================="
