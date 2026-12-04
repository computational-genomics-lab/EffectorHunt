#!/usr/bin/env bash
# Set up EffectorHunt from a fresh clone, in one command.
#
#   bash scripts/install.sh                  # the whole thing
#   bash scripts/install.sh --no-conda       # you already have an environment active
#   bash scripts/install.sh --skip-selftest  # set up, do not run the test genome
#   bash scripts/install.sh --prefix /opt    # where EffectorP 3.0 goes
#
# What it does, in order:
#   1. conda environment from environment.yml   (skip with --no-conda)
#   2. pip install -e .
#   3. EffectorP 3.0, with its bundled WEKA unzipped and verified
#   4. config/config.yaml, written from paths verified on this machine
#   5. the bundled test genome, end to end
#
# What it cannot do: SignalP 5.0 and TMHMM 2.0 need a free academic
# registration and may not be redistributed, so they are never installed
# automatically. The script tells you at the end whether they are missing and
# what the licence-free alternative is. See PREREQUISITES.md.
#
# Safe to re-run. Nothing here is destructive: an existing config is backed up
# before being replaced, and an existing EffectorP checkout is left alone.
set -uo pipefail

USE_CONDA=1
RUN_SELFTEST=1
PREFIX="$HOME/tools"
ENV_NAME="effectorhunt"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --no-conda)      USE_CONDA=0; shift ;;
    --skip-selftest) RUN_SELFTEST=0; shift ;;
    --prefix)        PREFIX="$2"; shift 2 ;;
    --env-name)      ENV_NAME="$2"; shift 2 ;;
    -h|--help)       sed -n '2,20p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "!! unknown argument: $1"; exit 2 ;;
  esac
done

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO" || { echo "!! cannot cd to $REPO"; exit 1; }

step() { printf '\n== %s\n' "$*"; }
note() { printf '   %s\n' "$*"; }
fail() { printf '\n!! %s\n' "$*" >&2; exit 1; }

printf '==================================================================\n'
printf 'EffectorHunt setup\n'
printf '  repository : %s\n' "$REPO"
printf '  EffectorP  : %s/EffectorP-3.0\n' "$PREFIX"
printf '==================================================================\n'

# --------------------------------------------------------------- 1. conda env
if [[ $USE_CONDA == 1 ]]; then
  step "1/5 conda environment '$ENV_NAME'"
  if ! command -v conda >/dev/null 2>&1; then
    note "conda not found - skipping this step."
    note "Either install Miniconda, or satisfy the dependencies yourself and"
    note "re-run with --no-conda. Needed: python>=3.8, EMBOSS, HMMER, a JRE."
  else
    # `conda activate` needs the shell hook; a plain `conda activate` in a
    # non-interactive script fails with "run conda init first".
    eval "$(conda shell.bash hook)" 2>/dev/null || \
      fail "could not initialise conda in this shell. Activate your environment
   yourself and re-run with --no-conda."
    CONDA_LOG="$(mktemp)"
    if conda env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
      note "environment '$ENV_NAME' already exists, updating it"
      conda env update -n "$ENV_NAME" -f environment.yml --prune 2>&1 \
        | tee "$CONDA_LOG"; CONDA_RC=${PIPESTATUS[0]}
    else
      conda env create -n "$ENV_NAME" -f environment.yml 2>&1 \
        | tee "$CONDA_LOG"; CONDA_RC=${PIPESTATUS[0]}
    fi

    if [[ ${CONDA_RC:-1} -ne 0 ]]; then
      echo
      note "conda could not build the environment."
      if grep -q "ResolvePackageNotFound\|PackagesNotFoundError" "$CONDA_LOG"; then
        note "These packages were not found in the configured channels:"
        grep -A20 "ResolvePackageNotFound\|PackagesNotFoundError" "$CONDA_LOG" \
          | grep -E '^\s+-\s' | sed 's/^/     /'
        note "environment.yml asks for conda-forge, bioconda and defaults;"
        note "check that ~/.condarc is not overriding them."
      fi
      rm -f "$CONDA_LOG"
      echo
      note "This need not stop you. If this machine already has python3,"
      note "EMBOSS, HMMER and a JRE, set up against the current python:"
      note "     bash scripts/install.sh --no-conda"
      fail "stopping rather than installing into the wrong environment"
    fi
    rm -f "$CONDA_LOG"

    conda activate "$ENV_NAME" || fail "could not activate '$ENV_NAME'"
    note "active environment: ${CONDA_PREFIX:-unknown}"
  fi
else
  step "1/5 conda environment"
  note "skipped (--no-conda); using python3 at $(command -v python3 || echo 'NOT FOUND')"
fi

command -v python3 >/dev/null || fail "python3 is not available"

# ------------------------------------------------------------- 2. the package
step "2/5 installing EffectorHunt"
python3 -m pip install -e . --quiet || fail "pip install -e . failed"
note "$(effectorhunt --version 2>/dev/null || echo 'installed, but effectorhunt is not on PATH')"
command -v effectorhunt >/dev/null \
  || fail "effectorhunt is not on PATH after installation. If you used
   --no-conda inside a virtualenv, make sure that environment is active."

# ---------------------------------------------------------------- 3. EffectorP
step "3/5 EffectorP 3.0"
# Ask the doctor whether a *working* EffectorP exists. Its exit code is not the
# right signal: it is non-zero when anything at all is blocking (a missing
# licensed tool, a broken spare copy elsewhere), so use its verdict line.
if python3 scripts/eh_doctor.py 2>/dev/null | grep -q "^  OK   EffectorP.py"; then
  note "a working EffectorP is already installed - leaving it alone"
else
  note "installing it (this downloads ~60 MB, mostly the bundled WEKA)"
  bash scripts/install_effectorp.sh "$PREFIX" \
    || fail "EffectorP installation failed. Read the output above: if it says
   java is missing, install a JRE (conda install -c conda-forge openjdk) and
   re-run this script."
fi

# ------------------------------------------------------------------ 4. config
step "4/5 writing config/config.yaml"
DOCTOR_LOG="$(mktemp)"
python3 scripts/eh_doctor.py --fix -o config/config.yaml 2>&1 | tee "$DOCTOR_LOG"
EFFECTORP_OK=0
grep -q "^  OK   EffectorP.py" "$DOCTOR_LOG" && EFFECTORP_OK=1
BLOCKING=0
grep -qE "^[0-9]+ blocking problem" "$DOCTOR_LOG" && BLOCKING=1
note "paths above were verified on this machine; edit the file if you move a tool"

# ---------------------------------------------------------------- 5. selftest
if [[ $RUN_SELFTEST == 1 ]]; then
  step "5/5 end-to-end test on the bundled test genome"
  SP_OK=1
  command -v signalp >/dev/null 2>&1 || SP_OK=0
  command -v tmhmm   >/dev/null 2>&1 || SP_OK=0
  if [[ $SP_OK == 1 ]]; then
    bash scripts/selftest.sh -c config/config.yaml
    RC=$?
  else
    note "SignalP and/or TMHMM are not installed, so the secretion stage"
    note "cannot run as configured. Testing the rest of the pipeline with"
    note "the licence-free DeepTMHMM path instead."
    if python3 -c "import biolib" >/dev/null 2>&1; then
      bash scripts/selftest.sh -c config/config.yaml -- \
        --sp-tool deeptmhmm --tm-tool deeptmhmm
      RC=$?
    else
      note "pybiolib is not installed either (pip install pybiolib)."
      note "Running the test with secretion filtering disabled: this checks"
      note "getorf, EffectorP/WEKA, hmmsearch, the motifs and the report, but"
      note "NOT SignalP or TMHMM. Do not use these settings on real data."
      bash scripts/selftest.sh -c config/config.yaml -- \
        --sp-tool none --tm-tool none
      RC=$?
    fi
  fi
else
  step "5/5 end-to-end test"
  note "skipped (--skip-selftest). Run it later with: bash scripts/selftest.sh"
  RC=-1          # not run: neither pass nor fail
fi

# ------------------------------------------------------------------- epilogue
printf '\n==================================================================\n'
if [[ ${RC:-0} -gt 0 ]]; then
  printf 'Setup finished, but the self-test did NOT pass.\n'
  printf 'The table above names the component to look at. Then:\n'
  printf '  python3 scripts/eh_doctor.py\n'
elif [[ ${RC:-0} -lt 0 ]]; then
  # Never claim it works on the strength of a test that was not run.
  if [[ ${EFFECTORP_OK:-0} == 1 && ${BLOCKING:-0} == 0 ]]; then
    printf 'Setup finished. Nothing is blocking, but nothing has been run\n'
    printf 'end to end yet - verify it before trusting a real run:\n'
  else
    printf 'Setup finished with problems still outstanding (see above), and\n'
    printf 'the end-to-end test has not been run:\n'
  fi
  printf '  bash scripts/selftest.sh\n'
elif [[ ${EFFECTORP_OK:-0} == 1 ]]; then
  printf 'EffectorHunt is installed and working: the whole pipeline ran on the\n'
  printf 'test genome and produced the expected result.\n'
else
  printf 'The self-test passed, but EffectorP was not verified - check above.\n'
fi
printf '\n'
MISSING=()
command -v signalp >/dev/null 2>&1 || MISSING+=("SignalP 5.0")
command -v tmhmm   >/dev/null 2>&1 || MISSING+=("TMHMM 2.0")
if [[ ${#MISSING[@]} -gt 0 ]]; then
  if [[ ${#MISSING[@]} == 2 ]]; then
    MISSING_TXT="${MISSING[0]} and ${MISSING[1]}"
  else
    MISSING_TXT="${MISSING[0]}"
  fi
  printf 'Still to do, and it cannot be automated:\n'
  printf '  %s need a free academic registration and may not be\n' "$MISSING_TXT"
  printf '  redistributed. See PREREQUISITES.md for the download and the\n'
  printf '  two shebang lines TMHMM needs edited.\n\n'
  printf '  Until then, run with the licence-free predictors:\n'
  printf '    effectorhunt predict -i genome.fna -o out/ \\\n'
  printf '        --sp-tool deeptmhmm --tm-tool deeptmhmm\n'
  printf '  Expect the secretome to differ by roughly 5-15%% from SignalP 5;\n'
  printf '  for a manuscript, get the licence.\n\n'
fi
printf 'First real run:\n'
printf '  effectorhunt predict -i your_genome.fna -o results/ -t 8\n'
printf '==================================================================\n'
rm -f "${DOCTOR_LOG:-}" 2>/dev/null || true
# RC is -1 when the self-test was skipped: that is not a failure to exit on.
[[ ${RC:-0} -lt 0 ]] && exit 0
exit "${RC:-0}"
