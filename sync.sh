#!/usr/bin/env bash
# Sync EffectorHunt from the Windows working copy to the server.
# Run this from MobaXterm (which provides rsync and maps C: to /drives/c).
#
#   bash sync.sh            # dry run - shows what would change, changes nothing
#   bash sync.sh --go       # actually sync
#
# Why rsync and not `scp -r`: it copies only what changed (seconds instead of
# minutes), and --exclude protects files that live only on the server.
#
# PROTECTED - never overwritten or deleted:
#   models/*.hmm       your HMM files live only on the server
#   *.egg-info, __pycache__, .git
#
# NOT protected: config/*.yaml. If you hand-edit a config on the server it will
# be overwritten. Make config changes on the Windows side and sync them across.

set -euo pipefail

# SRC is derived from where THIS SCRIPT lives, not hardcoded, so the repo can
# be moved or cloned elsewhere without editing anything. Override either side
# with the environment if your layout differs:
#   EH_SRC=/some/path EH_DEST=user@host:/path bash sync.sh --go
SRC="${EH_SRC:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/}"
DEST="${EH_DEST:-sutripa@10.0.0.239:/home/sutripa/EffectorHunt/}"

# ---------------------------------------------------------------------------
# Refuse to run on the destination machine.
#
# This script pushes Windows -> server and must be run from MobaXterm on the
# WINDOWS side. Run on the server, $SRC resolves to the server's own copy and
# rsync either syncs the directory onto itself or fails with a confusing
# "change_dir ... No such file or directory" that still prints a password
# prompt and a transfer summary - which reads like a sync happened when none
# did. That failure mode already cost one debugging session: a test suite was
# reported as passing when the new code had never left the Windows box.
# Keep the USER@HOST intact for ssh. Stripping the username here would make
# ssh fall back to whatever account is running the script, which on the Windows
# side is not sutripa.
DEST_USERHOST="${DEST%%:*}"          # sutripa@10.0.0.239
DEST_PATH="${DEST#*:}"               # /home/sutripa/EffectorHunt/
if [[ -d "$DEST_PATH" ]] && [[ "$(cd "$SRC" 2>/dev/null && pwd -P)" == "$(cd "$DEST_PATH" 2>/dev/null && pwd -P)" ]]; then
  cat >&2 <<EOF
>>> REFUSING TO RUN: you are on the destination machine.

    \$SRC and \$DEST are the same directory ($DEST_PATH).
    Nothing would be copied, but rsync would still print a password prompt
    and a transfer summary that looks like success.

    This script pushes Windows -> server. Run it from MobaXterm on Windows:

        cd /drives/c/Users/Lab-206/Downloads/EffectorHunt_new_/EffectorHunt
        bash sync.sh          # dry run
        bash sync.sh --go     # actually sync

    If you really are on the sending machine and this check is wrong, set
    EH_SRC explicitly.
EOF
  exit 2
fi

if [[ ! -d "$SRC" ]]; then
  echo ">>> source directory does not exist: $SRC" >&2
  echo "    Run this from the Windows side (MobaXterm maps C: to /drives/c)," >&2
  echo "    or set EH_SRC to the correct path." >&2
  exit 2
fi

# NOTE: --delete is deliberately NOT on by default. It removes anything on the
# server that is absent from the Windows copy, which will silently destroy
# results, chunk directories and anything else you created server-side inside
# ~/EffectorHunt. Pass --prune only when you specifically want that.
RSYNC_OPTS=(
  -av
  # PROTECT data/ FIRST. rsync applies rules in order and the first match
  # wins, so this include must precede the extension excludes below.
  #
  # Without it, --exclude '*.tsv' silently dropped data/results_summary.tsv -
  # the single source of truth for every figure - and the same rule would
  # eat data/**/*.faa. Those exclusions were written when every .tsv and .faa
  # in the tree was a run output; that stopped being true once data/ existed.
  --include 'data/'
  --include 'data/***'
  --include 'paper/'
  --include 'paper/***'
  --exclude 'models/*.hmm'
  --exclude '__pycache__/'
  --exclude '*.pyc'
  --exclude '*.egg-info/'
  --exclude '.git/'
  --exclude '.pytest_cache/'
  # never touch outputs, wherever they were written
  --exclude '*.log'
  --exclude 'results*/'
  --exclude 'out*/'
  --exclude 'eh_*/'
  --exclude '*/intermediate/'
  --exclude '*.tsv'
  --exclude '*.faa'
  --exclude '*.sto'
)

if [[ "${1:-}" == "--prune" ]]; then
  echo ">>> WARNING: --prune deletes server files not present on Windows."
  RSYNC_OPTS+=(--delete)
  set -- --go
fi

if [[ "${1:-}" == "--go" ]]; then
  echo ">>> syncing $SRC -> $DEST"
  rsync "${RSYNC_OPTS[@]}" "$SRC" "$DEST"
  echo
  echo ">>> verifying on the server"
  # Run the tests on the DESTINATION. A local pass proves nothing about what
  # arrived; this is the only check that the code you edited is the code that
  # will run. Also prints a checksum of the package so two machines can be
  # compared at a glance.
  ssh "${DEST_USERHOST}" "cd ${DEST_PATH} && \
    python3 -m effectorhunt --version && \
    echo -n 'models: ' && ls models/*.hmm 2>/dev/null | wc -l && \
    echo -n 'package checksum: ' && \
      find effectorhunt -name '*.py' | sort | xargs cat | md5sum && \
    python3 -m pytest tests/ -q"
  echo
  echo ">>> compare that checksum with the local one:"
  ( cd "$SRC" && find effectorhunt -name '*.py' | sort | xargs cat | md5sum )
else
  echo ">>> DRY RUN. Nothing will be changed. Re-run with:  bash sync.sh --go"
  echo
  rsync "${RSYNC_OPTS[@]}" --dry-run "$SRC" "$DEST"
fi
