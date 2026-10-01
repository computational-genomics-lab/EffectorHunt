#!/usr/bin/env python3
"""Update the docs that still describe the retired sync.sh workflow.

    python3 scripts/patch_docs_sync.py          # dry run
    python3 scripts/patch_docs_sync.py --go     # write (originals: *.pre_docs)

The server is now the working copy; GitHub is the record; the Windows PC is a
git clone. RUNBOOK.md still told readers to push Windows -> server with
sync.sh, CHANGELOG.md stopped at 0.6.0 while the package is 0.8.0, and the
DATA_LOCATIONS.md pre-release checklist still listed sync.sh.
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
E: dict[str, list[tuple[str, str]]] = {
    "RUNBOOK.md": [
        ("""The direction of travel is **Windows → server**, one way. Your validation data,
proteomes and licensed tools already live on aryabhatt and should stay there —
`DATA_LOCATIONS.md` is explicit that they are deliberately out of git. The only
thing that moves is code, and `sync.sh` already does that correctly.""",
         """The server (aryabhatt) is the working copy and GitHub is the record. Code is
edited and committed on the server and pushed to GitHub; any other machine,
including the Windows PC, is a `git clone` that only pulls. Your validation
data, proteomes and licensed tools live on aryabhatt and stay there —
`DATA_LOCATIONS.md` is explicit that they are deliberately out of git.
(`sync.sh`, which pushed a Windows copy over the server, was removed on
2026-10-01.)"""),
        ("""## 1. Sync the code up

From **MobaXterm on Windows**, not from the server:

```bash
cd /drives/c/Users/Lab-206/Downloads/EffectorHunt_new_/EffectorHunt
bash sync.sh            # dry run - read the file list
bash sync.sh --go       # actually sync, then runs the tests on the server
```

New files this carries across:

```
effectorhunt/twoloop/inflate.py          the shared loop
effectorhunt/twoloop/{build,genome,cli}.py   adapters + the verify fix
models.yaml                              two-loop class registry
TWOLOOP.md  RUNBOOK.md
scripts/eh_inventory.sh
tests/test_inflate.py  tests/test_secretome_formats.py  tests/fixtures/*
validation/secretome_e2e.sh
```

`sync.sh` excludes `*.faa`, `*.tsv` and `models/*.hmm` by design, so none of
your server-side data or HMMs can be overwritten by this.""",
         """## 1. Get the code current

On the server, confirm the working copy matches GitHub before running anything:

```bash
cd ~/EffectorHunt
git fetch -q origin && git status -sb | head -1    # want: ## main...origin/main
python3 -m pytest -q                                # 150 tests
```

On any other machine, `git pull` (or a fresh `git clone`). Never copy files from
another machine over the server's working copy; commit on the server instead.
Large data and HMM build scratch are excluded by `.gitignore`, so a pull cannot
overwrite them."""),
    ],
    "CHANGELOG.md": [
        ("not match the top entry here, the sync did not land.",
         "not match the top entry here, that copy is not on the latest commit (`git pull`)."),
        ("---\n\n## 0.6.0", """---

## 0.8.0 — calibrated release for the BMC Bioinformatics submission

| area | change |
|---|---|
| version | one version string, read from the installed distribution (package, CLI and `twoloop` all report 0.8.0) |
| classes | default class list referenced a non-existent `WYL` model and failed on fresh installs; now `WY`. `CRN_NTERM` registered as its own class so the high-confidence CRN tier is counted in manifests |
| config/tools | config discovered without `-c`; configured tool paths honoured by the two-loop engine; absent tools warn instead of being skipped silently; versions of all external tools written into every manifest |
| `twoloop/bench.py` | FASTA sequence lines no longer counted as identifiers; p-values no longer rounded to zero; leakage pairs persisted |
| WY model | retrained 2026-09-28 on 928 proteins from 11 species with both benchmark species excluded (0/212 reuse); held-out *B. lactucae* recall unchanged at 35/39. The previous model is kept, unshipped, in `data/superseded/` for harness checks |
| verification | `scripts/benchmark_stats.py`, `eval_wy.py`, `dbsize_rescale.py`, `crn_architecture.py` and `check_readme.py` regenerate the paper's numbers and fail on mismatch; inputs are all in the repository except the genome runs (`$EH_FINAL`, Zenodo) |
| workflow | `sync.sh` removed: the server commits and pushes, other machines clone and pull |

Changes between 0.6.0 and 0.8.0 not listed above are in `git log`.

---

## 0.6.0"""),
    ],
    "DATA_LOCATIONS.md": [
        ("- [ ] Genericise `sync.sh` (hardcodes `sutripa@10.0.0.239`)",
         "- [x] `sync.sh` removed (2026-10-01); it hardcoded `sutripa@10.0.0.239`. Note it remains in git history"),
    ],
}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--go", action="store_true")
    a = ap.parse_args()
    texts, bad = {}, 0
    for name, edits in E.items():
        p = REPO / name
        t = p.read_text(encoding="utf-8")
        for old, new in edits:
            c = t.count(old)
            if c != 1:
                bad += 1; print(f"  !! {name}: '{old[:50]!r}' matched {c}x"); continue
            t = t.replace(old, new); print(f"  ok {name}: {old.splitlines()[0][:50]}")
        texts[p] = t
    print(f"\n{'OK' if not bad else str(bad) + ' problem(s) - nothing written'}")
    if bad:
        return 1
    if not a.go:
        print("DRY RUN - re-run with --go"); return 0
    for p, t in texts.items():
        shutil.copy2(p, p.with_name(p.name + ".pre_docs")); p.write_text(t, encoding="utf-8")
    print("wrote RUNBOOK.md, CHANGELOG.md, DATA_LOCATIONS.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
