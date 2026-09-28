#!/usr/bin/env python3
"""Re-run ONLY stage 3 (classify) on the canonical runs after a model change,
with exactly the options each run was originally classified with.

    python3 scripts/rerun_stage3.py                      # dry run: show commands
    python3 scripts/rerun_stage3.py --go                 # back up, re-run, compare
    python3 scripts/rerun_stage3.py --go --changed WY WY_STRICT

Why not a bare `effectorhunt classify --force`: its defaults need not match
what each run recorded (classes, thresholds, --strict, GA use). Re-running
with different options would silently move CRN / RXLR counts too, and Table 4
would stop comparing like with like. This script reads every
stage3_classify.json, rebuilds the command from its recorded `params` and
`extra.classes`, and refuses to run a root whose genomes disagree.

Safety
  * before anything runs, each run's stage-3 manifest and its recorded
    artefacts are copied to <backup>/<root>/<genome>/ (small files only)
  * after the re-run, every class count is compared with the backup; only the
    classes named in --changed may move. Anything else moving is reported as
    UNEXPECTED and the script exits non-zero; restore with --restore.
"""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOTS = ["eh_proteomes", "eh_multigenome", "eh_assemblies", "eh_pinf",
         "eh_psorp6", "bench212_out"]

FLAG = {  # params key -> how to express it on the classify command line
    "hmm_evalue": lambda v: ["--evalue", str(v)] if v is not None else [],
    "hmm_dom_evalue": lambda v: ["--dom-evalue", str(v)] if v is not None else [],
    "hmm_min_score": lambda v: ["--min-score", str(v)] if v is not None else [],
    "hmm_db_size": lambda v: ["--db-size", str(v)] if v is not None else [],
    "hmm_incl_score": lambda v: ["--incl-score", str(v)] if v is not None else [],
    "use_ga_when_available": lambda v: [] if v in (True, None) else ["--no-ga"],
    "hmm_iterations": lambda v: ["--iterate", str(v)] if v and int(v) > 1 else [],
    "hmm_incl_evalue": lambda v: ["--incl-evalue", str(v)] if v is not None else [],
    "hmm_max_growth": lambda v: ["--max-growth", str(v)] if v is not None else [],
    "hmm_min_new_frac": lambda v: ["--min-new-frac", str(v)] if v is not None else [],
    "run_motif_regex": lambda v: [] if v in (True, None) else ["--no-motif-regex"],
    "motifs_file": lambda v: ["--motifs", str(v)] if v else [],
    "motif_assign": lambda v: [] if v in (True, None) else ["--no-motif-assign"],
    "strict": lambda v: ["--strict"] if v else [],
}
NOT_CLASSES = {"candidates"}


def load(p: Path) -> dict:
    return json.loads(p.read_text())


def options(rec: dict) -> tuple[list[str], list[str]]:
    params = rec.get("params", {})
    unknown = sorted(set(params) - set(FLAG))
    if unknown:
        sys.exit(f"!! unrecognised recorded params {unknown} - extend FLAG before re-running")
    opts: list[str] = []
    for k in FLAG:
        if k in params:
            opts += FLAG[k](params[k])
    classes = rec.get("extra", {}).get("classes") or []
    return opts, classes


def artefact_files(gdir: Path, rec: dict) -> list[Path]:
    out = [gdir / "stage3_classify.json"]
    for v in rec.get("artefacts", {}).values():
        p = Path(v)
        cand = p if p.exists() else gdir / p.name       # relocated runs
        if cand.is_file() and cand.stat().st_size < 500e6:
            out.append(cand)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", default=str(Path.home() / "eh_final"))
    ap.add_argument("--backup", default=str(Path.home() / "eh_archive_superseded" /
                                            f"stage3_before_{time.strftime('%Y%m%d_%H%M')}"))
    ap.add_argument("--changed", nargs="+", default=["WY", "WY_STRICT"],
                    help="classes allowed to change (default: WY WY_STRICT)")
    ap.add_argument("--threads", default="8")
    ap.add_argument("--exe", default="effectorhunt")
    ap.add_argument("--go", action="store_true")
    ap.add_argument("--restore", metavar="BACKUP_DIR")
    a = ap.parse_args()
    base = Path(a.base)

    if a.restore:
        src = Path(a.restore)
        for f in src.rglob("*"):
            if f.is_file():
                rel = f.relative_to(src)
                dst = base / rel
                shutil.copy2(f, dst)
                print(f"  restored {dst}")
        return 0

    plan = []
    for root in ROOTS:
        rdir = base / root
        recs = sorted(rdir.glob("*/stage3_classify.json"))
        if not recs:
            print(f"-- {root}: no stage-3 records, skipped")
            continue
        loaded = [(r.parent, load(r)) for r in recs]
        built = {json.dumps(options(rec)) for _, rec in loaded}
        if len(built) != 1:
            sys.exit(f"!! {root}: genomes were classified with different options - "
                     f"re-run them individually\n   {built}")
        opts, classes = options(loaded[0][1])
        cmd = [a.exe, "classify", "-o", str(rdir), "--force", "-t", a.threads]
        if classes:
            cmd += ["--classes", *classes]
        cmd += opts
        plan.append((root, rdir, loaded, cmd))
        print(f"\n== {root}: {len(loaded)} run(s): {', '.join(g.name for g, _ in loaded)}")
        print("   " + " ".join(cmd))

    if not a.go:
        print("\nDRY RUN - nothing executed. Re-run with --go.")
        return 0

    bdir = Path(a.backup)
    before: dict[str, dict] = {}
    for root, rdir, loaded, _ in plan:
        for gdir, rec in loaded:
            dst = bdir / root / gdir.name
            dst.mkdir(parents=True, exist_ok=True)
            for f in artefact_files(gdir, rec):
                shutil.copy2(f, dst / f.name)
            before[f"{root}/{gdir.name}"] = rec.get("counts", {})
    print(f"\nbacked up stage-3 manifests and artefacts -> {bdir}")

    for root, rdir, _, cmd in plan:
        print(f"\n>>> {root}")
        t0 = time.time()
        r = subprocess.run(cmd)
        print(f"    exit {r.returncode}  ({time.time() - t0:.0f} s)")
        if r.returncode != 0:
            print(f"!! {root} failed. Restore with:\n   python3 {sys.argv[0]} --restore {bdir}")
            return 1

    allowed = set(a.changed)
    bad = 0
    classes = sorted({c for d in before.values() for c in d} - NOT_CLASSES)
    print("\nbefore -> after (classes allowed to change: " + ", ".join(sorted(allowed)) + ")")
    print(f"{'run':46s} " + " ".join(f"{c:>15s}" for c in classes))
    for key, old in before.items():
        new = load(base / key / "stage3_classify.json").get("counts", {})
        cells = []
        for c in classes:
            o, n = old.get(c), new.get(c)
            if o == n:
                cells.append(f"{str(o):>15s}")
            else:
                mark = "" if c in allowed else " !!"
                bad += c not in allowed
                cells.append(f"{f'{o}->{n}{mark}':>15s}")
        print(f"{key:46s} " + " ".join(cells))
    if bad:
        print(f"\n!! {bad} UNEXPECTED change(s) outside {sorted(allowed)}.")
        print(f"   Restore with: python3 {sys.argv[0]} --restore {bdir}")
        return 2
    print("\nOK - only the allowed classes changed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
