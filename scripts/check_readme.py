#!/usr/bin/env python3
"""Check that README.md describes the software that is actually installed.

    python3 scripts/check_readme.py

For every `effectorhunt ...` command in a README code block it checks that the
subcommand exists and that every --flag appears in that subcommand's -h output;
that every class named after --classes is registered (config/models.yaml,
config/motifs.yaml, EFFECTORS) or defined on the same command line; and that
every local file the README links or names exists. Exit 1 on any problem.
"""
from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parent.parent
README = (REPO / "README.md").read_text(encoding="utf-8")
SUBS = {"secretome", "effectors", "classify", "predict", "status", "build-model"}


def help_text(sub: str) -> str:
    """`effectorhunt <sub> -h`, or the top-level help when sub is empty."""
    cmd = ["effectorhunt"] + ([sub] if sub else []) + ["-h"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    return r.stdout + r.stderr


def registered_classes() -> set[str]:
    out = {"EFFECTORS"}
    m = yaml.safe_load((REPO / "config/models.yaml").read_text()) or {}
    out |= set((m.get("classes") or {}).keys())
    mo = yaml.safe_load((REPO / "config/motifs.yaml").read_text()) or {}
    for x in mo.get("motifs") or []:
        if x.get("class"):
            out.add(x["class"])
    for key in ("classes", "class_rules", "rules"):
        v = mo.get(key)
        if isinstance(v, dict):
            out |= set(v.keys())
        elif isinstance(v, list):
            out |= {r.get("name") or r.get("class") for r in v if isinstance(r, dict)}
    return {c for c in out if c}


def main() -> int:
    bad = []
    blocks = re.findall(r"```bash\n(.*?)```", README, re.S)
    cmds, cur = [], ""
    for b in blocks:
        for line in b.splitlines():
            line = re.sub(r"\s+#\s.*$", "", line).rstrip()
            cur = (cur + " " + line.rstrip("\\").strip()) if cur else line.strip().rstrip("\\")
            if line.endswith("\\"):
                continue
            if cur.startswith("effectorhunt"):
                cmds.append(cur)
            cur = ""
    helps: dict[str, str] = {}
    known = registered_classes()
    print(f"registered classes: {' '.join(sorted(known))}")
    for c in cmds:
        tok = c.split()
        sub = tok[1] if len(tok) > 1 and tok[1] in SUBS else None
        if sub is None:
            # A top-level invocation with no subcommand - `effectorhunt
            # --version`, `effectorhunt -h` - is legitimate, so check its flags
            # against the top-level help instead of rejecting it.
            if len(tok) > 1 and tok[1].startswith("-"):
                h = helps.setdefault("", help_text(""))
                for fl in re.findall(r"(?<!\S)(--[a-z][a-z0-9-]*)", c):
                    if fl not in h:
                        bad.append(f"unknown top-level flag {fl}: {c}")
                continue
            bad.append(f"no subcommand: {c}")
            continue
        h = helps.setdefault(sub, help_text(sub))
        if "usage:" not in h:
            bad.append(f"`effectorhunt {sub} -h` failed: {h.strip().splitlines()[-1] if h.strip() else 'no output'}")
            continue
        for fl in re.findall(r"(?<!\S)(--[a-z][a-z0-9-]*)", c):
            if fl not in h:
                bad.append(f"`effectorhunt {sub}` has no {fl}   ({c[:70]})")
        if "--classes" in tok:
            i = tok.index("--classes") + 1
            local = set(re.findall(r"#([A-Z0-9_]+)'", c)) | set(re.findall(r"--custom-model ([A-Z0-9_]+)=", c)) \
                | set(re.findall(r"--motif-class '([A-Z0-9_]+)=", c))
            while i < len(tok) and not tok[i].startswith("-"):
                cl = tok[i]
                if cl not in known and cl not in local:
                    bad.append(f"class {cl} not registered   ({c[:70]})")
                i += 1
    for f in set(re.findall(r"\]\(([A-Za-z0-9_./-]+\.md)\)", README)) | \
            set(re.findall(r"`((?:scripts|config|paper|data|docs|analyses|models)/[A-Za-z0-9_./-]+)`", README)):
        if not (REPO / f).exists():
            bad.append(f"README names {f}, which does not exist")
    for name in ("docs/VALIDATION.md", "PREREQUISITES.md", "docs/MIGRATION.md"):
        if name in README and not (REPO / name).exists():
            bad.append(f"README names {name}, which does not exist")
    print(f"checked {len(cmds)} commands across {len(helps)} subcommands")
    if bad:
        print("\n".join("!! " + b for b in bad))
        return 1
    print("README matches the installed CLI, registry and repository - OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
