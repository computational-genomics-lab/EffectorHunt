#!/usr/bin/env python3
"""Check the real P. sojae example region against its expected output.

    python3 scripts/check_real_example.py            # check
    python3 scripts/check_real_example.py --write    # regenerate the expectations

This is the realistic companion to the synthetic self-test. It needs only
EMBOSS getorf, HMMER hmmsearch and the models shipped in this repository --
no SignalP, no TMHMM, no EffectorP -- so it runs anywhere and its answers are
exact rather than installation-dependent.

Thresholds are READ FROM config/models.yaml, not hard-coded here, and the
precedence (explicit bit score > GA > E-value) mirrors
effectorhunt.hmm.threshold_flags. That matters: an earlier version of this
script inferred thresholds from the GA lines in the .hmm files and so used
--cut_ga for RXLR_PF16810 where the pipeline uses score>=12.5, and an E-value
for CRN_nterm where the pipeline uses score>=57.5. The hit counts happened to
agree, which is exactly the trap -- a check that agrees by luck stops agreeing
the moment a threshold is tuned, and reports the pipeline as unchanged while
its class membership moves.

What it proves: the committed region is the one the expectations were computed
from (md5), ORF calling on it is reproducible, and every model in the registry
finds exactly the sequences it found when the example was created. The region
holds a pair of curated CRN loci, so the CRN models hit and RxLR and WY do not.

Regenerate with --write only after deliberately changing a model or a
threshold. Never to silence a failure: a change here means class membership
moved, which is a result that belongs in the changelog.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parent.parent
REGION = REPO / "data" / "testdata" / "real" / "psojae_region.fna"
EXPECTED = REPO / "data" / "testdata" / "real" / "expected_real.json"
REGISTRY = REPO / "config" / "models.yaml"

GETORF = {"minsize": 90, "find": 1, "table": 0}
# effectorhunt.config.Params defaults, used when a model entry omits them
FALLBACK_EVALUE, FALLBACK_DOM_EVALUE = 1e-5, 1e-3


def need(tool: str) -> str:
    p = shutil.which(tool)
    if not p:
        sys.exit(f"!! {tool} not found on PATH. This check needs EMBOSS "
                 f"(getorf) and HMMER (hmmsearch) only.")
    return p


def load_registry(path: Path) -> list[dict]:
    """Every model entry in the registry, whatever the nesting."""
    specs: list[dict] = []

    def walk(node):
        if isinstance(node, dict):
            if "name" in node and "path" in node:
                specs.append(node)
            for v in node.values():
                walk(v)
        elif isinstance(node, list):
            for v in node:
                walk(v)

    walk(yaml.safe_load(path.read_text()))
    for s in specs:
        s["_hmm"] = (path.parent / s["path"]).resolve()
    specs.sort(key=lambda s: s["name"])
    return specs


def has_ga(hmm: Path) -> bool:
    with open(hmm) as fh:
        for line in fh:
            if line.startswith("GA "):
                return True
            if line.startswith("HMM "):
                return False
    return False


def threshold_flags(spec: dict) -> tuple[list[str], str]:
    """Mirror of effectorhunt.hmm.threshold_flags: score > GA > E-value."""
    score = spec.get("min_score")
    if score is not None:
        dscore = spec.get("dom_score", score)
        return ["-T", str(score), "--domT", str(dscore)], f"score>={score}"
    if has_ga(spec["_hmm"]):
        return ["--cut_ga"], "GA"
    ev = spec.get("evalue") or FALLBACK_EVALUE
    dev = spec.get("dom_evalue") or FALLBACK_DOM_EVALUE
    return ["-E", str(ev), "--domE", str(dev)], f"E<={ev}"


def call_orfs(workdir: Path) -> Path:
    out = workdir / "orfs.faa"
    subprocess.run([need("getorf"), "-sequence", str(REGION), "-outseq",
                    str(out), "-minsize", str(GETORF["minsize"]),
                    "-find", str(GETORF["find"]), "-table",
                    str(GETORF["table"]), "-auto"], check=True)
    return out


def orf_coords(faa: Path) -> dict[str, list[int]]:
    out = {}
    for line in faa.read_text().splitlines():
        if line.startswith(">"):
            m = re.match(r">(\S+)\s+\[(\d+)\s*-\s*(\d+)\]", line)
            if m:
                out[m.group(1)] = [int(m.group(2)), int(m.group(3))]
    return out


def measure(workdir: Path, specs: list[dict]):
    faa = call_orfs(workdir)
    coords = orf_coords(faa)
    hits, cutoffs = {}, {}
    for s in specs:
        if not s["_hmm"].exists():
            sys.exit(f"!! registry names a missing model: {s['_hmm']}")
        flags, desc = threshold_flags(s)
        cutoffs[s["name"]] = desc
        dom = workdir / f"{s['name']}.domtbl"
        subprocess.run([need("hmmsearch"), *flags, "--domtblout", str(dom),
                        "-o", "/dev/null", str(s["_hmm"]), str(faa)], check=True)
        hits[s["name"]] = {l.split()[0] for l in dom.read_text().splitlines()
                           if not l.startswith("#") and l.strip()}
    return coords, hits, cutoffs


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--write", action="store_true",
                    help="regenerate expected_real.json from this run")
    ap.add_argument("--models", type=Path, default=REGISTRY,
                    help="model registry to read (default config/models.yaml)")
    a = ap.parse_args()

    if not REGION.exists():
        sys.exit(f"!! no region file at {REGION}\n"
                 f"   regenerate it with data/testdata/make_real_example.py")

    specs = load_registry(a.models)
    seq = "".join(l.strip() for l in REGION.read_text().splitlines()
                  if not l.startswith(">"))
    md5 = hashlib.md5(seq.encode()).hexdigest()

    with tempfile.TemporaryDirectory() as td:
        coords, hits, cutoffs = measure(Path(td), specs)

    crn = sorted(n for n in hits if n.startswith("CRN") and not n.endswith("_strict"))
    crn_agree = len({frozenset(hits[n]) for n in crn}) == 1 if crn else False

    if a.write:
        exp = json.loads(EXPECTED.read_text()) if EXPECTED.exists() else {}
        exp.setdefault("input", {})
        exp["input"]["region_md5"] = md5
        exp["input"]["region_length"] = len(seq)
        exp["getorf"] = {**GETORF, "n_orfs": len(coords)}
        exp.setdefault("hard", {})
        exp["hard"]["registry"] = str(a.models.relative_to(REPO))
        exp["hard"]["hmm_hits"] = {n: {"threshold": cutoffs[n],
                                       "n_orfs": len(hits[n])}
                                   for n in sorted(hits)}
        exp["hard"]["all_crn_models_agree_on_the_same_orfs"] = crn_agree
        ref = sorted(hits[crn[0]], key=lambda x: min(coords[x])) if crn else []
        exp["hard"]["crn_positive_orfs"] = {i: coords[i] for i in ref}
        EXPECTED.write_text(json.dumps(exp, indent=1) + "\n")
        print(f"wrote {EXPECTED.relative_to(REPO)}")
        return 0

    if not EXPECTED.exists():
        sys.exit(f"!! no expectations at {EXPECTED}; create them with --write")
    exp = json.loads(EXPECTED.read_text())
    want = exp["hard"]["hmm_hits"]

    fails: list[str] = []

    def check(ok: bool, label: str, got, expect):
        print(f"  {'PASS' if ok else 'FAIL'}  {label}: {got}"
              + ("" if ok else f"  (expected {expect})"))
        if not ok:
            fails.append(label)

    print(f"real example: {REGION.relative_to(REPO)}")
    print(f"registry:     {a.models.relative_to(REPO)}  ({len(specs)} models)")
    check(md5 == exp["input"]["region_md5"], "region md5", md5[:12],
          exp["input"]["region_md5"][:12])
    check(len(seq) == exp["input"]["region_length"], "region length",
          f"{len(seq):,} bp", f"{exp['input']['region_length']:,} bp")
    check(len(coords) == exp["getorf"]["n_orfs"], "ORFs from getorf",
          len(coords), exp["getorf"]["n_orfs"])
    check(set(hits) == set(want), "registry model set",
          f"{len(hits)} models", f"{len(want)}: {', '.join(sorted(want))}")
    for n in sorted(set(hits) & set(want)):
        check(cutoffs[n] == want[n]["threshold"], f"{n} threshold",
              cutoffs[n], want[n]["threshold"])
        check(len(hits[n]) == want[n]["n_orfs"], f"{n} ORFs hit",
              len(hits[n]), want[n]["n_orfs"])
    check(crn_agree == exp["hard"]["all_crn_models_agree_on_the_same_orfs"],
          "all CRN models agree on one ORF set", crn_agree,
          exp["hard"]["all_crn_models_agree_on_the_same_orfs"])
    want_ids = set(exp["hard"]["crn_positive_orfs"])
    got_ids = hits[crn[0]] if crn else set()
    check(got_ids == want_ids, "CRN-positive ORF identities",
          f"{len(got_ids)} ORFs", f"the {len(want_ids)} recorded ones")

    soft = exp.get("soft", {})
    if soft.get("measured_on"):
        print(f"\n  soft reference (needs SignalP/TMHMM/EffectorP, not checked "
              f"here):\n    {soft.get('summary', '')}")

    print()
    if fails:
        print(f"REAL EXAMPLE FAILED ({len(fails)} check(s)): {', '.join(fails)}")
        return 1
    print("REAL EXAMPLE PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
