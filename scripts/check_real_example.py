#!/usr/bin/env python3
"""Check the real P. sojae example region against its expected output.

    python3 scripts/check_real_example.py            # check
    python3 scripts/check_real_example.py --write    # regenerate the expectations

This is the realistic companion to the synthetic self-test. It needs only
EMBOSS getorf, HMMER hmmsearch and the models shipped in this repository --
no SignalP, no TMHMM, no EffectorP -- so it runs anywhere and its answers are
exact rather than installation-dependent.

What it proves: the committed region is the one the expectations were computed
from (md5), ORF calling on it is reproducible, and every shipped HMM finds
exactly the sequences it found when the example was created. The P. sojae
region holds a pair of curated CRN loci, so the CRN models hit and the RxLR
and WY models correctly do not.

Regenerate with --write only after deliberately changing a model or a getorf
parameter. Never to silence a failure: a change here means class membership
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

REPO = Path(__file__).resolve().parent.parent
REGION = REPO / "data" / "testdata" / "real" / "psojae_region.fna"
EXPECTED = REPO / "data" / "testdata" / "real" / "expected_real.json"
MODELS = REPO / "models"

# model -> hmmsearch threshold flags. Pfam models carry a GA line and the
# pipeline honours it (config.use_ga_when_available); the repository's own
# models have none, so they use the pipeline's default E-value cutoffs.
THRESHOLDS = {
    "CRN_PF20147":        ["--cut_ga"],
    "RxLR_PF16810":       ["--cut_ga"],
    "WYL_PF18488":        ["--cut_ga"],
    "128_CRN_model":      ["-E", "1e-5", "--domE", "1e-3"],
    "pfam_128_CRN_model": ["-E", "1e-5", "--domE", "1e-3"],
    "CRN_nterm":          ["-E", "1e-5", "--domE", "1e-3"],
    "WY_domain":          ["-E", "1e-5", "--domE", "1e-3"],
}

GETORF = {"minsize": 90, "find": 1, "table": 0}


def need(tool: str) -> str:
    p = shutil.which(tool)
    if not p:
        sys.exit(f"!! {tool} not found on PATH. This check needs EMBOSS "
                 f"(getorf) and HMMER (hmmsearch) only.")
    return p


def region_sequence() -> str:
    return "".join(l.strip() for l in REGION.read_text().splitlines()
                   if not l.startswith(">"))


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


def hmm_hits(model: str, faa: Path, workdir: Path) -> set[str]:
    hmm = MODELS / f"{model}.hmm"
    if not hmm.exists():
        sys.exit(f"!! missing model: {hmm}")
    dom = workdir / f"{model}.domtbl"
    subprocess.run([need("hmmsearch"), *THRESHOLDS[model], "--domtblout",
                    str(dom), "-o", "/dev/null", str(hmm), str(faa)],
                   check=True)
    return {l.split()[0] for l in dom.read_text().splitlines()
            if not l.startswith("#") and l.strip()}


def measure(workdir: Path):
    faa = call_orfs(workdir)
    coords = orf_coords(faa)
    hits = {m: hmm_hits(m, faa, workdir) for m in THRESHOLDS}
    return coords, hits


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--write", action="store_true",
                    help="regenerate expected_real.json from this run")
    a = ap.parse_args()

    if not REGION.exists():
        sys.exit(f"!! no region file at {REGION}\n"
                 f"   regenerate it with data/testdata/make_real_example.py")

    seq = region_sequence()
    md5 = hashlib.md5(seq.encode()).hexdigest()

    with tempfile.TemporaryDirectory() as td:
        coords, hits = measure(Path(td))

    crn_models = [m for m in THRESHOLDS if "CRN" in m]
    crn_sets = [hits[m] for m in crn_models]
    agree = all(s == crn_sets[0] for s in crn_sets)

    if a.write:
        exp = json.loads(EXPECTED.read_text()) if EXPECTED.exists() else {}
        exp.setdefault("input", {})
        exp["input"]["region_md5"] = md5
        exp["input"]["region_length"] = len(seq)
        exp["getorf"] = {**GETORF, "n_orfs": len(coords)}
        exp.setdefault("hard", {})
        exp["hard"]["hmm_hits"] = {
            m: {"threshold": " ".join(THRESHOLDS[m]), "n_orfs": len(hits[m])}
            for m in THRESHOLDS}
        exp["hard"]["all_crn_models_agree_on_the_same_orfs"] = agree
        exp["hard"]["crn_positive_orfs"] = {
            i: coords[i] for i in sorted(crn_sets[0], key=lambda x: min(coords[x]))}
        EXPECTED.write_text(json.dumps(exp, indent=1) + "\n")
        print(f"wrote {EXPECTED.relative_to(REPO)}")
        return 0

    if not EXPECTED.exists():
        sys.exit(f"!! no expectations at {EXPECTED}; create them with --write")
    exp = json.loads(EXPECTED.read_text())

    fails: list[str] = []
    def check(ok: bool, label: str, got, want):
        print(f"  {'PASS' if ok else 'FAIL'}  {label}: {got}"
              + ("" if ok else f"  (expected {want})"))
        if not ok:
            fails.append(label)

    print(f"real example: {REGION.relative_to(REPO)}")
    check(md5 == exp["input"]["region_md5"], "region md5", md5[:12],
          exp["input"]["region_md5"][:12])
    check(len(seq) == exp["input"]["region_length"], "region length",
          f"{len(seq):,} bp", f"{exp['input']['region_length']:,} bp")
    check(len(coords) == exp["getorf"]["n_orfs"], "ORFs from getorf",
          len(coords), exp["getorf"]["n_orfs"])
    for m in sorted(THRESHOLDS):
        want = exp["hard"]["hmm_hits"][m]["n_orfs"]
        check(len(hits[m]) == want, f"{m} ORFs hit", len(hits[m]), want)
    check(agree == exp["hard"]["all_crn_models_agree_on_the_same_orfs"],
          "all CRN models agree on one ORF set", agree,
          exp["hard"]["all_crn_models_agree_on_the_same_orfs"])
    want_ids = set(exp["hard"]["crn_positive_orfs"])
    check(crn_sets[0] == want_ids, "CRN-positive ORF identities",
          f"{len(crn_sets[0])} ORFs",
          f"the {len(want_ids)} recorded ones")

    soft = exp.get("soft", {})
    if soft.get("_status", "").startswith("NOT YET"):
        print("\n  note: the SignalP/TMHMM/EffectorP expectations are not "
              "measured yet;\n        this check covers the licence-free half "
              "of the pipeline only.")

    print()
    if fails:
        print(f"REAL EXAMPLE FAILED ({len(fails)} check(s)): {', '.join(fails)}")
        return 1
    print("REAL EXAMPLE PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
