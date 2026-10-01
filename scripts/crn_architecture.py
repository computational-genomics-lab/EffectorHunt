#!/usr/bin/env python3
"""Recount CRN architecture precision on P. sorghi (Supplementary Table S3) from
scratch, to settle which of three disagreeing sources is right.

    python3 scripts/crn_architecture.py [--orfs PATH] [--cpu 8]

For each CRN model at its shipped threshold (exactly as effectorhunt/hmm.py
builds it: CRN_nterm -T 57.5, PF20147 --cut_ga, CRN_128_sharp -E 1e-5 with
Z = the real database size) it runs hmmsearch over all P. sorghi ORFs, takes
the ORF hits, and scores each for CRN architecture with the patterns in
config/motifs.yaml. CRN_nterm is also swept over 20-57.5 bits, to compare with
the table in the models.yaml comment.

Harness: ORF hit counts at the shipped thresholds must be 14 / 23 / 30, the
numbers stated in the manuscript (section 3.6). Writes nothing; prints tables.
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parent.parent
DEF_ORFS = (Path(__import__("os").environ.get("EH_FINAL", Path.home() / "eh_final"))
            / "eh_psorp6/GCA_026184515.1_PsorP6_UCD_v1_genomic/all_orfs.faa")
MODELS = {  # name -> (file, hmmsearch threshold flags, expected ORF hits)
    "CRN_nterm": ("CRN_nterm.hmm", ["-T", "57.5", "--domT", "57.5"], 14),
    "CRN_PF20147": ("CRN_PF20147.hmm", ["--cut_ga"], 23),
    "CRN_128_sharp": ("pfam_128_CRN_model.hmm", ["-E", "1e-5", "--domE", "1e-3"], 30),
}
SWEEP = [20, 30, 40, 50, 57.5]


def motifs() -> dict:
    m = yaml.safe_load((REPO / "config/motifs.yaml").read_text())["motifs"]
    return {x["name"]: x for x in m}


def hits(model: Path, flags: list[str], orfs: Path, cpu: int) -> set[str]:
    with tempfile.NamedTemporaryFile(suffix=".tbl") as t:
        subprocess.run(["hmmsearch", "--noali", "-o", "/dev/null", "--tblout", t.name,
                        "--cpu", str(cpu), *flags, str(model), str(orfs)], check=True)
        return {l.split()[0] for l in open(t.name) if not l.startswith("#") and l.strip()}


def read_seqs(orfs: Path, want: set[str]) -> dict[str, str]:
    out, cur, buf = {}, None, []
    with open(orfs) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    out[cur] = "".join(buf)
                sid = line[1:].split()[0]
                cur, buf = (sid if sid in want else None), []
            elif cur is not None:
                buf.append(line.strip())
    if cur is not None:
        out[cur] = "".join(buf)
    return out


def find(m: dict, seq: str, after: int | None = None):
    pat = re.compile(m["pattern"])
    a = m.get("anchor", "anywhere")
    if a == "n_term":
        s, e = m.get("start", 0), m.get("end", 0) or len(seq)
        r = pat.search(seq[s:e])
        return (r.start() + s, r.end() + s) if r else None
    if a.startswith("after:"):
        if after is None:
            return None
        r = pat.search(seq[after: after + m.get("within", len(seq))])
        return (r.start() + after, r.end() + after) if r else None
    r = pat.search(seq)
    return (r.start(), r.end()) if r else None


def score(seq: str, M: dict) -> dict[str, bool]:
    lf = find(M["LFLAK"], seq)
    lfs = find(M["LFLAK_strict"], seq)
    hv = find(M["HVLVxxP"], seq)
    hvo = find(M["HVLVxxP_ordered"], seq, after=lf[1] if lf else None)
    return {"LFLAK+HVLVxxP (shipped)": bool(lf and hv),
            "LFLAK+HVLVxxP ordered": bool(lf and hvo),
            "LFLAK_strict+HVLVxxP": bool(lfs and hv),
            "LFLAK only": bool(lf), "HVLVxxP only": bool(hv)}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--orfs", default=str(DEF_ORFS))
    ap.add_argument("--cpu", type=int, default=8)
    a = ap.parse_args()
    orfs = Path(a.orfs)
    if not orfs.exists():
        sys.exit(f"!! {orfs} not found; pass --orfs")
    M = motifs()
    for need in ("LFLAK", "LFLAK_strict", "HVLVxxP", "HVLVxxP_ordered"):
        if need not in M:
            sys.exit(f"!! motif {need} not in config/motifs.yaml")

    runs = {}
    for name, (f, flags, exp) in MODELS.items():
        print(f"hmmsearch {name} {' '.join(flags)} ...", flush=True)
        runs[name] = (hits(REPO / "models" / f, flags, orfs, a.cpu), exp)
    for t in SWEEP[:-1]:
        print(f"hmmsearch CRN_nterm -T {t} ...", flush=True)
        runs[f"CRN_nterm@{t}"] = (hits(REPO / "models/CRN_nterm.hmm",
                                       ["-T", str(t), "--domT", str(t)], orfs, a.cpu), None)
    allids = set().union(*(h for h, _ in runs.values()))
    seqs = read_seqs(orfs, allids)
    arch = {i: score(seqs[i], M) for i in allids if i in seqs}

    bad = []
    cols = list(next(iter(arch.values())).keys()) if arch else []
    print(f"\n{'model':22s} {'ORF hits':>8s}  " + "  ".join(f"{c:>24s}" for c in cols))
    order = ["CRN_nterm", "CRN_PF20147", "CRN_128_sharp"] + [f"CRN_nterm@{t}" for t in SWEEP[:-1]]
    for name in order:
        h, exp = runs[name]
        cells = []
        for c in cols:
            k = sum(arch[i][c] for i in h if i in arch)
            cells.append(f"{k:>3d}/{len(h):<3d} ({100 * k / max(1, len(h)):3.0f}%)".rjust(24))
        flag = "" if exp is None or len(h) == exp else f"  !! expected {exp}"
        if flag:
            bad.append(f"{name}: {len(h)} ORF hits, manuscript says {exp}")
        print(f"{name:22s} {len(h):8d}  " + "  ".join(cells) + flag)

    n, p, s = (runs[k][0] for k in ("CRN_nterm", "CRN_PF20147", "CRN_128_sharp"))
    print(f"\nnesting: nterm in PF20147 {n <= p}; PF20147 in 128_sharp {p <= s}")
    print("\nsources to compare (shipped column):")
    print("  Table S3      nterm 6/14 (43%)   PF20147 6/23 (26%)   128_sharp 7/30 (23%)")
    print("  models.yaml   nterm 8/14 (57%) at 57.5; 11/26 at 20")
    print("  results TSV   nterm 12/24 (50%) at 20; PF20147 9/16 (56%); 128_sharp 11/24 (46%)")
    if bad:
        print("\n!! harness: " + "; ".join(bad))
        return 1
    print("\nharness: hit counts match the manuscript (14/23/30) - OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
