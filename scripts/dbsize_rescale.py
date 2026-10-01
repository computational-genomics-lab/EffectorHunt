#!/usr/bin/env python3
"""Class sensitivity against database size (section 3.4, Fig. 3c, Fig. S1) with
the retrained WY model, and the HaRxL19 tier-1 miss.

    python3 scripts/dbsize_rescale.py

The 89% / 80% / 66% figures were measured with the pre-retrain WY model and
were not recomputed after it (recompute_after_wy.py has no database-size block).
HMMER's sequence E-value is P-value x Z, so one search at -Z 1 gives the exact
E-value at any database size N. Nothing is written.

Harness, in order - every later number is conditional on the earlier ones:
  1. at N = 4,332, RxLR family u WY reproduces Table 2: old model 159/212, new 155/212
  2. with the shipped model, RxLR family u WY (the Table 2 definition) gives the
     manuscript's 111 / 102 / 89 of 129 at N = 129 / 3,419 / 1,882,961.
The earlier 89/80/66 came from a configuration no longer in the code: the
pre-retrain model gives 112/105/89 under the same definition (old column).
"""
from __future__ import annotations

import glob
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HOME = Path.home()
REPO = Path(__file__).resolve().parent.parent
TRUTH = REPO / "data/benchmark/positives212.faa"
FAMILY = REPO / "data/benchmark/predictions/eh212_rxlr.ids"
OLD_WY = REPO / "data/superseded/WY_domain_pre_retrain.hmm"
NEW_WY = REPO / "models/WY_domain.hmm"
PF = REPO / "models/RxLR_PF16810.hmm"
OLD_CALLS_REV = "bff37cc:data/benchmark/predictions/eh212_rxlrwy.ids"
SIZES = [129, 3419, 1882961]
WANT = {129: 111, 3419: 102, 1882961: 89}          # 86 / 79 / 69 % of 129 (manuscript 3.4)
SEQ_E, DOM_E, PF_BITS, PF_GA = 1e-5, 1e-3, 12.5, 26.9


def die(m):
    print("!!", m)
    sys.exit(1)


def fasta(p):
    d, k = {}, None
    for line in open(p):
        line = line.strip()
        if line.startswith(">"):
            k = line[1:].split()[0]
            d[k] = []
        elif k:
            d[k].append(line)
    return {k: "".join(v) for k, v in d.items()}


def ids_text(t):
    return {l.split()[0].lstrip(">") for l in t.splitlines() if l.strip() and not l.startswith("#")}


def search(hmm, db):
    """{target: (seq P-value, bit score, best domain P-value)} for every target."""
    with tempfile.TemporaryDirectory() as t:
        tb, dt = os.path.join(t, "t"), os.path.join(t, "d")
        subprocess.run(["hmmsearch", "--max", "-Z", "1", "--domZ", "1", "-E", "1e6", "--domE", "1e6",
                        "--noali", "-o", os.devnull, "--tblout", tb, "--domtblout", dt,
                        str(hmm), str(db)], check=True)
        r = {}
        for l in open(tb):
            if l[0] != "#":
                f = l.split()
                r[f[0]] = [float(f[4]), float(f[5]), 1.0]
        for l in open(dt):
            if l[0] != "#":
                f = l.split()
                if f[0] in r:
                    r[f[0]][2] = min(r[f[0]][2], float(f[12]))
    return r


def wy_at(r, n, dom):
    return {t for t, (p, s, d) in r.items() if p * n <= SEQ_E and (not dom or d * n <= DOM_E)}


def main():
    for p in (TRUTH, FAMILY, OLD_WY, NEW_WY, PF):
        if not p.exists():
            die(f"missing {p}")
    seqs = fasta(TRUTH)
    truth = set(seqs)
    hpa = {i for i in truth if not i.startswith("PvRXLR")}
    if (len(truth), len(hpa)) != (212, 129):
        die(f"truth {len(truth)} / Hpa {len(hpa)}; expected 212 / 129")
    fam = ids_text(FAMILY.read_text()) & truth
    old_calls = ids_text(subprocess.run(["git", "-C", str(REPO), "show", OLD_CALLS_REV],
                                        capture_output=True, text=True, check=True).stdout) & truth
    print(f"RxLR family calls: {len(fam)}/212; pre-retrain family u WY calls (bff37cc): {len(old_calls)}/212")

    R = {"old": search(OLD_WY, TRUTH), "new": search(NEW_WY, TRUTH)}
    pf = search(PF, TRUTH)

    # ---- harness 1: Table 2 at N = 4,332
    mode = None
    for dom in (False, True):
        o = fam | wy_at(R["old"], 4332, dom)
        n = fam | wy_at(R["new"], 4332, dom)
        print(f"harness 1 (domain E required={dom}): old {len(o)}/212 (want 159), new {len(n)}/212 (want 155)"
              + ("   old set identical to bff37cc" if o == old_calls else ""))
        if len(o) == 159 and len(n) == 155 and mode is None:
            mode = dom
    if mode is None:
        die("Table 2 not reproduced at N = 4,332 - paste this output")
    print(f"harness 1 OK (domain E required = {mode})\n")

    # ---- harness 2: which definition gave 89 / 80 / 66 with the old model?
    pf_bits = {t for t, (p, s, d) in pf.items() if s >= PF_BITS}
    pf_ga = {t for t, (p, s, d) in pf.items() if s >= PF_GA}
    defs = {
        "WY only": lambda k, n: wy_at(R[k], n, mode),
        "PF16810 12.5 bits u WY": lambda k, n: pf_bits | wy_at(R[k], n, mode),
        "PF16810 E<=1e-5 u WY": lambda k, n: {t for t, (p, s, d) in pf.items() if p * n <= SEQ_E}
                                            | wy_at(R[k], n, mode),
        "PF16810 GA u WY": lambda k, n: pf_ga | wy_at(R[k], n, mode),
        "RxLR family u WY": lambda k, n: fam | wy_at(R[k], n, mode),
    }
    print(f"{'definition (129 H. arabidopsidis)':<28}" + "".join(f"{'N=' + format(n, ','):>22}" for n in SIZES)
          + "   shipped model matches 3.4?")
    hits = []
    for name, f in defs.items():
        cells, ok = [], True
        for n in SIZES:
            o, w = len(f("old", n) & hpa), len(f("new", n) & hpa)
            ok &= w == WANT[n]
            cells.append(f"{o:>4} -> {w:<4}({100 * o / 129:3.0f}->{100 * w / 129:3.0f}%)")
        hits += [name] if ok else []
        print(f"{name:<28}" + "".join(f"{c:>22}" for c in cells) + ("   YES" if ok else ""))
    print("cells: old model count -> retrained model count (percent of 129)")
    if len(hits) == 1:
        f = defs[hits[0]]
        new = [round(100 * len(f("new", n) & hpa) / 129) for n in SIZES]
        print(f"\nharness 2 OK: '{hits[0]}' reproduces section 3.4: {new[0]}% / {new[1]}% / {new[2]}%")
    elif not hits:
        print("\n!! harness 2: section 3.4 not reproduced - paste this output")
    else:
        print(f"\n!! harness 2: several definitions reproduce 3.4: {hits} - paste this output")

    # ---- HaRxL19
    k = "HaRxL19"
    print(f"\n==== {k} (the one tier-1 effector missed) ====")
    if k not in seqs:
        c = [i for i in seqs if i.lower().startswith("harxl19")]
        print("exact ID not found; candidates:", c)
        if len(c) != 1:
            return 0
        k = c[0]
    s = seqs[k]
    print(f"length {len(s)} aa; first 80: {s[:80]}")
    print(f"in RxLR family calls: {k in fam};  in pre-retrain calls: {k in old_calls}")
    print("R.LR starts:", [m.start() + 1 for m in re.finditer(r"(?=R.LR)", s)],
          "  [ED][ED][KR] starts:", [m.start() + 1 for m in re.finditer(r"(?=[ED][ED][KR])", s)][:8])
    for lab, r in (("PF16810", pf), ("WY old", R["old"]), ("WY new", R["new"])):
        if k in r:
            p, sc, d = r[k]
            print(f"{lab:<8} bit {sc:6.1f}   E at 4,332 = {p * 4332:.2e}")
        else:
            print(f"{lab:<8} no score")
    sp = glob.glob(str(Path(os.environ.get("EH_FINAL", HOME / "eh_final")) / "bench212_out/*/calls_signalp.tsv"))
    for f in sp[:1]:
        for line in open(f):
            if line.split("\t")[0] == k or line.startswith(k + "\t"):
                print("SignalP call (benchmark run):", line.strip())
    return 0


if __name__ == "__main__":
    sys.exit(main())
