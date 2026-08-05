#!/usr/bin/env python3
"""Compare effector-prediction tools on identical inputs.

IMPORTANT — what can and cannot be measured
-------------------------------------------
With a positive-only set (curated effectors) you can measure SENSITIVITY and
nothing else. Accuracy, precision, F1 and false-positive rate all require true
negatives. A tool that predicts "effector" for every input scores 100%
sensitivity, so sensitivity alone cannot rank tools.

There is no gold-standard non-effector set for oomycetes. Two imperfect
negatives, reported separately rather than merged:

  decoys      composition-matched shuffles of the positives
              (scripts/shuffle_fasta.py). Tests whether a tool is responding to
              amino-acid composition. A tool scoring >0 here has a real problem;
              scoring 0 proves very little.

  background  real secreted proteins absent from every curated effector list.
              Weak labels - some are probably genuine uncharacterised effectors,
              so this OVERSTATES false positives. Treat as an upper bound.

Usage
-----
    python3 scripts/compare_tools.py \\
        --positives pos_ids.txt \\
        --decoys decoy_ids.txt \\
        --background bg_ids.txt \\
        --tool EffectorHunt:eh_results.tsv:effectorhunt \\
        --tool EffectorP:effectorp_out.tsv:effectorp \\
        --tool EffectorO:effectoro_out.csv:effectoro \\
        --tool effectR:effectr_ids.txt:idlist \\
        --runtime EffectorHunt=142 --runtime EffectorP=88

Each --tool is NAME:FILE:FORMAT. Formats: effectorhunt, effectorp, effectoro,
idlist.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

csv.field_size_limit(10_000_000)


def _p(path):
    """Expand ~ ourselves: bash does not expand it mid-word, so a path given as
    NAME:~/dir/file arrives here literally."""
    return Path(str(path)).expanduser()


def read_ids(path):
    return {l.strip().split()[0] for l in open(_p(path)) if l.strip()}


# ---------------------------------------------------------------- parsers
def parse_idlist(path):
    return read_ids(path)


# Which EffectorHunt classes count as a positive call. Set via --eh-classes.
EH_CLASSES = None       # None = any assigned class, including EFFECTOR


def parse_effectorhunt(path):
    """Positive = assigned to a counted class.

    By default ANY class counts, including EFFECTOR - which is EffectorP's
    verdict. That makes the whole-pipeline number, and comparing it against
    EffectorP alone is circular, because EffectorP is inside it.

    Use --eh-classes RXLR,RXLR_LIKE,RXLR_NOEER,WY,CRN to score only the
    independent class models.
    """
    out = set()
    with open(_p(path), newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            assigned = (row.get("assigned_classes") or "NA")
            if assigned == "NA":
                continue
            if EH_CLASSES is not None:
                got = {c.strip() for c in assigned.split(",") if c.strip()}
                if not (got & EH_CLASSES):
                    continue
            out.add(row.get("orf_id", "").split()[0])
    return out


def parse_effectorp(path):
    """EffectorP 3.0 tabular: positive unless the Non-effector column wins."""
    out = set()
    for line in open(_p(path)):
        s = line.strip()
        if not s or s.startswith(("#", "-", "=")) or s.lower().startswith(
                ("identifier", "number of", "total")):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 4:
            continue
        sid = f[0].strip().split()[0]
        cyto, apo = f[1].strip(), f[2].strip()
        if cyto.upper().startswith("Y") or apo.upper().startswith("Y"):
            out.add(sid)
    return out


def parse_effectoro(path):
    """EffectorO CSV: columns proteinID, prediction, probability, meaning."""
    out = set()
    with open(_p(path), newline="") as fh:
        for row in csv.DictReader(fh):
            pid = (row.get("proteinID") or "").strip()
            pred = (row.get("prediction") or "").strip()
            meaning = (row.get("meaning") or "").strip().lower()
            if not pid:
                continue
            if pred == "1" or "predicted_effector" == meaning:
                out.add(pid)
    return out


PARSERS = {"idlist": parse_idlist, "effectorhunt": parse_effectorhunt,
           "effectorp": parse_effectorp, "effectoro": parse_effectoro}


# ---------------------------------------------------------------- scoring
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--positives", required=True)
    ap.add_argument("--decoys")
    ap.add_argument("--background")
    ap.add_argument("--tool", action="append", required=True,
                    metavar="NAME:FILE:FORMAT")
    ap.add_argument("--runtime", action="append", default=[], metavar="NAME=SECONDS")
    ap.add_argument("--eh-classes", default=None, metavar="A,B,C",
                    help="restrict EffectorHunt positives to these classes. "
                         "Default counts every class INCLUDING EFFECTOR, which "
                         "is EffectorP's verdict - so the default number is not "
                         "independent of EffectorP. For an independent "
                         "comparison use: "
                         "--eh-classes RXLR,RXLR_LIKE,RXLR_NOEER,WY,WY_STRICT,CRN")
    a = ap.parse_args()

    global EH_CLASSES
    if a.eh_classes:
        EH_CLASSES = {c.strip() for c in a.eh_classes.split(",") if c.strip()}
        print(f"EffectorHunt scored on classes: {', '.join(sorted(EH_CLASSES))}")

    pos = read_ids(a.positives)
    dec = read_ids(a.decoys) if a.decoys else set()
    bg = read_ids(a.background) if a.background else set()
    times = {}
    for r in a.runtime:
        if "=" in r:
            k, v = r.split("=", 1)
            times[k] = v

    print(f"positives: {len(pos):,}   decoys: {len(dec):,}   background: {len(bg):,}")
    if not dec and not bg:
        print("\n!! No negative set supplied. Only SENSITIVITY is computable —\n"
              "   accuracy, precision and FPR are meaningless without negatives.\n")

    rows = []
    calls = {}
    for spec in a.tool:
        try:
            name, path, fmt = spec.split(":", 2)
        except ValueError:
            raise SystemExit(f"--tool must be NAME:FILE:FORMAT (got {spec!r})")
        if fmt not in PARSERS:
            raise SystemExit(f"unknown format {fmt!r}; use one of {list(PARSERS)}")
        if not Path(path).exists():
            print(f"  !! {name}: file not found, skipping ({path})", file=sys.stderr)
            continue
        called = PARSERS[fmt](Path(path))
        calls[name] = called

        tp = len(called & pos)
        fn = len(pos - called)
        sens = 100.0 * tp / max(1, len(pos))
        fp_d = len(called & dec)
        fp_b = len(called & bg)
        rows.append({
            "name": name, "tp": tp, "fn": fn, "sens": sens,
            "fp_d": fp_d, "fpr_d": 100.0 * fp_d / max(1, len(dec)) if dec else None,
            "fp_b": fp_b, "fpr_b": 100.0 * fp_b / max(1, len(bg)) if bg else None,
            "time": times.get(name, "-"),
        })

    # Width follows the longest tool name. A fixed 16 silently ran the name
    # into the next column whenever it was longer, producing rows like
    # "EffectorHunt_genomescale       66%     85    44   0 (0.0%)55 (2.8%)".
    w = max(16, max((len(r["name"]) for r in rows), default=16) + 2)
    print(f"\n{'tool':<{w}}{'sens':>7}{'TP':>7}{'FN':>6}"
          f"{'decoy FP':>13}{'bg FP':>13}{'runtime s':>12}")
    print("-" * (w + 58))
    for r in sorted(rows, key=lambda x: -x["sens"]):
        d = f"{r['fp_d']} ({r['fpr_d']:.1f}%)" if r["fpr_d"] is not None else "-"
        b = f"{r['fp_b']} ({r['fpr_b']:.1f}%)" if r["fpr_b"] is not None else "-"
        print(f"{r['name']:<{w}}{r['sens']:>6.0f}%{r['tp']:>7}{r['fn']:>6}"
              f"{d:>13}{b:>13}{str(r['time']):>12}")

    # ---- complementarity -------------------------------------------------
    names = list(calls)
    if len(names) > 1:
        print("\n--- pairwise: positives found by A but not B ---")
        for i in names:
            for j in names:
                if i == j:
                    continue
                only = len((calls[i] & pos) - calls[j])
                if only:
                    print(f"  {i} not {j}: {only}")
        allc = set().union(*(calls[n] & pos for n in names))
        print(f"\nunion of all tools: {len(allc)}/{len(pos)} "
              f"= {100*len(allc)/max(1,len(pos)):.0f}%")
        missed = pos - allc
        print(f"missed by every tool: {len(missed)}")
        if missed and len(missed) <= 30:
            print("  " + " ".join(sorted(missed)))

    print("\nReminder: sensitivity alone cannot rank tools. Read it together\n"
          "with the false-positive columns, and treat 'bg FP' as an upper bound.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
