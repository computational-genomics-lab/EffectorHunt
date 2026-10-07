#!/usr/bin/env python3
"""Sweep a comparator's own score into a ROC curve, but only after it reproduces the shipped calls.

Why: once a ROC-space figure is shown, the obvious reviewer question is "what is EffectorO's (or
EffectorP's) sensitivity at EffectorHunt's background rate?" This answers it from the score files
already on disk. Negatives are the 2,000 background proteins only (decoys excluded, as in the paper).

HARNESS (refuses to report anything unless all pass):
  1. every positive and background id has a score row
  2. the tool's shipped call set (--called) gives exactly --expect-tp / --expect-bg
  3. the shipped call set is a threshold on the chosen score column (called == score >= t);
     if not, that column is not the tool's decision score and no curve is drawn

Usage (on aryabhatt, in ~/eh_runs/bench212):
  python3 roc_curve_check.py --scores effectoro212.csv --score-col <prob column> \
      --pos pos212.ids --bg bg212.ids --called effectoro212.ids --expect-tp 189 --expect-bg 493 \
      [--eh <current EffectorHunt family-or-WY ids>] --out effectoro_roc.tsv
  python3 roc_curve_check.py --scores effectorp212.tsv --score-col "Cytoplasmic effector" \
      --score-col "Apoplastic effector" ... --called effectorp212.ids --expect-tp 185 --expect-bg 716
Run once with --list-cols to see the column names. Several --score-col values are combined by max;
a cell like "Y (0.873)" is read as 0.873; a cell with no number ("-") ranks below every number.
"""
import argparse
import csv
import re
import sys
from math import comb

NUM = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")


def norm(i):
    i = i.strip().lstrip(">").strip()
    return i.split()[0] if i else ""


def read_ids(path):
    """One id per line; a FASTA is accepted, in which case only header lines are read."""
    with open(path) as fh:
        lines = [l for l in fh if l.strip() and not l.startswith("#")]
    if any(l.startswith(">") for l in lines):
        lines = [l for l in lines if l.startswith(">")]
    return {norm(l) for l in lines} - {""}


def read_table(path, sep):
    with open(path, newline="") as fh:
        lines = [l for l in fh if l.strip()]
    if lines[0].startswith("#"):
        lines[0] = lines[0].lstrip("#").lstrip()
    lines = [l for l in lines if not l.startswith("#")]
    if sep is None:
        sep = "," if lines[0].count(",") > lines[0].count("\t") else "\t"
    rows = list(csv.reader(lines, delimiter=sep))
    return [h.strip() for h in rows[0]], rows[1:]


def col_index(header, c):
    if c.isdigit():
        return int(c) - 1
    if c not in header:
        sys.exit(f"column {c!r} not in header: {header}")
    return header.index(c)


def score(cell):
    m = NUM.findall(cell or "")
    return float(m[-1]) if m else float("-inf")


def mcnemar_exact(b, c):
    n, k = b + c, min(b, c)
    return 1.0 if n == 0 else min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scores", required=True)
    ap.add_argument("--id-col", default="1", help="name or 1-based index (default 1)")
    ap.add_argument("--score-col", action="append")
    ap.add_argument("--sep")
    ap.add_argument("--list-cols", action="store_true")
    ap.add_argument("--pos"), ap.add_argument("--bg"), ap.add_argument("--called")
    ap.add_argument("--expect-tp", type=int), ap.add_argument("--expect-bg", type=int)
    ap.add_argument("--eh", help="EffectorHunt call ids, for the paired test at matched background rate")
    ap.add_argument("--eh-bg", type=int, default=51, help="EffectorHunt background calls (default 51 of 2000)")
    ap.add_argument("--out", default="roc_curve.tsv")
    a = ap.parse_args()

    header, rows = read_table(a.scores, a.sep)
    if a.list_cols or not a.score_col:
        print("columns:", " | ".join(f"{i + 1}:{h}" for i, h in enumerate(header)))
        print("first row:", rows[0] if rows else "(none)")
        return
    for need in ("pos", "bg", "called", "expect_tp", "expect_bg"):
        if getattr(a, need) is None:
            sys.exit(f"--{need.replace('_', '-')} is required")

    ic = col_index(header, a.id_col)
    sc = [col_index(header, c) for c in a.score_col]
    S = {}
    for r in rows:
        if len(r) > max([ic] + sc):
            S[norm(r[ic])] = max(score(r[j]) for j in sc)
    pos, bg, called = read_ids(a.pos), read_ids(a.bg), read_ids(a.called)
    neg = bg
    print(f"positives {len(pos)}  background {len(neg)}  score rows {len(S)}  shipped calls {len(called)}")

    # ---- harness ----
    miss = sorted((pos | neg) - set(S))
    if miss:
        sys.exit(f"HARNESS FAIL 1: {len(miss)} positive/background ids have no score, e.g. {miss[:5]}")
    tp, fb = len(called & pos), len(called & neg)
    if (tp, fb) != (a.expect_tp, a.expect_bg):
        sys.exit(f"HARNESS FAIL 2: shipped calls give tp {tp}, bg {fb}; expected {a.expect_tp}, {a.expect_bg}")
    lab = pos | neg
    lo_called = min(S[i] for i in called & lab)
    hi_uncalled = max((S[i] for i in lab - called), default=float("-inf"))
    if lo_called < hi_uncalled:
        sys.exit(f"HARNESS FAIL 3: calls are not a threshold on this score (lowest called {lo_called}, "
                 f"highest uncalled {hi_uncalled}); no curve")
    print(f"harness OK: shipped calls = score >= {lo_called:g}; tp {tp}/212, bg {fb}/2000")

    # ---- sweep ----
    P, N = len(pos), len(neg)
    pts, best = [(0, 0, float("inf"))], None
    for t in sorted({S[i] for i in lab}, reverse=True):
        k = sum(1 for i in pos if S[i] >= t)
        f = sum(1 for i in neg if S[i] >= t)
        pts.append((k, f, t))
        if f <= a.eh_bg and (best is None or k > best[0]):
            best = (k, f, t)
    if pts[-1][:2] != (P, N):
        pts.append((P, N, float("-inf")))   # unscored tail: the tool reports no score below this point
    auc = sum((f1 - f0) / N * (k0 + k1) / (2 * P) for (k0, f0, _), (k1, f1, _) in zip(pts, pts[1:]))
    with open(a.out, "w") as fh:
        fh.write("threshold\ttp\tbg\tsensitivity\tbg_fpr\n")
        for k, f, t in pts:
            fh.write(f"{t:g}\t{k}\t{f}\t{k / P:.4f}\t{f / N:.4f}\n")
    print(f"curve: {len(pts)} points -> {a.out}; AUC (background negatives) {auc:.3f}"
          " (below the lowest score the tool reports, the curve is a straight line to (1,1))")

    k, f, t = best
    print(f"\nAT EFFECTORHUNT'S BACKGROUND RATE (<= {a.eh_bg}/2000): {k}/{P} = {100 * k / P:.1f}% "
          f"(score >= {t:g}, {f} background calls)")
    if a.eh:
        eh = read_ids(a.eh) & pos
        other = {i for i in pos if S[i] >= t}
        b_, c_ = len(eh - other), len(other - eh)
        print(f"EffectorHunt {len(eh)}/{P}; only EffectorHunt {b_}, only this tool {c_}; "
              f"exact McNemar p = {mcnemar_exact(b_, c_):.3g}")


if __name__ == "__main__":
    main()
