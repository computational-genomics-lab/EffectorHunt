#!/usr/bin/env python3
"""Turn one tool's own scores into a ROC curve on the 212-effector benchmark, after reproducing its calls.

Negatives are the 2,000 secreted background proteins only (decoys excluded, as in the paper).
Positives are the 212 curated RxLRs.

Each protein gets ONE rank value:
  tier      a FIXED call (--fixed, repeatable = tiers, highest first): a yes/no rule (EffectorHunt motif
            rules, effectR regex). Always called and ranked above every unfixed protein; inside a tier,
            proteins are ordered by the score below (tied where they have none; --tied-fixed ties them all).
  a number  the tool's score (--score-col; several are combined by max). A cell like "Y (0.873)" reads
            as 0.873. With --complement-col, a row with no number in --score-col uses 1 - that column
            (EffectorP 3.0 prints only a non-effector probability for non-effectors).
  -inf      no score reported (protein absent from the table, or "-"). One tied block at the end.
Tied blocks are drawn as straight lines, the standard ROC treatment of ties; the output marks them.

HARNESS (refuses to write a curve unless all pass):
  1. --pos / --bg ids are found (missing ids are allowed only with --allow-unscored)
  2. the shipped calls (--called) give exactly --expect-tp / --expect-bg
  3. fixed calls are a subset of the shipped calls, and the remaining shipped calls are a threshold
     on the score (a tie exactly at the cutoff is allowed and reported)

Input formats: a CSV/TSV with a header (--list-cols shows it), or HMMER --tblout (--hmmer-tblout:
id = column 1, score = full-sequence bit score, column 6).

Output TSV columns: threshold tp bg sensitivity bg_fpr segment   (segment = fixed | scored | unscored:
how the line from the previous point to this one was obtained).
Prints AUC (whole curve, ties as straight lines) and partial AUC up to 5% background, normalised to 0-1.

Examples (run in ~/eh_final/bench212):
  EffectorO:   --scores effectoro212.csv --id-col 2 --score-col 5 --called effectoro212.ids --expect-tp 189 --expect-bg 493
  EffectorP:   --scores effectorp212.tsv --score-col 2 --score-col 3 --complement-col 4 \\
               --called effectorp212.ids --expect-tp 185 --expect-bg 716
  EffectorHunt (WY swept, RxLR-family motif calls fixed):
               --scores wy212.tbl --hmmer-tblout --allow-unscored --fixed eh212_rxlr.ids \\
               --called eh212_rxlrwy.ids --expect-tp 155 --expect-bg 51
"""
import argparse
import csv
import re
import sys
from math import comb, inf

NUM = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")
PAUC_MAX = 0.05  # partial AUC up to 5% background false-positive rate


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


def read_tblout(path):
    S = {}
    with open(path) as fh:
        for l in fh:
            if l.startswith("#") or not l.strip():
                continue
            f = l.split()
            S[f[0]] = max(S.get(f[0], -inf), float(f[5]))
    return S


def col_index(header, c):
    if c.isdigit():
        return int(c) - 1
    if c not in header:
        sys.exit(f"column {c!r} not in header: {header}")
    return header.index(c)


def number(cell):
    m = NUM.findall(cell or "")
    return float(m[-1]) if m else None


def mcnemar_exact(b, c):
    n, k = b + c, min(b, c)
    return 1.0 if n == 0 else min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)


def auc_upto(pts, P, N, xmax=1.0):
    """Trapezoid area under (bg/N, tp/P) from x=0 to x=xmax; straight lines between points."""
    a = 0.0
    for (k0, f0), (k1, f1) in zip(pts, pts[1:]):
        x0, x1, y0, y1 = f0 / N, f1 / N, k0 / P, k1 / P
        if x0 >= xmax:
            break
        if x1 > xmax:                       # clip the last segment at xmax
            y1 = y0 + (y1 - y0) * (xmax - x0) / (x1 - x0)
            x1 = xmax
        a += (x1 - x0) * (y0 + y1) / 2
    return a


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scores", required=True)
    ap.add_argument("--hmmer-tblout", action="store_true", help="--scores is hmmsearch --tblout output")
    ap.add_argument("--id-col", default="1", help="name or 1-based index (default 1)")
    ap.add_argument("--score-col", action="append")
    ap.add_argument("--complement-col", help="rows with no number in --score-col use 1 - this column")
    ap.add_argument("--sep")
    ap.add_argument("--list-cols", action="store_true")
    ap.add_argument("--pos"), ap.add_argument("--bg"), ap.add_argument("--called")
    ap.add_argument("--fixed", action="append",
                    help="ids always called by a yes/no rule; repeat for tiers, highest first. Inside a tier, "
                         "proteins are ordered by the score (tied where they have none)")
    ap.add_argument("--tied-fixed", action="store_true", help="keep each fixed tier as one tied block instead")
    ap.add_argument("--allow-unscored", action="store_true", help="ids absent from --scores rank last")
    ap.add_argument("--expect-tp", type=int), ap.add_argument("--expect-bg", type=int)
    ap.add_argument("--eh", help="EffectorHunt call ids, for the paired test at matched background rate")
    ap.add_argument("--eh-bg", type=int, default=51, help="EffectorHunt background calls (default 51 of 2000)")
    ap.add_argument("--out", default="roc_curve.tsv")
    ap.add_argument("--scores-out", help="also write id, label, tier, score, rank per protein (for roc_bootstrap.py)")
    a = ap.parse_args()

    if a.hmmer_tblout:
        S = read_tblout(a.scores)
    else:
        header, rows = read_table(a.scores, a.sep)
        if a.list_cols or not a.score_col:
            print("columns:", " | ".join(f"{i + 1}:{h}" for i, h in enumerate(header)))
            print("first row:", rows[0] if rows else "(none)")
            return
        ic = col_index(header, a.id_col)
        sc = [col_index(header, c) for c in a.score_col]
        cc = col_index(header, a.complement_col) if a.complement_col else None
        need = max([ic] + sc + ([cc] if cc is not None else []))
        S, n_comp = {}, 0
        for r in rows:
            if len(r) <= need:
                continue
            vals = [v for v in (number(r[j]) for j in sc) if v is not None]
            if vals:
                v = max(vals)
            elif cc is not None and number(r[cc]) is not None:
                v, n_comp = 1 - number(r[cc]), n_comp + 1
            else:
                v = -inf
            S[norm(r[ic])] = v
        if cc is not None:
            print(f"complement column used for {n_comp} rows (score = 1 - {header[cc]})")

    for need in ("pos", "bg", "called", "expect_tp", "expect_bg"):
        if getattr(a, need) is None:
            sys.exit(f"--{need.replace('_', '-')} is required")
    pos, neg, called = read_ids(a.pos), read_ids(a.bg), read_ids(a.called)
    tiers = [read_ids(f) for f in (a.fixed or [])]          # highest tier first
    fixed = set().union(*tiers) if tiers else set()
    lab = pos | neg

    def tier_of(i):
        for n, t in enumerate(tiers):
            if i in t:
                return len(tiers) - n
        return 0

    # ---- harness ----
    miss = sorted(lab - set(S))
    if miss and not a.allow_unscored:
        sys.exit(f"HARNESS FAIL 1: {len(miss)} positive/background ids have no score, e.g. {miss[:5]}")
    T = {i: tier_of(i) for i in lab}
    print(f"positives {len(pos)}  background {len(neg)}  scored {sum(1 for i in lab if i in S)}  "
          f"fixed {len(fixed & lab)} in {len(tiers)} tier(s)  shipped calls {len(called & lab)}")
    for n, t in enumerate(tiers, 1):
        print(f"  tier {n}: {len(t & pos)} curated, {len(t & neg)} background")
    tp, fb = len(called & pos), len(called & neg)
    if (tp, fb) != (a.expect_tp, a.expect_bg):
        sys.exit(f"HARNESS FAIL 2: shipped calls give tp {tp}, bg {fb}; expected {a.expect_tp}, {a.expect_bg}")
    if fixed & lab - called:
        sys.exit(f"HARNESS FAIL 3: {len(fixed & lab - called)} fixed ids are not in the shipped calls")
    rest = (called & lab) - fixed
    if rest:
        lo_called = min(S.get(i, -inf) for i in rest)
        hi_uncalled = max((S.get(i, -inf) for i in lab - called), default=-inf)
        if lo_called < hi_uncalled or lo_called == -inf:
            sys.exit(f"HARNESS FAIL 3: calls are not a threshold on this score (lowest called {lo_called}, "
                     f"highest uncalled {hi_uncalled}); no curve")
        ties = sum(1 for i in lab - called if S.get(i, -inf) == lo_called)
        print(f"harness OK: shipped calls = fixed + score >= {lo_called:g}"
              + (f" ({ties} uncalled ids tied exactly at the cutoff)" if ties else ""))
    else:
        print("harness OK: shipped calls = fixed calls only")

    # ---- sweep: rank = (tier, score); one point per distinct rank, highest first ----
    P, N = len(pos), len(neg)

    def sweep(R):
        pts, best = [(0, 0, (inf, inf), "")], None
        for t in sorted(set(R.values()), reverse=True):
            k = sum(1 for i in pos if R[i] >= t)
            f = sum(1 for i in neg if R[i] >= t)
            seg = "scored" if abs(t[1]) != inf else ("fixed" if t[0] > 0 else "unscored")
            pts.append((k, f, t, seg))
            if f <= a.eh_bg and (best is None or k > best[0]):
                best = (k, f, t)
        if pts[-1][:2] != (P, N):
            sys.exit("internal error: curve does not end at (1,1)")
        xy = [(k, f) for k, f, _, _ in pts]
        return pts, best, auc_upto(xy, P, N), auc_upto(xy, P, N, PAUC_MAX) / PAUC_MAX

    within = bool(tiers) and not a.tied_fixed
    R = {i: (T[i], S.get(i, -inf) if (T[i] == 0 or within) else inf) for i in lab}
    pts, best, auc, pauc = sweep(R)
    if a.scores_out:   # the exact ranks the curve was swept on, one row per labelled protein
        order = {t: n for n, t in enumerate(sorted(set(R.values())))}
        with open(a.scores_out, "w") as fh:
            fh.write("id\tlabel\ttier\tscore\trank\n")
            for i in sorted(lab):
                fh.write(f"{i}\t{int(i in pos)}\t{R[i][0]}\t{R[i][1]:g}\t{order[R[i]]}\n")
        print(f"per-protein ranks -> {a.scores_out}")
    if tiers:   # report the other convention too, so the choice is visible
        R_alt = {i: (T[i], S.get(i, -inf) if (T[i] == 0 or not within) else inf) for i in lab}
        _, _, auc_alt, pauc_alt = sweep(R_alt)
    scored_share = sum((f1 - f0) for (_, f0, _, _), (_, f1, _, s) in zip(pts, pts[1:]) if s == "scored") / N

    def fmt(t):
        return f"{t[1]:g}" if not tiers else f"T{t[0]}:{t[1]:g}"

    with open(a.out, "w") as fh:
        fh.write("threshold\ttp\tbg\tsensitivity\tbg_fpr\tsegment\n")
        for k, f, t, sg in pts:
            fh.write(f"{fmt(t)}\t{k}\t{f}\t{k / P:.4f}\t{f / N:.4f}\t{sg}\n")
    print(f"curve: {len(pts)} points -> {a.out}")
    print(f"AUC {auc:.3f}   partial AUC to {PAUC_MAX:.0%} background (normalised) {pauc:.3f}   "
          f"share of background axis covered by real scores {scored_share:.0%}")
    if tiers:
        other = "fixed tiers tied" if within else "fixed tiers ordered by score"
        print(f"  (written: {'fixed tiers ordered by score' if within else 'fixed tiers tied'}; "
              f"with {other}: AUC {auc_alt:.3f}, pAUC {pauc_alt:.3f})")

    k, f, t = best
    print(f"\nAT EFFECTORHUNT'S BACKGROUND RATE (<= {a.eh_bg}/2000): {k}/{P} = {100 * k / P:.1f}% "
          f"(rank >= {fmt(t)}, {f} background calls)")
    if a.eh:
        eh = read_ids(a.eh) & pos
        other = {i for i in pos if R[i] >= t}
        b_, c_ = len(eh - other), len(other - eh)
        print(f"EffectorHunt {len(eh)}/{P}; only EffectorHunt {b_}, only this tool {c_}; "
              f"exact McNemar p = {mcnemar_exact(b_, c_):.3g}")


if __name__ == "__main__":
    main()
