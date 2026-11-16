#!/usr/bin/env python3
"""Paired, stratified bootstrap of AUC and partial AUC (to 5% background) on the 212-effector benchmark.

Input: one per-protein rank file per tool, written by roc_curve_check.py --scores-out
       (columns: id label tier score rank; label 1 = curated RxLR, 0 = background).
Every replicate resamples the 212 positives and the 2,000 background proteins separately, with
replacement, and applies the SAME resample to every tool, so differences between tools are paired.
AUC and pAUC are computed exactly as roc_curve_check.py does (trapezoids, ties as straight lines,
pAUC clipped at 5% background and divided by 0.05).

HARNESS: on the original sample every tool must reproduce its row of auc_table.tsv (--check) to the
4 decimals stored there, and all files must hold the same proteins with the same labels. Otherwise
nothing is written. The first tool is the reference: differences are first tool minus each other.
"""
import argparse
import csv
import sys

import numpy as np

PAUC_MAX = 0.05


def load(path):
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return {r["id"]: (int(r["label"]), int(r["rank"])) for r in rows}


def curve_metrics(inv, nu, w_pos, w_neg, pos_mask):
    tp = np.bincount(inv, weights=w_pos * pos_mask, minlength=nu)[::-1].cumsum()
    fp = np.bincount(inv, weights=w_neg * ~pos_mask, minlength=nu)[::-1].cumsum()
    P, N = tp[-1], fp[-1]
    x = np.concatenate(([0.0], fp / N)); y = np.concatenate(([0.0], tp / P))
    auc = float(np.sum((x[1:] - x[:-1]) * (y[1:] + y[:-1]) / 2))
    k = int(np.searchsorted(x, PAUC_MAX, side="right"))
    part = float(np.sum((x[1:k] - x[:k - 1]) * (y[1:k] + y[:k - 1]) / 2))
    if k < len(x):
        x0, x1, y0, y1 = x[k - 1], x[k], y[k - 1], y[k]
        yc = y0 + (y1 - y0) * (PAUC_MAX - x0) / (x1 - x0)
        part += (PAUC_MAX - x0) * (y0 + yc) / 2
    return auc, part / PAUC_MAX


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tools", nargs="+", help='"Name=path" (first = reference)')
    ap.add_argument("--check", required=True, help="auc_table.tsv with the point estimates to reproduce")
    ap.add_argument("--reps", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=20261113)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    names, data = [], []
    for t in a.tools:
        n, p = t.split("=", 1)
        names.append(n); data.append(load(p))
    ids = sorted(data[0])
    for n, d in zip(names, data):
        if sorted(d) != ids or any(d[i][0] != data[0][i][0] for i in ids):
            sys.exit(f"HARNESS FAIL: {n} does not hold the same proteins/labels as {names[0]}")
    pos_mask = np.array([data[0][i][0] == 1 for i in ids])
    P, N = int(pos_mask.sum()), int((~pos_mask).sum())
    print(f"proteins {len(ids)}: {P} positives, {N} background; tools: {', '.join(names)}")

    prep = []
    for d in data:
        u, inv = np.unique(np.array([d[i][1] for i in ids]), return_inverse=True)
        prep.append((inv, len(u)))

    with open(a.check) as fh:
        stored = {r["tool"]: r for r in csv.DictReader(fh, delimiter="\t")}
    ones = np.ones(len(ids))
    point = []
    for n, (inv, nu) in zip(names, prep):
        auc, pauc = curve_metrics(inv, nu, ones, ones, pos_mask)
        s = stored.get(n)
        if s is None:
            sys.exit(f"HARNESS FAIL: {n} has no row in {a.check}")
        if (f"{auc:.4f}", f"{pauc:.4f}") != (f"{float(s['AUC']):.4f}", f"{float(s['pAUC_5pct_normalised']):.4f}"):
            sys.exit(f"HARNESS FAIL: {n} gives AUC {auc:.4f} pAUC {pauc:.4f}; "
                     f"auc_table has {s['AUC']} {s['pAUC_5pct_normalised']}")
        point.append((auc, pauc))
        print(f"harness OK  {n:14s} AUC {auc:.4f}  pAUC {pauc:.4f}  (matches auc_table)")

    rng = np.random.default_rng(a.seed)
    pi, ni = np.flatnonzero(pos_mask), np.flatnonzero(~pos_mask)
    B = np.empty((a.reps, len(names), 2))
    for r in range(a.reps):
        w = np.bincount(np.concatenate((rng.choice(pi, P), rng.choice(ni, N))), minlength=len(ids)).astype(float)
        for t, (inv, nu) in enumerate(prep):
            B[r, t] = curve_metrics(inv, nu, w, w, pos_mask)

    ci = lambda v: (np.percentile(v, 2.5), np.percentile(v, 97.5))
    def pval(d):
        p = 2 * min(np.mean(d <= 0), np.mean(d >= 0))
        return f"< {1 / a.reps:.0e}" if p == 0 else f"{min(p, 1.0):.3g}"

    lines = ["comparison\tmetric\testimate\tci_low\tci_high\tp_two_sided"]
    for t, n in enumerate(names):
        for m, lab in enumerate(("AUC", "pAUC_5pct")):
            lo, hi = ci(B[:, t, m])
            lines.append(f"{n}\t{lab}\t{point[t][m]:.4f}\t{lo:.4f}\t{hi:.4f}\t")
    for t in range(1, len(names)):
        for m, lab in enumerate(("AUC", "pAUC_5pct")):
            d = B[:, 0, m] - B[:, t, m]
            lo, hi = ci(d)
            lines.append(f"{names[0]} - {names[t]}\t{lab}\t{point[0][m] - point[t][m]:.4f}\t{lo:.4f}\t{hi:.4f}\t{pval(d)}")
    with open(a.out, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"\n{a.reps} paired stratified bootstrap replicates, seed {a.seed} -> {a.out}\n")
    for l in lines:
        print("  " + l.replace("\t", "  |  "))


if __name__ == "__main__":
    main()
