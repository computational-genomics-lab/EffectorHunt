#!/usr/bin/env python3
"""make_corroborate.py - IDs with independent (non-HMM) evidence, taken from an EffectorHunt master table.

  python3 make_corroborate.py MASTER.tsv                 # lists the columns with their index
  python3 make_corroborate.py MASTER.tsv --cols a,b,c > corroborate.ids

A row is corroborated if ANY chosen column is "true" (anything except empty, NA, 0, false, no, -, .).
Pick evidence that does not come from the HMM being iterated: signal peptide, EffectorP,
and the motif-rule columns. Never pick an HMM hit/score column, or the test becomes circular.
"""
import argparse, csv, sys

FALSE = {'', 'na', 'nan', 'none', '0', '0.0', 'false', 'no', 'n', '-', '.'}

def truthy(v):
    v = v.strip().lower()
    return v not in FALSE and not v.startswith('non') and not v.startswith('not')

ap = argparse.ArgumentParser()
ap.add_argument('master')
ap.add_argument('--cols', help='comma-separated column names (or 0-based indices)')
ap.add_argument('--id-col', default=None, help='ID column (default: first column)')
ap.add_argument('--show', action='store_true', help='print the 6 commonest values of each --cols column and stop')
a = ap.parse_args()

with open(a.master, newline='') as fh:
    sample = fh.read(4096); fh.seek(0)
    delim = '\t' if sample.count('\t') >= sample.count(',') else ','
    rd = csv.reader(fh, delimiter=delim)
    head = next(rd, None)
    if head is None:
        sys.exit('!! master table is empty')
    if not a.cols:
        for i, h in enumerate(head):
            print(f'{i:3d}  {h}', file=sys.stderr)
        sys.exit('\nchoose evidence columns with --cols (SignalP / EffectorP / motif-rule columns, never HMM ones)')
    idx = [int(c) if c.isdigit() else head.index(c) for c in a.cols.split(',')]
    idc = 0 if a.id_col is None else (int(a.id_col) if a.id_col.isdigit() else head.index(a.id_col))
    if a.show:
        from collections import Counter
        cnt = {i: Counter() for i in idx}; ids = set(); nrow = 0
        for row in rd:
            nrow += 1; ids.add(row[idc])
            for i in idx:
                cnt[i][row[i] if i < len(row) else ''] += 1
        print(f'{nrow} rows, {len(ids)} distinct ids in column {head[idc]}', file=sys.stderr)
        for i in idx:
            print(f'{head[i]}: ' + '; '.join(f'{v!r}={c}' for v, c in cnt[i].most_common(6)), file=sys.stderr)
        sys.exit(0)
    n = k = 0
    for row in rd:
        n += 1
        if any(truthy(row[i]) for i in idx if i < len(row)):
            print(row[idc]); k += 1
print(f'{k} of {n} rows corroborated by {[head[i] for i in idx]}', file=sys.stderr)
