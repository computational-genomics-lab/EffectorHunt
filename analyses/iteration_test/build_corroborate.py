#!/usr/bin/env python3
"""build_corroborate.py RUN_DIR > corroborate.ids

Independent (non-HMM) evidence for EVERY ORF of one EffectorHunt run, so that sequences
recruited by iteration are judged fairly even though they are absent from the master table.

An ORF is corroborated if ANY of:
  - signal peptide        calls_signalp.tsv   has_sp == 1      (covers every ORF)
  - EffectorP effector    calls_effectorp.tsv is_effector == 1 (covers the secretome; outside it = no)
  - a motif class rule    effectorhunt_results.tsv motif_class_* true
                          (every ORF with a motif-class call is a candidate, so the table covers them)
HMM columns are never used: they would make the test circular.
"""
import csv, os, sys

FALSE = {'', 'na', 'nan', 'none', '0', '0.0', 'false', 'no', 'n', '-', '.'}


def truthy(v):
    v = (v or '').strip().lower()
    return v not in FALSE and not v.startswith('non') and not v.startswith('not')


def rows(path):
    with open(path, newline='') as fh:
        yield from csv.DictReader(fh, delimiter='\t')


d = sys.argv[1] if len(sys.argv) > 1 else sys.exit(__doc__)
sp = {r['id'] for r in rows(os.path.join(d, 'calls_signalp.tsv')) if truthy(r.get('has_sp'))}
ep = {r['id'] for r in rows(os.path.join(d, 'calls_effectorp.tsv')) if truthy(r.get('is_effector'))}

master = list(rows(os.path.join(d, 'effectorhunt_results.tsv')))
cols = [c for c in master[0] if c.startswith('motif_class_')] if master else []
# the master table has candidate_id and orf_id; use whichever holds the EH ORF ids
idcol = max(('orf_id', 'candidate_id'), key=lambda c: sum(1 for r in master[:500] if (r.get(c) or '') in sp | ep or (r.get(c) or '').startswith('EH')))
mo = {r[idcol] for r in master if any(truthy(r.get(c)) for c in cols)}

allc = sp | ep | mo
sys.stdout.write(''.join(i + '\n' for i in sorted(allc)))
print(f'signal peptide {len(sp):,} | EffectorP {len(ep):,} | motif class ({idcol}; {", ".join(cols)}) {len(mo):,} '
      f'| corroborated in total {len(allc):,}', file=sys.stderr)
