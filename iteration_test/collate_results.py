#!/usr/bin/env python3
"""collate_results.py RESULTS_DIR - one table from every summary.json under RESULTS_DIR (prints markdown)."""
import glob, json, os, sys

root = sys.argv[1] if len(sys.argv) > 1 else '.'
rows = []
for p in sorted(glob.glob(os.path.join(root, '**', 'summary.json'), recursive=True)):
    s = json.load(open(p))['summary']
    r1, add = s['round1'], s['added_after_round1']
    crit = s.get('criteria', {})
    arm = 'inflate' if s.get('cumulative') else s['guards']
    rows.append([os.path.relpath(os.path.dirname(p), root), arm, s['rounds_run'], s['stop'],
                 r1['n'], add['n'],
                 f"{r1.get('tp', '–')} → +{add.get('tp', '–')}" if 'tp' in r1 else '–',
                 add.get('decoy', '–'), add.get('bg', '–'),
                 s['corroboration']['added'] if 'corroboration' in s else '–',
                 s['corroboration']['round1'] if 'corroboration' in s else '–',
                 f"{sum(crit.values())}/{len(crit)}",
                 'ITERATE' if crit and all(crit.values()) else 'single-pass'])
hdr = ['run', 'arm', 'rounds', 'stop', 'round-1 hits', 'added', 'TP (r1 → added)', 'decoys added',
       'bg added', 'added corroborated', 'r1 corroborated', 'criteria passed', 'verdict']
print('| ' + ' | '.join(hdr) + ' |')
print('|' + '---|' * len(hdr))
for r in rows:
    print('| ' + ' | '.join(str(x) for x in r) + ' |')
