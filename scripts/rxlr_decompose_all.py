#!/usr/bin/env python3
"""RXLR decomposition for every genome run under one rerun folder.
Usage: python3 rxlr_decompose_all.py ~/eh_runs/eh_rerun_20261030 > rxlr_decompose.tsv"""
import csv, sys, glob, os
root = os.path.expanduser(sys.argv[1])
NO = ('', '0', 'false', 'na', 'nan', '-', 'no', 'n', 'none')
yes = lambda v: str(v).strip().lower() not in NO
efp = lambda r: yes(r['EffectorP_call']) and 'non' not in r['EffectorP_call'].lower()
hmm = lambda r: 'RXLR' in r['hmm_classes'].upper()
fin = lambda r: 'RXLR' in [c.strip().upper() for c in r['assigned_classes'].replace(';', ',').split(',')]
bg = {}
for bs in glob.glob(f'{root}/*/batch_summary.tsv'):
    run = os.path.basename(os.path.dirname(bs))
    for r in csv.DictReader(open(bs), delimiter='\t'):
        bg[(run, os.path.splitext(r['genome'])[0])] = (int(r['n_secreted']), int(r['n_effectors']), int(r['RXLR']))
cols = ['run','genome','NOEER','final_RXLR','final_check','kept','kept_supported','HMM_only_added',
        'dropped','dropped_HMM','dropped_EffP','dropped_EffP_pct','bg_EffP_pct','final_supported_pct']
print('\t'.join(cols))
for f in sorted(glob.glob(f'{root}/*/*/effectorhunt_results.tsv')):
    run = os.path.basename(os.path.dirname(os.path.dirname(f))); name = os.path.basename(os.path.dirname(f))
    rows = list(csv.DictReader(open(f), delimiter='\t'))
    N = [r for r in rows if yes(r['motif_class_RXLR_NOEER'])]; F = [r for r in rows if fin(r)]
    K = [r for r in N if fin(r)]; D = [r for r in N if not fin(r)]
    sec, eff, rx = bg.get((run, name), (0, 0, -1))
    pct = lambda a, b: f'{100*a/b:.1f}' if b else 'NA'
    print('\t'.join(map(str, [run, name, len(N), len(F), 'OK' if len(F) == rx else f'MISMATCH(batch={rx})',
        len(K), sum(hmm(r) or efp(r) for r in K), len(F) - len(K), len(D), sum(hmm(r) for r in D),
        sum(efp(r) for r in D), pct(sum(efp(r) for r in D), len(D)), pct(eff, sec),
        pct(sum(hmm(r) or efp(r) for r in F), len(F))])))
