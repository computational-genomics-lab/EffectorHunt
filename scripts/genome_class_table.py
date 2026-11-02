#!/usr/bin/env python3
"""Per-genome EffectorHunt class counts (CRN as union of CRN and CRN_NTERM) plus published counts.
Usage: python3 genome_class_table.py ~/eh_runs/eh_rerun_20261030 > genome_class_table.tsv"""
import csv, sys, glob, os
root = os.path.expanduser(sys.argv[1])
PUB = {  # genome -> (published RxLR, published CRN genes (+pseudogenes), source and method)
 'Psojae_P6497':           ('396', '100 (+102)', 'RxLR: Jiang 2008, HMM + motif search of six-frame genome ORFs; CRN: Haas 2009'),
 'Pramorum_Pr102_v1':      ('374', '19 (+42)',   'RxLR: Jiang 2008, HMM + motif search of six-frame genome ORFs; CRN: Haas 2009'),
 'Pramorum_Pr102_v3p':     ('374*', '19 (+42)*', '*counted on Pr-102 v1 (Jiang 2008; Haas 2009)'),
 'Pcapsici_LT1534':        ('357', '29 (+70)',   'Lamour 2012: RxLR = ORFs >210 nt, RXLR at aa 30-60 + SignalP >0.9; CRN = BLASTP vs 16 P. infestans CRNs on JGI gene models'),
 'Pinfestans_1306':        ('563*', '196 (+255)*', '*strain T30-4, Haas 2009: HMM + RxLR/dEER motif rules on ORFs; CRN HMM + manual curation'),
 'Pagathidicida_NZFS3770': ('78', '-',          'Guo 2020: gene models, intersection of Bhattacharjee, Whisson and Win RxLR predictors'),
 'Pagathidicida_3770chr':  ('147', '145',       'Cox 2022: gene models + getorf ORFs >=210 nt; 3-predictor RxLR intersection; CRN = effectR LFLAK regex or HMM'),
}
yes = lambda v: str(v).strip().lower() not in ('', '0', 'false', 'na', 'nan', '-', 'no', 'n', 'none')
cls = lambda r: {c.strip().upper() for c in r['assigned_classes'].replace(';', ',').split(',') if c.strip()}
cols = ['run','genome','RXLR','RXLR_LIKE','RXLR_NOEER','RXLR_W100','CRN_union','CRN','CRN_NTERM','NTERM_not_in_CRN',
        'WY','WY_STRICT','WYSTRICT_not_in_WY','EFFECTOR(EffectorP)','pub_RxLR','pub_CRN','published_source_method']
print('\t'.join(cols))
for f in sorted(glob.glob(f'{root}/*/*/effectorhunt_results.tsv')):
    run = f.split('/')[-3]; g = f.split('/')[-2]
    C = [cls(r) for r in csv.DictReader(open(f), delimiter='\t')]
    n = lambda k: sum(k in c for c in C)
    union = sum(('CRN' in c) or ('CRN_NTERM' in c) for c in C)
    nt_out = sum(('CRN_NTERM' in c) and ('CRN' not in c) for c in C)
    wy_out = sum(('WY_STRICT' in c) and ('WY' not in c) for c in C)
    p = PUB.get(g, ('-', '-', 'none published'))
    print('\t'.join(map(str, [run, g, n('RXLR'), n('RXLR_LIKE'), n('RXLR_NOEER'), n('RXLR_W100'), union, n('CRN'),
          n('CRN_NTERM'), nt_out, n('WY'), n('WY_STRICT'), wy_out, n('EFFECTOR'), *p])))
