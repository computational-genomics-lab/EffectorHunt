#!/usr/bin/env python3
"""Append the EffectorHunt 0.8.0 genome rerun and the published counts to
data/results_summary.tsv (sections genomes2026 and published2026).
Source: $EH_FINAL/eh_rerun_20261030/<run>/batch_summary.tsv (default ~/eh_final).
Idempotent: existing rows of these two sections are replaced."""
import csv, glob, os, sys

ROOT = os.path.join(os.path.expanduser(os.environ.get("EH_FINAL", "~/eh_final")), "eh_rerun_20261030")
TSV = "data/results_summary.tsv"
GENOMES = {  # batch_summary stem -> (key, accession)
    "Pagathidicida_NZFS3770": ("P_agathidicida_v2", "GCA_001314445.1"),
    "Pagathidicida_3770chr":  ("P_agathidicida_chr", "GCA_025722995.1"),
    "Pcapsici_LT1534":        ("P_capsici_v11", "GCA_000325885.1"),
    "Pcapsici_Pcap4.1":       ("P_capsici_pcap41", "GCA_016618375.1"),
    "Pinfestans_1306":        ("P_infestans_1306", "GCA_026225685.1"),
    "Pmelonis":               ("P_melonis", "local"),
    "Pmelonis_WB":            ("P_melonis_wb", "GCA_042257365.1"),
    "Pramorum_Pr102_v1":      ("P_ramorum_v1", "GCA_000149735.1"),
    "Pramorum_Pr102_v3p":     ("P_ramorum_v3", "GCA_020800215.1"),
    "Psojae_P6497":           ("P_sojae", "GCF_000149755.1"),
    "Psorghi_P6":             ("P_sorghi", "GCA_026184515.1"),
}
PUBLISHED = [  # key, metric, value, citation, note
    ("P_sojae", "rxlr", 396, "jiang2008", "genome-wide six-frame search"),
    ("P_ramorum_v1", "rxlr", 374, "jiang2008", "genome-wide six-frame search"),
    ("P_ramorum_v3", "rxlr", 374, "jiang2008", "counted on the v1 assembly"),
    ("P_capsici_v11", "rxlr", 357, "lamour2012", "ORFs >210 nt, RXLR at 30-60, SignalP >0.9"),
    ("P_infestans_1306", "rxlr", 563, "haas2009", "isolate T30-4"),
    ("P_agathidicida_v2", "rxlr", 78, "guo2020", "gene models, three-predictor intersection"),
    ("P_agathidicida_chr", "rxlr", 147, "cox2022", "gene models + ORFs, three-predictor intersection"),
    ("P_sojae", "crn", 100, "haas2009", "genes; +102 pseudogenes"),
    ("P_ramorum_v1", "crn", 19, "haas2009", "genes; +42 pseudogenes"),
    ("P_capsici_v11", "crn", 29, "lamour2012", "genes; +70 pseudogenes"),
    ("P_infestans_1306", "crn", 196, "haas2009", "isolate T30-4; +255 pseudogenes"),
    ("P_agathidicida_chr", "crn", 145, "cox2022", "gene models + ORFs"),
]
rows = []
for bs in sorted(glob.glob(f"{ROOT}/*/batch_summary.tsv")):
    run = os.path.basename(os.path.dirname(bs))
    inp = "proteome" if run.startswith("proteome") else "orfs"
    for r in csv.DictReader(open(bs), delimiter="\t"):
        stem = os.path.splitext(r["genome"])[0]
        if stem not in GENOMES:
            sys.exit(f"unknown genome {stem} in {bs}")
        key, acc = GENOMES[stem]; g = f"{key}_{inp}"; src = f"eh_rerun_20261030/{run}/batch_summary.tsv"
        n, sec = int(r["n_orfs"]), int(r["n_secreted"])
        for metric, val, unit in [("sequences", n, "count"), ("secretome", sec, "count"),
                                  ("secretome_frac", round(100 * sec / n, 2), "pct"),
                                  ("effectorp", int(r["n_effectors"]), "count"),
                                  ("rxlr", int(r["RXLR"]), "count"), ("crn", int(r["CRN"]), "count"),
                                  ("crn_nterm", int(r["CRN_NTERM"]), "count"), ("wy", int(r["WY"]), "count"),
                                  ("wy_strict", int(r["WY_STRICT"]), "count")]:
            rows.append(["genomes2026", metric, g, acc, val, unit, f"EffectorHunt 0.8.0 commit 372713e; {src}"])
for key, metric, val, cite, note in PUBLISHED:
    rows.append(["published2026", metric, key, cite, val, "count", note])

got = {(r[1], r[2]): r[4] for r in rows if r[0] == "genomes2026"}
expect = {("rxlr", "P_sojae_orfs"): 412, ("rxlr", "P_ramorum_v1_proteome"): 166,
          ("rxlr", "P_capsici_v11_orfs"): 289, ("crn", "P_agathidicida_chr_orfs"): 228,
          ("wy", "P_infestans_1306_orfs"): 584, ("sequences", "P_sorghi_orfs"): 1882961}
bad = {k: (got.get(k), v) for k, v in expect.items() if got.get(k) != v}
if bad or len(got) != 18 * 9:
    sys.exit(f"HARNESS FAIL: {bad} | rows {len(got)} (expected {18 * 9}) -- results_summary.tsv not changed")

lines = open(TSV, encoding="utf-8").read().splitlines()
keep = [l for l in lines if not (l.startswith("genomes2026\t") or l.startswith("published2026\t"))]
open(TSV, "w", encoding="utf-8").write("\n".join(keep + ["\t".join(map(str, r)) for r in rows]) + "\n")
print(f"harness OK; wrote {len(rows)} rows (genomes2026 {len(got)}, published2026 {len(PUBLISHED)}) to {TSV}")
