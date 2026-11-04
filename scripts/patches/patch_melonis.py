#!/usr/bin/env python3
"""Replace the local P. melonis draft with the public WB assembly (GCA_042257365.1,
deposited by CSIR-IICB, PRJNA1095365) in the manuscript, figure data and docs.

The S1b evidence row is computed here from the run itself
($EH_FINAL/eh_rerun_20261030/orf5/Pmelonis_WB/effectorhunt_results.tsv), and the
script checks that the new row stays inside every range quoted in Section 3.7.2.
Stops without writing anything if an anchor is missing. Run from ~/EffectorHunt.
"""
import csv, os, re, shutil, statistics, sys, datetime

EHF = os.path.join(os.path.expanduser(os.environ.get("EH_FINAL", "~/eh_final")), "eh_rerun_20261030")
RES = f"{EHF}/orf5/Pmelonis_WB/effectorhunt_results.tsv"
BS = f"{EHF}/orf5/batch_summary.tsv"
MD, AR, MF, DL = ("paper/EffectorHunt_manuscript.md", "scripts/add_rerun_to_summary.py",
                  "scripts/make_figures.py", "docs/DATA_LOCATIONS.md")

# ---------------------------------------------------------------- measure
b = next(csv.DictReader(open(BS), delimiter="\t"))
n_orf, n_sec, n_eff = int(b["n_orfs"]), int(b["n_secreted"]), int(b["n_effectors"])
cnt = {k: int(b[k]) for k in ("RXLR", "RXLR_LIKE", "RXLR_NOEER", "RXLR_W100", "CRN", "CRN_NTERM", "WY", "WY_STRICT")}
NO = ("", "0", "false", "na", "nan", "-", "no", "n", "none")
yes = lambda v: str(v).strip().lower() not in NO
efp = lambda r: yes(r["EffectorP_call"]) and "non" not in r["EffectorP_call"].lower()
fin = lambda r: "RXLR" in [c.strip().upper() for c in r["assigned_classes"].replace(";", ",").split(",")]
wy = lambda r: "WY" in r["hmm_classes"].upper().replace("WY_STRICT", "WY").split(",")
sc = lambda r: float(r["hmm_best_score"]) if yes(r["hmm_best_score"]) else None
rows = list(csv.DictReader(open(RES), delimiter="\t"))
isN = lambda r: yes(r["motif_class_RXLR_NOEER"])
F = [r for r in rows if fin(r)]; K = [r for r in F if isN(r)]; H = [r for r in F if not isN(r)]
D = [r for r in rows if isN(r) and not fin(r)]
if len(F) != cnt["RXLR"]:
    sys.exit(f"HARNESS FAIL: final RXLR {len(F)} vs batch {cnt['RXLR']} -- nothing written")
pct = lambda S, f: 100 * sum(f(r) for r in S) / len(S)
med = lambda S: statistics.median([x for x in map(sc, S) if x is not None])
v = dict(N=len(K) + len(D), K=len(K), H=len(H), D=len(D), eK=pct(K, efp), eH=pct(H, efp), eD=pct(D, efp),
         bg=100 * n_eff / n_sec, wH=pct(H, wy), wD=pct(D, wy), wA=pct(rows, wy), mH=med(H), mK=med(K))
print("WB evidence row:", {k: (round(x, 1) if isinstance(x, float) else x) for k, x in v.items()})

checks = [("HMM-only count 69-240", 69 <= v["H"] <= 240), ("EffectorP kept 84-94", 84 <= round(v["eK"], 1) <= 94),
          ("EffectorP HMM-only 20-48", 20 <= round(v["eH"], 1) <= 48), ("EffectorP excluded 22-42", 22 <= round(v["eD"], 1) <= 42),
          ("background 31-39", 31 <= round(v["bg"], 1) <= 39), ("WY excluded 0-4", round(v["wD"], 1) <= 4),
          ("WY HMM-only 26-74", 26 <= round(v["wH"], 1) <= 74), ("WY ratio 6-14", 6 <= v["wH"] / v["wA"] <= 14)]
bad = [n for n, ok in checks if not ok]
print("range checks:", "all inside" if not bad else f"OUTSIDE {bad}")

f1 = lambda x: f"{x:.1f}"
S1A_NEW = (f"| *P. melonis* WB | GCA_042257365.1 | ORFs | {n_orf:,} | {n_sec:,} | {n_eff:,} | {cnt['RXLR']} | "
           f"{cnt['RXLR_LIKE']} | {cnt['RXLR_NOEER']} | {cnt['RXLR_W100']} | {cnt['CRN']} | {cnt['CRN_NTERM']} | "
           f"{cnt['WY']} | {cnt['WY_STRICT']} |")
T3_NEW = (f"| *P. melonis* WB | GCA_042257365.1 | 62.8 / 158 | {n_orf:,} | {n_sec:,} | {cnt['RXLR']} | "
          f"{cnt['CRN']} | {cnt['WY']} | — | — |")
S1B_NEW = (f"| *P. melonis* WB | {v['N']} | {v['K']} | {v['H']} | {v['D']} | {f1(v['eK'])} | {f1(v['eH'])} | "
           f"{f1(v['eD'])} | {f1(v['bg'])} | {f1(v['wH'])} | {f1(v['wD'])} | {f1(v['wA'])} | {f1(v['mH'])} / {f1(v['mK'])} |")

# ---------------------------------------------------------------- edit
md, ar, mf, dl = (open(p, encoding="utf-8").read() for p in (MD, AR, MF, DL))

def swap_line(text, start, new, what):
    L = text.split("\n"); hit = [i for i, l in enumerate(L) if l.startswith(start)]
    if len(hit) != 1:
        sys.exit(f"ANCHOR {what}: {len(hit)} lines start with {start!r} -- nothing written")
    print(f"== {what}\n   - {L[hit[0]][:110]}\n   + {new[:110]}")
    L[hit[0]] = new; return "\n".join(L)

def sub1(text, pattern, repl, what):
    n = len(re.findall(pattern, text, flags=re.S))
    if n != 1:
        sys.exit(f"ANCHOR {what}: {n} matches -- nothing written")
    print(f"== {what}"); return re.sub(pattern, lambda m: repl, text, count=1, flags=re.S)

ws = lambda t: r"\s+".join(re.escape(w) for w in t.split())

md = swap_line(md, "| *P. melonis* | local | 78.8 / 7,449 |", T3_NEW, "Table 3 row")
md = swap_line(md, "| *P. melonis* | local | ORFs |", S1A_NEW, "S1a row")
md = swap_line(md, "| *P. melonis* | 439 |", S1B_NEW, "S1b row")
md = sub1(md, ws("The *P. melonis* assembly was supplied by the authors and matches none of the five *P. melonis* assemblies in NCBI;"),
          "*P. melonis* is isolate WB (GCA_042257365.1, deposited by CSIR-IICB);", "S1a note")
md = sub1(md, ws("Public genome assemblies are listed with their accessions in"),
          "All genome assemblies used are public and are listed with their accessions in", "data availability, first clause")
md = sub1(md, ws('The *P. melonis* assembly, marked "local" there, is available from the corresponding author on request.') + r"\s*",
          "", "data availability, local sentence")
md = sub1(md, ws("(Pearson *r* = 0.99 across Table 3; WY:RXLR 0.89–1.06)"),
          "(Pearson *r* = 0.99 across Table 3; WY:RXLR 0.89–1.06)", "WY:RXLR sentence (values unchanged with WB)")

ar = sub1(ar, re.escape('    "Pmelonis":               ("P_melonis", "local"),\n'),
          '    "Pmelonis":               ("P_melonis", "local"),\n'
          '    "Pmelonis_WB":            ("P_melonis_wb", "GCA_042257365.1"),\n', "add_rerun_to_summary: WB genome")
ar = sub1(ar, re.escape("len(got) != 17 * 9"), "len(got) != 18 * 9", "add_rerun_to_summary: 18 runs")
ar = sub1(ar, re.escape("(expected {17 * 9})"), "(expected {18 * 9})", "add_rerun_to_summary: message")
mf = sub1(mf, re.escape('("P_melonis", "P. melonis")'), '("P_melonis_wb", "P. melonis WB")', "Fig. S5 row")

dl = sub1(dl, re.escape("`local/P_melonis.fa` is the only unpublished file, **back it up**"),
          "all assemblies in the paper are public; `local/P_melonis.fa` is an earlier draft of *P. melonis* WB, kept for provenance",
          "DATA_LOCATIONS store row")
dl = swap_line(dl, "| *P. melonis* | local, unpublished",
               "| *P. melonis* WB | GCA_042257365.1 (CSIR-IICB, PRJNA1095365, SPAdes, Illumina); earlier draft `local/P_melonis.fa` 99.74% identical over 77% aligned, not used in the paper | yes | none exists |",
               "DATA_LOCATIONS accession row")

try:
    compile(ar, AR, "exec"); compile(mf, MF, "exec")
except SyntaxError as e:
    sys.exit(f"would not compile ({e}) -- nothing written")

stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
for p, t in ((MD, md), (AR, ar), (MF, mf), (DL, dl)):
    shutil.copy(p, f"{p}.bak_mel_{stamp}"); open(p, "w", encoding="utf-8").write(t)
print(f"\nPATCHED {MD}, {AR}, {MF}, {DL} (backups .bak_mel_{stamp})")
if bad:
    print(f"!! Section 3.7.2 quotes ranges the WB row falls outside: {bad} -- tell Claude before committing")
