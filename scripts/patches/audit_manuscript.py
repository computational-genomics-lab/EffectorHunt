#!/usr/bin/env python3
"""Consistency audit: every genome-scale number in the manuscript against the run outputs.

Reads nothing but files; writes nothing. Run from ~/EffectorHunt after any patch and before
every build:
    python3 scripts/patches/audit_manuscript.py            # defaults below
    python3 scripts/patches/audit_manuscript.py --md paper/EffectorHunt_manuscript.md \
        --runs ~/eh_final/eh_rerun_20261030 --summary data/results_summary.tsv

Checks
  A  table cells: Table 3 (ORF genomes), Table 4 (proteome / ORFs), Table 5 (assembly
     version), Supplementary Table S1a (all runs) and S1b (RxLR evidence) cell by cell
     against batch_summary.tsv / effectorhunt_results.tsv of eh_rerun_20261030
  B  numbers quoted in the text (ratios, deltas vs published, ranges) recomputed from the runs
  C  data/results_summary.tsv section genomes2026 against the runs (figures are drawn from it)
  D  hygiene: stale strings, ROC values against auc_ci.tsv, Section/Table cross-references,
     citation keys missing from the .bib, [[placeholders]] still open
Exit status = number of FAIL lines (0 = clean). WARN and INFO never fail the audit.
"""
import argparse, csv, glob, math, os, re, statistics as st, sys

ap = argparse.ArgumentParser()
ap.add_argument("--md", default="paper/EffectorHunt_manuscript.md")
ap.add_argument("--runs", default=os.path.join(os.path.expanduser(os.environ.get("EH_FINAL", "~/eh_final")), "eh_rerun_20261030"))
ap.add_argument("--summary", default="data/results_summary.tsv")
ap.add_argument("--bib", default=None, help="default: first paper/*.bib")
a = ap.parse_args()

OUT = {"PASS": 0, "FAIL": 0, "WARN": 0, "INFO": 0, "SKIP": 0}
def say(level, what, detail=""):
    OUT[level] += 1
    print(f"{level:4s}  {what}" + (f"  |  {detail}" if detail else ""))

# ------------------------------------------------------------------ run outputs
# genome stems used in the paper (the draft P. melonis in orf/ is deliberately absent)
ACC = {"Pagathidicida_NZFS3770": "GCA_001314445.1", "Pagathidicida_3770chr": "GCA_025722995.1",
       "Pcapsici_LT1534": "GCA_000325885.1", "Pcapsici_Pcap4.1": "GCA_016618375.1",
       "Pinfestans_1306": "GCA_026225685.1", "Pmelonis_WB": "GCA_042257365.1",
       "Pramorum_Pr102_v1": "GCA_000149735.1", "Pramorum_Pr102_v3p": "GCA_020800215.1",
       "Psojae_P6497": "GCF_000149755.1", "Psorghi_P6": "GCA_026184515.1"}
SUMKEY = {"Pagathidicida_NZFS3770": "P_agathidicida_v2", "Pagathidicida_3770chr": "P_agathidicida_chr",
          "Pcapsici_LT1534": "P_capsici_v11", "Pcapsici_Pcap4.1": "P_capsici_pcap41",
          "Pinfestans_1306": "P_infestans_1306", "Pmelonis_WB": "P_melonis_wb",
          "Pramorum_Pr102_v1": "P_ramorum_v1", "Pramorum_Pr102_v3p": "P_ramorum_v3",
          "Psojae_P6497": "P_sojae", "Psorghi_P6": "P_sorghi"}
TABLE3 = ["Pagathidicida_NZFS3770", "Pcapsici_LT1534", "Pramorum_Pr102_v1", "Pramorum_Pr102_v3p",
          "Pmelonis_WB", "Psojae_P6497", "Pinfestans_1306", "Psorghi_P6"]
PUB_RXLR = {"Psojae_P6497": 396, "Pramorum_Pr102_v1": 374, "Pramorum_Pr102_v3p": 374, "Pcapsici_LT1534": 357,
            "Pinfestans_1306": 563, "Pagathidicida_NZFS3770": 78, "Pagathidicida_3770chr": 147}
PUB_CRN = {"Psojae_P6497": (100, 102), "Pramorum_Pr102_v1": (19, 42), "Pramorum_Pr102_v3p": (19, 42),
           "Pcapsici_LT1534": (29, 70), "Pinfestans_1306": (196, 255)}
KEYS = ["n_orfs", "n_secreted", "n_effectors", "RXLR", "RXLR_LIKE", "RXLR_NOEER", "RXLR_W100",
        "CRN", "CRN_NTERM", "WY", "WY_STRICT"]

RUN, RES = {}, {}
for bs in sorted(glob.glob(f"{a.runs}/*/batch_summary.tsv")):
    rdir = os.path.basename(os.path.dirname(bs)); inp = "proteome" if rdir.startswith("proteome") else "orf"
    for r in csv.DictReader(open(bs), delimiter="\t"):
        stem = os.path.splitext(r["genome"])[0]
        if stem not in ACC:
            continue
        RUN[(stem, inp)] = {k: int(r[k]) for k in KEYS}
        f = os.path.join(os.path.dirname(bs), stem, "effectorhunt_results.tsv")
        if os.path.exists(f):
            RES[(stem, inp)] = f
if not RUN:
    sys.exit(f"no batch_summary.tsv under {a.runs} -- set --runs or EH_FINAL")
orf_runs = [s for (s, i) in RUN if i == "orf"]; prot_runs = [s for (s, i) in RUN if i == "proteome"]
print(f"runs: {len(orf_runs)} ORF + {len(prot_runs)} proteome in the paper set (from {a.runs})\n")
if len(orf_runs) != 10 or len(prot_runs) != 7:
    say("FAIL", "paper run set", f"expected 10 ORF + 7 proteome, found {len(orf_runs)} + {len(prot_runs)}")

# ------------------------------------------------------------------ manuscript
md = open(a.md, encoding="utf-8").read()
norm = lambda t: re.sub(r"\s+", " ", t.replace("−", "-").replace("–", "-").replace("—", "-"))
MDN = norm(md)

def which(text):
    """Map a table row label (or the whole row) to a genome stem."""
    for stem, acc in ACC.items():
        if acc in text:
            return stem
    t = text.lower()
    rules = [("pcap_4.1", "Pcapsici_Pcap4.1"), ("capsici", "Pcapsici_LT1534"),
             ("chromosome", "Pagathidicida_3770chr"), ("agathidicida", "Pagathidicida_NZFS3770"),
             ("v3", "Pramorum_Pr102_v3p"), ("2021", "Pramorum_Pr102_v3p"), ("ramorum", "Pramorum_Pr102_v1"),
             ("pr-102", "Pramorum_Pr102_v1"), ("sojae", "Psojae_P6497"), ("infestans", "Pinfestans_1306"),
             ("sorghi", "Psorghi_P6"), ("melonis", "Pmelonis_WB")]
    for k, s in rules:
        if k in t:
            return s
    return None

def nums(cell):
    c = re.sub(r"\[@[^\]]*\]", "", cell)
    c = re.sub(r"[*`ᵃᵇᶜᵈ†‡]", "", c).replace("−", "-")
    return [float(x.replace(",", "")) for x in re.findall(r"-?\d[\d,]*(?:\.\d+)?", c)]

def tables(text):
    L = text.split("\n"); i = 0
    while i < len(L):
        if L[i].startswith("|") and i + 1 < len(L) and re.match(r"^\|[\s:|-]+\|\s*$", L[i + 1]):
            hdr = [h.strip().strip("*").lower() for h in L[i].strip().strip("|").split("|")]
            j = i + 2; rows = []
            while j < len(L) and L[j].startswith("|"):
                rows.append([c.strip() for c in L[j].strip().strip("|").split("|")]); j += 1
            yield i + 1, hdr, rows; i = j
        else:
            i += 1

COL = {"orfs": "n_orfs", "sequences": "n_orfs", "secretome": "n_secreted", "effectorp+": "n_effectors",
       "rxlr": "RXLR", "rxlr_like": "RXLR_LIKE", "rxlr_noeer": "RXLR_NOEER", "rxlr_w100": "RXLR_W100",
       "crn": "CRN", "crn_nterm": "CRN_NTERM", "wy": "WY", "wy_strict": "WY_STRICT"}

def check_cells(where, stem, inp, hdr, row, pair=None):
    bad = []
    for h, c in zip(hdr, row):
        k = COL.get(h)
        if not k:
            continue
        got = nums(c)
        if pair:   # "proteome / ORF" or "old -> new"
            want = [RUN[p][k] for p in pair if p in RUN]
            if len(want) == 2 and got[:2] != want:
                bad.append(f"{h}: '{c}' expected {want[0]:,} / {want[1]:,}")
        else:
            if (stem, inp) not in RUN:
                bad.append(f"no run for {stem} {inp}"); break
            w = RUN[(stem, inp)][k]
            if not got or got[0] != w:
                bad.append(f"{h}: '{c}' expected {w:,}")
    tag = f"{where}: {stem} ({inp})" if not pair else f"{where}: {stem}"
    say("FAIL" if bad else "PASS", tag, "; ".join(bad))
    return not bad

print("== A  table cells")
seen = {"t3": set(), "s1a": set(), "t4": set(), "t5": set(), "s1b": set()}
s1b_rows = []
for line, hdr, rows in tables(md):
    h0 = hdr[0] if hdr else ""
    if "input" in hdr:                                         # Supplementary Table S1a
        for r in rows:
            d = dict(zip(hdr, r)); stem = which(" ".join(r[:2])); inp = "proteome" if "prote" in d["input"].lower() else "orf"
            if "local" in r[1].lower() or stem is None:
                say("FAIL", f"S1a line ~{line}: row '{r[0]}'", "accession 'local' or unknown genome (draft P. melonis row still present?)"); continue
            check_cells(f"S1a line ~{line}", stem, inp, hdr, r); seen["s1a"].add((stem, inp))
    elif "orfs" in hdr and "accession" in hdr:                 # Table 3
        for r in rows:
            stem = which(" ".join(r[:2]))
            if stem is None or "local" in r[1].lower():
                say("FAIL", f"Table 3 line ~{line}: row '{r[0]}'", "accession 'local' or unknown genome"); continue
            check_cells(f"Table 3 line ~{line}", stem, "orf", hdr, r); seen["t3"].add(stem)
            d = dict(zip(hdr, r))
            pr = next((v for k, v in d.items() if k.startswith("published rxlr")), None)
            if pr is not None and stem in PUB_RXLR:
                ok = nums(pr)[:1] == [PUB_RXLR[stem]]
                say("PASS" if ok else "FAIL", f"Table 3 published RxLR {stem}", "" if ok else f"'{pr}' expected {PUB_RXLR[stem]}")
            pc = next((v for k, v in d.items() if k.startswith("published crn")), None)
            if pc is not None and stem in PUB_CRN:
                ok = nums(pc)[:2] == [PUB_CRN[stem][0], PUB_CRN[stem][1]]
                say("PASS" if ok else "FAIL", f"Table 3 published CRN {stem}", "" if ok else f"'{pc}' expected {PUB_CRN[stem][0]} (+{PUB_CRN[stem][1]})")
    elif h0.startswith("genome (annotation)"):                 # Table 4: proteome / ORFs
        for r in rows:
            stem = which(r[0])
            check_cells(f"Table 4 line ~{line}", stem, None, hdr, r, pair=[(stem, "proteome"), (stem, "orf")]); seen["t4"].add(stem)
    elif "isolate" in hdr and "assemblies" in hdr:             # Table 5: old -> new assembly
        PAIRS = {"Pramorum_Pr102_v1": ("Pramorum_Pr102_v1", "Pramorum_Pr102_v3p"),
                 "Pagathidicida_NZFS3770": ("Pagathidicida_NZFS3770", "Pagathidicida_3770chr"),
                 "Pcapsici_LT1534": ("Pcapsici_LT1534", "Pcapsici_Pcap4.1")}
        for r in rows:
            stem = which(r[0]); p = PAIRS.get(stem)
            if not p:
                say("FAIL", f"Table 5 line ~{line}: row '{r[0]}'", "unknown isolate"); continue
            check_cells(f"Table 5 line ~{line}", stem, None, hdr, r, pair=[(p[0], "orf"), (p[1], "orf")]); seen["t5"].add(stem)
    elif "motif-only" in hdr:                                  # Supplementary Table S1b
        s1b_rows = [(line, hdr, r) for r in rows]

for name, want, got in [("Table 3", set(TABLE3), seen["t3"]), ("S1a", set(RUN), seen["s1a"]),
                        ("Table 4", set(prot_runs), seen["t4"]),
                        ("Table 5", {"Pramorum_Pr102_v1", "Pagathidicida_NZFS3770", "Pcapsici_LT1534"}, seen["t5"])]:
    miss = want - got
    say("FAIL" if miss else "PASS", f"{name} covers every run it should", f"missing: {sorted(miss)}" if miss else f"{len(got)} rows")

# ------------------------------------------------------------------ evidence (S1b)
NO = ("", "0", "false", "na", "nan", "-", "no", "n", "none")
yes = lambda v: str(v).strip().lower() not in NO
efp = lambda r: yes(r["EffectorP_call"]) and "non" not in r["EffectorP_call"].lower()
fin = lambda r: "RXLR" in [c.strip().upper() for c in r["assigned_classes"].replace(";", ",").split(",")]
wyh = lambda r: "WY" in r["hmm_classes"].upper().replace("WY_STRICT", "WY").split(",")
score = lambda r: float(r["hmm_best_score"]) if yes(r["hmm_best_score"]) else None
EV = {}
for stem in orf_runs:
    f = RES.get((stem, "orf"))
    if not f:
        continue
    rows = list(csv.DictReader(open(f), delimiter="\t"))
    isN = lambda r: yes(r["motif_class_RXLR_NOEER"])
    F = [r for r in rows if fin(r)]; K = [r for r in F if isN(r)]; H = [r for r in F if not isN(r)]
    D = [r for r in rows if isN(r) and not fin(r)]
    pct = lambda S, fn: 100 * sum(fn(r) for r in S) / len(S) if S else float("nan")
    med = lambda S: st.median([x for x in map(score, S) if x is not None] or [float("nan")])
    b = RUN[(stem, "orf")]
    EV[stem] = dict(N=len(K) + len(D), K=len(K), H=len(H), D=len(D), eK=pct(K, efp), eH=pct(H, efp), eD=pct(D, efp),
                    bg=100 * b["n_effectors"] / b["n_secreted"], wH=pct(H, wyh), wD=pct(D, wyh), wA=pct(rows, wyh),
                    mH=med(H), mK=med(K), final_ok=len(F) == b["RXLR"])
    if not EV[stem]["final_ok"]:
        say("FAIL", f"evidence harness {stem}", f"final RXLR {len(F)} != batch {b['RXLR']}")
print("\n== A  Supplementary Table S1b (RxLR evidence)")
if not s1b_rows:
    say("WARN", "S1b table", "no table with a 'motif-only' column found")
elif not EV:
    say("SKIP", "S1b cells", "no effectorhunt_results.tsv found under --runs")
else:
    order = ["N", "K", "H", "D", "eK", "eH", "eD", "bg", "wH", "wD", "wA"]
    for line, hdr, r in s1b_rows:
        stem = which(r[0])
        if stem not in EV:
            say("SKIP" if stem else "FAIL", f"S1b line ~{line}: '{r[0]}'", "no results file" if stem else "unknown genome"); continue
        v = EV[stem]; vals = [x for c in r[1:12] for x in nums(c)[:1]]
        bad = [f"{k}={g} expected {v[k]:.1f}" for k, g in zip(order, vals)
               if (abs(g - v[k]) > (0 if k in "NKHD" else 0.051))]
        ms = nums(r[12]) if len(r) > 12 else []
        if len(ms) == 2 and (abs(ms[0] - v["mH"]) > 0.051 or abs(ms[1] - v["mK"]) > 0.051):
            bad.append(f"median '{r[12]}' expected {v['mH']:.1f} / {v['mK']:.1f}")
        say("FAIL" if bad else "PASS", f"S1b {stem}", "; ".join(bad)); seen["s1b"].add(stem)
    miss = set(EV) - seen["s1b"]
    say("FAIL" if miss else "PASS", "S1b covers every ORF run", f"missing: {sorted(miss)}" if miss else f"{len(seen['s1b'])} rows")

# ------------------------------------------------------------------ B  numbers in the text
print("\n== B  numbers quoted in the text")
def present(what, cands, level="FAIL"):
    cands = [norm(c) for c in cands]
    hit = next((c for c in cands if c in MDN), None)
    say("PASS" if hit else level, what, f"found '{hit}'" if hit else f"none of {cands} in the manuscript")

def rng(lo, hi, dp):
    c = {f"{lo:.{dp}f}-{hi:.{dp}f}"}
    if dp == 0:
        c |= {f"{math.floor(lo)}-{math.ceil(hi)}", f"{round(lo)}-{round(hi)}"}
    return sorted(c)

pairs = [s for s in prot_runs if (s, "orf") in RUN]
rat = {s: RUN[(s, "orf")]["RXLR"] / RUN[(s, "proteome")]["RXLR"] for s in pairs}
present("ORF / proteome RxLR ratio range", rng(min(rat.values()), max(rat.values()), 2))
QUOTED = {("Psojae_P6497", "orf"), ("Pramorum_Pr102_v1", "orf"), ("Pramorum_Pr102_v3p", "orf"), ("Pcapsici_LT1534", "orf")}
for s, pub in PUB_RXLR.items():
    for inp in ("orf", "proteome"):
        if (s, inp) in RUN and not s.startswith("Pagathidicida"):
            d = 100 * (RUN[(s, inp)]["RXLR"] - pub) / pub
            present(f"delta vs published, {s} {inp}", [f"{d:+.1f}%", f"{d:+.0f}%"],
                    level="FAIL" if (s, inp) in QUOTED else "INFO")
d = 100 * (RUN[("Pagathidicida_NZFS3770", "orf")]["RXLR"] - 78) / 78
present("delta vs published, P. agathidicida v2", [f"{d:+.0f}%"])
present("P. agathidicida chromosome-level vs Cox 2022", [f"{RUN[('Pagathidicida_3770chr', 'orf')]['RXLR']} against 147"])
c = RUN[("Psojae_P6497", "orf")]["CRN"]; present("P. sojae CRN vs published range", [f"{c} against 100-202"])
c = RUN[("Pramorum_Pr102_v1", "orf")]["CRN"]; present("P. ramorum CRN vs published range", [f"{c} against 19-61"])
fr = {s: 100 * RUN[(s, "orf")]["n_secreted"] / RUN[(s, "orf")]["n_orfs"] for s in orf_runs}
present("secretome fraction, ORF maximum", [f"{max(fr.values()):.1f}%"]); present("secretome fraction, ORF minimum", [f"{min(fr.values()):.1f}%"])
frp = {s: 100 * RUN[(s, "proteome")]["n_secreted"] / RUN[(s, "proteome")]["n_orfs"] for s in prot_runs}
present("secretome fraction, proteome range", rng(min(frp.values()), max(frp.values()), 1))
t3 = [s for s in TABLE3 if (s, "orf") in RUN]
wr = [RUN[(s, "orf")]["WY"] / RUN[(s, "orf")]["RXLR"] for s in t3]
present("WY:RXLR range across Table 3", rng(min(wr), max(wr), 2))
x = [RUN[(s, "orf")]["RXLR"] for s in t3]; y = [RUN[(s, "orf")]["WY"] for s in t3]
mx, my = st.mean(x), st.mean(y)
r = sum((p - mx) * (q - my) for p, q in zip(x, y)) / math.sqrt(sum((p - mx) ** 2 for p in x) * sum((q - my) ** 2 for q in y))
present("Pearson r WY vs RXLR across Table 3", [f"= {r:.2f} across Table 3"])
p = {s: RUN[(s, "orf")] for s in ("Pcapsici_LT1534", "Pcapsici_Pcap4.1")}
inc = lambda k: f"+{100 * (p['Pcapsici_Pcap4.1'][k] / p['Pcapsici_LT1534'][k] - 1):.0f}%"
present("P. capsici Pcap_4.1 vs v11: ORFs, RxLR, CRN increases (patch_integrate E2)",
        [f"({inc('n_orfs')}, {inc('RXLR')} and {inc('CRN')})"], level="WARN")
if len(EV) == len(orf_runs):
    col = lambda k: [EV[s][k] for s in EV]
    present("S1b range: EffectorP, kept", rng(min(col("eK")), max(col("eK")), 0))
    present("S1b range: EffectorP, background", rng(min(col("bg")), max(col("bg")), 0))
    present("S1b range: EffectorP, excluded", rng(min(col("eD")), max(col("eD")), 0))
    present("S1b range: WY, excluded", rng(min(col("wD")), max(col("wD")), 0))
    present("S1b range: HMM-only count", [f"{min(col('H'))}-{max(col('H'))}"])
    present("S1b range: EffectorP, HMM-only", rng(min(col("eH")), max(col("eH")), 0))
    present("S1b range: WY, HMM-only", rng(min(col("wH")), max(col("wH")), 0))
    ratio = [EV[s]["wH"] / EV[s]["wA"] for s in EV]
    present("S1b range: WY enrichment of HMM-only calls", rng(min(ratio), max(ratio), 1))
    srg = min(EV, key=lambda s: EV[s]["mH"])
    say("PASS" if srg == "Psorghi_P6" else "FAIL", "lowest HMM-only median score is P. sorghi", f"{srg} {EV[srg]['mH']:.1f}")
else:
    say("SKIP", "S1b ranges in the text", f"results files for {len(EV)}/{len(orf_runs)} ORF runs")

# ------------------------------------------------------------------ C  results_summary.tsv
print("\n== C  data/results_summary.tsv (feeds Fig. 3d, S2, S5)")
if os.path.exists(a.summary):
    MET = {"sequences": "n_orfs", "secretome": "n_secreted", "effectorp": "n_effectors", "rxlr": "RXLR",
           "crn": "CRN", "crn_nterm": "CRN_NTERM", "wy": "WY", "wy_strict": "WY_STRICT"}
    have = {(r[1], r[2]): r[4] for r in csv.reader(open(a.summary, encoding="utf-8"), delimiter="\t") if r and r[0] == "genomes2026"}
    bad, n = [], 0
    for (stem, inp), v in RUN.items():
        g = f"{SUMKEY[stem]}_{'orfs' if inp == 'orf' else 'proteome'}"
        for m, k in MET.items():
            n += 1
            if str(have.get((m, g))) != str(v[k]):
                bad.append(f"{m} {g}: tsv {have.get((m, g))} run {v[k]}")
    say("FAIL" if bad else "PASS", f"genomes2026 rows ({n} checked)", "; ".join(bad[:6]) + (" ..." if len(bad) > 6 else ""))
else:
    say("SKIP", "results_summary.tsv", f"{a.summary} not found")

# ------------------------------------------------------------------ D  hygiene
print("\n== D  hygiene")
for s, why in [("supplied by the authors", "P. melonis is public now (WB, GCA_042257365.1)"),
               ("available from the corresponding author on request", "every assembly is public"),
               ("| local |", "draft P. melonis row"), ("6-14 times", "corrected range is 5.6-13.6"),
               ("mattered only where one assembly was fragmented", "contradicted by the P. capsici row of Table 5 (patch_integrate E1)"),
               ("was stable across assembly versions of the same isolate;", "contradicted by Table 5 (patch_integrate E3)")]:
    say("FAIL" if norm(s) in MDN else "PASS", f"stale text absent: '{s}'", why if norm(s) in MDN else "")
ci_path = os.path.join(os.path.dirname(a.summary) or ".", "benchmark", "predictions", "roc_curves", "auc_ci.tsv")
if os.path.exists(ci_path):          # Supplementary Figure S8: every quoted AUC / pAUC value and interval
    f3 = lambda x: f"{float(x):.3f}"
    with open(ci_path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            e, lo, hi = f3(r["estimate"]), f3(r["ci_low"]), f3(r["ci_high"])
            present(f"ROC {r['comparison']} {r['metric']}", [f"{e} ({lo}-{hi})", f"{e} (95% CI {lo}-{hi})"])
    say("FAIL" if "Full ROC curves on the 212-effector benchmark" not in MDN else "PASS",
        "Supplementary Figure S8 legend describes the full-ROC figure")
else:
    say("SKIP", "ROC values (Supplementary Figure S8)", f"{ci_path} not found")
heads = set(re.findall(r"^#+\s+(\d+(?:\.\d+)+)\b", md, flags=re.M))
cited = set()
for m in re.finditer(r"Sections?\s+((?:\d+\.\d+(?:\.\d+)*)(?:\s*(?:,|and|-|–)\s*\d+\.\d+(?:\.\d+)*)*)", md):
    cited |= set(re.findall(r"\d+\.\d+(?:\.\d+)*", m.group(1)))
miss = sorted(cited - heads, key=lambda v: [int(x) for x in v.split(".")])
say("FAIL" if miss else "PASS", "every cited Section exists as a heading", f"missing: {miss}" if miss else f"{len(cited)} cited")
tc = set(re.findall(r"(?<!Supplementary )\bTables? (\d+)\b", md)); tcap = set(re.findall(r"\*\*Table (\d+)\.\*\*", md))
say("FAIL" if tc - tcap else "PASS", "every cited Table has a caption", f"missing: {sorted(tc - tcap)}" if tc - tcap else f"Tables {sorted(tcap, key=int)}")
sc = set(re.findall(r"Supplementary Tables? (S\d+[a-z]?)", md)); scap = set(re.findall(r"\*\*Supplementary Table (S\d+[a-z]?)\.\*\*", md))
say("FAIL" if sc - scap else "PASS", "every cited Supplementary Table has a caption", f"missing: {sorted(sc - scap)}" if sc - scap else f"{sorted(scap)}")
bib = a.bib or next(iter(sorted(glob.glob(os.path.join(os.path.dirname(a.md), "*.bib")))), None)
if bib:
    keys = set(re.findall(r"@\w+\s*\{\s*([^,\s]+)", open(bib, encoding="utf-8").read()))
    used = set(re.findall(r"\[@([A-Za-z][\w-]*)", md)) | set(re.findall(r";\s*@([A-Za-z][\w-]*)", md))
    miss = sorted(used - keys)
    say("FAIL" if miss else "PASS", f"citation keys in {os.path.basename(bib)}", f"missing: {miss}" if miss else f"{len(used)} used")
else:
    say("SKIP", "citation keys", "no .bib next to the manuscript")
ph = sorted(set(re.findall(r"\[\[[^\]]+\]\]", md)))
say("WARN" if ph else "PASS", f"open placeholders: {len(ph)}", ", ".join(ph))
if "Claims made without a citation" in md:
    say("WARN", "internal appendix 'Claims made without a citation' still in the manuscript", "remove before submission")
say("INFO", "Implementation describes Loop 1 / frozen model library (Fig. 2)",
    "found" if re.search(r"Loop 1|model library built once|frozen (model )?(library|registry)", md, flags=re.I) else "NOT found -- Fig. 2 shows it, the text should too")

print(f"\nSUMMARY  " + "  ".join(f"{k} {v}" for k, v in OUT.items()))
sys.exit(OUT["FAIL"])
