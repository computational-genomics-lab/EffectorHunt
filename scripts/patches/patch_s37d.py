#!/usr/bin/env python3
"""Fourth patch for the Section 3.7 rewrite: figures and their legends.

 1. Writes scripts/add_rerun_to_summary.py and runs it: appends the 0.8.0 rerun
    (section genomes2026) and the published counts (section published2026) to
    data/results_summary.tsv, read from $EH_FINAL/eh_rerun_20261030/*/batch_summary.tsv,
    with a harness that must reproduce known values.
 2. scripts/make_figures.py: new Fig. 3d (difference from published RxLR count,
    ORF vs proteome), new Supplementary Fig. S2 (secretome fraction and ORF/proteome
    RxLR ratio, 7 paired assemblies), new Supplementary Fig. S5 (8 assemblies of
    Table 3, ORF input).
 3. Manuscript legends for Fig. 3d, S2, S5; cite S2b in Section 3.7.2.
 4. paper/to_bmc.py: Additional-file description for S1a, S1b, S2, S5.
Stops without writing anything if an anchor is missing. Run from ~/EffectorHunt.
"""
import re, shutil, datetime, sys, subprocess, os

MF, MD, TB = "scripts/make_figures.py", "paper/EffectorHunt_manuscript.md", "paper/to_bmc.py"
mf, md, tb = (open(p, encoding="utf-8").read() for p in (MF, MD, TB))

def ws(t):
    return r"\s+".join(re.escape(w) for w in t.split())

def one_sub(text, pattern, repl, what):
    hits = re.findall(pattern, text, flags=re.S)
    if len(hits) != 1:
        sys.exit(f"ANCHOR {what}: {len(hits)} matches, expected 1 -- nothing written")
    print(f"== {what}")
    return re.sub(pattern, lambda m: repl, text, count=1, flags=re.S)

def block(text, start, end, repl, what):
    i = text.find(start); j = text.find(end, i + 1) if i >= 0 else -1
    if i < 0 or j < 0 or text.count(start) != 1:
        sys.exit(f"ANCHOR {what}: start/end not found uniquely -- nothing written")
    print(f"== {what}")
    return text[:i] + repl + text[j:]

ADD_SCRIPT = r'''#!/usr/bin/env python3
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
if bad or len(got) != 17 * 9:
    sys.exit(f"HARNESS FAIL: {bad} | rows {len(got)} (expected {17 * 9}) -- results_summary.tsv not changed")

lines = open(TSV, encoding="utf-8").read().splitlines()
keep = [l for l in lines if not (l.startswith("genomes2026\t") or l.startswith("published2026\t"))]
open(TSV, "w", encoding="utf-8").write("\n".join(keep + ["\t".join(map(str, r)) for r in rows]) + "\n")
print(f"harness OK; wrote {len(rows)} rows (genomes2026 {len(got)}, published2026 {len(PUBLISHED)}) to {TSV}")
'''

FIG3D = '''# -- d: published counts, ORF vs proteome --------------------------------
    ax = fig.add_subplot(gs[1, 1])

    def _get(**kw):
        try:
            return one(rows, **kw)
        except Exception:
            return None
    gens = [("P_sojae", "P. sojae"), ("P_ramorum_v1", "P. ramorum\\nPr-102 v1"),
            ("P_ramorum_v3", "P. ramorum\\nPr-102 v3"),
            ("P_infestans_1306", "P. infestans\\n1306\\u2021"),
            ("P_capsici_v11", "P. capsici\\nLT1534")]
    w = 0.38
    for i, (g, _) in enumerate(gens):
        pub = one(rows, section="published2026", metric="rxlr", group=g)
        for off, inp, col, hatch in ((-w / 2, "orfs", C_GREY, None),
                                     (w / 2, "proteome", C_EH, "///")):
            v = _get(section="genomes2026", metric="rxlr", group=f"{g}_{inp}")
            if v is None:
                continue
            d = 100 * (v - pub) / pub
            ax.bar(i + off, d, width=w, color=col, hatch=hatch, edgecolor="black",
                   linewidth=0.5)
            ax.annotate(f"{d:+.0f}%", (i + off, d), textcoords="offset points",
                        xytext=(0, 3 if d >= 0 else -9), ha="center", fontsize=6.2,
                        fontweight="bold")
    ax.axhline(0, color="black", linewidth=0.9)
    ax.set_xticks(range(len(gens)))
    ax.set_xticklabels([l.replace("\\n", " ") for _, l in gens], fontsize=6.0,
                       style="italic", rotation=30, ha="right")
    ax.set_ylabel("difference from published RxLR count (%)")
    ax.set_ylim(-85, 35)
    ax.grid(axis="y", alpha=0.18, linewidth=0.5); ax.set_axisbelow(True)
    ax.set_title("d", loc="left", fontweight="bold", fontsize=11)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(facecolor=C_GREY, edgecolor="black", label="six-frame ORFs"),
                       Patch(facecolor=C_EH, edgecolor="black", hatch="///",
                             label="annotated proteome")],
              frameon=False, fontsize=6.0, loc="lower left")
    ax.text(0.5, 0.98, "ORF counts track published scans;\\nproteome counts track the annotation",
            transform=ax.transAxes, ha="center", va="top", fontsize=6.0, color=C_GREY)

'''

FIGS2 = '''def figS2(rows, out):
    """Input type on the same assembly: secretome fraction (a) and the ratio of
    RxLR candidates from six-frame ORFs to those from the annotated proteome (b),
    for the seven assemblies with a public annotation (Table 4 of the source)."""
    gens = [("P_ramorum_v1", "P. ramorum Pr-102 v1"), ("P_ramorum_v3", "P. ramorum Pr-102 v3"),
            ("P_sojae", "P. sojae P6497"), ("P_agathidicida_chr", "P. agathidicida 3770"),
            ("P_capsici_pcap41", "P. capsici Pcap_4.1"), ("P_infestans_1306", "P. infestans 1306"),
            ("P_sorghi", "P. sorghi P6")]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.6, 3.0), layout="constrained")
    x = range(len(gens)); w = 0.38
    fo = [one(rows, section="genomes2026", metric="secretome_frac", group=f"{g}_orfs") for g, _ in gens]
    fp = [one(rows, section="genomes2026", metric="secretome_frac", group=f"{g}_proteome") for g, _ in gens]
    a1.bar([i - w / 2 for i in x], fo, w, color=C_GREY, edgecolor="black", linewidth=0.5, label="six-frame ORFs")
    a1.bar([i + w / 2 for i in x], fp, w, color=C_EH, hatch="///", edgecolor="black", linewidth=0.5,
           label="annotated proteome")
    a1.set_xticks(list(x)); a1.set_xticklabels([l for _, l in gens], rotation=40, ha="right",
                                               fontsize=6, style="italic")
    a1.set_ylabel("secretome (% of input sequences)")
    a1.set_title("a  spurious ORFs dilute the secretome", loc="left", fontsize=8)
    a1.set_ylim(0, max(fp) * 1.3)
    a1.legend(frameon=False, fontsize=6, loc="upper center", ncol=2)
    ratio = [one(rows, section="genomes2026", metric="rxlr", group=f"{g}_orfs")
             / one(rows, section="genomes2026", metric="rxlr", group=f"{g}_proteome") for g, _ in gens]
    a2.bar(list(x), ratio, 0.6, color=C_EH, edgecolor="black", linewidth=0.5)
    a2.axhline(1, color="black", linewidth=0.8, linestyle="--")
    for i, r in enumerate(ratio):
        a2.annotate(f"{r:.2f}", (i, r), textcoords="offset points", xytext=(0, 3),
                    ha="center", fontsize=6.5)
    a2.set_xticks(list(x)); a2.set_xticklabels([l for _, l in gens], rotation=40, ha="right",
                                               fontsize=6, style="italic")
    a2.set_ylabel("RxLR candidates, ORFs / proteome")
    a2.set_ylim(0, max(ratio) * 1.15)
    a2.set_title("b  ORF input finds more RxLRs on every assembly", loc="left", fontsize=8)
    save(fig, out, "figureS2_input_type")


'''

FIGS5 = '''def figS5(rows, out):
    """RXLR, CRN and WY counts for the eight assemblies of the source Table 3,
    six-frame ORF input, one pipeline, one threshold set; ordered by ORF count."""
    gens = [("P_agathidicida_v2", "P. agathidicida NZFS3770"), ("P_capsici_v11", "P. capsici LT1534"),
            ("P_ramorum_v1", "P. ramorum Pr-102 v1"), ("P_ramorum_v3", "P. ramorum Pr-102 v3"),
            ("P_melonis", "P. melonis"), ("P_sojae", "P. sojae P6497"),
            ("P_infestans_1306", "P. infestans 1306"), ("P_sorghi", "P. sorghi P6")]
    fig, ax = plt.subplots(figsize=(6.6, 3.2), layout="constrained")
    w = 0.27
    for k, (cls, col) in enumerate([("rxlr", C_EH), ("crn", C_EP), ("wy", C_EO)]):
        vals = [one(rows, section="genomes2026", metric=cls, group=f"{g}_orfs") for g, _ in gens]
        ax.bar([i + (k - 1) * w for i in range(len(gens))], vals, width=w,
               color=col, edgecolor="black", linewidth=0.4, label=cls.upper())
    ax.set_xticks(range(len(gens)))
    ax.set_xticklabels([l for _, l in gens], rotation=35, ha="right", fontsize=6.5, style="italic")
    ax.set_ylabel("candidates")
    ax.legend(frameon=False, ncol=3, loc="upper left")
    ax.set_title("Eight assemblies, six-frame ORFs, one calibrated threshold per class "
                 "(ordered by ORF count)", fontsize=7.5)
    save(fig, out, "figureS5_species_counts")


'''

# ---- make_figures.py
mf = block(mf, "# -- d: input type", '    save(fig, out, "figure3_validation")', FIG3D, "make_figures: Fig. 3d")
mf = block(mf, "def figS2(rows, out):", "def figS3(rows, out):", FIGS2, "make_figures: Fig. S2")
mf = block(mf, "def figS5(rows, out):", "def figS6(rows, out):", FIGS5, "make_figures: Fig. S5")

# ---- manuscript legends + S2b citation
md = one_sub(md, ws("(**d**) Difference from published RxLR counts by input type."),
    "(**d**) Difference from the published RxLR count for the same isolate:\n"
    "six-frame ORFs (grey) against the annotated proteome (hatched), Table 3.\n"
    "*P. agathidicida* is omitted because its published counts required three\n"
    "predictors to agree; ‡ published count for isolate T30-4.", "legend Fig. 3d")
md = one_sub(md, ws("(**a**) Secretome as a percentage of input sequences. (**b**) Difference from published RxLR counts by input type."),
    "(**a**) Secretome as a percentage of input\n"
    "sequences for the seven assemblies with a public annotation: six-frame ORFs\n"
    "against the annotated proteome of the same assembly. (**b**) RxLR candidates\n"
    "from six-frame ORFs divided by those from the annotated proteome (Table 4);\n"
    "the dashed line marks equality.", "legend Fig. S2")
md = one_sub(md, ws("RxLR, CRN and WY candidate counts across eight genomes under one pipeline and one calibrated threshold per class."),
    "RxLR, CRN and WY candidate counts for the\n"
    "eight assemblies of Table 3 (six-frame ORFs) under one pipeline and one\n"
    "calibrated threshold per class, ordered by ORF count.", "legend Fig. S5")
md = one_sub(md, ws("(1.11–4.08×; Table 4), and the gap"),
    "(1.11–4.08×; Table 4, Supplementary Figure S2b), and the gap", "cite S2b")

# ---- to_bmc Additional-file description
tb = one_sub(tb, ws("secretome fraction and published-count differences by input type (S2),"),
    "secretome fraction and RxLR ratio by input type on the same assembly (S2),", "to_bmc: S2 description")
tb = one_sub(tb, ws("class counts across eight genomes (S5),"),
    "class counts across eight assemblies (S5),", "to_bmc: S5 description")
tb = one_sub(tb, ws("assemblies and full class breakdown for the eight genomes (S1a, S1b),"),
    "assemblies and all class counts for every genome run (S1a), RxLR evidence by\n"
    "group (S1b),", "to_bmc: S1a/S1b description")

# ---- refuse to write a make_figures.py that does not compile
try:
    compile(mf, MF, "exec")
except SyntaxError as e:
    sys.exit(f"make_figures.py would not compile ({e}) -- nothing written")

# ---- write everything, then add the data rows
stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
for path, text in ((MF, mf), (MD, md), (TB, tb)):
    shutil.copy(path, f"{path}.bak_s37d_{stamp}")
    open(path, "w", encoding="utf-8").write(text)
open("scripts/add_rerun_to_summary.py", "w", encoding="utf-8").write(ADD_SCRIPT)
shutil.copy("data/results_summary.tsv", f"data/results_summary.tsv.bak_s37d_{stamp}")
print(f"\nPATCHED {MF}, {MD}, {TB} (backups .bak_s37d_{stamp}); wrote scripts/add_rerun_to_summary.py")
r = subprocess.run([sys.executable, "scripts/add_rerun_to_summary.py"])
if r.returncode:
    sys.exit("add_rerun_to_summary.py failed - figures will not build until it passes")
r = subprocess.run([sys.executable, "-m", "py_compile", MF])
print("make_figures.py compiles" if r.returncode == 0 else "make_figures.py DOES NOT COMPILE")
