#!/usr/bin/env python3
"""Final ROC integration, 2026-11-16: the full ROC curves with bootstrap confidence intervals
become Supplementary Figure S8 and are reported in the Results.

  R1  Results, "Against class-agnostic effector predictors": one new paragraph after the
      paragraph that cites Supplementary Figure S8 (AUC, partial AUC, paired differences, how
      the EffectorHunt curve is built, why effectR is shown as points).
  R2  Supplementary Figure S8 legend replaced (the new figure contains the old one: panel b
      shows the comparator curves at EffectorHunt's background rate).
  R3  paper/to_bmc.py: Additional-file description of S8; AUC and ROC added to Abbreviations
      (the abbreviation edit is skipped, not fatal, if the list is not found).
  R4  scripts/make_figures_bmc.py: additional/FigS8.* is taken from paper/figures/roc_full/.
  R5  scripts/patches/audit_manuscript.py: the "provisional ROC" warning becomes a check of
      every quoted AUC/pAUC value against auc_ci.tsv; two stale messages corrected.

Every number is read from data/benchmark/predictions/roc_curves/ and formatted exactly as
the figure formats it; the patch stops if the files differ from the values reviewed on
2026-11-16, or if a statement in the new text cannot be re-derived on this machine.

Dry run by default (prints every change in full, writes nothing):
    python3 scripts/patches/patch_roc_s8.py
    python3 scripts/patches/patch_roc_s8.py --apply     # backups .bak_roc_<stamp>
Idempotent. If a required anchor is missing, nothing is written. Run from ~/EffectorHunt on main,
after roc-wip has been merged.
"""
import csv, datetime, io, os, re, shutil, sys, textwrap, tokenize

MD, TB, MF, AU = ("paper/EffectorHunt_manuscript.md", "paper/to_bmc.py",
                  "scripts/make_figures_bmc.py", "scripts/patches/audit_manuscript.py")
CURVES = "data/benchmark/predictions/roc_curves"
BENCH = os.path.expanduser(os.environ.get("EH_BENCH", "~/eh_final/bench212"))
APPLY = "--apply" in sys.argv

# ---------------------------------------------------------------- numbers, from the files
REVIEWED = {  # (comparison, metric): (estimate, ci_low, ci_high) as written by roc_bootstrap.py, 2026-11-16
    ("EffectorHunt", "AUC"): ("0.9319", "0.9071", "0.9539"), ("EffectorHunt", "pAUC_5pct"): ("0.5906", "0.5029", "0.6742"),
    ("EffectorO", "AUC"): ("0.8917", "0.8679", "0.9138"), ("EffectorO", "pAUC_5pct"): ("0.3260", "0.2605", "0.3964"),
    ("EffectorP 3.0", "AUC"): ("0.8238", "0.7955", "0.8514"), ("EffectorP 3.0", "pAUC_5pct"): ("0.1675", "0.1164", "0.2262"),
    ("EffectorHunt - EffectorO", "AUC"): ("0.0402", "0.0175", "0.0623"),
    ("EffectorHunt - EffectorO", "pAUC_5pct"): ("0.2647", "0.1688", "0.3597"),
    ("EffectorHunt - EffectorP 3.0", "AUC"): ("0.1081", "0.0777", "0.1387"),
    ("EffectorHunt - EffectorP 3.0", "pAUC_5pct"): ("0.4231", "0.3332", "0.5155"),
}
for need in (f"{CURVES}/auc_ci.tsv", f"{CURVES}/auc_table.tsv", f"{CURVES}/effectorhunt_roc.tsv",
             f"{CURVES}/effectoro_roc.tsv", "paper/figures/roc_full/roc_full.png", "scripts/roc_bootstrap.py", "scripts/make_full_roc.sh"):
    if not os.path.exists(need):
        sys.exit(f"MISSING {need} -- is roc-wip merged into main? nothing written")
with open(f"{CURVES}/auc_ci.tsv") as fh:
    CI = {(r["comparison"], r["metric"]): (r["estimate"], r["ci_low"], r["ci_high"]) for r in csv.DictReader(fh, delimiter="\t")}
if CI != REVIEWED:
    diff = [k for k in REVIEWED if CI.get(k) != REVIEWED[k]] + [k for k in CI if k not in REVIEWED]
    sys.exit(f"NUMBERS CHANGED since the 2026-11-16 review ({diff}) -- nothing written; paste auc_ci.tsv to Claude")
with open(f"{CURVES}/auc_table.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        k = (r["tool"], "AUC")
        if k in CI and (r["AUC"], r["pAUC_5pct_normalised"]) != (CI[k][0], CI[(r["tool"], "pAUC_5pct")][0]):
            sys.exit(f"auc_table.tsv and auc_ci.tsv disagree for {r['tool']} -- re-run scripts/make_full_roc.sh; nothing written")
with open(f"{CURVES}/effectorhunt_roc.tsv") as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))
N_BG = int(rows[-1]["bg"])
unscored = sum(int(b["bg"]) - int(a["bg"]) for a, b in zip(rows, rows[1:]) if b["segment"] != "scored")
UNSC = round(100 * unscored / N_BG)
if (N_BG, int(rows[-1]["tp"]), UNSC) != (2000, 212, 7):
    sys.exit(f"EffectorHunt curve: {rows[-1]['tp']} positives, {N_BG} background, {UNSC}% unscored; "
             "text expects 212, 2000 and 7% -- nothing written")
with open(f"{CURVES}/effectoro_roc.tsv") as fh:
    eo = {(int(r["tp"]), int(r["bg"])) for r in csv.DictReader(fh, delimiter="\t")}
if (189, 502) not in eo:
    sys.exit("EffectorO curve: expected a tied step ending at 189 effectors / 502 background (9 ties at the 0.5 cutoff, "
             "Table 2 uses 493) -- nothing written")
RB = f"{BENCH}/effectr_rebuild/HMM.ids"
if os.path.exists(RB) and os.path.exists(f"{BENCH}/pos212.ids"):
    ids = lambda p: {l.strip().lstrip(">").split()[0] for l in open(p) if l.strip()}
    tp_rebuild, tp_sept = len(ids(RB) & ids(f"{BENCH}/pos212.ids")), len(ids(f"{BENCH}/effectr/RxLR_hmm.ids") & ids(f"{BENCH}/pos212.ids"))
    if (tp_rebuild, tp_sept) != (112, 114):
        sys.exit(f"effectR: rebuild recovers {tp_rebuild}, reported run {tp_sept}; text expects 112 and 114 -- nothing written")
    print("verified here: effectR single-threaded rebuild 112/212, reported run 114/212")
else:
    print(f"!! not re-verified on this machine: effectR rebuild 112 vs 114 ({RB} not found); value from the 2026-11-13 check")
f3 = lambda x: f"{float(x):.3f}"                       # the figure's own formatting
def v(comp, metric, ci95=False):
    e, lo, hi = CI[(comp, metric)]
    return f"{f3(e)} ({'95% CI ' if ci95 else ''}{f3(lo)}–{f3(hi)})"
print(f"numbers verified against {CURVES}/ (10 bootstrap rows, auc_table, {UNSC}% of the background axis unscored, "
      "EffectorO tie 493-502)\n")

EH, EO, EP = "EffectorHunt", "EffectorO", "EffectorP 3.0"
wrap = lambda t: textwrap.fill(" ".join(t.split()), 79, break_on_hyphens=False, break_long_words=False)
R1_NEW = wrap(f"""
Sweeping each tool's own score gives complete receiver operating characteristic (ROC) curves
(Supplementary Figure S8). The area under the curve (AUC) is {v(EH, 'AUC', True)} for EffectorHunt,
{v(EO, 'AUC')} for EffectorO and {v(EP, 'AUC')} for EffectorP 3.0; EffectorHunt exceeds EffectorO by
{v(EH + ' - ' + EO, 'AUC')} and EffectorP 3.0 by {v(EH + ' - ' + EP, 'AUC')}. The tools differ most at the
low background rates that matter at genome scale: the partial AUC up to 5% background, normalised
to 0–1, is {v(EH, 'pAUC_5pct')} for EffectorHunt against {v(EO, 'pAUC_5pct')} and {v(EP, 'pAUC_5pct')},
differences of {v(EH + ' - ' + EO, 'pAUC_5pct')} and {v(EH + ' - ' + EP, 'pAUC_5pct')}. Confidence
intervals are percentile intervals from 2,000 bootstrap replicates that resample effectors and
background proteins separately and score all three tools on each resample
(`scripts/roc_bootstrap.py`). They treat proteins as independent, so homology among the curated
effectors is likely to make them too narrow; the AUC difference from EffectorO, whose lower
bound is {f3(CI[(EH + ' - ' + EO, 'AUC')][1])}, is the result most exposed to this. EffectorHunt has no
single score. Its curve ranks `RXLR` motif calls first, then calls by the relaxed RxLR-family motif
classes, each ordered by WY-domain bit score, and then lowers the WY threshold; it therefore passes
through the default setting by construction, and proteins without a WY score ({UNSC}% of the
background axis) are tied and drawn as straight lines. effectR is shown at its two reported
operating points only: it rebuilds its HMM from its own regular-expression hits on every run and
retains no per-protein score, and a deterministic single-threaded rebuild on the same input
recovered 112 rather than 114 of the 212 effectors.
""")
R2_NEW = wrap("""
**Supplementary Figure S8.** Full ROC curves on the 212-effector benchmark. Sensitivity on the 212
curated RxLR effectors against the false-positive rate on the 2,000 secreted background proteins;
shuffled decoys are not used as negatives. **a** The whole ROC space. **b** The region up to 5%
background, where the tools differ. Solid lines sweep a tool's own score: EffectorO's effector
probability; EffectorP 3.0's effector probability, or one minus its non-effector probability where
no effector probability is printed; for EffectorHunt, `RXLR` motif calls and then the relaxed
RxLR-family motif calls, each ordered by WY-domain bit score, followed by the WY threshold. Dashed
segments join proteins to which a tool gives no score; they are tied and drawn straight, the
standard ROC treatment of ties. Markers show the default settings of Table 2, with Wilson 95%
confidence intervals in **b**; the vertical line marks EffectorHunt's background rate. EffectorO
gives nine background proteins a probability of exactly 0.5, its cutoff, without calling them, so
its marker (493 background calls) lies within a tied step of its curve that ends at 502. effectR is
shown as points because it rebuilds its HMM on every run and reports no per-protein score. The key
gives the area under each curve and the partial area up to 5% background (normalised to 0–1), with
95% confidence intervals from 2,000 paired, stratified bootstrap replicates. A curve is drawn only
after `scripts/roc_curve_check.py` reproduces that tool's Table 2 calls from its scores; the figure
is regenerated by `scripts/make_full_roc.sh`.
""")

# ---------------------------------------------------------------- helpers
flat = lambda t: " ".join(t.split())
ws = lambda t: r"\s+".join(re.escape(w) for w in t.split())
files = {p: open(p, encoding="utf-8").read() for p in (MD, TB, MF, AU)}
orig = dict(files)
missing, skipped, done = [], [], 0

def in_string(src, pos):
    starts = [0]
    for line in src.splitlines(True):
        starts.append(starts[-1] + len(line))
    off = lambda rc: starts[rc[0] - 1] + rc[1]
    kinds = {tokenize.STRING} | {getattr(tokenize, k) for k in ("FSTRING_MIDDLE",) if hasattr(tokenize, k)}
    return any(t.type in kinds and off(t.start) <= pos < off(t.end)
               for t in tokenize.generate_tokens(io.StringIO(src).readline))

def show(name, path, old, new, full=False):
    cut = (lambda t: t) if full else (lambda t: t if len(t) < 400 else t[:400] + " …")
    print(f"== {name}   [{path}]")
    if old: print("   - " + cut(flat(old)))
    print("   + " + cut(flat(new)) + "\n")

# ---------------------------------------------------------------- R1 Results paragraph
md = files[MD]
if "Sweeping each tool's own score gives complete" in flat(md):
    print("ALREADY  R1 Results paragraph")
else:
    hits = list(re.finditer(ws("Supplementary Figure S8). No cutoff of either tool's score gives more"), md))
    if len(hits) != 1:
        missing.append(f"R1: anchor sentence found {len(hits)} times in {MD}")
    else:
        end = md.find("\n\n", hits[0].end())
        start = md.rfind("\n\n", 0, hits[0].start()) + 2
        if end < 0:
            missing.append("R1: could not find the end of the anchor paragraph")
        else:
            print(f"== R1 new paragraph   [{MD}]   inserted after this existing paragraph (kept unchanged):")
            print(textwrap.indent(md[start:end], "   | ") + "\n   + NEW:\n" + textwrap.indent(R1_NEW, "   + ") + "\n")
            md = md[:end] + "\n\n" + R1_NEW + md[end:]; done += 1

# ---------------------------------------------------------------- R2 legend
if "Full ROC curves on the 212-effector benchmark" in flat(md):
    print("ALREADY  R2 Supplementary Figure S8 legend")
else:
    hits = [m.start() for m in re.finditer(r"^\*\*Supplementary Figure S8\.\*\*", md, flags=re.M)]
    if len(hits) != 1:
        missing.append(f"R2: S8 legend found {len(hits)} times in {MD}")
    else:
        i = hits[0]
        nxt = re.search(r"^(\*\*Supplementary (Figure|Table) S|#+ )", md[i + 10:], flags=re.M)
        j = i + 10 + nxt.start() if nxt else -1
        old = md[i:j].rstrip() if j > 0 else ""
        if j < 0 or len(old) > 4000:
            missing.append("R2: could not find the end of the S8 legend")
        else:
            words = flat(old).split()
            clash = [" ".join(words[k:k + 8]) for k in range(0, max(1, len(words) - 8), 4)
                     if " ".join(words[k:k + 8]) in flat(files[TB])]
            if clash:
                missing.append(f"R2: paper/to_bmc.py has an exact-match edit on the old legend ({clash[0]!r}); "
                               "the build would fail -- paste this line to Claude")
            else:
                print(f"== R2 Supplementary Figure S8 legend   [{MD}]\n   - OLD (removed in full):")
                print(textwrap.indent(old, "   - ") + "\n   + NEW:\n" + textwrap.indent(R2_NEW, "   + ") + "\n")
                md = md[:i] + R2_NEW + "\n\n" + md[j:]; done += 1
files[MD] = md

# ---------------------------------------------------------------- R3 to_bmc.py
tb = files[TB]
if "full ROC curves with bootstrap confidence" in flat(tb):
    print("ALREADY  R3 Additional-file description")
else:
    hits = list(re.finditer(r"the ROC-space comparison with comparator(\s+)curves \(S8\)", tb))
    if len(hits) != 1 or not in_string(tb, hits[0].start()):
        missing.append(f"R3: Additional-file description of S8 found {len(hits)} times in {TB} (or not inside a string)")
    else:
        m = hits[0]; new = f"full ROC curves with bootstrap confidence{m.group(1)}intervals (S8)"
        show("R3 Additional-file description", TB, m.group(0), new)
        tb = tb[:m.start()] + new + tb[m.end():]; done += 1
if re.search(r"^ROC: ", tb, flags=re.M) or "ROC: receiver" in tb:
    print("ALREADY  R3b abbreviations")
else:
    m = re.search(r"HMM: hidden Markov model(\s+)ORF: open reading frame", tb)
    a_ = re.search(r"aa: amino acids(\s+)", tb)
    if m and a_ and m.group(1) == a_.group(1) and in_string(tb, m.start()) and in_string(tb, a_.start()) \
            and tb.count("ORF: open reading frame") == 1 and tb.count("aa: amino acids") == 1:
        sep = m.group(1)
        tb = tb.replace("ORF: open reading frame", "ORF: open reading frame" + sep + "ROC: receiver operating characteristic")
        tb = tb.replace("aa: amino acids" + sep, "aa: amino acids" + sep + "AUC: area under the ROC curve" + sep)
        print(f"== R3b abbreviations   [{TB}]\n   + AUC: area under the ROC curve (after aa)\n"
              "   + ROC: receiver operating characteristic (after ORF)\n"); done += 1
    else:
        skipped.append("R3b: Abbreviations list not found in the expected form in paper/to_bmc.py -- AUC and ROC are "
                       "defined in the text; tell Claude so they can be added to the list by hand")
files[TB] = tb

# ---------------------------------------------------------------- R4 make_figures_bmc.py
mf = files[MF]
if "roc_full" in mf:
    print("ALREADY  R4 FigS8 from roc_full")
else:
    hits = list(re.finditer(r'^([ \t]+)print\("  s8     -> additional/FigS8 \(roc_space_figure\.py\)"\)[ \t]*\n', mf, flags=re.M))
    if len(hits) != 1:
        missing.append(f"R4: the FigS8 print line found {len(hits)} times in {MF}")
    else:
        m = hits[0]; ind = m.group(1)
        block = textwrap.indent(textwrap.dedent('''\
            # 2026-11-16: Supplementary Figure S8 is the full-ROC figure (scripts/make_full_roc.sh ->
            # paper/figures/roc_full/, AUC and pAUC with bootstrap CIs). It needs the comparator
            # outputs in ~/eh_final/bench212 and hmmsearch, so it is not redrawn here: the committed
            # files replace the roc_space output copied above.
            import pathlib as _pl, shutil as _sh
            _rf = _pl.Path(__file__).resolve().parents[1] / "paper" / "figures" / "roc_full"
            _n = 0
            for _ext in ("png", "pdf", "tif"):
                if (_rf / f"roc_full.{_ext}").exists():
                    _sh.copy2(_rf / f"roc_full.{_ext}", DIRS["add"] / f"FigS8.{_ext}")
                    _n += 1
            print(f"  s8     -> additional/FigS8 replaced by paper/figures/roc_full ({_n} files)" if _n else
                  "!! Fig. S8: paper/figures/roc_full/roc_full.* not found - run scripts/make_full_roc.sh")
            '''), ind)
        show("R4 FigS8 taken from roc_full", MF, "", "13 lines added after: " + m.group(0).strip())
        mf = mf[:m.end()] + block + mf[m.end():]; done += 1
files[MF] = mf

# ---------------------------------------------------------------- R5 audit
au = files[AU]
AUD = [("R5a audit: ROC values checked against auc_ci.tsv",
 '''for s in ["0.931", "0.565", "0.892", "0.326", "pAUC"]:
    if s in md:
        say("WARN", f"provisional full-ROC value '{s}' in the manuscript", "full ROC curves are not final (roc-full-curves-2026-11-05)")
''',
 '''ci_path = os.path.join(os.path.dirname(a.summary) or ".", "benchmark", "predictions", "roc_curves", "auc_ci.tsv")
if os.path.exists(ci_path):          # Supplementary Figure S8: every quoted AUC / pAUC value and interval
    f3 = lambda x: f"{float(x):.3f}"
    with open(ci_path) as fh:
        for r in csv.DictReader(fh, delimiter="\\t"):
            e, lo, hi = f3(r["estimate"]), f3(r["ci_low"]), f3(r["ci_high"])
            present(f"ROC {r['comparison']} {r['metric']}", [f"{e} ({lo}-{hi})", f"{e} (95% CI {lo}-{hi})"])
    say("FAIL" if "Full ROC curves on the 212-effector benchmark" not in MDN else "PASS",
        "Supplementary Figure S8 legend describes the full-ROC figure")
else:
    say("SKIP", "ROC values (Supplementary Figure S8)", f"{ci_path} not found")
''', "ci_path = os.path.join"),
 ("R5b audit: corrected message", '("6-14 times", "corrected range is 5.6-13.7")', '("6-14 times", "corrected range is 5.6-13.6")', "is 5.6-13.6"),
 ("R5c audit: recognise the model-library section",
  'r"Loop 1|frozen (model )?(library|registry)"', 'r"Loop 1|model library built once|frozen (model )?(library|registry)"',
  "model library built once"),
 ("R5d audit: docstring", "hygiene: stale strings, provisional ROC numbers,", "hygiene: stale strings, ROC values against auc_ci.tsv,", "ROC values against auc_ci.tsv")]
for name, old, new, key in AUD:
    if key in au:
        print(f"ALREADY  {name}"); continue
    if au.count(old) != 1:
        missing.append(f"{name}: anchor found {au.count(old)} times in {AU}"); continue
    show(name, AU, old, new); au = au.replace(old, new); done += 1
files[AU] = au

# ---------------------------------------------------------------- write
for p in (TB, MF, AU):
    if files[p] != orig[p]:
        try:
            compile(files[p], p, "exec")
        except SyntaxError as e:
            sys.exit(f"{p} would not compile after the edit ({e}) -- nothing written")
for s in skipped:
    print("SKIPPED  " + s)
if missing:
    print("\nANCHORS MISSING -- nothing written:\n  " + "\n  ".join(missing)); sys.exit(1)
changed = [p for p in files if files[p] != orig[p]]
if not APPLY:
    print(f"DRY RUN: {done} edits ready in {len(changed)} files, nothing written. Re-run with --apply."); sys.exit(0)
stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
for p in changed:
    shutil.copy(p, f"{p}.bak_roc_{stamp}"); open(p, "w", encoding="utf-8").write(files[p])
print(f"PATCHED {done} edits in {', '.join(changed) or 'no files'} (backups .bak_roc_{stamp})")
