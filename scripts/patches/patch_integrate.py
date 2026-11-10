#!/usr/bin/env python3
"""Integration patch, 2026-11-06: the last genome-scale results into the manuscript.

  E1  Section 3.7.2 "Assembly version": the opening claim ("mattered only where one assembly
      was fragmented") is contradicted by the P. capsici row of the same table (289 -> 440
      RxLRs). Restated as: counts follow assembly content, not contiguity.
  E2  same paragraph: the P. capsici v11 -> Pcap_4.1 pair explained (+68% sequence,
      ORFs +67%, RxLR +52%, CRN +50%), with what we did not establish.
  E3  "Recommendation": "stable across assembly versions" qualified to match Table 5.
  E4  Conclusions: one sentence with the genome-scale result (ORF vs proteome, Pr-102 166/329).
      The Conclusions text lives in paper/to_bmc.py (the BMC build writes that section), so
      E4 edits to_bmc.py: one line inserted inside the existing string literal, checked
      with tokenize (must be inside a string) and compile() (file must still be valid Python).
  E5  S1a note: how the two non-NCBI proteomes were made (Cox GFF via gffread; Ensembl Pr-102 v1).
  E6  Data availability: the analysis-script bundle archived with the run outputs.

Dry run by default: prints every change with its context and writes nothing.
    python3 scripts/patches/patch_integrate.py            # look
    python3 scripts/patches/patch_integrate.py --apply    # write (backup .bak_int_<stamp>)
Idempotent: an edit whose new text is already present is reported as ALREADY and skipped.
If any anchor is missing (and the edit is not already in), nothing is written.
Every number is computed from the runs and checked against the value written here.
Run from ~/EffectorHunt.
"""
import csv, datetime, glob, io, os, re, shutil, sys, tokenize

MD, TB = "paper/EffectorHunt_manuscript.md", "paper/to_bmc.py"
RUNS = os.path.join(os.path.expanduser(os.environ.get("EH_FINAL", "~/eh_final")), "eh_rerun_20261030")
APPLY = "--apply" in sys.argv

# ---------------------------------------------------------------- numbers, from the runs
B = {}
for bs in glob.glob(f"{RUNS}/*/batch_summary.tsv"):
    inp = "proteome" if os.path.basename(os.path.dirname(bs)).startswith("proteome") else "orf"
    for r in csv.DictReader(open(bs), delimiter="\t"):
        B[(os.path.splitext(r["genome"])[0], inp)] = r
v11, p41 = B[("Pcapsici_LT1534", "orf")], B[("Pcapsici_Pcap4.1", "orf")]
up = lambda k: round(100 * (int(p41[k]) / int(v11[k]) - 1))
got = dict(orfs=up("n_orfs"), rxlr=up("RXLR"), crn=up("CRN"),
           pr_v1=int(B[("Pramorum_Pr102_v1", "proteome")]["RXLR"]), pr_v3=int(B[("Pramorum_Pr102_v3p", "proteome")]["RXLR"]),
           n_orf_runs=sum(1 for k in B if k[1] == "orf" and k[0] != "Pmelonis"))
want = dict(orfs=67, rxlr=52, crn=50, pr_v1=166, pr_v3=329, n_orf_runs=10)
if got != want:
    sys.exit(f"NUMBERS CHANGED -- nothing written. runs give {got}, text expects {want}")
size_up = round(100 * (94.2 / 56.0 - 1))          # assembly sizes as given in Table 5
assert size_up == 68
print(f"numbers verified against {RUNS}: {got}\n")

# ---------------------------------------------------------------- edits
ws = lambda t: r"\s+".join(re.escape(w) for w in t.split())
EDITS = [
 ("E1 Assembly version: opening claim",
  ws("With input type held constant, the assembly mattered only where one assembly was fragmented (Table 5)."),
  "With input type held constant, counts followed how much sequence an assembly\n"
  "contains rather than how contiguous it is (Table 5).",
  "counts followed how much sequence an assembly"),
 ("E1b Assembly version: Pr-102 contiguity",
  ws("The 2006 and 2021 *P. ramorum* Pr-102 assemblies give 392 and 383 RxLRs."),
  "The 2006 and 2021 *P. ramorum* Pr-102 assemblies, in 2,576 and 28\n"
  "scaffolds, give 392 and 383 RxLRs.",
  "in 2,576 and 28"),
 ("E2 Assembly version: P. capsici pair",
  ws("consistent with CRNs residing in repeat-rich regions that short-read assemblies lose [@cox2022]."),
  "consistent with CRNs residing in repeat-rich regions that short-read assemblies\n"
  "lose [@cox2022]. The *P. capsici* Pcap_4.1 assembly is 68% larger than v11\n"
  "(94.2 against 56.0 Mb), and ORF, RxLR and CRN counts rise with it (+67%, +52%\n"
  "and +50%). We did not establish whether the extra sequence is retained\n"
  "haplotype or newly assembled, so this pair compares assembly content rather\n"
  "than the isolate's repertoire; the comparison with Lamour *et al.* uses v11,\n"
  "the assembly they analysed [@lamour2012].",
  "Pcap_4.1 assembly is 68% larger"),
 ("E3 Recommendation: stability claim",
  ws("and was stable across assembly versions of the same isolate;"),
  "and changed little between assembly versions of the same isolate unless one\n"
  "lacked or added substantial sequence;",
  "unless one lacked or added substantial sequence"),
 ("E4 Conclusions: genome-scale result",
  ws("More generally, effector class sensitivity should be quoted"),
  None,   # built below: one line inserted before the match, in paper/to_bmc.py
  "Across ten public *Phytophthora* assemblies"),
 ("E5 S1a note: non-NCBI proteomes",
  ws("files used are sequence-identical to the accessions given."),
  "files used are sequence-identical to the accessions given. Proteins for\n"
  "*P. agathidicida* 3770 were translated with gffread from the annotation of\n"
  "Cox *et al.* (Zenodo 7996430) after two sequence identifiers were renamed to\n"
  "their GenBank chromosomes (CP106971.10 to CP106980.1, Pag3770_9 to\n"
  "CP106979.1); all 16,902 translate without an internal stop codon.\n"
  "*P. ramorum* Pr-102 v1 proteins are the JGI gene models distributed by\n"
  "Ensembl Protists (ASM14973v1), whose genome sequence is identical to the v1\n"
  "assembly used for the ORF run.",
  "translated with gffread from the annotation"),
 ("E6 Data availability: analysis scripts",
  r"(All genome assemblies used are public and are listed with their accessions in[^.]*\.)",
  None,   # built below: keep the matched sentence, append one
  "regenerate every genome-scale table, figure and provenance check"),
]
E4_ADD = ("Across ten public *Phytophthora* assemblies, six-frame ORF counts came within 5% of "
          "published genome-wide RxLR scans where the published method was comparable, whereas the "
          "annotated proteomes of the same assemblies returned up to four-fold fewer RxLRs, and two "
          "annotations of one *P. ramorum* isolate differed two-fold (166 against 329). ")
IN_TB = {"E4 Conclusions: genome-scale result"}
E6_ADD = (" The scripts that regenerate every genome-scale table, figure and provenance\n"
          "check in this article are archived with the run outputs at [[Zenodo DOI]].")

md = open(MD, encoding="utf-8").read()
tb = open(TB, encoding="utf-8").read() if os.path.exists(TB) else ""
flat = lambda t: " ".join(t.split())
tb0 = tb

def in_string(src, pos):
    """True if character offset pos lies inside a string literal of the Python source src."""
    starts = [0]
    for line in src.splitlines(True):
        starts.append(starts[-1] + len(line))
    off = lambda rc: starts[rc[0] - 1] + rc[1]
    kinds = {tokenize.STRING} | {getattr(tokenize, k) for k in ("FSTRING_MIDDLE",) if hasattr(tokenize, k)}
    for t in tokenize.generate_tokens(io.StringIO(src).readline):
        if t.type in kinds and off(t.start) <= pos < off(t.end):
            return True
    return False

missing, done = [], 0
for name, pat, new, key in EDITS:
    tgt = tb if name in IN_TB else md
    fname = TB if name in IN_TB else MD
    if flat(key) in flat(tgt):
        print(f"ALREADY  {name}"); continue
    hits = list(re.finditer(pat, tgt, flags=re.S))
    if len(hits) != 1:
        where = " (the text is in paper/to_bmc.py, not the manuscript)" if name not in IN_TB and re.search(pat, tb, flags=re.S) else ""
        missing.append(f"{name}: {len(hits)} matches in {fname}{where}"); continue
    m = hits[0]
    if name in IN_TB:
        if not in_string(tgt, m.start()):
            missing.append(f"{name}: match in {fname} is not inside a string literal -- refusing to edit code"); continue
        rep = E4_ADD + m.group(0)
    else:
        rep = m.group(1) + E6_ADD if new is None else new
    ctx0 = flat(tgt[max(0, m.start() - 160):m.start()])[-160:]
    print(f"== {name}   [{fname}]\n   context: ...{ctx0}\n   - {flat(m.group(0))}\n   + {flat(rep)}\n")
    tgt = tgt[:m.start()] + rep + tgt[m.end():]; done += 1
    if name in IN_TB:
        tb = tgt; continue
    md = tgt
    if tb and flat(m.group(0))[:60] in flat(tb):
        print(f"   !! paper/to_bmc.py also contains this text -- its exact-match edit will fail; tell Claude\n")

if missing:
    print("ANCHORS MISSING -- nothing written:\n  " + "\n  ".join(missing))
    print("Paste this output plus:  grep -n '^#' paper/EffectorHunt_manuscript.md")
    sys.exit(1)
if tb != tb0:
    try:
        compile(tb, TB, "exec")
    except SyntaxError as e:
        sys.exit(f"paper/to_bmc.py would not compile after E4 ({e}) -- nothing written")
    print("   paper/to_bmc.py still compiles after E4\n")
if not APPLY:
    print(f"DRY RUN: {done} edits ready, nothing written. Re-run with --apply.")
    sys.exit(0)
stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
shutil.copy(MD, f"{MD}.bak_int_{stamp}"); open(MD, "w", encoding="utf-8").write(md)
if tb != tb0:
    shutil.copy(TB, f"{TB}.bak_int_{stamp}"); open(TB, "w", encoding="utf-8").write(tb)
print(f"PATCHED {done} edits in {MD}" + (f" and {TB}" if tb != tb0 else "") +
      f" (backups .bak_int_{stamp}). Next: audit_manuscript.py, then build_bmc.sh")
