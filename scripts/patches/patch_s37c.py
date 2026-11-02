#!/usr/bin/env python3
"""Third patch for the Section 3.7 rewrite.
 1. Repair the Discussion sentence broken by patch_s37b (stopped at the decimal point in "-19.0").
 2. Cite Fig. 3d in the new Section 3.7.2 directly.
 3. paper/to_bmc.py: drop the obsolete "cite Fig. 3d" edit, and renumber tables
    for the BMC build as 3->4, 4->5, 5->6 (the build inserts the per-species
    recall table as Table 3), instead of the old single 3->5 rename.
Stops without writing anything if an anchor is missing.

Usage (from ~/EffectorHunt): python3 scripts/patches/patch_s37c.py
"""
import re, shutil, datetime, sys

MD, TB = "paper/EffectorHunt_manuscript.md", "paper/to_bmc.py"
md = open(MD, encoding="utf-8").read()
tb = open(TB, encoding="utf-8").read()

def ws(t):
    return r"\s+".join(re.escape(w) for w in t.split())

def one(text, pattern, repl, what):
    hits = re.findall(pattern, text, flags=re.S)
    if len(hits) != 1:
        sys.exit(f"ANCHOR {what}: {len(hits)} matches, expected 1 -- nothing written")
    print(f"\n== {what}\n-- old: {' '.join(hits[0].split())[:300]}\n-- new: {' '.join(repl.split())[:300]}")
    return re.sub(pattern, lambda m: repl, text, count=1, flags=re.S)

# 1. Discussion sentence
md = one(md,
    ws("RxLR counts depend on input type: six-frame ORF counts come within 5% of published genome-wide scans where the methods are comparable, and annotated proteomes return up to four-fold fewer on the same assembly.0% to +16.0%, and annotated proteomes fall 6–12% short of genome-wide scans."),
    "RxLR counts depend on input type: six-frame ORF counts come within 5% of\n"
    "published genome-wide scans where the methods are comparable, while annotated\n"
    "proteomes return up to four-fold fewer RxLRs on the same assembly.",
    "Discussion sentence")

# 2. cite Fig. 3d in 3.7.2
md = one(md, ws("+2.4%; Table 3), and CRN counts fall"),
    "+2.4%; Table 3, Fig. 3d), and CRN counts fall", "cite Fig. 3d in 3.7.2")

# 3a. remove obsolete to_bmc edit
tb = one(tb,
    r'[ \t]*body = sub\(body, "published figures \(Table 3, Supplementary Figure S2\):",\s*'
    r'"published figures \(Table 3, Fig\. 3d; Supplementary Figure S2\):",\s*'
    r'what="CONTENT §3\.7\.2 cite Fig\. 3d \(was never cited\)"\)\n',
    "", "to_bmc: drop old Fig. 3d edit")

# 3b. renumber tables 3,4,5 -> 4,5,6 in one pass
NEW_RENUM = ('    body = re.sub(r"\\bTable ([345])\\b", lambda m: f"Table {int(m.group(1)) + 1}", body)\n'
             '    data_avail = re.sub(r"\\bTable ([345])\\b", lambda m: f"Table {int(m.group(1)) + 1}", data_avail)\n')
tb = one(tb,
    r'[ \t]*body = re\.sub\(r"\\bTable 3\\b", "Table 5", body\)\n'
    r'[ \t]*data_avail = re\.sub\(r"\\bTable 3\\b", "Table 5", data_avail\)\n',
    NEW_RENUM, "to_bmc: renumber 3,4,5 -> 4,5,6")
tb = tb.replace("#    Table 3. The eight-genome table stays Table 4, and the published-count\n"
                "    #    table (was 3, cited after Table 4) becomes Table 5.",
                "#    Table 3. Source Tables 3-5 (Section 3.7: ORF genomes, input type,\n"
                "    #    assembly version) become Tables 4-6.")

stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
for path, text in ((MD, md), (TB, tb)):
    shutil.copy(path, f"{path}.bak_s37c_{stamp}")
    open(path, "w", encoding="utf-8").write(text)
print(f"\nPATCHED {MD} and {TB} (backups .bak_s37c_{stamp})")
