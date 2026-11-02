#!/usr/bin/env python3
"""Follow-up to patch_s37.py: remove the stale S1b, rename S1c -> S1b, fix the
data-availability sentence, the Discussion clause on published counts and the
citation-appendix row for Lamour 2012. Stops if any anchor is missing.

Usage: python3 patch_s37b.py paper/EffectorHunt_manuscript.md
"""
import sys, re, shutil, datetime

p = sys.argv[1]
s = open(p, encoding='utf-8').read()
orig = s

def ws(text):  # regex for text that may be re-wrapped across lines
    return r'\s+'.join(re.escape(w) for w in text.split())

def sub1(pattern, repl, what, flags=re.S):
    global s
    n = len(re.findall(pattern, s, flags))
    if n != 1:
        sys.exit(f"ANCHOR {what}: found {n} matches, expected 1 -- nothing changed")
    old = re.search(pattern, s, flags).group(0)
    s = re.sub(pattern, lambda m: repl, s, count=1, flags=flags)
    print(f"\n== {what}\n-- old: {' '.join(old.split())[:400]}\n-- new: {' '.join(repl.split())[:400]}")

# 1) delete the stale S1b block (caption up to the S1c caption)
sub1(re.escape("**Supplementary Table S1b.** Full class breakdown") + r".*?(?=\*\*Supplementary Table S1c\.\*\*)",
     "", "delete old S1b")

# 2) rename S1c -> S1b everywhere (caption + text reference)
n = s.count("Supplementary Table S1c")
if n < 2:
    sys.exit(f"ANCHOR rename: 'Supplementary Table S1c' found {n} times, expected >=2 -- nothing changed")
s = s.replace("Supplementary Table S1c", "Supplementary Table S1b")
print(f"\n== renamed S1c -> S1b ({n} places)")

# 3) data availability
sub1(ws('Table 3 and Supplementary Table S1; the two marked "local" there (*P. agathidicida* NZFS3770 and *P. melonis*) are available from the corresponding author on request.'),
     'Table 3 and Supplementary Table S1a. The *P. melonis* assembly, marked\n'
     '"local" there, is available from the corresponding author on request. The\n'
     '*P. agathidicida* 3770 annotation used in Table 4 is that of Cox *et al.*\n'
     '[@cox2022] (Zenodo record 7996430), with two sequence names corrected to the\n'
     'GenBank chromosome accessions.',
     "data availability")

# 4) Discussion clause: replace from the phrase up to the next ';' or '.'
sub1(ws("RxLR counts differ from published figures by") + r"[^;.]*",
     "RxLR counts depend on input type: six-frame ORF counts come within 5% of\n"
     "published genome-wide scans where the methods are comparable, and annotated\n"
     "proteomes return up to four-fold fewer on the same assembly",
     "Discussion clause on published counts")

# 5) citation appendix row 9
sub1(re.escape("verify 357 in Lamour"),
     "357 verified in Lamour et al. 2012, MPMI 25(10):1350–1360 (ORF-based RxLR rule)",
     "appendix row 9")

stamp = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy(p, f"{p}.bak_s37b_{stamp}")
open(p, 'w', encoding='utf-8').write(s)
print(f"\nPATCHED {p} (backup .bak_s37b_{stamp})")
print("\n== remaining checks:")
for n, line in enumerate(s.splitlines(), 1):
    if re.search(r"NA1|S1c|Full class breakdown|−6\.3|−12\.0", line):
        print(f"{n:5d}: {line[:140]}")
print("== supplementary table captions:")
for n, line in enumerate(s.splitlines(), 1):
    if line.startswith("**Supplementary Table"):
        print(f"{n:5d}: {line[:80]}")
