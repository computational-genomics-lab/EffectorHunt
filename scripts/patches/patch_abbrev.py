#!/usr/bin/env python3
"""Add AUC and ROC to the Abbreviations list of the BMC build (paper/to_bmc.py).

The list is a block of ("KEY", "meaning"), lines; line 180 on 2026-11-16 is ("ORF", "open reading frame"),.
  ("ROC", "receiver operating characteristic"),  goes directly after the ORF line;
  ("AUC", "area under the ROC curve"),           goes after the ("aa", ...) line if the block has one,
                                                  otherwise at the top of the block.
Both are defined at first use in the Results paragraph added by patch_roc_s8.py.

Dry run by default; --apply writes (backup .bak_abbr_<stamp>). Idempotent. Stops without writing if
the block is not found exactly once or the file would no longer compile. Run from ~/EffectorHunt.
"""
import datetime, re, shutil, sys

TB = "paper/to_bmc.py"
APPLY = "--apply" in sys.argv
src = open(TB, encoding="utf-8").read()
L = src.split("\n")
ENTRY = re.compile(r'^(\s*)\("([^"]+)",\s*"([^"]+)"\),?\s*(#.*)?$')

have = {m.group(2) for m in map(ENTRY.match, L) if m}
orf = [i for i, l in enumerate(L) if re.match(r'^\s*\("ORF",\s*"open reading frame"\),\s*$', l)]
if len(orf) != 1:
    sys.exit(f'ANCHOR: ("ORF", "open reading frame"), found {len(orf)} times in {TB} -- nothing written')
i = orf[0]
a = i
while a > 0 and ENTRY.match(L[a - 1]):
    a -= 1
b = i
while b + 1 < len(L) and ENTRY.match(L[b + 1]):
    b += 1
block = [ENTRY.match(l).group(2) for l in L[a:b + 1]]
print(f"abbreviation block: lines {a + 1}-{b + 1} of {TB}: {', '.join(block)}")
if len(block) < 3:
    sys.exit("the block around the ORF line has fewer than 3 entries -- not the list expected; nothing written")
indent = ENTRY.match(L[i]).group(1)
todo = []
if "ROC" not in have:
    todo.append((i + 1, f'{indent}("ROC", "receiver operating characteristic"),', "after ORF"))
else:
    print("ALREADY  ROC")
if "AUC" not in have:
    aa = [k for k in range(a, b + 1) if ENTRY.match(L[k]).group(2) == "aa"]
    pos = aa[0] + 1 if aa else a
    todo.append((pos, f'{indent}("AUC", "area under the ROC curve"),', "after aa" if aa else "at the top of the block"))
else:
    print("ALREADY  AUC")
for pos, line, where in sorted(todo, reverse=True):      # insert from the bottom so positions stay valid
    L.insert(pos, line)
    print(f"== insert {where} (line {pos + 1}): {line.strip()}")
new = "\n".join(L)
if not todo:
    print("nothing to do"); sys.exit(0)
try:
    compile(new, TB, "exec")
except SyntaxError as e:
    sys.exit(f"{TB} would not compile after the edit ({e}) -- nothing written")
if not APPLY:
    print(f"DRY RUN: {len(todo)} lines ready, nothing written. Re-run with --apply."); sys.exit(0)
stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
shutil.copy(TB, f"{TB}.bak_abbr_{stamp}")
open(TB, "w", encoding="utf-8").write(new)
print(f"PATCHED {TB}: {len(todo)} lines (backup .bak_abbr_{stamp})")
