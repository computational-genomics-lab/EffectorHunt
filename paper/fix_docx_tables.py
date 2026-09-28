#!/usr/bin/env python3
"""Post-process pandoc .docx output so tables span the text width with
column widths proportional to their content.

Pandoc writes tables at content width with near-equal fixed columns, which
Word, LibreOffice and journal PDF converters render with the species column
wrapping ("P. / ramorum / NA1"). Here each column gets a width proportional
to its longest cell (capped, so one long note cannot starve the others), the
table is fixed to the full 16 cm text block, and the header row repeats on
page breaks.

    python3 paper/fix_docx_tables.py file.docx [...]
"""
import sys

from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

TEXT_TWIPS = 9070          # 16.0 cm: A4 minus 2.5 cm margins
CAP, FLOOR = 28, 5         # characters


def set_one(parent, tag, **attrs):
    for e in parent.findall(qn(tag)):
        parent.remove(e)
    e = OxmlElement(tag)
    for k, v in attrs.items():
        e.set(qn(f"w:{k}"), str(v))
    parent.append(e)
    return e


for path in sys.argv[1:]:
    doc = Document(path)
    for t in doc.tables:
        ncol = len(t.columns)
        # minimum: the longest unbreakable token, so no word or number wraps
        # mid-token ("RX/LR", "proteom/e"); then spread what is left in
        # proportion to how much longer each column's longest line is.
        minw = [3] * ncol
        need = [FLOOR] * ncol
        for row in t.rows:
            for j, cell in enumerate(row.cells[:ncol]):
                for line in cell.text.split("\n"):
                    need[j] = max(need[j], min(CAP, len(line)))
                    for tok in line.split():
                        minw[j] = max(minw[j], min(18, len(tok)))
        CH, PAD = 118, 230                       # twips per char at 10 pt (monospace-safe); cell margins
        base = [(m + 1) * CH + PAD for m in minw]   # +1: bold header glyphs are wider
        spare = TEXT_TWIPS - sum(base)
        extra = [max(0, n - m) for n, m in zip(need, minw)]
        if spare > 0 and sum(extra):
            widths = [b + int(spare * e / sum(extra)) for b, e in zip(base, extra)]
        else:   # too wide even at minimum: scale proportionally
            widths = [int(TEXT_TWIPS * b / sum(base)) for b in base]

        tblPr = t._tbl.tblPr
        set_one(tblPr, "w:tblW", type="dxa", w=TEXT_TWIPS)
        set_one(tblPr, "w:tblLayout", type="fixed")
        grid = t._tbl.tblGrid
        for gc, w in zip(grid.findall(qn("w:gridCol")), widths):
            gc.set(qn("w:w"), str(w))
        for row in t.rows:
            for cell, w in zip(row.cells[:ncol], widths):
                tcPr = cell._tc.get_or_add_tcPr()
                set_one(tcPr, "w:tcW", type="dxa", w=w)
        if t.rows:
            trPr = t.rows[0]._tr.get_or_add_trPr()
            if trPr.find(qn("w:tblHeader")) is None:
                trPr.append(OxmlElement("w:tblHeader"))
    doc.save(path)
    print(f"  tables fitted to text width: {path} ({len(doc.tables)})")
