#!/usr/bin/env python3
"""Build paper/bmc/reference-bmc.docx: the Word style template pandoc uses for
the BMC submission. Double line spacing, continuous line numbers, page numbers
in the footer, 12 pt serif body, 2.5 cm margins, A4 - the layout BMC asks for
at submission so reviewers can cite line numbers.

    python3 paper/make_reference_bmc.py      # needs pandoc + python-docx
"""
import os
import subprocess
import sys
from pathlib import Path

try:
    from docx import Document
    from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import Cm, Pt
except ImportError as e:
    sys.exit(f"python-docx import failed ({e}) under {sys.executable}:\n  {sys.executable} -m pip install --user python-docx")

OUT = Path(__file__).resolve().parent / "bmc" / "reference-bmc.docx"
OUT.parent.mkdir(exist_ok=True)
base = OUT.with_name("_pandoc_default.docx")
with open(base, "wb") as fh:
    subprocess.run([os.environ.get("PANDOC", "pandoc"), "--print-default-data-file", "reference.docx"],
                   stdout=fh, check=True)

doc = Document(base)
for name in ("Title",):
    rpr = doc.styles[name].element.get_or_add_rPr()
    for c in rpr.findall(qn("w:color")):
        rpr.remove(c)
for name in ("Normal", "Body Text", "First Paragraph", "Compact", "Bibliography",
             "Abstract", "Title", "Author", "Date", "Block Text"):
    try:
        st = doc.styles[name]
    except KeyError:
        continue
    st.font.name = "Times New Roman"
    st.element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman") if st.element.rPr is not None and st.element.rPr.rFonts is not None else None
    st.font.size = Pt(12)
    pf = st.paragraph_format
    pf.line_spacing_rule = WD_LINE_SPACING.DOUBLE
    pf.space_after = Pt(0)
    pf.space_before = Pt(0)
doc.styles["Title"].font.size = Pt(16)
for lvl, size in ((1, 14), (2, 12), (3, 12)):
    try:
        st = doc.styles[f"Heading {lvl}"]
        st.font.name = "Times New Roman"
        st.font.size = Pt(size)
        st.font.bold = True
        st.font.italic = lvl == 3
        rpr = st.element.get_or_add_rPr()
        for c in rpr.findall(qn("w:color")):
            rpr.remove(c)
        st.paragraph_format.space_before = Pt(12)
        st.paragraph_format.space_after = Pt(6)
    except KeyError:
        pass
# black headings: pandoc's template colours Title and Heading styles (and
# their linked "... Char" styles) blue via w:color / themeColor
for st in doc.styles:
    try:
        nm = st.name or ""
    except Exception:
        continue
    if nm.startswith(("Heading", "Title", "Subtitle")):
        rpr = st.element.find(qn("w:rPr"))
        if rpr is not None:
            for c in rpr.findall(qn("w:color")):
                rpr.remove(c)
# tables single-spaced and smaller so wide tables fit
for name in ("Compact", "Table"):
    try:
        st = doc.styles[name]
        st.font.size = Pt(10)
        st.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
    except KeyError:
        pass

sec = doc.sections[-1]
sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
for side in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
    setattr(sec, side, Cm(2.5))

# continuous line numbering
sectPr = sec._sectPr
for old in sectPr.findall(qn("w:lnNumType")):
    sectPr.remove(old)
ln = OxmlElement("w:lnNumType")
ln.set(qn("w:countBy"), "1")
ln.set(qn("w:restart"), "continuous")
ln.set(qn("w:distance"), "283")  # 0.5 cm
# lnNumType must precede pgNumType/cols/docGrid in sectPr
anchor = sectPr.find(qn("w:pgNumType")) or sectPr.find(qn("w:cols")) or sectPr.find(qn("w:docGrid"))
if anchor is not None:
    anchor.addprevious(ln)
else:
    sectPr.append(ln)

# page number, centred in the footer
p = sec.footer.paragraphs[0] if sec.footer.paragraphs else sec.footer.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
ppr = p._p.get_or_add_pPr()
ppr.append(OxmlElement("w:suppressLineNumbers"))
run = p.add_run()
for tag, text in (("begin", None), (None, "PAGE"), ("end", None)):
    if tag:
        fc = OxmlElement("w:fldChar")
        fc.set(qn("w:fldCharType"), tag)
        run._r.append(fc)
    else:
        it = OxmlElement("w:instrText")
        it.set(qn("xml:space"), "preserve")
        it.text = text
        run._r.append(it)

doc.save(OUT)
base.unlink()
print(f"wrote {OUT}")
