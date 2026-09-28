#!/usr/bin/env python3
"""Render the manuscript tables as high-resolution images.

NOT FOR THE JOURNAL SUBMISSION. Journals require editable tables: they are
typeset by production, read by screen readers, and reviewers copy values from
them. A table submitted as an image is routinely returned by the editorial
office. The .docx built by paper/build_docx.sh contains real Word tables and
that is what should be submitted.

These images are for slides, posters and the graphical abstract, where a
picture of a table is the right object.

    python3 scripts/make_table_images.py --outdir paper/tables
    python3 scripts/make_table_images.py --outdir paper/tables --dpi 600

Tables are parsed from paper/EffectorHunt_manuscript.md, so they cannot drift
from the manuscript - edit the markdown, re-render.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    sys.exit("matplotlib required:  pip install --user matplotlib")

REPO = Path(__file__).resolve().parent.parent
MD = REPO / "paper" / "EffectorHunt_manuscript.md"

HEAD_BG = "#2A6F97"
HEAD_FG = "white"
ROW_A = "#FFFFFF"
ROW_B = "#EEF4F8"
EDGE = "#C7D3DC"
HILITE = "#FDEDEC"      # rows worth the reader's eye


def parse_tables(text):
    """Pull every pipe table out of the markdown, with its caption."""
    out = []
    lines = text.split("\n")
    i = 0
    while i < len(lines):
        if lines[i].startswith("|") and i + 1 < len(lines) and \
                re.match(r"^\|[\s:|-]+\|$", lines[i + 1]):
            # walk back for the nearest **Table N.** caption
            cap = ""
            for j in range(i - 1, max(-1, i - 8), -1):
                m = re.search(r"\*\*((?:Supplementary )?Table S?\d+)\.\*\*\s*(.*)",
                              lines[j])
                if m:
                    cap = f"{m.group(1)}. {m.group(2)}".strip()
                    # caption may wrap over following lines
                    k = j + 1
                    while k < i and lines[k].strip() and not lines[k].startswith("|"):
                        cap += " " + lines[k].strip()
                        k += 1
                    break
            hdr = [c.strip() for c in lines[i].strip("|").split("|")]
            body, i = [], i + 2
            while i < len(lines) and lines[i].startswith("|"):
                body.append([c.strip() for c in lines[i].strip("|").split("|")])
                i += 1
            out.append((cap, hdr, body))
        else:
            i += 1
    return out


def clean(s):
    """Strip markdown emphasis and citation keys for display."""
    s = re.sub(r"\[@[^\]]+\]", "", s)
    s = s.replace("**", "").replace("`", "")
    s = re.sub(r"\*(.+?)\*", r"\1", s)
    return s.strip()


def render(cap, hdr, body, path, dpi):
    hdr = [clean(h) for h in hdr]
    body = [[clean(c) for c in row] for row in body]
    ncol, nrow = len(hdr), len(body)

    # width scales with content; height with row count
    widths = []
    for j in range(ncol):
        longest = max([len(hdr[j])] + [len(r[j]) for r in body if j < len(r)])
        widths.append(max(0.55, min(2.6, 0.085 * longest + 0.35)))
    fig_w = sum(widths) + 0.4
    fig_h = 0.34 * (nrow + 1) + 1.05

    fig, ax = plt.subplots(figsize=(fig_w, fig_h), dpi=dpi)
    ax.axis("off")

    tbl = ax.table(cellText=body, colLabels=hdr, cellLoc="center",
                   colWidths=[w / sum(widths) for w in widths], loc="center")
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(8.5)
    tbl.scale(1, 1.55)

    for (r, c), cell in tbl.get_celld().items():
        cell.set_edgecolor(EDGE)
        cell.set_linewidth(0.6)
        if r == 0:
            cell.set_facecolor(HEAD_BG)
            cell.set_text_props(color=HEAD_FG, fontweight="bold")
            cell.set_height(cell.get_height() * 1.15)
        else:
            row = body[r - 1]
            # highlight the row the reader should notice: a bolded first cell
            # in the source markdown, or a proteome row in the species tables
            hot = any("proteome" == x for x in row) and "input" in " ".join(hdr).lower()
            cell.set_facecolor(HILITE if hot else (ROW_A if r % 2 else ROW_B))
            if c == 0:
                cell.set_text_props(ha="left", style="italic")
                cell.PAD = 0.04

    if cap:
        fig.suptitle(cap, fontsize=8, y=0.995, ha="center", va="top",
                     wrap=True, color="#1d2731")
    fig.savefig(path, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default=str(REPO / "paper" / "tables"))
    ap.add_argument("--dpi", type=int, default=400,
                    help="400 is ample for slides; 600 for large-format posters")
    a = ap.parse_args()

    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    tables = parse_tables(MD.read_text())
    if not tables:
        sys.exit(f"no pipe tables found in {MD}")

    print(f"{len(tables)} tables from {MD.name} -> {out}  ({a.dpi} dpi)")
    for n, (cap, hdr, body) in enumerate(tables, 1):
        m = re.match(r"(Supplementary Table S\d+|Table \d+)", cap or "")
        stem = (m.group(1).replace(" ", "_") if m else f"table{n}")
        for ext in ("png", "pdf"):
            render(cap, hdr, body, out / f"{stem}.{ext}", a.dpi)
        print(f"  {stem}  ({len(body)} rows x {len(hdr)} cols)")

    print("\nReminder: submit the .docx tables, not these images.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
