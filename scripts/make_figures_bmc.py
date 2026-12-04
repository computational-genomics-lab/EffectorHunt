#!/usr/bin/env python3
"""Export the manuscript figures in BMC Bioinformatics submission form.

This wraps scripts/make_figures.py rather than editing it, so the figures stay
drawn from exactly the same code and data/results_summary.tsv. Only the output
changes:

  * main-text figures  -> paper/bmc/figures/Fig1.{pdf,tif} ...  (uploaded one
                          file per figure, as BMC requires)
  * supplementary S1-S7 -> paper/bmc/additional/FigS1.png ...   (bundled into
                          Additional file 1 by build_bmc.sh)
  * Fig. S8 (ROC space with comparator curves) is drawn by
    scripts/roc_space_figure.py from data/benchmark/predictions/*_roc.tsv
  * Fig. 2 (two-loop schematic) is drawn outside matplotlib and copied from
    paper/figures/frozen/
  * PDF with TrueType (Type 42) fonts, so text stays editable/searchable
  * TIFF at 600 dpi, RGB, LZW-compressed (BMC accepts TIFF, PDF, EPS, PNG)
  * a font floor (default 6 pt): any text drawn smaller is raised to the floor
  * a report per figure: size in mm against BMC's 170 x 225 mm maximum, the
    smallest font actually drawn, and every pair of overlapping text labels

The overlap check matters because raising small fonts can make hand-placed
labels collide. Any overlap it reports must be looked at before submission.

    python3 scripts/make_figures_bmc.py
    python3 scripts/make_figures_bmc.py --font-floor 7 --only fig2
"""
from __future__ import annotations

import argparse
import itertools
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.text as mtext  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

import make_figures as mf  # noqa: E402

MAX_W_MM, MAX_H_MM = 170.0, 225.0
MM = 25.4

# make_figures key -> (BMC file stem, main text?)
NAMES = {
    "fig1": ("Fig1", True), "fig2": ("Fig2", True), "fig3": ("Fig3", True),
    "fig4": ("Fig4", True),
    "s1": ("FigS1", False), "s2": ("FigS2", False), "s3": ("FigS3", False),
    "s4": ("FigS4", False), "s5": ("FigS5", False), "s6": ("FigS6", False),
    "s7": ("FigS7", False), "figS7": ("FigS7", False),
}

FLOOR = 6.0
_orig_set_fontsize = mtext.Text.set_fontsize


def _floored_set_fontsize(self, fontsize):
    _orig_set_fontsize(self, fontsize)
    try:
        if self.get_fontsize() < FLOOR:
            _orig_set_fontsize(self, FLOOR)
    except Exception:
        pass


def _texts(fig, skip_ticks=False):
    """Visible, non-empty text. Tick labels are skipped for the overlap test:
    matplotlib lays them out itself, off-view ticks still exist as objects,
    and rotated labels have axis-aligned boxes that 'overlap' without the
    glyphs touching - all false positives."""
    ticks = set()
    if skip_ticks:
        for ax in fig.get_axes():
            for axis in (ax.xaxis, ax.yaxis):
                for tk in axis.get_major_ticks() + axis.get_minor_ticks():
                    ticks.update((id(tk.label1), id(tk.label2)))
                ticks.add(id(axis.get_offset_text()))
    out = []
    for t in fig.findobj(mtext.Text):
        if not t.get_visible() or not t.get_text().strip() or id(t) in ticks:
            continue
        out.append(t)
    return out


def _report(fig, name):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    bbox = fig.get_tightbbox(r)
    w_mm, h_mm = bbox.width * MM, bbox.height * MM
    texts = _texts(fig)
    sizes = [t.get_fontsize() for t in texts]
    min_pt = min(sizes) if sizes else float("nan")
    boxes = []
    for t in _texts(fig, skip_ticks=True):
        try:
            boxes.append((t, t.get_window_extent(r)))
        except Exception:
            pass
    overlaps = []
    for (a, ba), (b, bb) in itertools.combinations(boxes, 2):
        if a.axes is not None and b.axes is not None and a.axes is not b.axes:
            continue
        ix = min(ba.x1, bb.x1) - max(ba.x0, bb.x0)
        iy = min(ba.y1, bb.y1) - max(ba.y0, bb.y0)
        if ix > 1 and iy > 1:  # >1 px in both directions: a real collision
            area = ix * iy / max(1.0, min(ba.width * ba.height, bb.width * bb.height))
            if area > 0.05:
                overlaps.append((a.get_text()[:28], b.get_text()[:28], area))
    flag = []
    if w_mm > MAX_W_MM + 0.5:
        flag.append(f"width {w_mm:.0f} mm > {MAX_W_MM:.0f}: journal will scale by {MAX_W_MM / w_mm:.2f}")
    if h_mm > MAX_H_MM + 0.5:
        flag.append(f"height {h_mm:.0f} mm > {MAX_H_MM:.0f}")
    scale = min(1.0, MAX_W_MM / w_mm, MAX_H_MM / h_mm)
    eff = min_pt * scale
    if eff < 6:
        flag.append(f"smallest text prints at {eff:.1f} pt after scaling")
    return dict(name=name, w=w_mm, h=h_mm, min_pt=min_pt, eff=eff,
                overlaps=overlaps, flags=flag)


REPORT: list[dict] = []
DIRS: dict[str, Path] = {}


def _flatten_tiff(path):
    """Rewrite a TIFF as RGB on white, keeping its dpi and LZW compression.

    The header of this file says the main figures are RGB, but matplotlib
    hands TIFF off to PIL with an alpha channel, so they come out RGBA. The
    alpha is fully opaque, so nothing looks wrong on screen - and then an RGBA
    TIFF reaches a journal's production system, which is where alpha channels
    cause trouble. Flatten at the point of writing instead of afterwards.
    """
    from PIL import Image
    with Image.open(path) as im:
        if im.mode != "RGBA":
            return
        dpi = im.info.get("dpi", (600, 600))
        flat = Image.new("RGB", im.size, "white")
        flat.paste(im, mask=im.getchannel("A"))
    flat.save(path, format="TIFF", compression="tiff_lzw", dpi=dpi)


def bmc_save(fig, out, name):
    """Replacement for make_figures.save()."""
    key = CURRENT[0]
    stem, main = NAMES.get(key, (name, False))
    rep = _report(fig, stem)
    REPORT.append(rep)
    if main:
        d = DIRS["main"]
        fig.savefig(d / f"{stem}.pdf")
        fig.savefig(d / f"{stem}.tif", dpi=600, facecolor="white",
                    pil_kwargs={"compression": "tiff_lzw"})
        _flatten_tiff(d / f"{stem}.tif")
        fig.savefig(d / f"{stem}.png", dpi=300)  # preview only, not uploaded
    else:
        d = DIRS["add"]
        fig.savefig(d / f"{stem}.png", dpi=300)
        fig.savefig(d / f"{stem}.pdf")
    plt.close(fig)
    print(f"  {key:6s} -> {d.name}/{stem}")


CURRENT = [""]


def main() -> int:
    global FLOOR
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default=str(mf.REPO / "paper" / "bmc"))
    ap.add_argument("--font-floor", type=float, default=6.0)
    ap.add_argument("--only", default=None)
    a = ap.parse_args()
    FLOOR = a.font_floor

    out = Path(a.outdir)
    DIRS["main"] = out / "figures"
    DIRS["add"] = out / "additional"
    for d in DIRS.values():
        d.mkdir(parents=True, exist_ok=True)

    matplotlib.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42,
                                "savefig.dpi": 600})
    mtext.Text.set_fontsize = _floored_set_fontsize
    mf.save = bmc_save

    unknown = [k for k in mf.FIGS if k not in NAMES]
    if unknown:
        print(f"!! figure keys with no BMC name: {unknown} - add them to NAMES")
        return 1

    rows = mf.load()
    for k, f in mf.FIGS.items():
        if k == "fig2":  # two-loop Fig. 2 is drawn outside matplotlib; copy the frozen files
            import shutil
            src = mf.REPO / "paper" / "figures" / "frozen"
            for ext in ("pdf", "tif", "png"):
                if (src / f"Fig2.{ext}").exists():
                    shutil.copy2(src / f"Fig2.{ext}", DIRS["main"] / f"Fig2.{ext}")
            print("Fig2: copied frozen two-loop figure from", src)
            continue
        if a.only in (None, k):
            CURRENT[0] = k
            f(rows, out)

    if a.only in (None, "s8"):
        # Fig. S8: ROC space with comparator curves. Its own harness refuses to draw unless
        # Table 2 and the matched-rate recalls (75 and 35 of 212) are reproduced.
        import subprocess
        tmp = out / "_roc"
        r = subprocess.run([sys.executable, str(HERE / "roc_space_figure.py"), str(tmp),
                            str(mf.REPO / "data" / "benchmark" / "predictions")])
        if r.returncode:
            print("!! Fig. S8 (roc_space_figure.py) failed - see above")
            return 1
        import shutil
        for ext in ("png", "pdf"):
            shutil.copy2(tmp / f"roc_space.{ext}", DIRS["add"] / f"FigS8.{ext}")
        shutil.rmtree(tmp)
        print("  s8     -> additional/FigS8 (roc_space_figure.py)")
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

    print(f"\nBMC figure check (max {MAX_W_MM:.0f} x {MAX_H_MM:.0f} mm; font floor {FLOOR} pt)")
    print(f"{'file':7s} {'w mm':>6s} {'h mm':>6s} {'min pt':>7s} {'printed':>8s}  issues")
    bad = 0
    for r in REPORT:
        issues = "; ".join(r["flags"]) or "ok"
        print(f"{r['name']:7s} {r['w']:6.0f} {r['h']:6.0f} {r['min_pt']:7.1f} {r['eff']:8.1f}  {issues}")
        for a1, b1, ar in r["overlaps"]:
            bad += 1
            print(f"          OVERLAP ({ar:.0%}): '{a1}'  x  '{b1}'")
    print(f"\n{bad} text overlap(s). Open every file listed with an OVERLAP before submitting.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
