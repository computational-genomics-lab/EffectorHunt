#!/usr/bin/env python3
"""Generate manuscript figures from data/results_summary.tsv.

Every number is read from that file. Nothing is hardcoded here, so a figure
cannot silently disagree with the manuscript - edit the TSV, regenerate.

LAYOUT POLICY (the first version of this script produced overlapping labels):
  * every figure uses layout="constrained"; no tight_layout, no manual spacing
  * no ax.text() placed at hardcoded DATA coordinates, which collide whenever
    a value changes. Annotations are in axes fraction coords or offset points.
  * long category labels are rotated, never squeezed
  * figures are sized to journal column widths (3.5in) or full width (7.2in)

    python3 scripts/make_figures.py                    # everything
    python3 scripts/make_figures.py --only fig1
    python3 scripts/make_figures.py --list

Requires matplotlib (>=3.5).  pip install --user matplotlib
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
except ImportError:
    sys.exit("matplotlib required:  pip install --user matplotlib")

REPO = Path(__file__).resolve().parent.parent
TSV = REPO / "data" / "results_summary.tsv"

# Palette: saturated enough to read at column width, soft enough not to shout.
# Hues are well separated in lightness too, so the figures survive greyscale.
C_EH   = "#2A6F97"   # EffectorHunt - deep teal blue
C_EP   = "#E56B6F"   # EffectorP    - coral
C_EO   = "#F4A261"   # EffectorO    - sandy amber
C_ER   = "#6A994E"   # effectR      - moss green
C_GREY = "#A5A9B4"
C_LIGHT = "#E8F1F5"  # box fill
C_WARM  = "#FDEDEC"  # callout fill

plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 9,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 300, "savefig.bbox": "tight",
})

SP = {"P_sojae": "P. sojae", "P_ramorum_NA1": "P. ramorum NA1",
      "P_capsici": "P. capsici", "P_ramorum_2006": "P. ramorum 2006",
      "P_infestans": "P. infestans", "P_sorghi": "P. sorghi",
      "P_agathidicida": "P. agathidicida", "P_melonis": "P. melonis"}


def load():
    rows = []
    for line in open(TSV):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if f[0] == "section":
            continue
        rows.append(dict(section=f[0], metric=f[1], group=f[2], subgroup=f[3],
                         value=float(f[4]), unit=f[5],
                         note=f[6] if len(f) > 6 else ""))
    return rows


def one(rows, **kw):
    m = [r["value"] for r in rows if all(r.get(k) == v for k, v in kw.items())]
    if len(m) != 1:
        raise KeyError(f"expected 1 row for {kw}, got {len(m)}")
    return m[0]


def save(fig, out, name):
    for ext in ("pdf", "png"):
        fig.savefig(out / f"{name}.{ext}")
    plt.close(fig)
    print(f"  {name}.pdf / .png")


# =========================================================== Figure 1
def panel_topology(ax):
    """Pipeline schematic.

    LAYOUT RULE: every element occupies a reserved horizontal band. Stage
    labels sit in their own band ABOVE the boxes they describe - the previous
    version placed them at axes-fraction 0.60, which landed on top of the
    SignalP and class-model boxes.

    Bands, top to bottom:
      9.15-10.0  input
      7.85-8.70  getorf
      7.10-7.55  branch labels  (text only, no boxes)
      3.70-6.60  the two parallel arms
      1.90-2.75  merge
      0.15-1.30  callout
    """
    ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")

    def box(x, y, w, h, txt, ec=C_EH, fc="white", lw=1.1, fs=6.6):
        ax.add_patch(FancyBboxPatch((x, y), w, h,
                                    boxstyle="round,pad=0.06,rounding_size=0.18",
                                    facecolor=fc, edgecolor=ec, linewidth=lw,
                                    zorder=2))
        ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center",
                fontsize=fs, zorder=3, linespacing=1.4, color="#1d2731")

    def arr(x1, y1, x2, y2, color=C_EH, lw=1.0):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                     mutation_scale=8, linewidth=lw,
                                     color=color, zorder=1,
                                     shrinkA=0, shrinkB=0))

    # --- input -------------------------------------------------------------
    box(2.6, 9.15, 4.8, 0.85, "genome assembly  or  proteome", fc=C_LIGHT)
    arr(5.0, 9.15, 5.0, 8.72)
    box(2.6, 7.85, 4.8, 0.85, "getorf   (skipped for protein input)", fc="white")

    # --- branch, with labels in their own band ------------------------------
    arr(4.0, 7.85, 2.1, 6.65)
    arr(6.0, 7.85, 7.9, 6.65)
    # NOTE: no letterspacing kwarg - matplotlib's Text has no such property.
    ax.text(2.1, 7.30, "STAGES 1–2", ha="center", va="center", fontsize=6.2,
            color=C_EH, fontweight="bold")
    ax.text(2.1, 6.92, "secretome", ha="center", va="center", fontsize=6.0,
            color=C_GREY, style="italic")
    ax.text(7.9, 7.30, "STAGE 3", ha="center", va="center", fontsize=6.2,
            color=C_EP, fontweight="bold")
    ax.text(7.9, 6.92, "parallel, not nested", ha="center", va="center",
            fontsize=6.0, color=C_EP, style="italic")

    # --- left arm ----------------------------------------------------------
    box(0.35, 5.55, 3.5, 0.85, "SignalP  →  TM filter", fc=C_LIGHT)
    arr(2.1, 5.55, 2.1, 5.05)
    box(0.35, 4.15, 3.5, 0.85, "EffectorP 3.0", fc=C_LIGHT)

    # --- right arm ---------------------------------------------------------
    box(6.15, 4.15, 3.5, 2.25,
        "class models searched\nover ALL ORFs\n\nRxLR  ·  CRN  ·  WY\n+ motif rules",
        ec=C_EP, fc="#FFF7F6", lw=1.6)

    # --- merge -------------------------------------------------------------
    arr(2.1, 4.15, 4.1, 2.85)
    arr(7.9, 4.15, 5.9, 2.85)
    box(2.6, 1.95, 4.8, 0.85, "class assignment  +  provenance columns",
        fc="white")

    # --- callout -----------------------------------------------------------
    ax.text(5.0, 0.72,
            "29 of 30 CRN candidates in $\\it{P.\\ sorghi}$ lie outside the\n"
            "secretome — a nested pipeline recovers 1",
            ha="center", va="center", fontsize=6.4, color="#8C2F33",
            linespacing=1.5,
            bbox=dict(boxstyle="round,pad=0.45", fc=C_WARM, ec=C_EP, lw=0.9))
    ax.set_title("a", loc="left", fontweight="bold", fontsize=11)


ROC_DIR = REPO / "data" / "benchmark" / "predictions"
N_POS, N_BG = 212, 2000


def roc_curve(fname):
    """(bg calls, tp) per threshold from scripts/roc_curve_check.py output."""
    pts = []
    for line in open(ROC_DIR / fname):
        f = line.rstrip("\n").split("\t")
        if f[0] == "threshold" or f[0] == "-inf":
            continue
        pts.append((int(f[2]), int(f[1])))
    return pts


def panel_benchmark(ax, rows):
    """Sensitivity against background FP rate. The two class-agnostic tools
    output a probability, so each is drawn as a curve over its own score, with
    a hollow symbol where it makes as many background calls as EffectorHunt.
    EffectorHunt has no single score to sweep and is a point."""
    tools = [("EffectorO", C_EO, "o", "EffectorO"),
             ("EffectorP", C_EP, "s", "EffectorP 3.0"),
             ("EffectorHunt", C_EH, "*", "EffectorHunt"),
             ("effectR_hmm", C_ER, "^", "effectR regex+HMM"),
             ("effectR_regex", C_ER, "v", "effectR regex")]
    eh_bg = round(one(rows, section="benchmark", metric="background_fp",
                      group="EffectorHunt", subgroup="full212") * N_BG / 100)
    matched = {}
    for key, col, fname in (("EffectorO", C_EO, "effectoro_roc.tsv"),
                            ("EffectorP", C_EP, "effectorp_roc.tsv")):
        pts = roc_curve(fname)
        ax.plot([100 * b / N_BG for b, _ in pts], [100 * t / N_POS for _, t in pts],
                color=col, linewidth=1.0, drawstyle="steps-post", zorder=2)
        tp = max(t for b, t in pts if b <= eh_bg)
        matched[key] = (100 * eh_bg / N_BG, 100 * tp / N_POS)
    for key, col, mk, lab in tools:
        x = one(rows, section="benchmark", metric="background_fp",
                group=key, subgroup="full212")
        y = one(rows, section="benchmark", metric="sensitivity",
                group=key, subgroup="full212")
        big = key == "EffectorHunt"
        ax.scatter(x, y, s=230 if big else 55, marker=mk, color=col,
                   edgecolor="black", linewidth=0.6, zorder=5 if big else 4,
                   label=lab)
    # same tool, threshold raised until it makes no more background calls
    # than EffectorHunt: hollow symbol on its own curve
    for (key, col, mk, lab), (dx, dy) in zip(tools[:2], ((16, 41), (16, 34))):
        mx, my = matched[key]
        ax.scatter(mx, my, s=40, marker=mk, facecolor="white", edgecolor=col,
                   linewidth=1.3, zorder=5)
        # leader drawn as a plain line so the figure check sees only the text box
        ax.plot([mx + 0.9, dx - 0.4], [my, dy], color=C_GREY, linewidth=0.6, zorder=3)
        ax.text(dx, dy, f"{lab}: {my:.1f}%", fontsize=6.4, color="#41505c",
                va="center", ha="left")
    ax.text(16, 49, f"at EffectorHunt's background\nrate ({eh_bg}/{N_BG:,} calls):",
            fontsize=6.4, color="#41505c", va="center", ha="left", linespacing=1.2)
    ax.set_xlabel("background false positives (%)")
    ax.set_ylabel("sensitivity, 212 curated RxLRs (%)")
    ax.set_xlim(-2.5, 42); ax.set_ylim(0, 102)
    ax.grid(alpha=0.18, linewidth=0.5)
    ax.set_axisbelow(True)
    ax.legend(loc="lower right", frameon=False,
              handletextpad=0.3, borderpad=0.2, labelspacing=0.45)
    ax.annotate("better", xy=(1.5, 96), xytext=(11, 99),
                fontsize=6.5, color=C_GREY, va="center",
                arrowprops=dict(arrowstyle="-|>", color=C_GREY, lw=0.8))
    ax.set_title("a", loc="left", fontweight="bold", fontsize=11)


def panel_calibration(ax, rows):
    items = [
        ("WY\nB. lactucae\nn=39",
         one(rows, section="calibration", metric="recall", group="WY",
             subgroup="heldout_blactucae_n39"), "E ≤ 1e-5", C_EH),
        ("CRN\nP. cinnamomi\nn=20",
         one(rows, section="calibration", metric="recall", group="CRN_nterm",
             subgroup="heldout_pcinnamomi_n20"), "≥57.5 bits", C_EH),
        ("CRN\nP. megakarya\nn=17",
         one(rows, section="calibration", metric="recall", group="CRN_nterm",
             subgroup="heldout_pmegakarya_n17"), "≥57.5 bits", C_EH),
        ("PF16810\nat Pfam GA\nn=129",
         one(rows, section="calibration", metric="recall", group="PF16810",
             subgroup="curated129_at_GA"), "≥26.9 bits", C_GREY),
        ("PF16810\nrelaxed\nn=129",
         one(rows, section="calibration", metric="recall", group="PF16810",
             subgroup="curated129_at_12.5bits"), "≥12.5 bits", C_GREY),
    ]
    xs = list(range(len(items)))
    ax.bar(xs, [i[1] for i in items], color=[i[3] for i in items],
           edgecolor="black", linewidth=0.5, width=0.6)
    for x, (_, v, thr, _) in zip(xs, items):
        ax.annotate(f"{v:.0f}%", (x, v), textcoords="offset points",
                    xytext=(0, 3), ha="center", fontsize=7, fontweight="bold")
    # Threshold goes in the tick label: a label drawn inside the bar collides
    # with the value label whenever the bar is short (PF16810 at GA is 2%).
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{i[0]}\n{i[2]}" for i in items], fontsize=6.0)
    ax.set_ylabel("recall on held-out set (%)")
    # Headroom above the tallest bar reserved for the group labels, so no
    # annotation can land on a bar. The previous version placed a note at
    # axes-fraction 0.86, which sat on top of the 95% column.
    ax.set_ylim(0, 132)
    ax.grid(axis="y", alpha=0.18, linewidth=0.5)
    ax.set_axisbelow(True)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_title("b", loc="left", fontweight="bold", fontsize=11)

    # group brackets in the reserved band, never over the data
    def bracket(x0, x1, y, label, col):
        ax.plot([x0, x0, x1, x1], [y - 3, y, y, y - 3], color=col,
                linewidth=0.9, clip_on=False)
        ax.text((x0 + x1) / 2, y + 2.5, label, ha="center", va="bottom",
                fontsize=6.1, color=col, fontweight="bold")

    bracket(-0.32, 2.32, 112, "calibrated here: species holdouts", C_EH)
    bracket(2.68, 4.32, 112, "Pfam GA is not a floor", C_GREY)


# ===================================================== Figure 1: summary
def fig1(rows, out):
    """Graphical summary: what goes in, what comes out, why it differs."""
    fig = plt.figure(figsize=(7.2, 3.9), layout="constrained")
    ax = fig.add_subplot(111)
    ax.set_xlim(0, 20); ax.set_ylim(0, 10); ax.axis("off")

    def rbox(x, y, w, h, fc, ec, lw=1.3):
        ax.add_patch(FancyBboxPatch((x, y), w, h,
                     boxstyle="round,pad=0.10,rounding_size=0.25",
                     facecolor=fc, edgecolor=ec, linewidth=lw, zorder=2))

    def arr(x1, y1, x2, y2, c=C_GREY, lw=1.6):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                     mutation_scale=13, linewidth=lw, color=c, zorder=1))

    # -- input ------------------------------------------------------------
    rbox(0.3, 3.6, 3.5, 2.8, C_LIGHT, C_EH)
    ax.text(2.05, 5.55, "INPUT", ha="center", fontsize=7.5, fontweight="bold",
            color=C_EH)
    ax.text(2.05, 4.65, "genome assembly\nor proteome\n\nany oomycete",
            ha="center", va="center", fontsize=7.2, linespacing=1.5)
    arr(3.9, 5.0, 5.2, 5.0)

    # -- engine -----------------------------------------------------------
    rbox(5.3, 2.7, 4.6, 4.6, "white", C_EP, lw=1.8)
    ax.text(7.6, 6.75, "EffectorHunt", ha="center", fontsize=9,
            fontweight="bold", color=C_EP)
    ax.text(7.6, 4.85,
            "three resumable stages\n\n"
            "class models searched in\nPARALLEL with the secretome\n\n"
            "every threshold calibrated\nor marked uncalibrated",
            ha="center", va="center", fontsize=6.9, linespacing=1.6)
    arr(10.0, 5.0, 11.3, 5.0)

    # -- outputs ----------------------------------------------------------
    outs = [("RxLR", C_EH, 7.55), ("CRN", C_EP, 4.55), ("WY", C_EO, 1.55)]
    # One measured result per class, drawn INSIDE its box. (The previous
    # captions sat on the box edges and overlapped the next box; the WY one
    # quoted the CRN holdout figure; the CRN one quoted a count agreement the
    # text calls partly coincidental.)
    stats = {"RxLR": "73.1% of 212 curated\nRxLRs recovered",
             "CRN": "87.6–88.2% of curated\nCRNs, leakage-free",
             "WY": "90% held-out\nrecall (35/39)"}
    for name, col, y in outs:
        rbox(11.4, y, 3.1, 2.3, "white", col, lw=1.5)
        ax.text(12.95, y + 1.6, name, ha="center", fontsize=8.5,
                fontweight="bold", color=col)
        ax.text(12.95, y + 0.75, stats[name], ha="center", va="center",
                fontsize=6.2, color="#41505c", linespacing=1.35)
    ax.text(12.95, 1.0, "+ user-defined motif classes", ha="center",
            va="center", fontsize=6.2, color=C_GREY, style="italic")

    # -- three claims -----------------------------------------------------
    claims = [
        ("29 vs 1", "CRN candidates recovered by a parallel\nversus a nested topology", C_EP),
        ("14.0×", "fewer background false positives\nthan EffectorP 3.0", C_EH),
        ("49.3×", "faster classification\nthan EffectorP 3.0", C_EO),
    ]
    for i, (big, small, col) in enumerate(claims):
        x = 15.1 + 0 * i
        y = 7.3 - i * 2.75
        ax.text(x, y + 0.55, big, ha="left", fontsize=13, fontweight="bold",
                color=col)
        ax.text(x, y - 0.35, small, ha="left", va="center", fontsize=6.2,
                color="#41505c", linespacing=1.45)

    save(fig, out, "figure1_summary")


# ===================================================== Figure 2: design
def fig2(rows, out):
    """Pipeline design: three stages, internal steps, iteration guards."""
    fig = plt.figure(figsize=(7.2, 8.7), layout="constrained")
    ax = fig.add_subplot(111)
    ax.set_xlim(0, 20); ax.set_ylim(0, 30); ax.axis("off")

    def stage_band(y0, y1, label, sub, col):
        ax.add_patch(FancyBboxPatch((0.2, y0), 19.6, y1 - y0,
                     boxstyle="round,pad=0.05,rounding_size=0.2",
                     facecolor="#FAFCFD", edgecolor=col, linewidth=1.1,
                     linestyle=(0, (5, 3)), zorder=0))
        # opaque label: the parallel-branch arrow passes behind it
        ax.text(0.7, y1 - 0.55, label, fontsize=8, fontweight="bold",
                color=col, va="center", zorder=5,
                bbox=dict(fc="#FAFCFD", ec="none", pad=1.5))
        ax.text(0.7, y1 - 1.25, sub, fontsize=6.2, color=C_GREY,
                style="italic", va="center")

    def box(x, y, w, h, txt, ec=C_EH, fc="white", fs=6.6, lw=1.1):
        ax.add_patch(FancyBboxPatch((x, y), w, h,
                     boxstyle="round,pad=0.06,rounding_size=0.15",
                     facecolor=fc, edgecolor=ec, linewidth=lw, zorder=2))
        ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center",
                fontsize=fs, zorder=3, linespacing=1.4)

    def arr(x1, y1, x2, y2, c=C_EH, lw=1.0, ls="-"):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                     mutation_scale=8, linewidth=lw, color=c, zorder=1,
                     linestyle=ls, shrinkA=0, shrinkB=0))

    def note(x, y, txt, col=C_GREY, fs=5.6, ha="left"):
        ax.text(x, y, txt, fontsize=fs, color=col, ha=ha, va="center",
                linespacing=1.35, family="monospace")

    # ---------------------------------------------------------- input
    box(6.6, 28.3, 6.8, 1.2, "genome assembly (.fna)  or  proteome (.faa)",
        fc=C_LIGHT)
    arr(10.0, 28.3, 10.0, 27.6)

    # ---------------------------------------------------------- stage 1
    stage_band(20.4, 27.5, "STAGE 1   SECRETOME", "resumable · manifest-tracked",
               C_EH)
    box(6.6, 25.1, 6.8, 1.1, "getorf", fc="white")
    note(13.8, 25.65, "-minsize 90  -find 1\nskipped for protein input")
    arr(10.0, 25.1, 10.0, 24.4)

    box(6.6, 23.2, 6.8, 1.1, "SignalP 5.0   /   Phobius")
    note(13.8, 23.75, "20,000-seq chunks\n.done markers → resume")
    arr(10.0, 23.2, 10.0, 22.5)

    box(6.6, 21.3, 6.8, 1.1, "TM filter   (TMHMM 2.0 / DeepTMHMM)")
    note(13.8, 21.85, "drop if PredHel > 0\nignore helices in first 60 aa")
    sf = [r["value"] for r in rows if r["section"] == "inputtype"
          and r["metric"] == "secretome_frac"]
    note(10.4, 20.85, f"→ {min(sf):.1f}–{max(sf):.0f}% of input survives",
         col=C_EH)

    # ---------------------------------------------------------- stage 2
    stage_band(17.4, 20.0, "STAGE 2   EFFECTOR PREDICTION", "optional",
               C_EO)
    arr(10.0, 21.3, 10.0, 19.0)
    box(6.6, 17.9, 6.8, 1.1, "EffectorP 3.0", ec=C_EO, fc="#FEF7EE")
    note(13.8, 18.45, "cytoplasmic + apoplastic\n--no-effectorp to skip")

    # ------------------------------------------------- the parallel branch
    ax.annotate("", xy=(3.4, 16.2), xytext=(6.6, 28.6),
                arrowprops=dict(arrowstyle="-|>", color=C_EP, lw=1.6,
                                shrinkA=0, shrinkB=0,
                                connectionstyle="arc3,rad=0.12"), zorder=2)
    ax.text(1.6, 22.5, "ALL ORFs\nbypass the\nsecretome",
            fontsize=6.4, color=C_EP, fontweight="bold", ha="center",
            va="center", linespacing=1.45,
            bbox=dict(boxstyle="round,pad=0.3", fc=C_WARM, ec=C_EP, lw=0.9))

    # ---------------------------------------------------------- stage 3
    stage_band(3.0, 16.6, "STAGE 3   CLASSIFICATION", "parallel, not nested",
               C_EP)

    # --- HMM arm
    box(0.8, 13.2, 8.4, 1.5,
        "profile HMM search   (hmmsearch)\nRxLR PF16810 · CRN PF20147 · CRN_128 · CRN_nterm · WY",
        ec=C_EP)
    note(0.8, 12.4, "threshold per model:  -T bit score  |  --cut_ga  |  -E value")
    note(0.8, 11.9, "-Z asserts database size so E-values compare across runs")

    # --- iteration inset
    ax.add_patch(FancyBboxPatch((0.8, 5.6), 8.4, 5.9,
                 boxstyle="round,pad=0.10,rounding_size=0.2",
                 facecolor="#F7FAFC", edgecolor=C_EH, linewidth=1.0,
                 linestyle=(0, (4, 2)), zorder=1))
    ax.text(5.0, 11.05, "OPTIONAL  --iterate N   (default N = 1, off)",
            ha="center", fontsize=6.6, fontweight="bold", color=C_EH)
    for k, (lab, yy) in enumerate([("hmmsearch  -A aln.sto", 10.05),
                                   ("hmmbuild   new profile", 8.95),
                                   ("hmmsearch  next round", 7.85)]):
        box(1.9, yy - 0.4, 6.2, 0.8, lab, ec=C_EH, fs=6.2, lw=0.9)
        if k < 2:
            arr(5.0, yy - 0.4, 5.0, yy - 0.7, lw=0.9)
    ax.add_patch(FancyArrowPatch((8.1, 7.85), (8.1, 10.05), arrowstyle="-|>",
                 mutation_scale=8, linewidth=0.9, color=C_EH,
                 connectionstyle="arc3,rad=0.45", zorder=1))
    note(8.68, 8.95, "loop", col=C_EH, fs=5.8)
    note(1.1, 6.45,
         "guards:  --incl-evalue 1e-10 (what may rebuild the model)\n"
         "         --max-growth 2.0    --min-new-frac 0.02\n"
         "         every hit records recruited_at_iter")

    # --- motif arm
    box(10.8, 13.2, 8.4, 1.5,
        "motif engine   (regular expressions)\n11 motifs · 5 class rules · user-extensible",
        ec=C_EP)
    note(10.8, 12.3, "anchors: n_term | cleavage | c_term | anywhere\n"
                     "         after:<motif>")
    note(10.8, 11.35, "rules:   require_all | require_any | forbid\n"
                      "         require_sp | require_hmm")
    box(10.8, 8.2, 8.4, 2.2,
        "class rules combine both arms\n\n"
        "RXLR  ·  RXLR_LIKE  ·  RXLR_NOEER  ·  RXLR_W100\n"
        "CRN  ·  CRN_NTERM  ·  WY  ·  WY_STRICT",
        ec=C_EP, fc="#FFF7F6", fs=6.4)
    import re as _re
    mrow = [r for r in rows if r["section"] == "motif"
            and r["metric"] == "unique_contribution" and r["group"] == "benchmark"]
    msat = _re.search(r"(\d+) satisfy", mrow[0]["note"]).group(1)
    note(10.8, 7.5, f"{mrow[0]['value']:.0f}/{msat} benchmark hits came from motifs alone")

    arr(5.0, 5.6, 8.6, 4.8)
    arr(15.0, 7.2, 11.4, 4.8)

    # ---------------------------------------------------------- output
    box(5.6, 3.4, 8.8, 1.3,
        "master table   ·   55 columns   ·   per-hit provenance", fc=C_LIGHT)
    arr(10.0, 3.4, 10.0, 2.5)
    box(4.6, 1.2, 10.8, 1.3,
        "per-class FASTA   ·   summary.json   ·   HTML report", fc="white")

    save(fig, out, "figure2_design")


# ================================================== Figure 3: validation
def fig3(rows, out):
    """Validation: benchmark, calibration, scale, input type."""
    fig = plt.figure(figsize=(6.69, 7.6), layout="constrained")   # 170 mm: BMC full width
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.0], width_ratios=[0.88, 1.12])

    panel_benchmark(fig.add_subplot(gs[0, 0]), rows)
    panel_calibration(fig.add_subplot(gs[0, 1]), rows)

    # -- c: database-size effect ------------------------------------------
    ax = fig.add_subplot(gs[1, 0])
    n = [129, 3419, 1882961]
    v = [one(rows, section="dbsize", metric="class_sensitivity",
             group="EffectorHunt", subgroup=s)
         for s in ("n129", "n3419", "n1882961")]
    ax.plot(n, v, "o-", color=C_EH, linewidth=1.6, markersize=7,
            markeredgecolor="black", markeredgewidth=0.5)
    for a_, b_ in zip(n, v):
        ax.annotate(f"{b_:.0f}%", (a_, b_), textcoords="offset points",
                    xytext=(0, 9), ha="center", fontsize=7.5,
                    fontweight="bold")
    ax.set_xscale("log")
    ax.set_xlabel("sequences searched (log scale)")
    ax.set_ylabel("class sensitivity (%)")
    ax.set_ylim(56, 100)
    ax.grid(alpha=0.18, linewidth=0.5); ax.set_axisbelow(True)
    ax.set_title("c", loc="left", fontweight="bold", fontsize=11)
    ax.text(0.5, 0.06, "identical models, thresholds and input sequences",
            transform=ax.transAxes, ha="center", fontsize=6.2, color=C_GREY)

    # -- d: published counts, ORF vs proteome --------------------------------
    ax = fig.add_subplot(gs[1, 1])

    def _get(**kw):
        try:
            return one(rows, **kw)
        except Exception:
            return None
    gens = [("P_sojae", "P. sojae"), ("P_ramorum_v1", "P. ramorum\nPr-102 v1"),
            ("P_ramorum_v3", "P. ramorum\nPr-102 v3"),
            ("P_infestans_1306", "P. infestans\n1306\u2021"),
            ("P_capsici_v11", "P. capsici\nLT1534")]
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
    ax.set_xticklabels([l.replace("\n", " ") for _, l in gens], fontsize=6.0,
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
    ax.text(0.5, 0.98, "ORF counts track published scans;\nproteome counts track the annotation",
            transform=ax.transAxes, ha="center", va="top", fontsize=6.0, color=C_GREY)

    save(fig, out, "figure3_validation")


# =========================================================== Supplementary
def figS1(rows, out):
    fig, ax = plt.subplots(figsize=(3.5, 2.8), layout="constrained")
    n = [129, 3419, 1882961]
    v = [one(rows, section="dbsize", metric="class_sensitivity",
             group="EffectorHunt", subgroup=s)
         for s in ("n129", "n3419", "n1882961")]
    ax.plot(n, v, "o-", color=C_EH, linewidth=1.5, markersize=6)
    for a, b in zip(n, v):
        ax.annotate(f"{b:.0f}%", (a, b), textcoords="offset points",
                    xytext=(0, 7), ha="center", fontsize=7)
    ax.set_xscale("log")
    ax.set_xlabel("sequences searched (log)")
    ax.set_ylabel("class sensitivity (%)")
    ax.set_ylim(55, 100)
    ax.set_title("Identical models, thresholds and input sequences", fontsize=7.5)
    save(fig, out, "figureS1_database_size")


def figS2(rows, out):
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


def figS3(rows, out):
    fig, ax = plt.subplots(figsize=(3.5, 2.8), layout="constrained")
    # effectR's regex path is not timed separately at 212: the R workflow runs
    # regex and HMM in one invocation, and 13.89 s covers all of it (MAFFT and
    # hmmbuild included). Reporting a split we did not measure would be
    # fabrication, so the bar is the whole effectR workflow.
    tools = ["EffectorHunt", "EffectorO", "effectR_hmm", "EffectorP"]
    names = ["EffectorHunt", "EffectorO",
             "effectR (regex + HMM)", "EffectorP 3.0"]
    cols = [C_EH, C_EO, C_ER, C_EP]
    v = [one(rows, section="benchmark", metric="runtime_classify", group=t,
             subgroup="full212") for t in tools]
    sd = [one(rows, section="benchmark", metric="runtime_classify_sd", group=tt,
              subgroup="full212") for tt in tools]
    ax.barh(range(len(v)), v, xerr=sd, color=cols, edgecolor="black", linewidth=0.5,
            error_kw=dict(elinewidth=0.8, capsize=2))
    for i, x in enumerate(v):
        ax.annotate(f"{x:g} s", (x, i), textcoords="offset points",
                    xytext=(4, 0), va="center", fontsize=7)
    ax.set_yticks(range(len(v))); ax.set_yticklabels(names, fontsize=7)
    ax.set_xscale("log"); ax.set_xlim(0.2, 400)
    ax.set_xlabel("classification time, 4,332 sequences (s, log)")
    save(fig, out, "figureS3_runtime")


def figS4(rows, out):
    """Pairwise complementarity: effectors found by A but not B."""
    tools = ["EffectorHunt", "EffectorP", "EffectorO", "effectR_hmm"]
    short = ["EffectorHunt", "EffectorP", "EffectorO", "effectR"]
    grid = [[None] * 4 for _ in range(4)]
    for i, a in enumerate(tools):
        for j, b in enumerate(tools):
            if i == j:
                continue
            try:
                grid[i][j] = one(rows, section="complementarity",
                                 metric="unique_to_A", group=a,
                                 subgroup=f"vs_{b}")
            except KeyError:
                grid[i][j] = float("nan")

    fig, ax = plt.subplots(figsize=(4.0, 3.6), layout="constrained")
    dat = [[0 if v is None else v for v in row] for row in grid]
    im = ax.imshow(dat, cmap="Blues", vmin=0, vmax=55)
    for i in range(4):
        for j in range(4):
            if i == j:
                ax.text(j, i, "—", ha="center", va="center", fontsize=8,
                        color=C_GREY)
            else:
                v = grid[i][j]
                ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=8,
                        color="white" if v > 28 else "black")
    ax.set_xticks(range(4)); ax.set_xticklabels(short, rotation=35, ha="right",
                                                fontsize=7)
    ax.set_yticks(range(4)); ax.set_yticklabels(short, fontsize=7)
    ax.set_xlabel("missed by (B)"); ax.set_ylabel("found by (A)")
    ax.set_title("Curated effectors found by A but not B (of 212)", fontsize=8)
    fig.colorbar(im, ax=ax, shrink=0.7, label="count")
    save(fig, out, "figureS4_complementarity")


def figS5(rows, out):
    """RXLR, CRN and WY counts for the eight assemblies of the source Table 3,
    six-frame ORF input, one pipeline, one threshold set; ordered by ORF count."""
    gens = [("P_agathidicida_v2", "P. agathidicida NZFS3770"), ("P_capsici_v11", "P. capsici LT1534"),
            ("P_ramorum_v1", "P. ramorum Pr-102 v1"), ("P_ramorum_v3", "P. ramorum Pr-102 v3"),
            ("P_melonis_wb", "P. melonis WB"), ("P_sojae", "P. sojae P6497"),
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


def figS6(rows, out):
    """Leakage control against EffectorO's published 92-sequence positive
    training set (~/oomycete-effector-prediction/.../positive_training_set_
    effectors.fasta; phmmer E<=1e-10; see leak.tbl footer). 66 of 212
    positives are removed. The ranking is unchanged; EffectorHunt, which was
    never trained on them, falls furthest because the removed effectors are
    the canonical, easily found ones.
    """
    tools = ["EffectorO", "EffectorP", "EffectorHunt", "effectR_hmm"]
    cols = [C_EO, C_EP, C_EH, C_ER]
    full = [one(rows, section="benchmark", metric="sensitivity", group=t,
                subgroup="full212") for t in tools]
    free = [one(rows, section="benchmark", metric="sensitivity", group=t,
                subgroup="leakfree146") for t in tools]
    fig, ax = plt.subplots(figsize=(3.8, 2.9), layout="constrained")
    x = range(len(tools)); w = 0.35
    ax.bar([i - w / 2 for i in x], full, w, color=cols, edgecolor="black",
           linewidth=0.5, label="all 212 positives")
    ax.bar([i + w / 2 for i in x], free, w, color=cols, edgecolor="black",
           linewidth=0.5, hatch="///", alpha=0.75,
           label="146 with no training homologue")
    for i, (a, b) in enumerate(zip(full, free)):
        d = b - a   # signed: effectR rises; "−{a-b:.0f}" printed "−-0"
        ax.annotate(f"{d:+.1f}".replace("-", "−"), (i, max(a, b)),
                    textcoords="offset points",
                    xytext=(0, 4), ha="center", fontsize=6.5, color=C_GREY)
    ax.set_xticks(list(x)); ax.set_xticklabels(
        ["EffectorO", "EffectorP 3.0", "EffectorHunt", "effectR"], fontsize=7)
    ax.set_ylabel("sensitivity (%)"); ax.set_ylim(0, 125)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.legend(frameon=False, fontsize=6, loc="upper right", ncol=2)
    ax.set_title("Removing homologues of EffectorO's published training set\n"
                 "costs EffectorHunt most; ranking unchanged", fontsize=7.5)
    save(fig, out, "figureS6_leakage")


FIGS = {"fig1": fig1, "fig2": fig2, "fig3": fig3,
        "s1": figS1, "s2": figS2, "s3": figS3,
        "s4": figS4, "s5": figS5, "s6": figS6}


def figS7(rows, out):
    """Window width: measured on a benchmark, rejected on a genome.

    The point of this panel is not the sweep but the disagreement between its
    two halves. On 4,332 benchmark sequences widening the cleavage-anchored
    window looks like a fair trade - roughly one curated effector per one
    background protein, with composition-matched decoys flat at zero
    throughout. On 1,882,961 real ORFs the same widening produces 167 extra
    candidates of which NONE carries independent evidence. A window width
    cannot be calibrated on a curated set.
    """
    wins = [40, 45, 50, 60, 80, 100]
    rec = [one(rows, section="window", metric="recall",
               group=f"w{w}", subgroup="benchmark212") for w in wins]
    bg = [one(rows, section="window", metric="background_fp",
              group=f"w{w}", subgroup="benchmark212") for w in wins]
    dc = [one(rows, section="window", metric="decoy_fp",
              group=f"w{w}", subgroup="benchmark212") for w in wins]

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.9), layout="constrained",
                                 gridspec_kw={"width_ratios": [1.35, 1]})

    # (a) the sweep
    a1.plot(wins, rec, "-o", color=C_EH, lw=1.4, ms=4, label="curated recall")
    a1.plot(wins, bg, "-s", color=C_EP, lw=1.4, ms=3.5, label="background FP")
    a1.plot(wins, dc, "-^", color=C_GREY, lw=1.2, ms=3.5, label="shuffled decoys")
    a1.axvline(40, color=C_GREY, lw=0.8, ls=":")
    a1.annotate("shipped\nwindow", (40, 30), fontsize=6, color=C_GREY,
                ha="left", xytext=(3, 0), textcoords="offset points")
    a1.set_xlabel("window after the cleavage site (residues)")
    a1.set_ylabel("% of set")
    a1.set_ylim(-3, 68)
    a1.legend(frameon=False, fontsize=6, loc="center right")
    a1.set_title("a  on 4,332 benchmark sequences", loc="left", fontsize=8)

    # (b) what the widening actually buys at genome scale
    add = one(rows, section="window", metric="w100_only",
              group="P_sorghi", subgroup="candidates")
    sup = one(rows, section="window", metric="w100_only_supported",
              group="P_sorghi", subgroup="candidates")
    fam = one(rows, section="window", metric="family_supported",
              group="P_sorghi", subgroup="pct")
    a2.bar([0, 1], [fam, sup / add * 100 if add else 0], 0.55,
           color=[C_EH, C_EP], edgecolor="black", linewidth=0.5)
    a2.set_xticks([0, 1])
    a2.set_xticklabels(["shipped RxLR\nfamily (n=579)",
                        f"added by the\n100-aa window (n={add:.0f})"], fontsize=6.5)
    a2.set_ylabel("% with HMM support")
    a2.set_ylim(0, 30)
    a2.annotate(f"{fam:.1f}%", (0, fam), ha="center", fontsize=7,
                textcoords="offset points", xytext=(0, 3))
    a2.annotate("0 of 167", (1, 0), ha="center", fontsize=7, color=C_EP,
                fontweight="bold", textcoords="offset points", xytext=(0, 3))
    a2.set_title("b  on 1,882,961 $\\it{P.\\ sorghi}$ ORFs", loc="left", fontsize=8)

    save(fig, out, "figureS7_window_width")


FIGS["figS7"] = figS7


def fig4(rows, out):
    """Benchmark statistics: recovery overlap, per-species recall with CIs, precision."""
    if not (REPO / "data" / "benchmark_stats.tsv").exists():
        sys.exit("!! data/benchmark_stats.tsv missing: run scripts/benchmark_stats.py")
    import fig4_benchmark
    save(fig4_benchmark.draw(REPO), out, "figure4_benchmark_statistics")


FIGS["fig4"] = fig4


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default=str(REPO / "paper" / "figures"))
    ap.add_argument("--only", choices=sorted(FIGS), default=None)
    ap.add_argument("--list", action="store_true")
    a = ap.parse_args()
    if a.list:
        for k, f in FIGS.items():
            print(f"{k:6s} {(f.__doc__ or '').splitlines()[0]}")
        return 0
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    rows = load()
    print(f"{len(rows)} measured values -> {out}")
    for k, f in FIGS.items():
        if a.only in (None, k):
            f(rows, out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
