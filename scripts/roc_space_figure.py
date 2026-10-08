#!/usr/bin/env python3
"""ROC-space figure for the 212-effector benchmark (EffectorHunt vs effectR, EffectorO, EffectorP 3.0).

Every tool is plotted at its shipped operating point:
  y = sensitivity        = curated positives called / 212
  x = background FPR     = background proteins called / 2,000
Shuffled decoys are NOT used as negatives: EffectorO and EffectorP 3.0 score a shuffle exactly as
its parent, so that control is invalid for them (manuscript, "The shuffled-decoy control is invalid
for composition-based classifiers"). Precision is not a ROC quantity; it depends on prevalence and is
shown separately (Fig. 4c).

EffectorHunt combines motif rules and HMMs with per-model thresholds and has no single score to
sweep, so it is a point. With a curve directory (second argument), EffectorO and EffectorP 3.0 are
also drawn as curves over their own probabilities (scripts/roc_curve_check.py output); no AUC is
compared. In the BMC build this figure is Additional file 1, Fig. S8 (scripts/make_figures_bmc.py).

Counts: manuscript Table 2 (post-WY-retrain build) = claude/training-leakage-findings-2026-09-28.md
section 4 = claude/benchmark212-four-tool-comparison.md (competitor rows). The script refuses to draw
if its derived numbers disagree with the published ones.

Usage: python3 roc_space_figure.py [outdir] [dir with effectoro_roc.tsv + effectorp_roc.tsv]   -> roc_space.{pdf,png,tif}
"""
import os
import sys
from math import sqrt

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

N_POS, N_BG = 212, 2000

# tool: (true positives, background calls, decoy calls)
COUNTS = {
    "EffectorHunt": (155, 51, 0),
    "effectR (regex + HMM)": (114, 31, 3),
    "effectR (regex only)": (73, 16, 3),
    "EffectorO": (189, 493, 1890),
    "EffectorP 3.0": (185, 716, 1850),
}

# Published values the derived numbers must reproduce (Table 2 sensitivity + Wilson CI; abstract fold changes)
PUBLISHED = {
    "EffectorHunt": ("73.1", "66.8", "78.6"),
    "effectR (regex + HMM)": ("53.8", "47.1", "60.4"),
    "effectR (regex only)": ("34.4", "28.4", "41.1"),
    "EffectorO": ("89.2", "84.2", "92.7"),
    "EffectorP 3.0": ("87.3", "82.1", "91.1"),
}


def wilson(k, n, z=1.959963984540054):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * (c - h), 100 * (c + h)


def harness():
    rows = {}
    for tool, (tp, bg, _dec) in COUNTS.items():
        sens = 100 * tp / N_POS
        fpr = 100 * bg / N_BG
        lo, hi = wilson(tp, N_POS)
        flo, fhi = wilson(bg, N_BG)
        got = (f"{sens:.1f}", f"{lo:.1f}", f"{hi:.1f}")
        if got != PUBLISHED[tool]:
            sys.exit(f"HARNESS FAIL {tool}: derived {got}, published {PUBLISHED[tool]}")
        rows[tool] = dict(tp=tp, bg=bg, sens=sens, fpr=fpr, s_ci=(lo, hi), f_ci=(flo, fhi))
    eh = COUNTS["EffectorHunt"][1]
    for other, fold in (("EffectorO", "9.7"), ("EffectorP 3.0", "14.0")):
        if f"{COUNTS[other][1] / eh:.1f}" != fold:
            sys.exit(f"HARNESS FAIL fold change vs {other}")
    print("harness OK: sensitivities, Wilson CIs and fold changes reproduce the manuscript")
    return rows


# ---- style: Liberation Sans is metric-identical to Arial (BMC's recommended face) ----
INK, INK2, MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, AXIS = "#e1e0d9", "#c3c2b7"
TINT = "#e6eff5"   # light tint of C_EH

# Same colours and symbols as the main figures (scripts/make_figures.py), so a tool looks the same
# in Fig. 3a, Fig. 4 and here: EffectorHunt teal star, EffectorO amber circle, EffectorP coral square,
# effectR green triangles.
C_EH, C_EO, C_EP, C_ER = "#2A6F97", "#F4A261", "#E56B6F", "#6A994E"
STYLE = {
    "EffectorHunt": dict(color=C_EH, marker="*", ms=10.0, mfc=C_EH),
    "effectR (regex + HMM)": dict(color=C_ER, marker="^", ms=6.5, mfc=C_ER),
    "effectR (regex only)": dict(color=C_ER, marker="v", ms=6.5, mfc=C_ER),
    "EffectorO": dict(color=C_EO, marker="o", ms=6.0, mfc=C_EO),
    "EffectorP 3.0": dict(color=C_EP, marker="s", ms=5.5, mfc=C_EP),
}
SHORT = {"effectR (regex + HMM)": "effectR regex+HMM", "effectR (regex only)": "effectR regex only"}
ORDER = ["EffectorHunt", "effectR (regex + HMM)", "effectR (regex only)", "EffectorO", "EffectorP 3.0"]

plt.rcParams.update({
    "font.family": "Liberation Sans", "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5, "pdf.fonttype": 42, "ps.fonttype": 42, "axes.edgecolor": AXIS,
    "axes.linewidth": 0.6, "xtick.color": INK2, "ytick.color": INK2, "xtick.major.size": 2.5,
    "ytick.major.size": 2.5, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "text.color": INK,
    "axes.labelcolor": INK,
})


def frame(ax):
    ax.grid(True, color=GRID, lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def point(ax, r, tool, zorder=5):
    st = STYLE[tool]
    s, f = r["sens"], r["fpr"]
    ax.errorbar(f, s, yerr=[[s - r["s_ci"][0]], [r["s_ci"][1] - s]],
                xerr=[[f - r["f_ci"][0]], [r["f_ci"][1] - f]], fmt="none", ecolor=st["color"],
                elinewidth=0.8, capsize=0, alpha=0.75, zorder=zorder - 1)
    ax.plot(f, s, ls="none", marker=st["marker"], ms=st["ms"], mfc=st["mfc"], mec=st["color"],
            mew=1.1, zorder=zorder)


def arrow(ax, p0, p1, color):
    ax.annotate("", xy=p1, xytext=p0, zorder=3,
                arrowprops=dict(arrowstyle="-|>", color=color, lw=0.8, mutation_scale=7,
                                shrinkA=5, shrinkB=6))


CURVES = {  # tool: (file, shipped tp, shipped bg, tp at <=51 bg)  -- from roc_curve_check.py runs
    "EffectorO": ("effectoro_roc.tsv", 189, 493, 75),
    "EffectorP 3.0": ("effectorp_roc.tsv", 185, 716, 35),
}


def load_curves(cdir):
    """Read roc_curve_check.py output; refuse unless each curve hits the shipped and matched points."""
    out = {}
    for tool, (fn, tp0, bg0, tp51) in CURVES.items():
        path = os.path.join(cdir, fn)
        with open(path) as fh:
            rows = [l.rstrip("\n").split("\t") for l in fh][1:]
        pts = [(int(r[1]), int(r[2]), r[0]) for r in rows]
        # proteins tied at the shipped cutoff make one step that jumps over the shipped point; require the
        # shipped point to lie inside a single step (between two consecutive curve points)
        if not any(k0 <= tp0 <= k1 and f0 <= bg0 <= f1 for (k0, f0, _), (k1, f1, _) in zip(pts, pts[1:])):
            sys.exit(f"CURVE HARNESS FAIL {tool}: shipped point {tp0}/{bg0} not on curve")
        best = max(k for k, f, _ in pts if f <= 51)
        if best != tp51:
            sys.exit(f"CURVE HARNESS FAIL {tool}: {best} at <=51 bg, expected {tp51}")
        rep = [(100 * f / N_BG, 100 * k / N_POS) for k, f, t in pts if t != "-inf"]  # drop extrapolated tail
        out[tool] = dict(xy=rep, m=(100 * 51 / N_BG, 100 * tp51 / N_POS), tp51=tp51)
    print("curve harness OK: shipped points on curves; matched-rate recall 75 and 35 reproduced")
    return out


def draw(rows, outdir, curves=None):
    mm = 1 / 25.4
    W, H = 170, 100                                   # mm; BMC full width, leaves room for a legend
    fig = plt.figure(figsize=(W * mm, H * mm))
    bot, top = 33, 7                                  # mm below axes (labels + key), above axes (titles)
    ax = fig.add_axes([13 / W, bot / H, 67 / W, (H - bot - top) / H])
    bx = fig.add_axes([99.5 / W, bot / H, 67 / W, (H - bot - top) / H])
    eo, ep, eh = rows["EffectorO"], rows["EffectorP 3.0"], rows["EffectorHunt"]
    er, rx = rows["effectR (regex + HMM)"], rows["effectR (regex only)"]

    # ---------------- panel a: full ROC space ----------------
    frame(ax)
    ax.plot([0, 100], [0, 100], color=AXIS, lw=0.7, zorder=1)
    ax.text(64, 59, "random classifier", rotation=45, rotation_mode="anchor", color=MUTED,
            fontsize=6.5, ha="center", va="bottom", transform_rotates_text=True)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.set_aspect("auto")
    ax.set_xticks(range(0, 101, 20))
    ax.set_yticks(range(0, 101, 20))
    ax.set_xlabel("Background false-positive rate (%)\nof 2,000 secreted background proteins")
    ax.set_ylabel("Sensitivity (%)\nof 212 curated RxLR effectors")
    ax.add_patch(Rectangle((0, 25), 4, 60, fill=False, ec=MUTED, lw=0.6, zorder=2))   # = panel b limits
    ax.text(5.5, 27, "enlarged in b", color=INK2, fontsize=6.5, ha="left", va="bottom")

    if curves:
        for t, c in curves.items():
            xs, ys = zip(*c["xy"])
            ax.plot(xs, ys, color=STYLE[t]["color"], lw=1.0, drawstyle="steps-post", zorder=2.5)
    for t in ORDER:
        point(ax, rows[t], t)
    ax.text(eo["fpr"], eo["s_ci"][1] + 2.2, "EffectorO", ha="center", va="bottom", fontsize=7)
    ax.text(ep["fpr"] + 2.8, ep["sens"], "EffectorP 3.0", ha="left", va="center", fontsize=7)
    if curves:
        # curves fill the space right of the point: label in the free gap between EffectorP's curve and the
        # diagonal, with a leader line; the default-cutoff comparison is carried by the key instead of an arrow
        ax.annotate("EffectorHunt", xy=(eh["fpr"], eh["sens"]), xytext=(19, 46), fontsize=7, weight="bold",
                    ha="left", va="center", zorder=6,
                    arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6, shrinkA=1, shrinkB=5))
    else:
        ax.text(eh["fpr"] + 2.5, eh["sens"] - 4.0, "EffectorHunt", ha="left", va="top", fontsize=7, weight="bold")
        arrow(ax, (eh["fpr"], eh["sens"]), (eo["fpr"], eo["sens"]), INK2)
    if not curves:
      ax.text(30, 79.5, f"EffectorO: {eo['tp'] - eh['tp']} more effectors,\n{eo['bg'] - eh['bg']} more background calls",
            ha="left", va="top", fontsize=6.5, color=INK2, linespacing=1.25)
    fig.text(1.0 / W, (H - top + 0.6) / H, "a", fontsize=9, weight="bold", va="bottom")
    ax.text(0.0, 1.035, "All tools, full ROC space", transform=ax.transAxes, fontsize=7.5, va="bottom")

    # ---------------- panel b: class-aware region ----------------
    frame(bx)
    bx.set_xlim(0, 4)
    bx.set_ylim(5 if curves else 25, 85)
    bx.set_xticks([0, 1, 2, 3, 4])
    bx.set_yticks(range(10 if curves else 30, 81, 10))
    bx.set_xlabel("Background false-positive rate (%)\nof 2,000 secreted background proteins")
    bx.set_ylabel("Sensitivity (%)")
    # the region that would dominate EffectorHunt: higher sensitivity AND fewer background calls
    bx.add_patch(Rectangle((0, eh["sens"]), eh["fpr"], 85 - eh["sens"], fc=TINT, ec="none", zorder=0.5))
    bx.text(eh["fpr"] / 2, (eh["sens"] + 85) / 2, "no tool here:\nmore sensitive and\nfewer background calls",
            ha="center", va="center", fontsize=6.3, color=INK2, linespacing=1.2)
    if curves:
        bx.axvline(eh["fpr"], color=AXIS, lw=0.7, zorder=1)
        for t, c in curves.items():
            xs, ys = zip(*[p for p in c["xy"] if p[0] <= 4.2])
            bx.plot(xs, ys, color=STYLE[t]["color"], lw=1.2, drawstyle="steps-post", zorder=2.5)
            mx, my = c["m"]
            st = STYLE[t]
            bx.plot(mx, my, ls="none", marker=st["marker"], ms=st["ms"] * 0.9, mfc="white", mec=st["color"],
                    mew=1.1, zorder=5)
            bx.text(mx + 0.12, my - 1.5, f"{t}: {c['m'][1]:.1f}%", ha="left", va="top", fontsize=6.5, color=INK2)
        bx.text(eh["fpr"] + 0.08, 47.5, "EffectorHunt's\nbackground rate", ha="left", va="bottom", fontsize=6.3,
                color=MUTED, linespacing=1.15)
    for t in ORDER[:3]:
        point(bx, rows[t], t)
    bx.text(eh["fpr"] + 0.12, eh["sens"] + 1.0, "EffectorHunt", ha="left", va="bottom", fontsize=7, weight="bold")
    bx.text(er["fpr"] - 0.12, er["sens"] + 1.0, "effectR\nregex + HMM", ha="right", va="bottom", fontsize=7,
            linespacing=1.15)
    bx.text(rx["fpr"] + 0.12, rx["sens"] - 1.0, "effectR\nregex only", ha="left", va="top", fontsize=7,
            linespacing=1.15)
    arrow(bx, (er["fpr"], er["sens"]), (eh["fpr"], eh["sens"]), INK2)
    bx.text(0.1 if curves else 2.17, 67 if curves else 59.5,
            (f"vs effectR: {eh['tp'] - er['tp']} more effectors,\n{eh['bg'] - er['bg']} more background calls" if curves else
             f"EffectorHunt:\n{eh['tp'] - er['tp']} more effectors,\n{eh['bg'] - er['bg']} more background calls"),
            ha="left", va="center", fontsize=6.5, color=INK2, linespacing=1.25)
    fig.text(87.5 / W, (H - top + 0.6) / H, "b", fontsize=9, weight="bold", va="bottom")
    bx.text(0.0, 1.035, "Low-background region, enlarged" if curves else "Class-aware tools, enlarged", transform=bx.transAxes, fontsize=7.5, va="bottom")

    # ---------------- key: two rows, grouped by what the tool predicts ----------------
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    fw = fig.get_window_extent(rend).width

    def put(x_mm, y_mm, txt, **kw):
        t = fig.text(x_mm / W, y_mm / H, txt, fontsize=6.5, va="center", **kw)
        return x_mm + t.get_window_extent(rend).width / fw * W

    def mark(x_mm, y_mm, tool):
        st = STYLE[tool]
        fig.add_artist(plt.Line2D([x_mm / W], [y_mm / H], ls="none", marker=st["marker"], ms=st["ms"] * 0.75,
                                  mfc=st["mfc"], mec=st["color"], mew=1.0, transform=fig.transFigure))
        return x_mm + 3.2

    groups = [("Class-aware", ORDER[:3]), ("Class-agnostic", ORDER[3:])]
    y_rows, x_lead, x_first = (12.0, 6.5), 1.0, 24.0
    put(x_lead, 18.0, "Each entry: sensitivity  |  background false-positive rate", color=INK2)
    right = 0
    for (grp, tools), y in zip(groups, y_rows):
        put(x_lead, y, grp, weight="bold", color=INK2)
        x = x_first
        for t in tools:
            r = rows[t]
            x = mark(x, y, t)
            x = put(x, y, SHORT.get(t, t), weight="bold" if t == "EffectorHunt" else "normal")
            x = put(x + 1.6, y, f"{r['sens']:.1f}%  |  {r['fpr']:.2f}%", color=INK2)
            x += 7.0
        right = max(right, x - 7.0)
    if right > W - 2:
        sys.exit(f"layout: key overflows the figure ({right:.1f} mm > {W - 2} mm)")

    os.makedirs(outdir, exist_ok=True)
    base = os.path.join(outdir, "roc_space")
    fig.savefig(base + ".pdf")
    fig.savefig(base + ".png", dpi=600)
    fig.savefig(base + ".tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    print("wrote", base + ".{pdf,png,tif}", f"({W} x {H} mm)")
    return fig


if __name__ == "__main__":
    rows = harness()
    for t in ORDER:
        r = rows[t]
        print(f"  {t:24s} sens {r['sens']:5.1f}% [{r['s_ci'][0]:.1f}-{r['s_ci'][1]:.1f}]  "
              f"bg FPR {r['fpr']:5.2f}% [{r['f_ci'][0]:.2f}-{r['f_ci'][1]:.2f}]")
    out = sys.argv[1] if len(sys.argv) > 1 else "."
    cdir = sys.argv[2] if len(sys.argv) > 2 else None
    draw(rows, out, load_curves(cdir) if cdir else None)
