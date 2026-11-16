#!/usr/bin/env python3
"""Full ROC curves for every scored tool on the 212-effector benchmark, with AUC and partial AUC.

Reads the curve files written by roc_curve_check.py (one per tool) and draws:
  a  the whole ROC space, every curve from (0,0) to (1,1)
  b  the low-background region (0-5% background false-positive rate), where the tools differ
and a key giving each tool's AUC and partial AUC (to 5% background, normalised to 0-1).

Line style says where each part of a curve comes from:
  solid   the tool's own score, swept threshold by threshold
  dashed  a tied block: yes/no calls with no score (EffectorHunt motif rules, effectR regex) at the
          start, or proteins the tool gives no score at the end. Ties are drawn as straight lines,
          the standard ROC convention, and AUC counts them that way.
Filled markers = each tool's shipped setting (Table 2). effectR regex-only has no score: a point only.

EffectorHunt's curve ranks its motif calls first (strict RxLR, then the relaxed RxLR family), each tier
ordered by WY score, then sweeps the WY threshold. effectR's curve, when present, ranks its regex calls
first and sweeps its own HMM, rebuilt with its own commands single-threaded. Say both in the legend.

Usage:  python3 roc_full_curves.py <curve dir> [outdir]
  <curve dir> holds any of the files in CURVES below; a missing file draws that tool as a point.
Writes roc_full.{pdf,png,tif} and auc_table.tsv to outdir (default: current directory).

To change things later, edit only the CONFIG block: counts, file names, colours, the pAUC limit.
"""
import os
import sys
from math import sqrt

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

# ============================== CONFIG ==============================
N_POS, N_BG = 212, 2000
PAUC_MAX = 0.05                      # partial AUC limit (fraction of background)
ZOOM_X = 5.0                         # panel b x limit, % background

# tool: shipped tp, shipped bg (Table 2), curve file (or None), colour, marker, filled
TOOLS = {
    "EffectorHunt":          dict(tp=155, bg=51,  file="effectorhunt_roc.tsv", color="#0f5e63", marker="*", ms=11),
    "EffectorO":             dict(tp=189, bg=493, file="effectoro_roc.tsv",    color="#c98500", marker="o", ms=6.5),
    "EffectorP 3.0":         dict(tp=185, bg=716, file="effectorp_roc.tsv",    color="#d9583b", marker="s", ms=6.0),
    "effectR (regex + HMM)": dict(tp=114, bg=31,  file="effectr_roc.tsv",      color="#3b8b3b", marker="^", ms=7.0),
    "effectR (regex only)":  dict(tp=73,  bg=16,  file=None,                   color="#3b8b3b", marker="^", ms=7.0,
                                  hollow=True),
}
# Published Table 2 sensitivities (%, Wilson 95% CI) the counts must reproduce before anything is drawn
PUBLISHED = {"EffectorHunt": "73.1", "EffectorO": "89.2", "EffectorP 3.0": "87.3",
             "effectR (regex + HMM)": "53.8", "effectR (regex only)": "34.4"}
FONT = "Liberation Sans"             # metric-compatible with Arial
INK, INK2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
# ====================================================================


def wilson(k, n, z=1.959963984540054):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * (c - h), 100 * (c + h)


def read_curve(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        rows = [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]
    pts = [(int(r["tp"]), int(r["bg"]), r.get("segment", "scored")) for r in rows]
    if pts[0][:2] != (0, 0) or pts[-1][:2] != (N_POS, N_BG):
        sys.exit(f"CURVE FAIL {path}: does not run from (0,0) to ({N_POS},{N_BG}); "
                 "re-make it with the current roc_curve_check.py")
    return pts


def auc_upto(pts, xmax=1.0):
    a = 0.0
    for (k0, f0, _), (k1, f1, _) in zip(pts, pts[1:]):
        x0, x1, y0, y1 = f0 / N_BG, f1 / N_BG, k0 / N_POS, k1 / N_POS
        if x0 >= xmax:
            break
        if x1 > xmax:
            y1, x1 = y0 + (y1 - y0) * (xmax - x0) / (x1 - x0), xmax
        a += (x1 - x0) * (y0 + y1) / 2
    return a


def harness(curve_dir):
    rows, curves = {}, {}
    for t, c in TOOLS.items():
        s = f"{100 * c['tp'] / N_POS:.1f}"
        if s != PUBLISHED[t]:
            sys.exit(f"HARNESS FAIL {t}: {s}% does not match Table 2 ({PUBLISHED[t]}%)")
        rows[t] = dict(sens=100 * c["tp"] / N_POS, fpr=100 * c["bg"] / N_BG,
                       s_ci=wilson(c["tp"], N_POS), f_ci=wilson(c["bg"], N_BG))
        path = os.path.join(curve_dir, c["file"]) if c["file"] else None
        if path and os.path.exists(path):
            pts = read_curve(path)
            # the shipped point must lie on the curve, or inside one tied step of it
            if not any(k0 <= c["tp"] <= k1 and f0 <= c["bg"] <= f1
                       for (k0, f0, _), (k1, f1, _) in zip(pts, pts[1:])):
                sys.exit(f"CURVE FAIL {t}: shipped point {c['tp']}/{c['bg']} is not on {path}")
            curves[t] = dict(pts=pts, auc=auc_upto(pts), pauc=auc_upto(pts, PAUC_MAX) / PAUC_MAX)
        elif path:
            print(f"note: {path} not found; {t} drawn as a point")
    ci_path = os.path.join(curve_dir, "auc_ci.tsv")
    if os.path.exists(ci_path):
        with open(ci_path) as fh:
            hd = fh.readline().rstrip("\n").split("\t")
            ci = {(r["comparison"], r["metric"]): r for r in (dict(zip(hd, l.rstrip("\n").split("\t"))) for l in fh)}
        for t, cv in curves.items():
            for key, m in (("auc", "AUC"), ("pauc", "pAUC_5pct")):
                r = ci.get((t, m))
                if r is None or r["estimate"] != f"{cv[key]:.4f}":
                    print(f"note: auc_ci.tsv does not match the {t} curve; CIs not drawn (re-run roc_bootstrap.py)")
                    break
                cv[key + "_ci"] = (float(r["ci_low"]), float(r["ci_high"]))
    print("harness OK: Table 2 reproduced; every curve passes through its tool's shipped setting")
    return rows, curves


def draw_curve(ax, pts, color, xmax=100):
    """Solid where the tool's score was swept; dashed across tied blocks."""
    runs = []                                   # consecutive segments of one style -> one polyline
    for (k0, f0, _), (k1, f1, seg) in zip(pts, pts[1:]):
        if 100 * f0 / N_BG > xmax:
            break
        st = seg == "scored"
        if runs and runs[-1][0] == st:
            runs[-1][1].append((f1, k1))
        else:
            runs.append((st, [(f0, k0), (f1, k1)]))
    for st, xy in runs:
        ax.plot([100 * f / N_BG for f, _ in xy], [100 * k / N_POS for _, k in xy], color=color,
                lw=1.5 if st else 1.0, ls="-" if st else (0, (3, 2)), solid_joinstyle="miter",
                solid_capstyle="butt", zorder=3)


def draw_point(ax, r, c, err=True):
    face = "white" if c.get("hollow") else c["color"]
    if err:
        ax.errorbar(r["fpr"], r["sens"], yerr=[[r["sens"] - r["s_ci"][0]], [r["s_ci"][1] - r["sens"]]],
                    xerr=[[r["fpr"] - r["f_ci"][0]], [r["f_ci"][1] - r["fpr"]]], fmt="none",
                    ecolor=c["color"], elinewidth=0.8, alpha=0.7, zorder=4)
    ax.plot(r["fpr"], r["sens"], ls="none", marker=c["marker"], ms=c["ms"], mfc=face, mec=c["color"],
            mew=1.1, zorder=5)


def frame(ax):
    ax.grid(True, color=GRID, lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    curve_dir, outdir = sys.argv[1], (sys.argv[2] if len(sys.argv) > 2 else ".")
    rows, curves = harness(curve_dir)

    plt.rcParams.update({
        "font.family": FONT, "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5, "pdf.fonttype": 42, "axes.edgecolor": AXIS, "axes.linewidth": 0.6,
        "xtick.color": INK2, "ytick.color": INK2, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "text.color": INK, "axes.labelcolor": INK})
    W, H, mm = 170, 120, 1 / 25.4
    fig = plt.figure(figsize=(W * mm, H * mm))
    bot, top = 52, 7
    ax = fig.add_axes([13 / W, bot / H, 67 / W, (H - bot - top) / H])
    bx = fig.add_axes([99.5 / W, bot / H, 67 / W, (H - bot - top) / H])

    # ---- a: full ROC space ----
    frame(ax)
    ax.plot([0, 100], [0, 100], color=AXIS, lw=0.7, zorder=1)
    ax.text(70, 65, "random classifier", rotation=45, rotation_mode="anchor", color=MUTED, fontsize=6.5,
            ha="center", va="bottom", transform_rotates_text=True)
    ax.set(xlim=(0, 100), ylim=(0, 100.5), xticks=range(0, 101, 20), yticks=range(0, 101, 20))
    ax.set_xlabel("Background false-positive rate (%)\nof 2,000 secreted background proteins")
    ax.set_ylabel("Sensitivity (%)\nof 212 curated RxLR effectors")
    ax.add_patch(Rectangle((0, 0), ZOOM_X, 100, fill=False, ec=MUTED, lw=0.6, zorder=2))
    ax.text(ZOOM_X + 1.5, 3, "enlarged in b", color=INK2, fontsize=6.5, va="bottom")
    for t, c in TOOLS.items():
        if t in curves:
            draw_curve(ax, curves[t]["pts"], c["color"])
    for t, c in TOOLS.items():
        draw_point(ax, rows[t], c, err=False)
    fig.text(1 / W, (H - top + 0.6) / H, "a", fontsize=9, weight="bold", va="bottom")
    ax.text(0, 1.035, "Full ROC space", transform=ax.transAxes, fontsize=7.5, va="bottom")

    # ---- b: low-background region ----
    frame(bx)
    bx.set(xlim=(0, ZOOM_X), ylim=(0, 100.5), xticks=range(0, int(ZOOM_X) + 1), yticks=range(0, 101, 20))
    bx.set_xlabel("Background false-positive rate (%)\nof 2,000 secreted background proteins")
    bx.set_ylabel("Sensitivity (%)")
    eh = rows["EffectorHunt"]
    bx.axvline(eh["fpr"], color=AXIS, lw=0.7, zorder=1)
    bx.text(eh["fpr"] + 0.06, 1.5, "EffectorHunt's background rate", color=MUTED, fontsize=6.3, va="bottom")
    for t, c in TOOLS.items():
        if t in curves:
            draw_curve(bx, curves[t]["pts"], c["color"], xmax=ZOOM_X)
    for t, c in TOOLS.items():
        if rows[t]["fpr"] <= ZOOM_X:
            draw_point(bx, rows[t], c)
    fig.text(87.5 / W, (H - top + 0.6) / H, "b", fontsize=9, weight="bold", va="bottom")
    bx.text(0, 1.035, f"Low-background region (0–{ZOOM_X:g}%)", transform=bx.transAxes, fontsize=7.5,
            va="bottom")

    # ---- key: one row per tool, with AUC and pAUC ----
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    fw = fig.get_window_extent(rend).width
    cols = [2, 37, 60, 88, 116]      # mm: tool | default setting | AUC | pAUC | curve source
    y0 = 34.0
    heads = ["Tool", "Default: sens. | bg", "AUC (95% CI)", f"pAUC ≤{PAUC_MAX:.0%} (95% CI)", "Curve from"]
    for x, h in zip(cols, heads):
        fig.text(x / W, y0 / H, h, fontsize=6.5, color=INK2, weight="bold", va="center")
    src = {"EffectorHunt": "motif tiers by WY score, then WY swept", "EffectorO": "own probability",
           "EffectorP 3.0": "own probability; 1 − p(non-effector) if absent",
           "effectR (regex + HMM)": "own HMM rebuilt single-threaded; regex calls first",
           "effectR (regex only)": "no score: point only"}
    for i, (t, c) in enumerate(TOOLS.items()):
        y = y0 - 4.4 * (i + 1)
        face = "white" if c.get("hollow") else c["color"]
        fig.add_artist(Line2D([(cols[0] + 1.5) / W], [y / H], ls="none", marker=c["marker"],
                              ms=c["ms"] * 0.8, mfc=face, mec=c["color"], mew=1.0, transform=fig.transFigure))
        fig.text((cols[0] + 4) / W, y / H, t, fontsize=6.5, va="center",
                 weight="bold" if t == "EffectorHunt" else "normal")
        r = rows[t]
        fig.text(cols[1] / W, y / H, f"{r['sens']:.1f}%  |  {r['fpr']:.2f}%", fontsize=6.5, va="center")
        cv = curves.get(t)
        val = lambda k: (f"{cv[k]:.3f}" + (f" ({cv[k + '_ci'][0]:.3f}–{cv[k + '_ci'][1]:.3f})"
                                             if k + "_ci" in cv else "")) if cv else "–"
        fig.text(cols[2] / W, y / H, val("auc"), fontsize=6.5, va="center")
        fig.text(cols[3] / W, y / H, val("pauc"), fontsize=6.5, va="center")
        nocurve = {"effectR (regex + HMM)": "HMM rebuilt each run: point only",
                   "effectR (regex only)": "no score: point only"}
        fig.text(cols[4] / W, y / H, src[t] if cv else nocurve.get(t, "curve file missing"),
                 fontsize=6.0, va="center", color=INK2)
    fig.text(cols[0] / W, 7.4 / H, "Solid: the tool's own score swept.  Dashed: tied calls with no score "
             "(yes/no rules at the start, unscored proteins at the end), drawn straight as in standard ROC.",
             fontsize=6.0, color=INK2, va="center")
    fig.text(cols[0] / W, 3.6 / H, "Markers: each tool's default setting (Table 2); crosses in b: Wilson 95% CIs.  "
             "AUC/pAUC CIs: 2,000 paired, stratified bootstrap replicates.",
             fontsize=6.0, color=INK2, va="center")

    os.makedirs(outdir, exist_ok=True)
    base = os.path.join(outdir, "roc_full")
    fig.savefig(base + ".pdf")
    fig.savefig(base + ".png", dpi=600)
    fig.savefig(base + ".tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    with open(os.path.join(outdir, "auc_table.tsv"), "w") as fh:
        fh.write("tool\tshipped_tp\tshipped_bg\tAUC\tpAUC_5pct_normalised\n")
        for t, c in TOOLS.items():
            cv = curves.get(t)
            fh.write(f"{t}\t{c['tp']}\t{c['bg']}\t{cv['auc']:.4f}\t{cv['pauc']:.4f}\n" if cv else
                     f"{t}\t{c['tp']}\t{c['bg']}\tNA\tNA\n")
    for t in TOOLS:
        cv = curves.get(t)
        print(f"  {t:24s} AUC {cv['auc']:.3f}  pAUC(5%) {cv['pauc']:.3f}" if cv else f"  {t:24s} point only")
    print(f"wrote {base}.{{pdf,png,tif}} and {outdir}/auc_table.tsv ({W} x {H} mm)")


if __name__ == "__main__":
    main()
