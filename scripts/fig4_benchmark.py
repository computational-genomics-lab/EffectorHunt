"""Figure 4: benchmark statistics - what each tool recovers, how certain the
recall is per species, and what the measured error rates imply for precision
on a real secretome.

Reads data/benchmark_stats.tsv, written by scripts/benchmark_stats.py from the
per-tool call lists (and checked there against Table 2). Called from
make_figures.py as FIGS["fig4"]; not run on its own.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

C = {"EffectorHunt": "#2A6F97", "EffectorO": "#F4A261", "EffectorP": "#E56B6F",
     "effectR_hmm": "#6A994E", "effectR_regex": "#6A994E"}
MARK = {"EffectorHunt": "*", "EffectorO": "o", "EffectorP": "s",
        "effectR_hmm": "^", "effectR_regex": "v"}
LABEL = {"EffectorHunt": "EffectorHunt", "EffectorO": "EffectorO",
         "EffectorP": "EffectorP 3.0", "effectR_hmm": "effectR regex+HMM",
         "effectR_regex": "effectR regex"}
UPSET = ["EffectorHunt", "EffectorO", "EffectorP", "effectR_hmm"]
INK, MUTED, GRID = "#222222", "#6B7280", "#E5E7EB"
SP_DARK, SP_LIGHT = "#4B5563", "#B8BDC7"


def load(repo: Path):
    rate, pat = {}, {}
    for line in open(repo / "data" / "benchmark_stats.tsv"):
        if line.startswith("#") or line.startswith("kind"):
            continue
        f = line.rstrip("\n").split("\t")
        if f[0] == "rate":
            rate[(f[1], f[2])] = (int(f[3]), int(f[4]), float(f[6]), float(f[7]))
        elif f[0] == "pattern":
            pat.setdefault(f[1], {})[f[2]] = int(f[3])
    return rate, pat


def _upset(fig, gs, rate, pat):
    sub = gs.subgridspec(2, 2, width_ratios=[1.0, 3.6], height_ratios=[1.5, 1.0],
                         wspace=0.04, hspace=0.05)
    a_bar = fig.add_subplot(sub[0, 1])
    a_mat = fig.add_subplot(sub[1, 1], sharex=a_bar)
    a_set = fig.add_subplot(sub[1, 0], sharey=a_mat)

    combos = [(k, v.get("Hpa", 0), v.get("Pv", 0)) for k, v in pat.items()
              if v.get("Hpa", 0) + v.get("Pv", 0) > 0]
    none = [c for c in combos if set(c[0].split("|")) == {"0"}]
    rest = sorted([c for c in combos if c not in none], key=lambda c: -(c[1] + c[2]))
    combos = rest + none
    x = np.arange(len(combos))
    h = np.array([c[1] for c in combos]); v = np.array([c[2] for c in combos])
    a_bar.bar(x, h, width=0.66, color=SP_DARK, label="H. arabidopsidis (129)")
    a_bar.bar(x, v, width=0.66, bottom=h, color=SP_LIGHT, label="P. viticola (83)")
    for i, (hh, vv) in enumerate(zip(h, v)):
        a_bar.annotate(f"{hh + vv}", (i, hh + vv), textcoords="offset points",
                       xytext=(0, 2), ha="center", fontsize=6.5, color=INK)
    if none:
        a_bar.annotate("missed by\nevery tool", (len(combos) - 1, h[-1] + v[-1]),
                       textcoords="offset points", xytext=(0, 12), ha="center",
                       fontsize=6, color=MUTED)
    a_bar.set_ylabel("curated RxLRs")
    a_bar.spines[["top", "right", "bottom"]].set_visible(False)
    a_bar.tick_params(axis="x", bottom=False, labelbottom=False)
    a_bar.grid(axis="y", color=GRID, linewidth=0.5); a_bar.set_axisbelow(True)
    a_bar.legend(loc="upper right", frameon=False, fontsize=6.5)
    fig.text(0.005, 0.995, "a", fontweight="bold", fontsize=11, va="top")

    ny = len(UPSET)
    for i, (k, _, _) in enumerate(combos):
        bits = [int(b) for b in k.split("|")]
        on = [ny - 1 - j for j, b in enumerate(bits) if b]
        a_mat.scatter([i] * ny, range(ny), s=22, color="#D9DCE1", zorder=1)
        if on:
            a_mat.plot([i, i], [min(on), max(on)], color=INK, linewidth=1.2, zorder=2)
            a_mat.scatter([i] * len(on), on, s=26, color=INK, zorder=3)
    a_mat.set_yticks(range(ny))
    a_mat.set_yticklabels([LABEL[t] for t in reversed(UPSET)], fontsize=6.5)
    a_mat.tick_params(axis="both", length=0, labelbottom=False, labelleft=False)
    for s in a_mat.spines.values():
        s.set_visible(False)
    a_mat.set_ylim(-0.6, ny - 0.4)

    sizes = [rate[(t, "all")][0] for t in reversed(UPSET)]
    a_set.barh(range(ny), sizes, height=0.55,
               color=[C[t] for t in reversed(UPSET)])
    for j, s in enumerate(sizes):
        a_set.annotate(f"{s}", (s, j), textcoords="offset points", xytext=(3, 0),
                       ha="left", va="center", fontsize=6.5, color="white",
                       fontweight="bold")
    a_set.invert_xaxis()
    a_set.set_xlabel("recovered of 212", fontsize=7)
    a_set.spines[["top", "left"]].set_visible(False)
    a_set.yaxis.tick_right()
    a_set.tick_params(axis="y", length=0, labelright=True, pad=4)
    a_set.set_yticks(range(ny))
    a_set.set_yticklabels([LABEL[t] for t in reversed(UPSET)], fontsize=6.5)
    a_set.set_xlim(230, 0)


def _species(ax, rate):
    tools = [t for t in ["EffectorO", "EffectorP", "EffectorHunt", "effectR_hmm",
                         "effectR_regex"] if (t, "Hpa") in rate]
    for i, t in enumerate(tools):
        for dx, sp, face in ((-0.16, "Hpa", C[t]), (0.16, "Pv", "white")):
            k, n, lo, hi = rate[(t, sp)]
            p = 100 * k / n
            ax.errorbar(i + dx, p, yerr=[[p - lo], [hi - p]], fmt=MARK[t],
                        ms=7 if MARK[t] == "*" else 5, mfc=face, mec=C[t],
                        mew=1.1, ecolor=C[t], elinewidth=1.0, capsize=2)
    ax.set_xticks(range(len(tools)))
    short = {"EffectorO": "EffectorO", "EffectorP": "EffectorP\n3.0", "EffectorHunt": "Effector-\nHunt",
             "effectR_hmm": "effectR\nregex+HMM", "effectR_regex": "effectR\nregex"}
    ax.set_xticklabels([short[t] for t in tools], fontsize=6.3)
    ax.set_ylim(0, 100)
    ax.set_ylabel("recall, % (Wilson 95% CI)")
    ax.grid(axis="y", color=GRID, linewidth=0.5); ax.set_axisbelow(True)
    h1 = plt.Line2D([], [], marker="o", ls="", mfc=SP_DARK, mec=SP_DARK, ms=5,
                    label="H. arabidopsidis (129)")
    h2 = plt.Line2D([], [], marker="o", ls="", mfc="white", mec=SP_DARK, ms=5,
                    label="P. viticola (83)")
    ax.legend(handles=[h1, h2], loc="lower left", frameon=False, fontsize=6.3)
    ax.set_title("b", loc="left", fontweight="bold", fontsize=11)


def _precision(ax, rate, n_boot=4000, seed=7):
    rng = np.random.default_rng(seed)
    pi = np.linspace(0.01, 0.30, 118)
    bench = 212 / 2212
    ends = []
    for t in UPSET:
        k, n, _, _ = rate[(t, "all")]
        kb, nb, _, _ = rate[(t, "background")]
        r, f = k / n, kb / nb
        prec = lambda rr, ff: rr * pi / (rr * pi + ff * (1 - pi))
        rb = rng.binomial(n, r, n_boot)[:, None] / n
        fb = np.maximum(rng.binomial(nb, f, n_boot), 0.5)[:, None] / nb
        pb = rb * pi / (rb * pi + fb * (1 - pi))
        lo, hi = np.percentile(pb, [2.5, 97.5], axis=0)
        ax.fill_between(100 * pi, 100 * lo, 100 * hi, color=C[t], alpha=0.16, lw=0)
        y = 100 * prec(r, f)
        ax.plot(100 * pi, y, color=C[t], lw=1.6)
        yb = 100 * r * bench / (r * bench + f * (1 - bench))
        ax.plot(100 * bench, yb, MARK[t], color=C[t], mec="white", mew=0.8,
                ms=9 if MARK[t] == "*" else 6, zorder=4)
        ends.append((y[-1], t))
    # direct labels at the right edge, nudged apart
    ends.sort()
    placed = []
    for y, t in ends:
        yy = y if not placed or y - placed[-1] > 6.5 else placed[-1] + 6.5
        placed.append(yy)
        ax.annotate(LABEL[t].replace(" regex+HMM", ""), (30, y), xytext=(31, yy),
                    textcoords="data", fontsize=6.3, color=INK, va="center",
                    annotation_clip=False)
    ax.axvline(100 * bench, color=MUTED, lw=0.7, ls=":")
    ax.annotate("benchmark\n(9.6%)", (100 * bench, 3), xytext=(3, 0),
                textcoords="offset points", fontsize=6, color=MUTED)
    ax.set_xlim(0, 30); ax.set_ylim(0, 100)
    ax.set_xlabel("RxLR effectors as % of the secreted proteins searched")
    ax.set_ylabel("expected precision, % (bootstrap 95% band)")
    ax.grid(color=GRID, linewidth=0.5); ax.set_axisbelow(True)
    ax.set_title("c", loc="left", fontweight="bold", fontsize=11)


def draw(repo: Path):
    rate, pat = load(repo)
    fig = plt.figure(figsize=(6.45, 6.8), layout="constrained")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.0], width_ratios=[1.0, 1.08])
    _upset(fig, gs[0, :], rate, pat)
    _species(fig.add_subplot(gs[1, 0]), rate)
    _precision(fig.add_subplot(gs[1, 1]), rate)
    return fig
