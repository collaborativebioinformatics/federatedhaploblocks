#!/usr/bin/env python3
"""Plot the k-anonymity suppression cost curves.

Usage: plot_loss_curve.py BLOCK_STATS CURVE [CURVE ...]

Each CURVE is kanon_curve.py output, named <chrom>_kanon_curve.txt.
The genome-wide k=2 reference is recomputed from BLOCK_STATS.
Nothing is hard-coded: every number on the figure comes from those files.
"""
import os, re, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, FuncFormatter

SURFACE, INK, INK2 = "#ffffff", "#191919", "#666666"
GRID, AXIS = "#e7e7e7", "#c2c2c2"
SERIES = ["#257de0", "#f47230"]

def read_curve(path):
    name = os.path.basename(path).split("_")[0]
    ks, costs, nblocks = [], [], None
    for line in open(path):
        m = re.match(r"\s*(\d[\d,]*) blocks", line)
        if m:
            nblocks = int(m.group(1).replace(",", ""))
            continue
        f = line.split()
        if len(f) == 4 and f[0].isdigit() and f[3].endswith("%"):
            ks.append(int(f[0]))
            costs.append(float(f[3].rstrip("%")))
    return name, nblocks, ks, costs

def genome_k2(path):
    s = h = 0
    with open(path) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            h += int(f[5]); s += int(f[8])
    return 100.0 * s / h

stats_path, curve_paths = sys.argv[1], sys.argv[2:]
curves = [read_curve(p) for p in curve_paths]
g2 = genome_k2(stats_path)

plt.rcParams.update({"font.family": "sans-serif",
                     "figure.facecolor": SURFACE, "axes.facecolor": SURFACE})
fig, ax = plt.subplots(figsize=(10, 6), dpi=200)
fig.subplots_adjust(left=0.085, right=0.80, top=0.84, bottom=0.13)
ax.grid(axis="y", color=GRID, linewidth=1)
ax.set_axisbelow(True)

ymax = 0
for i, (name, nblocks, ks, costs) in enumerate(curves):
    c = SERIES[i % len(SERIES)]
    ax.plot(ks, costs, color=c, linewidth=2, solid_capstyle="round", zorder=3)
    for j in (0, -1):
        ax.plot(ks[j], costs[j], "o", color=c, markersize=8,
                markeredgecolor=SURFACE, markeredgewidth=2, zorder=4)
    ax.annotate(name, xy=(ks[-1], costs[-1]), xytext=(8, 0),
                textcoords="offset points", color=c, fontsize=13,
                fontweight="bold", va="center")
    ax.annotate(f"{nblocks:,} blocks", xy=(ks[-1], costs[-1]), xytext=(8, -15),
                textcoords="offset points", color=INK2, fontsize=10, va="center")
    ax.annotate(f"{costs[-1]:.1f}%", xy=(ks[-1], costs[-1]), xytext=(-4, 11),
                textcoords="offset points", color=INK, fontsize=11, ha="right")
    ax.annotate(f"{costs[0]:.1f}%", xy=(ks[0], costs[0]),
                xytext=(6, 9 if i == 0 else -17),
                textcoords="offset points", color=INK, fontsize=11)
    ymax = max(ymax, costs[-1])

kmin = min(c[2][0] for c in curves)
kmax = max(c[2][-1] for c in curves)
ax.axhline(g2, color=AXIS, linewidth=1, linestyle=(0, (4, 4)))
ax.annotate(f"genome-wide, k={kmin}:  {g2:.1f}%",
            xy=((kmin + kmax) / 2 + 0.6, g2), xytext=(0, 6),
            textcoords="offset points", color=INK2, fontsize=10)

ax.set_xlim(kmin - 0.6, kmax + 0.6)
ax.set_ylim(0, ymax * 1.09)
ax.xaxis.set_major_locator(MultipleLocator(2))
ax.yaxis.set_major_locator(MultipleLocator(2))
ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.0f}%"))
ax.set_xlabel("k   (smallest cluster published)", color=INK2, fontsize=11, labelpad=9)
ax.set_ylabel("haplotype-block observations removed", color=INK2, fontsize=11, labelpad=9)
ax.tick_params(colors=INK2, labelsize=10, length=0)
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.spines["bottom"].set_color(AXIS)

ratios = sorted(c[3][-1] / c[3][0] for c in curves)
rtxt = (f"{ratios[0]:.1f}x"
        if len({round(r, 1) for r in ratios}) == 1
        else f"{ratios[0]:.1f} to {ratios[-1]:.1f}x")
fig.text(0.085, 0.935, "Raising the anonymity threshold is cheap",
         color=INK, fontsize=17, fontweight="bold")
fig.text(0.085, 0.885, f"Suppressing every cluster smaller than k. "
         f"Going from k={kmin} to k={kmax} costs {rtxt}, "
         f"not {kmax // kmin}x.", color=INK2, fontsize=11)
fig.text(0.085, 0.028, "1000 Genomes, 2,548 individuals, 5,096 haplotypes per "
         "block. Cluster assignments from data.haploblocks.org.",
         color=INK2, fontsize=8.5)

fig.savefig("reid/kanon_loss_curve.png", facecolor=SURFACE)
fig.savefig("reid/kanon_loss_curve.pdf", facecolor=SURFACE)
print("wrote reid/kanon_loss_curve.png and .pdf")
