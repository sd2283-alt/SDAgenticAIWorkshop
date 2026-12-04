"""Draw figures/section2.png, and combine all panels into the report's figure page (figures/figure_page.png)."""
from importlib import import_module

import matplotlib.pyplot as plt

from common import BLUE, FIGURES

# A plain "import" doesn't work for file names that start with a number
section1 = import_module("04_section1")
idhm = import_module("05_section2_idhm")
distance = import_module("06_section2_distance")


def draw_section2(axes):
    a, b, c, d, e = axes
    distance.draw_distance(a, "coh_noHyp", "Local coherence, r = 5\n(MES-Hyp left out)", 1)
    a.plot([], [], color="#b5b5b5", lw=0.9, label="Section")
    a.plot([], [], color=BLUE, lw=2, label="Mean ± SE")
    a.legend(frameon=False, fontsize=6.5, loc="upper left")
    distance.draw_distance(b, "pct_structured", "% spots structured", 100, unit=" pct-pt")
    idhm.draw_groups(c, "zone_own_pct_structured", "% spots structured", 110)
    idhm.draw_groups(d, "mean_coherence_fig4b_set", "Mean MP coherence\n(Fig. 4B set)", 0.55)
    idhm.draw_hypoxia_link(e)


# ---- Section 2 figure ----
fig = plt.figure(figsize=(7.2, 5.0), dpi=300)
grid = fig.add_gridspec(2, 6, hspace=0.65, wspace=1.6, left=0.09, right=0.98, top=0.95, bottom=0.12)
axes = [fig.add_subplot(grid[place]) for place in
        [(0, slice(0, 3)), (0, slice(3, 6)), (1, slice(0, 2)), (1, slice(2, 4)), (1, slice(4, 6))]]
draw_section2(axes)
for ax, letter, x in zip(axes, "ABCDE", [-0.17, -0.17, -0.28, -0.28, -0.28]):
    ax.text(x, 1.04, letter, transform=ax.transAxes, fontsize=11, fontweight="bold")
fig.savefig(FIGURES / "section2.png", facecolor="white")

# ---- Figure page: panels A-E from Section 1, F-J from Section 2 ----
plt.rcParams.update({"font.size": 6.5, "axes.labelsize": 6.5, "xtick.labelsize": 6, "ytick.labelsize": 6})
fig = plt.figure(figsize=(7.3, 8.0), dpi=300)


def add_row(n, **position):
    grid = fig.add_gridspec(1, n, **position)
    return [fig.add_subplot(grid[0, i]) for i in range(n)]


maps = fig.add_gridspec(2, 3, left=0.02, right=0.74, top=0.965, bottom=0.665, hspace=0.18, wspace=0.08)
a, b = [[fig.add_subplot(maps[i, j]) for j in range(3)] for i in range(2)]
c, d, e = add_row(3, left=0.12, right=0.985, top=0.595, bottom=0.455, wspace=0.95, width_ratios=[1, 0.75, 1])
f, g = add_row(2, left=0.08, right=0.985, top=0.36, bottom=0.24, wspace=0.28)
h, i, j = add_row(3, left=0.08, right=0.985, top=0.165, bottom=0.065, wspace=0.7)

section1.draw_labels(a)
section1.draw_zones(b)
section1.draw_shuffle_test(c)
section1.draw_vs_authors(d)
section1.draw_programs(e)
draw_section2([f, g, h, i, j])

for ax in a + b:
    ax.title.set_fontsize(6.5)
for ax in [f, g, j]:
    ax.title.set_fontsize(5.8)
for ax, letter, x in zip([a[0], b[0], c, d, e, f, g, h, i, j], "ABCDEFGHIJ",
                         [-0.05, -0.05, -0.62, -0.42, -0.95, -0.2, -0.14, -0.34, -0.48, -0.42]):
    ax.text(x, 1.06, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
fig.savefig(FIGURES / "figure_page.png", facecolor="white")
