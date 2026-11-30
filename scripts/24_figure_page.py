"""The report's single figure page: all Section 1 and Section 2 panels redrawn on one canvas (A-J).

Panels come from the drawing functions in 11_section1_figures.py and 23_section2_figures.py (same
data, same encodings), relabelled:
  A labels, B zones, C observed vs null, D vs authors' zones, E MP coherence      (Section 1)
  F coherence vs distance, G % structured vs distance, H/I GBM vs IDHm, J hypoxia link  (Section 2)
Output: figures/figure_page.png (7.3 x 8.0 in, 300 dpi). Run: python scripts/24_figure_page.py
"""
import importlib.util
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent


def load(name):
    spec = importlib.util.spec_from_file_location(name.replace(".py", ""), HERE / name)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


s1 = load("11_section1_figures.py")
s2 = load("23_section2_figures.py")
plt.rcParams.update({"font.size": 6.5, "axes.labelsize": 6.5, "xtick.labelsize": 6, "ytick.labelsize": 6})

fig = plt.figure(figsize=(7.3, 8.0), dpi=300)
# rows 1-2: maps (legend space on the right); rows 3-5: plots
gm = fig.add_gridspec(2, 3, left=0.02, right=0.74, top=0.965, bottom=0.665, hspace=0.18, wspace=0.08)
axA = [fig.add_subplot(gm[0, i]) for i in range(3)]
axB = [fig.add_subplot(gm[1, i]) for i in range(3)]
g3 = fig.add_gridspec(1, 3, left=0.12, right=0.985, top=0.595, bottom=0.455, wspace=0.95, width_ratios=[1, 0.75, 1])
axC, axD, axE = (fig.add_subplot(g3[0, i]) for i in range(3))
g4 = fig.add_gridspec(1, 2, left=0.08, right=0.985, top=0.36, bottom=0.24, wspace=0.28)
axF, axG = (fig.add_subplot(g4[0, i]) for i in range(2))
g5 = fig.add_gridspec(1, 3, left=0.08, right=0.985, top=0.165, bottom=0.065, wspace=0.7)
axH, axI, axJ = (fig.add_subplot(g5[0, i]) for i in range(3))

s1.draw_A(axA); s1.draw_B(axB); s1.draw_C(axC); s1.draw_D(axD); s1.draw_E(axE)
s2.draw_A(axF); s2.draw_B(axG); s2.draw_C(axH); s2.draw_D(axI); s2.draw_E(axJ)

for ax in axA + axB:
    ax.title.set_fontsize(6.5)
for ax in [axF, axG, axJ]:
    ax.title.set_fontsize(5.8)
for ax, s, dx in [(axA[0], "A", -0.05), (axB[0], "B", -0.05), (axC, "C", -0.62), (axD, "D", -0.42),
                  (axE, "E", -0.95), (axF, "F", -0.2), (axG, "G", -0.14), (axH, "H", -0.34),
                  (axI, "I", -0.48), (axJ, "J", -0.42)]:
    ax.text(dx, 1.06, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
fig.savefig(HERE.parent / "figures" / "figure_page.png", dpi=300, facecolor="white")
print("wrote figures/figure_page.png")
