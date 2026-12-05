"""Draw the 60Co decay scheme: straight arrows for the nuclear transitions,
wavy red arrows for the emitted photons (Fig. 1(b) of the paper).
Output: figures/co60_decay_scheme.pdf/.png"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"],
                     "mathtext.fontset": "cm", "axes.unicode_minus": False})

fig, ax = plt.subplots(figsize=(3.0, 3.9))
ax.set_xlim(0, 10); ax.set_ylim(0, 13); ax.axis("off")

lw = 1.6
# levels
ax.plot([0.2, 4.6], [11.6, 11.6], "k", lw=lw)          # 60Co
yl = {"4": 8.6, "2": 5.2, "0": 1.8}
for y in yl.values():
    ax.plot([2.4, 7.0], [y, y], "k", lw=lw)

# labels
ax.text(2.0, 11.9, r"$^{60}_{27}\mathrm{Co}$", fontsize=15, ha="center", va="bottom")
ax.text(5.6, 8.85, r"$^{60}_{28}\mathrm{Ni}^{*}$", fontsize=15, ha="center", va="bottom")
ax.text(5.0, 1.55, r"$^{60}_{28}\mathrm{Ni}$", fontsize=15, ha="center", va="top")
ax.text(7.25, 9.2, r"$(J^{\pi}=4^{+})$", fontsize=10, va="center")
ax.text(7.25, yl["2"], r"$(J^{\pi}=2^{+})$", fontsize=10, va="center")
ax.text(7.25, 1.2, r"$(J^{\pi}=0^{+})$", fontsize=10, va="center")

# beta- arrow
ax.add_patch(FancyArrowPatch((2.0, 11.6), (3.6, 8.65), arrowstyle="-|>",
             mutation_scale=12, color="blue", lw=1.4))
ax.text(3.3, 10.3, r"$\beta^{-}$", fontsize=14, color="k")

def transition(y_top, y_bot, label):
    x = 3.4
    # nuclear transition: straight black arrow between the levels
    ax.add_patch(FancyArrowPatch((x, y_top), (x, y_bot + 0.02), arrowstyle="-|>",
                 mutation_scale=11, color="k", lw=1.3))
    # emitted photon: wavy red line (whole periods) ending in a clean arrowhead
    ym = 0.5 * (y_top + y_bot)
    x0, L, n = x + 0.25, 2.2, 4                     # start, wave length, periods
    t = np.linspace(0, 1, 600)
    xs = x0 + L * t
    ys = ym + 0.2 * np.sin(2 * np.pi * n * t)
    ax.plot(xs, ys, color="red", lw=1.3, solid_capstyle="round")
    ax.annotate("", xy=(xs[-1] + 0.55, ym), xytext=(xs[-1] - 0.02, ym),
                arrowprops=dict(arrowstyle="-|>,head_length=0.5,head_width=0.25",
                                color="red", lw=1.3, shrinkA=0, shrinkB=0))
    xs = np.append(xs, xs[-1] + 0.55)
    ax.text(xs[-1] + 0.4, ym, label, fontsize=10, va="center")

transition(yl["4"], yl["2"], r"$\gamma_1$ (1173 keV)")
transition(yl["2"], yl["0"], r"$\gamma_2$ (1332 keV)")

FIG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "figures")
fig.savefig(os.path.join(FIG, "co60_decay_scheme.pdf"), bbox_inches="tight", pad_inches=0.02)
fig.savefig(os.path.join(FIG, "co60_decay_scheme.png"), dpi=200, bbox_inches="tight")
