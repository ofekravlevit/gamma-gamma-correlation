"""Draw the 22Na decay scheme in the same style as the 60Co one (the paper's Fig. 1(a)
uses the drawing figures/na22_decay_scheme_drawing.png of the same scheme):
straight arrows for the nuclear transitions, wavy red arrows for the emitted photons,
and the two back-to-back 511 keV photons from the positron annihilation.
Output: figures/na22_decay_scheme.pdf/.png"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"],
                     "mathtext.fontset": "cm", "axes.unicode_minus": False})

fig, ax = plt.subplots(figsize=(3.0, 3.9))
ax.set_xlim(-1.2, 10); ax.set_ylim(0, 13); ax.axis("off")
lw = 1.6


def photon(x0, y, direction, L=1.6, n=4):
    """Wavy red photon starting at x0, going right (+1) or left (-1), with an arrowhead."""
    t = np.linspace(0, 1, 400)
    xs = x0 + direction * L * t
    ys = y + 0.15 * np.sin(2 * np.pi * n * t)
    ax.plot(xs, ys, color="red", lw=1.2, solid_capstyle="round")
    ax.annotate("", xy=(xs[-1] + direction * 0.45, y), xytext=(xs[-1] - direction * 0.02, y),
                arrowprops=dict(arrowstyle="-|>,head_length=0.45,head_width=0.22",
                                color="red", lw=1.2, shrinkA=0, shrinkB=0))


# levels
ax.plot([1.0, 5.0], [11.6, 11.6], "k", lw=lw)            # 22Na
ax.plot([4.4, 8.4], [6.8, 6.8], "k", lw=lw)              # 22Ne*  (1274.5 keV)
ax.plot([4.0, 8.4], [1.8, 1.8], "k", lw=lw)              # 22Ne ground state
ax.text(3.0, 11.9, r"$^{22}_{11}\mathrm{Na}$", fontsize=15, ha="center", va="bottom")
ax.text(7.0, 7.05, r"$^{22}_{10}\mathrm{Ne}^{*}$", fontsize=15, ha="center", va="bottom")
ax.text(6.2, 1.55, r"$^{22}_{10}\mathrm{Ne}$", fontsize=15, ha="center", va="top")

# beta+ decay
ax.add_patch(FancyArrowPatch((2.7, 11.6), (5.0, 6.85), arrowstyle="-|>",
             mutation_scale=12, color="blue", lw=1.4))
ax.text(4.3, 9.4, r"$\beta^{+}$", fontsize=14)

# gamma transition 1274.5 keV
x = 6.0
ax.add_patch(FancyArrowPatch((x, 6.8), (x, 1.82), arrowstyle="-|>", mutation_scale=11, color="k", lw=1.3))
photon(x + 0.35, 4.1, +1, L=1.6)
ax.text(x + 0.35, 4.75, r"$\gamma$ (1274.5 keV)", fontsize=10, va="center")

# positron annihilation: two 511 keV photons in opposite directions
ax.text(2.0, 7.05, r"$e^{+}e^{-}$", fontsize=13, ha="center", va="bottom")
photon(1.6, 6.3, -1, L=1.2, n=3)
photon(2.4, 6.3, +1, L=1.2, n=3)
ax.text(0.2, 5.55, r"$\gamma$", fontsize=10, ha="center", va="center")
ax.text(0.2, 4.95, "(511 keV)", fontsize=9, ha="center", va="center")
ax.text(3.8, 5.55, r"$\gamma$", fontsize=10, ha="center", va="center")
ax.text(3.8, 4.95, "(511 keV)", fontsize=9, ha="center", va="center")

FIG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "figures")
fig.savefig(os.path.join(FIG, "na22_decay_scheme.pdf"), bbox_inches="tight", pad_inches=0.02)
fig.savefig(os.path.join(FIG, "na22_decay_scheme.png"), dpi=200, bbox_inches="tight")
