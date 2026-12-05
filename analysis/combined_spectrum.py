"""Alternative to Fig. 2 (not used in the paper): all four calibrated spectra on one axis
(log scale of rate density).
Color = source (Na-22 blue, Co-60 orange); line style = detector (DET3 solid, DET2 dashed)."""
import numpy as np
import matplotlib.pyplot as plt
from common import *
import spectra_fwhm as sf
from make_figures import density


def main():
    out, store = sf.main()
    setup_style()
    fig, ax = plt.subplots(figsize=(6.6, 4.3))
    col = {"Na22": "#1f5fa8", "Co60": "#d9731a"}
    lab = {"Na22": r"$^{22}$Na", "Co60": r"$^{60}$Co"}
    for src in ("Na22", "Co60"):
        for det, ls, lw in (("DET3", "-", 1.3), ("DET2", "--", 1.1)):
            a, b = store["cal"][det]
            y, real = store["spectra"][(det, src)], store["real"][(det, src)]
            E, d, _ = density(det, src, a, b, y, real)
            ax.plot(E, d, ls, color=col[src], lw=lw, drawstyle="steps-mid", label=f"{lab[src]}, {det}")
    for E0, txt, src, yy in ((511, "511 keV", "Na22", 0.42), (1274.5, "1274.5 keV", "Na22", 0.055),
                             (1173.2, "1173.2 keV", "Co60", 3.3), (1332.5, "1332.5 keV", "Co60", 2.7)):
        ax.annotate(txt, (E0, yy), ha="center", fontsize=9, color=col[src])
    ax.set_yscale("log")
    ax.set_xlim(350, 1450); ax.set_ylim(2e-3, 6)
    ax.set_xlabel("Energy [keV]")
    ax.set_ylabel(r"Rate density [s$^{-1}$ keV$^{-1}$]")
    ax.set_title(r"Calibrated spectra of $^{22}$Na and $^{60}$Co")
    ax.legend(loc="lower left", bbox_to_anchor=(0.25, 0.40), ncol=2, fontsize=9, framealpha=0.95)
    savefig(fig, "spectra_combined")


if __name__ == "__main__":
    main()
