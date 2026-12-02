"""Figures of the paper (Ofek's part), produced from the analysis results.

Writes for each figure
  figures/<name>.pdf          matplotlib version (vector PDF)
  figures/<name>_pgf.tex      the same data as pgfplots coordinates, used in the LaTeX source
Spectra are plotted as a rate density [counts s^-1 keV^-1], so that the area under a
curve between two energies is the count rate in that energy range.
"""
import json
import numpy as np
import matplotlib.pyplot as plt
from common import *
import spectra_fwhm as sf

E_MIN, E_MAX = 350, 1450      # keV, the relevant part of the spectra
BIN_KEV = 6.0                 # approximate plotting bin width


def density(det, src, a, b, y, real):
    nb = max(1, int(round(BIN_KEV / a)))
    x = np.arange(len(y), dtype=float)
    xb, yb = rebin(x, y, nb)
    E = a * xb + b
    dens = yb / (nb * a) / real              # counts s^-1 keV^-1
    m = (E >= E_MIN) & (E <= E_MAX)
    return E[m], dens[m], nb


def coords(xs, ys, fmt="({:.1f},{:.4f})"):
    return " ".join(fmt.format(x, y) for x, y in zip(xs, ys))


def fig_spectra(out, store):
    setup_style()
    fig, axes = plt.subplots(2, 1, figsize=(6.4, 6.0), sharex=True)
    tex = {}
    for ax, src in zip(axes, ("Na22", "Co60")):
        for det, col, ls in (("DET2", "C0", "-"), ("DET3", "C3", "--")):
            a, b, res = store[(det, "cal")]
            y, real = store[(det, src)]
            E, d, nb = density(det, src, a, b, y, real)
            ax.plot(E, d, ls, color=col, lw=1.1, drawstyle="steps-mid", label=det)
            tex[f"{det}_{src}"] = coords(E, d)
            # FWHM bars (not for the unresolved Co-60 lines of DET2)
            bars = []
            for r in res[src]:
                if det == "DET2" and src == "Co60":
                    continue
                lvl = r["half_level"] / (a * real)
                e1, e2 = a * r["left_ch"] + b, a * r["right_ch"] + b
                ax.plot([e1, e2], [lvl, lvl], "-", color=col, lw=2.2, alpha=0.8)
                bars.append(f"({e1:.1f},{lvl:.4f}) ({e2:.1f},{lvl:.4f})")
            tex[f"{det}_{src}_fwhm"] = bars
        name = r"$^{22}$Na" if src == "Na22" else r"$^{60}$Co"
        ax.set_title(f"{name} spectra")
        ax.set_ylabel(r"Rate density [s$^{-1}$ keV$^{-1}$]")
        ax.legend(loc="upper left" if src == "Co60" else "upper right")
    axes[-1].set_xlabel("Energy [keV]")
    axes[-1].set_xlim(E_MIN, E_MAX)
    savefig(fig, "spectra")
    with open(f"{FIG}/spectra_pgf.json", "w") as f:
        json.dump(tex, f)


def fig_na22():
    setup_style()
    t = load_csv("na22_angular.csv"); t = t[np.argsort(t["theta_deg"])]
    bg = load_csv("na22_background.csv")
    Rbg = float(bg["counts"] / bg["time_s"]); dRbg = float(np.sqrt(bg["counts"]) / bg["time_s"])
    th = t["theta_deg"].astype(float)
    R = t["counts"] / t["time_s"] - Rbg
    dR = np.sqrt(t["counts"] / t["time_s"] ** 2 + dRbg ** 2)
    res = json.load(open(f"{RES}/coincidence_timing.json"))["na22_angular"]["overlap"]
    p = (res["R0"], res["theta0"], res["alpha"])
    slope = (disk_overlap(th + 0.01, *p) - disk_overlap(th - 0.01, *p)) / 0.02
    s = np.sqrt(dR ** 2 + slope ** 2)          # 1 deg reading uncertainty
    xf = np.arange(145, 215.01, 0.5); yf = disk_overlap(xf, *p)
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    ax.errorbar(th, R, s, fmt="o", ms=4, capsize=2, color="C0", label="Measured")
    ax.plot(xf, yf, color="C3", lw=1.6, label="Disk-overlap fit")
    ax.set_title(r"$^{22}$Na annihilation photons in coincidence")
    ax.set_xlabel(r"Angle between detectors $\theta$ [deg]")
    ax.set_ylabel(r"Coincidence rate [s$^{-1}$]")
    ax.set_xlim(145, 215); ax.set_ylim(-0.3, 7.0); ax.legend(loc="upper left")
    savefig(fig, "na22_angular")
    tex = dict(points=" ".join(f"({a:.0f},{b:.4f}) +- (0,{c:.4f})" for a, b, c in zip(th, R, s)),
               fit=coords(xf, yf, "({:.1f},{:.3f})"))
    with open(f"{FIG}/na22_angular_pgf.json", "w") as f:
        json.dump(tex, f)


if __name__ == "__main__":
    out, store = sf.main()
    fig_spectra(out, store)
    fig_na22()
