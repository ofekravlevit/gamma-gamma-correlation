"""Spectrum figures and the 22Na angular scan, produced from the analysis results.

figures/spectra_2x2.pdf/.png    Fig. 2 of the paper: calibrated spectra of DET2 and DET3 for 22Na
                                and 60Co as (1/N) dN/dE, with the measured background, FWHM and
                                centroid of each photopeak (no fitted curves).
figures/spectra.pdf/.png        the same spectra as a rate density [counts s^-1 keV^-1], so that
                                the area under a curve is a count rate (not used in the paper);
                                spectra_pgf.json holds the same data as pgfplots coordinates.
figures/na22_angular.pdf/.png   22Na angular scan with its Gaussian fit (coordinates in
                                na22_angular_pgf.json).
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
            a, b = store["cal"][det]; res = store["res"]
            y, real = store["spectra"][(det, src)], store["real"][(det, src)]
            E, d, nb = density(det, src, a, b, y, real)
            ax.plot(E, d, ls, color=col, lw=1.1, drawstyle="steps-mid", label=det)
            tex[f"{det}_{src}"] = coords(E, d)
            # FWHM bars at half the net height above the local background (resolved lines only)
            bars = []
            for r in res[(det, src)]:
                if not r["resolved"]:
                    continue
                (xL, yL), (xR, yR) = r["bg_left"], r["bg_right"]
                xm = 0.5 * (r["left_ch"] + r["right_ch"])
                lvl = (yL + (yR - yL) * (xm - xL) / (xR - xL) + r["H"] / 2) / (a * real)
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


LAB = {"Na22": r"$^{22}$Na", "Co60": r"$^{60}$Co"}
LINES = {"Na22": (511.0, 1274.5), "Co60": (1173.2, 1332.5)}


def fig_spectra_2x2(store):
    """Fig. 2 of the paper: calibrated spectra, rows 22Na / 60Co, columns DET2 / DET3,
    y = (1/N) dN/dE in MeV^-1 (unit area; N = counts between 100 and 1500 keV).
    Red markers show the direct measurement: dashed grey = local linear background,
    red horizontal bar = FWHM at half the net height, red vertical line = centroid.
    For lines not resolved at half maximum (60Co in DET2) only the centroid is drawn (dotted).
    All spectra use the 22Na calibration of their own detector."""
    B = 16
    plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10", "DejaVu Serif"],
                         "mathtext.fontset": "cm", "axes.unicode_minus": False,
                         "axes.formatter.use_mathtext": True, "axes.grid": False, "font.size": 8})
    fig, axs = plt.subplots(2, 2, figsize=(3.4, 3.3), sharex=True, sharey="row",
                            gridspec_kw=dict(hspace=0.08, wspace=0.06))
    for r, src in enumerate(("Na22", "Co60")):
        rowtop = 0
        for c, det in enumerate(("DET2", "DET3")):
            ax = axs[r, c]
            y = store["spectra"][(det, src)]
            a, b = store["cal"][det]
            x = np.arange(len(y), dtype=float)
            xb, yb = rebin(x, y, B)
            E = a * xb + b
            sel = (E > 100) & (E < 1500)
            N = yb[sel].sum()
            k = 1e3 / (N * B * a)                    # counts per bin -> 1/N dN/dE [1/MeV]
            kc = 1e3 / (N * a)                       # counts per channel -> 1/N dN/dE [1/MeV]
            ax.step(E[sel], yb[sel] * k, where="mid", color="0.25", lw=0.6)
            top = (yb[sel & (E > 250)] * k).max(); rowtop = max(rowtop, top)
            for i, L in enumerate(store["res"][(det, src)]):
                (xL, yL), (xR, yR) = L["bg_left"], L["bg_right"]
                bgc = lambda xx: yL + (yR - yL) * (xx - xL) / (xR - xL)
                if i == 0 or src == "Na22":
                    ax.plot([a * xL + b, a * xR + b], [yL * kc, yR * kc], "--", color="0.55", lw=0.7)
                xc = L["channel"]; Ec = a * xc + b
                ytop = (bgc(L["peak_bin_channel"]) + L["H"]) * kc
                ax.plot([Ec, Ec], [bgc(xc) * kc, ytop], "-" if L["resolved"] else ":", color="r", lw=0.9)
                if L["resolved"]:
                    xm = 0.5 * (L["left_ch"] + L["right_ch"])
                    lvl = (bgc(xm) + L["H"] / 2) * kc
                    ax.plot([a * L["left_ch"] + b, a * L["right_ch"] + b], [lvl, lvl], "-", color="r", lw=1.4)
                Elit = LINES[src][i]
                if src == "Na22" and i == 0:
                    xy, xt = (Ec + 15, ytop * 0.85), (Ec + 260, ytop * 0.85)
                elif src == "Na22":
                    xy, xt = (Ec, ytop * 1.08), (Ec - 60, ytop * 1.08 + 0.25 * top)
                else:
                    xy = (Ec, ytop * 1.03)
                    xt = (Ec + (-270 if i == 0 else -10), ytop * 1.03 + (0.10 if i == 0 else 0.22) * top)
                ax.annotate(f"{Elit:g}", xy=xy, xytext=xt, va="center",
                            ha="center", fontsize=6.5,
                            arrowprops=dict(arrowstyle="-|>", color="k", lw=0.6, mutation_scale=6))
            ax.text(0.04, 0.93, f"({'ab'[c] if r == 0 else 'cd'[c]}) {LAB[src]}, {det}",
                    transform=ax.transAxes, fontsize=7, va="top")
            ax.tick_params(labelsize=7)
        axs[r, 0].set_ylim(0, (1.6 if src == "Na22" else 1.75) * rowtop)
        axs[r, 0].set_ylabel(r"$\frac{1}{N}\frac{dN}{dE}$ [MeV$^{-1}$]", fontsize=8)
    for c in range(2):
        axs[1, c].set_xlabel("Energy [keV]", fontsize=8)
    axs[0, 0].set_xlim(100, 1500); axs[0, 0].set_xticks([250, 750, 1250])
    savefig(fig, "spectra_2x2")
    plt.rcdefaults()


def fig_na22():
    setup_style()
    t = load_csv("na22_angular.csv"); t = t[np.argsort(t["theta_deg"])]
    bg = load_csv("na22_background.csv")
    Rbg = float(bg["counts"] / bg["time_s"]); dRbg = float(np.sqrt(bg["counts"]) / bg["time_s"])
    th = t["theta_deg"].astype(float)
    R = t["counts"] / t["time_s"] - Rbg
    dR = np.sqrt(t["counts"] / t["time_s"] ** 2 + dRbg ** 2)
    g = json.load(open(f"{RES}/coincidence_timing.json"))["na22_angular"]["gauss"]
    gauss = lambda x: g["A"] * np.exp(-(x - g["mu"]) ** 2 / (2 * g["sigma"] ** 2))
    slope = (gauss(th + 0.01) - gauss(th - 0.01)) / 0.02
    s = np.sqrt(dR ** 2 + slope ** 2)          # 1 deg reading uncertainty
    xf = np.arange(145, 215.01, 0.5); yf = gauss(xf)
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    ax.errorbar(th, R, s, fmt="o", ms=4, capsize=2, color="C0", label="Measured")
    ax.plot(xf, yf, color="C3", lw=1.6, label="Gaussian fit")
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
    fig_spectra_2x2(store)
    fig_na22()
