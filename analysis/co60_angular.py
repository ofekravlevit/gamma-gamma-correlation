"""Co-60 angular correlation: figure and fits (the text of this part is written in Sec. 4.3).

Angles above 180 deg are folded to 360 - theta. The coincidence rate is fitted with
W(theta) = C [1 + a2 cos^2 theta + a4 cos^4 theta], once with a2, a4 free and once with
the theoretical values a2 = 1/8, a4 = 1/24 (only C free). No background was measured
for Co-60, so none is subtracted.
"""
import json
import numpy as np
import scipy.optimize as so
import matplotlib.pyplot as plt
from common import *


def W(th, C, a2, a4):
    c = np.cos(np.radians(th))
    return C * (1 + a2 * c ** 2 + a4 * c ** 4)


def main():
    setup_style()
    t = load_csv("co60_angular.csv")
    th = t["theta_deg"].astype(float)
    thf = np.where(th > 180, 360 - th, th)
    R = t["counts"] / t["time_s"]; dR = np.sqrt(t["counts"]) / t["time_s"]
    pf, cf = so.curve_fit(W, thf, R, p0=[1.23, 0.1, 0.0], sigma=dR, absolute_sigma=True)
    chif = np.sum(((R - W(thf, *pf)) / dR) ** 2) / (len(R) - 3)
    fix = lambda x, C: W(x, C, 1 / 8, 1 / 24)
    px, cx = so.curve_fit(fix, thf, R, p0=[1.23], sigma=dR, absolute_sigma=True)
    chix = np.sum(((R - fix(thf, *px)) / dR) ** 2) / (len(R) - 1)
    iso = np.sum(R / dR ** 2) / np.sum(1 / dR ** 2)
    chiiso = np.sum(((R - iso) / dR) ** 2) / (len(R) - 1)
    ef = np.sqrt(np.diag(cf))
    A = pf[1] + pf[2]
    dA = np.sqrt(cf[1, 1] + cf[2, 2] + 2 * cf[1, 2])
    out = dict(free=dict(C=pf[0], C_err=ef[0], a2=pf[1], a2_err=ef[1], a4=pf[2], a4_err=ef[2],
                         A=A, A_err=dA, chi2r=chif, dof=len(R) - 3),
               theory_fixed=dict(C=px[0], C_err=np.sqrt(cx[0, 0]), chi2r=chix, dof=len(R) - 1),
               isotropic=dict(R=iso, chi2r=chiiso, dof=len(R) - 1))
    with open(f"{RES}/co60_angular.json", "w") as f:
        json.dump(out, f, indent=2, default=float)
    print(json.dumps(out, indent=1, default=lambda v: round(float(v), 4)))

    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.errorbar(thf[th <= 180], R[th <= 180], dR[th <= 180], fmt="o", ms=5, capsize=2, color="C0",
                label=r"Measured, $\theta \leq 180^\circ$")
    ax.errorbar(thf[th > 180], R[th > 180], dR[th > 180], fmt="s", ms=5, capsize=2, color="C1", mfc="white",
                label=r"Measured, $\theta > 180^\circ$ (folded)")
    x = np.linspace(85, 185, 400)
    ax.plot(x, W(x, *pf), "-", color="C3", label=r"Fit, $a_2$, $a_4$ free")
    ax.plot(x, fix(x, *px), "--", color="k", label=r"Theory $4\to2\to0$ ($a_2=1/8$, $a_4=1/24$)")
    ax.set_title(r"Angular correlation of the $^{60}$Co cascade")
    ax.set_xlabel(r"Angle between detectors $\theta$ [deg]")
    ax.set_ylabel(r"Coincidence rate [s$^{-1}$]")
    ax.set_xlim(85, 185); ax.legend(fontsize=9, loc="upper left")
    savefig(fig, "co60_angular")


if __name__ == "__main__":
    main()
