"""Coincidence timing (delay curves) and the Na-22 angular scan.

* Delay curves: coincidence rate vs. the delay setting of one SCA (dial units).
  The DET2-DET3 curve is fitted with a flat top with error-function edges.
  Resolving time: a coincidence is counted while the two SCA pulses are less than tau
  apart, so the plateau of the delay curve is 2*tau wide. The ORTEC 551 delay was on
  the 0.1-1.1 us range (10-turn dial, 0.1 us per dial unit): the 1-11 us range would give
  tau = 0.95 us, longer than the 0.5 us SCA output pulses, which is impossible.
* Na-22 angular scan: background-subtracted coincidence rate vs. theta, fitted
  with a Gaussian. A 1 deg uncertainty in reading theta is propagated through
  the local slope of the model and added in quadrature to the Poisson error.
"""
import json
import numpy as np
import scipy.optimize as so
import matplotlib.pyplot as plt
from common import *

THETA_READ_ERR = 1.0   # deg
DISTANCE_CM = 8.4
US_PER_DIAL = 0.1      # ORTEC 551 delay, 0.1-1.1 us range: 0.1 us per dial unit


def rate(tab):
    r = tab["counts"] / tab["time_s"]
    dr = np.sqrt(np.maximum(tab["counts"], 1)) / tab["time_s"]
    return r, dr


def delay_curves(out):
    d23 = load_csv("delay_det2_det3_sca3.csv")
    o = np.argsort(d23["delay_dial"]); d23 = d23[o]
    x = d23["delay_dial"]; r, dr = rate(d23)
    p, c = so.curve_fit(flat_top, x, r, p0=[5.8, 1.45, 3.2, 0.05], sigma=dr, absolute_sigma=True,
                        bounds=([0, 1.2, 3.0, 1e-3], [10, 1.5, 3.5, 0.2]))
    chi2r = np.sum(((r - flat_top(x, *p)) / dr) ** 2) / (len(x) - 4)
    plateau = (x >= 1.5) & (x <= 3.0)
    w = 1 / dr[plateau] ** 2
    mean = np.sum(w * r[plateau]) / w.sum(); mean_err = 1 / np.sqrt(w.sum())
    chi2_flat = np.sum(((r[plateau] - mean) / dr[plateau]) ** 2) / (plateau.sum() - 1)
    out["delay_23"] = dict(plateau_rate=mean, plateau_rate_err=mean_err, n_plateau=int(plateau.sum()),
                           chi2r_flat=chi2_flat, chi2r_fit=chi2r,
                           rise_between=[1.4, 1.5], fall_between=[3.2, 3.5],
                           center=(1.45 + 3.35) / 2, center_err=np.hypot(0.05, 0.15) / 2,
                           width=3.35 - 1.45, width_err=np.hypot(0.05, 0.15),
                           tau_ns=(3.35 - 1.45) * US_PER_DIAL * 1e3 / 2,
                           tau_err_ns=np.hypot(0.05, 0.15) * US_PER_DIAL * 1e3 / 2)

    d1 = load_csv("delay_det1_det2_sca1.csv"); d1 = d1[np.argsort(d1["delay_dial"])]
    x1 = d1["delay_dial"]; r1, dr1 = rate(d1)
    top = (x1 >= 19.8) & (x1 <= 20.0)
    w1 = 1 / dr1[top] ** 2
    m1 = np.sum(w1 * r1[top]) / w1.sum()
    out["delay_12_sca1"] = dict(max_rate=float(r1.max()), max_at=float(x1[r1.argmax()]),
                                top_mean=m1, top_mean_err=1 / np.sqrt(w1.sum()),
                                chi2r_top=np.sum(((r1[top] - m1) / dr1[top]) ** 2) / (top.sum() - 1),
                                nonzero_range=[float(x1[r1 > 0.2].min()), float(x1[r1 > 0.2].max())],
                                selected=19.95)
    d2 = load_csv("delay_det1_det2_sca2.csv"); d2 = d2[np.argsort(d2["delay_dial"])]
    r2, dr2 = rate(d2)
    m2 = np.sum(r2 / dr2 ** 2) / np.sum(1 / dr2 ** 2)
    out["delay_12_sca2"] = dict(min_rate=float(r2.min()), max_rate=float(r2.max()),
                                max_at=float(d2["delay_dial"][r2.argmax()]),
                                chi2r_const=np.sum(((r2 - m2) / dr2) ** 2) / (len(r2) - 1))
    d3 = load_csv("delay_det1_det3_sca3.csv"); d3 = d3[np.argsort(d3["delay_dial"])]
    r3, dr3 = rate(d3)
    out["delay_13_sca3"] = dict(min_rate=float(r3.min()), max_rate=float(r3.max()),
                                max_at=float(d3["delay_dial"][r3.argmax()]))

    # ---------- figure ----------
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.6, 3.6))
    xx = np.linspace(0.9, 4.1, 800)
    a.errorbar(x, r, dr, fmt="o", ms=4, capsize=2, color="C0", label="Measured rate")
    a.plot(xx, flat_top(xx, *p), "--", color="C3", label="Flat top, erf edges")
    a.set_title(r"(a) DET2–DET3, $^{22}$Na, $\theta=180^\circ$")
    a.set_xlabel("SCA3 delay setting [dial units]"); a.set_ylabel(r"Coincidence rate [s$^{-1}$]")
    a.set_ylim(-0.3, 7.5); a.legend(loc="lower center", fontsize=9)
    b.errorbar(x1, r1, dr1, fmt="o", ms=4, capsize=2, color="C2", label="SCA1 scanned")
    b.axvline(19.95, color="gray", ls=":", label="Selected setting")
    b.set_title("(b) DET1–DET2, triple-coincidence setup")
    b.set_xlabel("SCA1 delay setting [dial units]"); b.set_ylabel(r"Coincidence rate [s$^{-1}$]")
    b.set_xlim(19.4, 20.6); b.set_ylim(-0.1, 2.6); b.legend(loc="upper right", fontsize=9)
    fig.tight_layout()
    savefig(fig, "delay_curves")


def na22_angular(out):
    t = load_csv("na22_angular.csv"); t = t[np.argsort(t["theta_deg"])]
    bg = load_csv("na22_background.csv")
    Rbg = float(bg["counts"] / bg["time_s"]); dRbg = float(np.sqrt(bg["counts"]) / bg["time_s"])
    th = t["theta_deg"].astype(float)
    R = t["counts"] / t["time_s"] - Rbg
    dR = np.sqrt(t["counts"] / t["time_s"] ** 2 + dRbg ** 2)

    def fit_with_theta_err(f, p0):
        p = np.array(p0, float); s = dR
        for _ in range(8):
            slope = (f(th + 0.01, *p) - f(th - 0.01, *p)) / 0.02
            s = np.sqrt(dR ** 2 + (slope * THETA_READ_ERR) ** 2)
            p, c = so.curve_fit(f, th, R, p0=p, sigma=s, absolute_sigma=True, maxfev=20000)
        chi2 = np.sum(((R - f(th, *p)) / s) ** 2)
        return p, c, s, chi2 / (len(th) - len(p))

    gauss = lambda x, A, mu, sg: A * np.exp(-(x - mu) ** 2 / (2 * sg ** 2))
    pg, cg, sg_, chig = fit_with_theta_err(gauss, [5.7, 180, 10])
    # same fit without the angle term, for reference
    pg0, cg0 = so.curve_fit(gauss, th, R, p0=pg, sigma=dR, absolute_sigma=True)
    chig0 = np.sum(((R - gauss(th, *pg0)) / dR) ** 2) / (len(th) - 3)
    eg = np.sqrt(np.diag(cg))
    xf = np.linspace(140, 220, 8001)
    out["na22_angular"] = dict(
        background_rate=Rbg, background_rate_err=dRbg,
        gauss=dict(A=pg[0], A_err=eg[0], mu=pg[1], mu_err=eg[1], sigma=abs(pg[2]), sigma_err=eg[2],
                   fwhm_deg=FWHM_PER_SIGMA * abs(pg[2]), fwhm_err_deg=FWHM_PER_SIGMA * eg[2],
                   chi2r=chig, chi2r_without_theta_err=chig0, dof=len(th) - 3),
        peak_rate_measured=float(R[th == 180][0]),
        background_fraction_of_peak=Rbg / float(R[th == 180][0]))
    sing = load_csv("singles_rates.csv")
    na = sing[sing["source"] == "Na22"]
    out["singles_na22"] = {str(d): float(c / ts) for d, c, ts in zip(na["detector"], na["counts"], na["time_s"])}

    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.errorbar(th, R, sg_, fmt="o", ms=4, capsize=2, color="C0", label="Measured rate", zorder=3)
    ax.plot(xf, gauss(xf, *pg), color="C3", lw=1.6, label="Gaussian fit")
    ax.set_title(r"Angular scan of $^{22}$Na annihilation photons")
    ax.set_xlabel(r"Angle between detectors $\theta$ [deg]")
    ax.set_ylabel(r"Net coincidence rate [s$^{-1}$]")
    ax.set_xlim(143, 217); ax.set_ylim(-0.3, 7.3); ax.legend(loc="upper left", fontsize=9)
    savefig(fig, "na22_angular")


def main():
    setup_style()
    out = {}
    delay_curves(out)
    na22_angular(out)
    with open(f"{RES}/coincidence_timing.json", "w") as f:
        json.dump(out, f, indent=2, default=float)
    print(json.dumps(out, indent=1, default=lambda v: round(float(v), 4)))


if __name__ == "__main__":
    main()
