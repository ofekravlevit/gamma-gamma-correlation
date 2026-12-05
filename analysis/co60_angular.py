"""Co-60 angular correlation (Sec. "Angular correlation of 60Co") and Fig. 3 of the paper.

* Accidental coincidences: R_acc = 2 tau R2 R3 (Knoll), with tau from the DET2-DET3
  delay curve (results/coincidence_timing.json, run coincidence_timing.py first) and the
  singles rates of the SCA outputs, i.e. the pulses that reach the coincidence unit.
  singles_rates.csv has two Co-60 rows per detector: the lower one is the SCA (energy
  window) output, the higher one the total rate. R_acc does not depend on theta and is
  subtracted from every point.
* Angles above 180 deg are folded to 360 - theta (W depends only on cos^2 and cos^4).
  The rate is fitted with W(theta) = C [1 + a2 cos^2 theta + a4 cos^4 theta]
  (a2, a4 free; eps = a2 + a4 with its error from the covariance matrix).
* Theory 4 -> 2 -> 0: A22 = 0.102, A44 = 0.0091, reduced for the finite detector size
  by Q_k^2 (Rose 1953), with Q_k averaged over a cone of the geometric half-angle
  arctan(2.54 cm / 8.4 cm) = 16.8 deg. Fitted with only the amplitude free.
* Also: isotropic fit, direct ratio W(180)/W(90) from the 180 and 90+270 deg points,
  symmetry of the rates at theta and 360 - theta.
Outputs: results/co60_angular.json, figures/co60_angular.pdf/.png (folded, absolute rates),
         figures/angular.pdf/.png (Fig. 3 of the paper: (a) 22Na Gaussian fit, (b) 60Co, unitless)
"""
import json
import numpy as np
import scipy.optimize as so
from scipy.integrate import quad
from scipy.special import eval_legendre
import matplotlib.pyplot as plt
from common import *

A22, A44 = 0.1020, 0.0091            # 4(2)2(2)0 Legendre coefficients
HALF_ANGLE = np.degrees(np.arctan(2.54 / 8.4))   # 1" detector radius at 8.4 cm


def W(th, C, a2, a4):
    c = np.cos(np.radians(th))
    return C * (1 + a2 * c ** 2 + a4 * c ** 4)


def Qk(k, alpha_deg):
    """Attenuation coefficient of P_k averaged over a cone of half-angle alpha."""
    al = np.radians(alpha_deg)
    return quad(lambda b: eval_legendre(k, np.cos(b)) * np.sin(b), 0, al)[0] / (1 - np.cos(al))


def W_leg(th, A2, A4):
    c = np.cos(np.radians(th))
    return 1 + A2 * eval_legendre(2, c) + A4 * eval_legendre(4, c)


def main():
    setup_style()
    timing = json.load(open(f"{RES}/coincidence_timing.json"))
    tau = timing["delay_23"]["tau_ns"] * 1e-9
    dtau = timing["delay_23"]["tau_err_ns"] * 1e-9

    sing = load_csv("singles_rates.csv")
    co = sing[sing["source"] == "Co60"]
    rates = {}
    for det in ("DET2", "DET3"):
        r = co["counts"][co["detector"] == det] / co["time_s"][co["detector"] == det]
        rates[det] = float(r.min())                  # SCA (windowed) output
    R2, R3 = rates["DET2"], rates["DET3"]
    Racc = 2 * tau * R2 * R3
    dRacc = 2 * dtau * R2 * R3

    t = load_csv("co60_angular.csv")
    th = t["theta_deg"].astype(float)
    N, ts = t["counts"].astype(float), t["time_s"].astype(float)
    thf = np.where(th > 180, 360 - th, th)
    Rraw = N / ts
    R = Rraw - Racc
    dR = np.sqrt(N) / ts

    # direct ratio from the 180 deg and the 90 + 270 deg points
    i180 = th == 180; i90 = (th == 90) | (th == 270)
    r180 = R[i180][0]; d180 = dR[i180][0]
    r90 = N[i90].sum() / ts[i90].sum() - Racc; d90 = np.sqrt(N[i90].sum()) / ts[i90].sum()
    eps_dir = r180 / r90 - 1
    deps_dir = (r180 / r90) * np.hypot(d180 / r180, d90 / r90)

    # free fit
    pf, cf = so.curve_fit(W, thf, R, p0=[1.2, 0.1, 0.0], sigma=dR, absolute_sigma=True)
    chif = np.sum(((R - W(thf, *pf)) / dR) ** 2)
    ef = np.sqrt(np.diag(cf))
    J = np.array([0, 1, 1])
    eps = pf[1] + pf[2]; deps = np.sqrt(J @ cf @ J)
    rho = cf[1, 2] / (ef[1] * ef[2])
    # same fit without subtracting accidentals, to show their effect
    p0f, c0f = so.curve_fit(W, thf, Rraw, p0=pf, sigma=dR, absolute_sigma=True)

    # theory, finite size
    Q2, Q4 = Qk(2, HALF_ANGLE), Qk(4, HALF_ANGLE)
    eps_point = W_leg(180, A22, A44) / W_leg(90, A22, A44) - 1
    Wth = lambda x: W_leg(x, A22 * Q2 ** 2, A44 * Q4 ** 2) / W_leg(90, A22 * Q2 ** 2, A44 * Q4 ** 2)
    eps_th = Wth(180) - 1
    pt, ct = so.curve_fit(lambda x, C: C * Wth(x), thf, R, p0=[1.2], sigma=dR, absolute_sigma=True)
    chit = np.sum(((R - pt[0] * Wth(thf)) / dR) ** 2)
    iso = np.sum(R / dR ** 2) / np.sum(1 / dR ** 2)
    chii = np.sum(((R - iso) / dR) ** 2)

    sym = {}
    for a, b in ((90, 270), (150, 210), (120, 240), (130, 230)):
        ia, ib = th == a, th == b
        sym[f"{a}_{b}"] = float((Rraw[ia][0] - Rraw[ib][0]) / np.hypot(dR[ia][0], dR[ib][0]))

    trip = load_csv("triple_gamma.csv")

    out = dict(
        accidentals=dict(tau_ns=tau * 1e9, tau_err_ns=dtau * 1e9, R2_sca=R2, R3_sca=R3,
                         R_acc=Racc, R_acc_err=dRacc, fraction_of_rate=Racc / Rraw.mean()),
        direct=dict(eps=eps_dir, eps_err=deps_dir),
        free=dict(C=pf[0], C_err=ef[0], a2=pf[1], a2_err=ef[1], a4=pf[2], a4_err=ef[2],
                  corr_a2_a4=rho, eps=eps, eps_err=deps, chi2=chif, dof=len(R) - 3,
                  chi2r=chif / (len(R) - 3), eps_without_accidental_subtraction=p0f[1] + p0f[2]),
        theory=dict(half_angle_deg=HALF_ANGLE, Q2=Q2, Q4=Q4, eps_point=eps_point, eps_finite=eps_th,
                    C=pt[0], C_err=np.sqrt(ct[0, 0]), chi2=chit, dof=len(R) - 1, chi2r=chit / (len(R) - 1)),
        isotropic=dict(R=iso, chi2=chii, dof=len(R) - 1, chi2r=chii / (len(R) - 1)),
        sigma_above_zero=eps / deps, sigma_below_theory=(eps_th - eps) / deps,
        symmetry_sigma=sym,
        triple=[dict(theta_det3=int(a), theta_det1=int(b), time_s=int(c), counts=int(d), note=str(e))
                for a, b, c, d, e in zip(trip["theta_det3_deg"], trip["theta_det1_deg"], trip["time_s"],
                                         trip["counts"], trip["note"])])
    with open(f"{RES}/co60_angular.json", "w") as f:
        json.dump(out, f, indent=2, default=float)
    print(json.dumps(out, indent=1, default=lambda v: round(float(v), 4)))

    # ---- folded figure with absolute rates (not used in the paper) ----
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.errorbar(thf[th <= 180], R[th <= 180], dR[th <= 180], fmt="o", ms=5, capsize=2, color="C0",
                label=r"Measured, $\theta \leq 180^\circ$")
    ax.errorbar(thf[th > 180], R[th > 180], dR[th > 180], fmt="s", ms=5, capsize=2, color="C1", mfc="white",
                label=r"Measured, $\theta > 180^\circ$ (folded)")
    x = np.linspace(85, 185, 400)
    ax.plot(x, W(x, *pf), "-", color="C3", label=r"Fit, $a_2$, $a_4$ free")
    ax.plot(x, pt[0] * Wth(x), "--", color="k", label=r"Theory $4\to2\to0$ (finite size)")
    ax.set_title(r"Angular correlation of the $^{60}$Co cascade (accidentals subtracted)")
    ax.set_xlabel(r"Angle between detectors $\theta$ [deg]")
    ax.set_ylabel(r"Coincidence rate [s$^{-1}$]")
    ax.set_xlim(85, 185); ax.legend(fontsize=9, loc="upper left")
    savefig(fig, "co60_angular")

    fig_paper(pf, pt, Wth, th, R, dR)


def fig_paper(pf, pt, Wth, thC, Rc, dRC):
    """Fig. 3: (a) 22Na scan / fitted peak rate with the Gaussian fit, (b) 60Co W = R/A."""
    plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10", "DejaVu Serif"],
                         "mathtext.fontset": "cm", "font.size": 10, "axes.unicode_minus": False,
                         "axes.formatter.use_mathtext": True, "axes.grid": False,
                         "axes.labelsize": 10, "xtick.labelsize": 10, "ytick.labelsize": 10})
    na = load_csv("na22_angular.csv"); na = na[np.argsort(na["theta_deg"])]
    bg = load_csv("na22_background.csv")
    Rbg = float(bg["counts"] / bg["time_s"])
    thN = na["theta_deg"].astype(float)
    RN = na["counts"] / na["time_s"]; dRN = np.sqrt(na["counts"]) / na["time_s"]
    g = json.load(open(f"{RES}/coincidence_timing.json"))["na22_angular"]["gauss"]
    gauss = lambda x: g["A"] * np.exp(-(x - g["mu"]) ** 2 / (2 * g["sigma"] ** 2)) + Rbg
    Rmax = gauss(g["mu"])
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.8), gridspec_kw=dict(wspace=0.28))
    ax1.errorbar(thN, RN / Rmax, xerr=1.0, yerr=dRN / Rmax, fmt="o", ms=4, color="k", mfc="white",
                 capsize=2, label="measured")
    xx = np.linspace(140, 220, 400)
    ax1.plot(xx, gauss(xx) / Rmax, "r-", lw=1.2, label="Gaussian fit")
    ax1.axhline(Rbg / Rmax, color="0.5", ls=":", lw=0.9, label="background")
    ax1.set(xlabel=r"$\theta$ [deg]", ylabel=r"$R(\theta)/R_{\max}$", xlim=(140, 220))
    ax1.legend(fontsize=7.5, frameon=False, loc="upper left")
    ax1.text(0.97, 0.93, "(a) $^{22}$Na", transform=ax1.transAxes, ha="right", va="top")
    A0 = pf[0]
    thf = np.where(thC > 180, 360 - thC, thC)
    ax2.errorbar(thC, Rc / A0, yerr=dRC / A0, fmt="s", ms=4, color="k", mfc="white", capsize=2, label="measured")
    xx = np.linspace(90, 270, 400)      # W depends only on cos^2 and cos^4: one fit covers 90-270 deg
    ax2.plot(xx, W(xx, *pf) / A0, "r-", lw=1.2, label=r"fit $1+a_2\cos^2\theta+a_4\cos^4\theta$")
    ax2.plot(xx, pt[0] * Wth(xx) / A0, "b--", lw=1.2, label=r"theory $4\to2\to0$ (finite size)")
    ax2.set(xlabel=r"$\theta$ [deg]", ylabel=r"$W(\theta)=R(\theta)/A$", xlim=(80, 280),
            xticks=[90, 135, 180, 225, 270])
    ax2.set_ylim(1.13 / A0, 1.50 / A0)
    ax2.legend(fontsize=7.5, frameon=False, loc="upper left")
    ax2.text(0.97, 0.06, "(b) $^{60}$Co", transform=ax2.transAxes, ha="right")
    savefig(fig, "angular")
    plt.rcdefaults()


if __name__ == "__main__":
    main()
