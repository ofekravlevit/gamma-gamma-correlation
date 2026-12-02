"""Part 1 (revised): photopeaks located with scipy.signal.find_peaks and widths
measured directly as FWHM (scipy.signal.peak_widths at half prominence), without
assuming a Gaussian line shape.

* Spectra are rebinned (16 channels; 64 for the weak 1274.5 keV line) and converted to a rate density
  [counts s^-1 keV^-1] after calibration, so that areas under the curves are rates.
* A peak is accepted if its prominence exceeds a fixed fraction of the highest bin in
  its search window (this threshold rejects statistical fluctuations); the two
  overlapping Co-60 lines are taken as the two most prominent peaks of one window.
* Peak position: count-weighted centroid of the bins above half prominence.
  Statistical uncertainty: (FWHM/2.355)/sqrt(N), N = counts in those bins.
* Linear calibration E = a*ch + b from the two Na-22 lines; Co-60 lines test it.
"""
import json
import numpy as np
from scipy.signal import find_peaks, peak_widths
from common import *

E_NA = (511.0, 1274.537)
E_CO = (1173.228, 1332.492)
# channel windows: (lo, hi, channels per bin, number of peaks, prominence threshold)
SEARCH = {
    ("DET2", "Na22"): [(1400, 2400, 16, 1, 0.3), (3700, 5300, 64, 1, 0.3)],
    ("DET3", "Na22"): [(2400, 3500, 16, 1, 0.3), (6200, 7800, 64, 1, 0.3)],
    ("DET2", "Co60"): [(3600, 5100, 16, 2, 0.1)],
    ("DET3", "Co60"): [(6000, 7800, 16, 2, 0.1)],
}


def measure(x, y, xs, ys, i, nb):
    """FWHM at half prominence and centroid of the peak at rebinned index i."""
    w, h, l, r = peak_widths(ys, [i], rel_height=0.5)
    step = xs[1] - xs[0]
    left_ch, right_ch = xs[0] + l[0] * step, xs[0] + r[0] * step
    sel = (x >= left_ch) & (x <= right_ch)
    N = y[sel].sum()
    fwhm_ch = w[0] * step
    return dict(channel=np.sum(x[sel] * y[sel]) / N,
                channel_err=fwhm_ch / FWHM_PER_SIGMA / np.sqrt(N),
                fwhm_ch=fwhm_ch, counts=N, left_ch=left_ch, right_ch=right_ch,
                half_level=h[0] / nb)


def find_lines(y, lo, hi, nb, n, prom_frac):
    """The n most prominent peaks between channels lo and hi, sorted by position."""
    x = np.arange(len(y), dtype=float)
    xb, yb = rebin(x, y, nb)
    m = (xb >= lo) & (xb < hi)
    xs, ys = xb[m], yb[m]
    pk, props = find_peaks(ys, prominence=prom_frac * ys.max())
    if len(pk) < n:
        raise RuntimeError(f"found {len(pk)} peaks in {lo}-{hi}, expected {n}")
    best = sorted(np.argsort(props["prominences"])[::-1][:n], key=lambda k: pk[k])
    out = []
    for k in best:
        r = measure(x, y, xs, ys, pk[k], nb)
        r["prominence_frac"] = props["prominences"][k] / ys.max()
        out.append(r)
    return out


def main():
    setup_style()
    out, store = {}, {}
    for det in ("DET2", "DET3"):
        res = {}
        for src in ("Na22", "Co60"):
            y, real = load_mca(f"{DATA}/spectra/{det}_{src}.mca")
            store[(det, src)] = (y, real)
            res[src] = [r for w in SEARCH[(det, src)] for r in find_lines(y, *w)]
        n1, n2 = res["Na22"]
        a = (E_NA[1] - E_NA[0]) / (n2["channel"] - n1["channel"])
        b = E_NA[0] - a * n1["channel"]
        da = a * np.hypot(n1["channel_err"], n2["channel_err"]) / (n2["channel"] - n1["channel"])
        db = np.hypot(n1["channel_err"] * a, n1["channel"] * da)
        lines = []
        for src, El in (("Na22", E_NA), ("Co60", E_CO)):
            for r, e in zip(res[src], El):
                E = a * r["channel"] + b
                # uncertainty of a calibrated energy (calibration points are correlated; use
                # simple linear interpolation error between the two Na lines)
                t = (r["channel"] - n1["channel"]) / (n2["channel"] - n1["channel"])
                dE = np.sqrt((a * r["channel_err"]) ** 2 + ((1 - t) * a * n1["channel_err"]) ** 2
                             + (t * a * n2["channel_err"]) ** 2) if src == "Co60" else 0.0
                lines.append(dict(source=src, E_lit=e, channel=r["channel"], channel_err=r["channel_err"],
                                  E=E, E_err=dE, FWHM_keV=a * r["fwhm_ch"],
                                  resolution_pct=100 * a * r["fwhm_ch"] / e,
                                  prominence_frac=r["prominence_frac"]))
        out[det] = dict(a=a, a_err=da, b=b, b_err=db, lines=lines)
        store[(det, "cal")] = (a, b, res)
    with open(f"{RES}/spectra_fwhm.json", "w") as f:
        json.dump(out, f, indent=2, default=float)
    for d, c in out.items():
        print(f"{d}: a={c['a']:.5f}+-{c['a_err']:.5f} b={c['b']:.1f}+-{c['b_err']:.1f}")
        for L in c["lines"]:
            print(f"   {L['source']} {L['E_lit']:8.1f}: E={L['E']:7.1f}+-{L['E_err']:.1f}  FWHM={L['FWHM_keV']:5.1f} keV ({L['resolution_pct']:.1f}%) prom={L['prominence_frac']:.2f}")
    return out, store


if __name__ == "__main__":
    main()
