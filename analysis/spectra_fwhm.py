"""Photopeak positions and widths measured directly from the MCA spectra,
without fitting any line shape (no Gaussian, no Lorentzian).

For every photopeak (or the overlapping 60Co doublet):
1. Locate the peak(s) in the rebinned spectrum with scipy.signal.find_peaks
   (prominence threshold, to reject statistical fluctuations).
2. Local background: walk outward from the peak(s) on a lightly smoothed copy of the
   spectrum until it stops falling and is below 60% of the peak top (the local minimum
   on each side). The background is
   the straight line through the mean counts of 3 bins around these two minima. One
   common line is used under the two 60Co lines.
3. Net spectrum = measured counts - background.
   Peak height H = highest net bin. FWHM = distance between the two points where the
   net spectrum crosses H/2, found by linear interpolation between neighbouring bins.
   This is the physical FWHM (half of the net height above the continuum). It is NOT the
   width returned by scipy.signal.peak_widths(rel_height=0.5), which is measured at half
   the *prominence*, i.e. relative to the higher of the two surrounding minima instead of
   the background under the peak; that width is stored for comparison only.
   If the net spectrum does not fall below H/2 between the two 60Co lines, the lines are
   "not resolved": no FWHM is given, and the centroid range (step 4) ends at the valley
   (the lowest net bin between the two lines) instead of the half-maximum point.
4. Centroid = count-weighted mean channel of the background-subtracted counts in the
   raw (not rebinned) channels between the two half-maximum points.
5. Uncertainties: Poisson. Every channel is resampled from a Poisson distribution with
   mean equal to the measured counts and steps 1-4 (and the calibration) are repeated
   N_MC times; the quoted error is the standard deviation of the replicas. This includes
   the fluctuation of the background estimate. The centroid error is cross-checked with
   the analytic formula sigma_c^2 = sum[(x - c)^2 y] / N_net^2.
6. Two-point calibration E = a*ch + b from the 511 and 1274.537 keV 22Na centroids; the
   calibrated 60Co energies and all FWHM in keV carry the propagated errors of a and b.

The raw .mca files in data/spectra are only read, never modified.
Output: results/spectra_fwhm.json
"""
import json
import warnings
import numpy as np
from scipy.signal import find_peaks, peak_widths
from common import *

warnings.filterwarnings("ignore", message="some peaks have")  # peak_widths in Poisson replicas

E_NA = (511.0, 1274.537)        # keV, 22Na lines used for the calibration
E_CO = (1173.228, 1332.492)     # keV, 60Co lines (test of the calibration)
N_MC = 2000                     # Poisson replicas
SEED = 12345
SMOOTH = 5                      # bins, moving average used only to find the background minima
EDGE_FRAC = 0.6                 # the background minimum must lie below this fraction of the peak top
# search windows in channels: (lo, hi, channels per bin, number of peaks, prominence threshold)
# Bin widths: the peak height is the highest bin, so with too few counts per bin it is
# biased upward by noise and the FWHM comes out too small. The 22Na spectra have few
# counts, so their lines use 32 (511 keV) and 64 (1274.5 keV) channels per bin; with these
# the FWHM no longer changes beyond its error between 24 and 48 channels per bin
# (see validate_spectra.py). The 60Co spectra have ~10x more counts and use 16.
SEARCH = {
    ("DET2", "Na22"): [(1400, 2400, 32, 1, 0.3), (3700, 5300, 64, 1, 0.3)],
    ("DET3", "Na22"): [(2400, 3500, 32, 1, 0.3), (6200, 7800, 64, 1, 0.3)],
    ("DET2", "Co60"): [(3600, 5100, 16, 2, 0.1)],
    ("DET3", "Co60"): [(6000, 7800, 16, 2, 0.1)],
}


def smooth(y, n=SMOOTH):
    return np.convolve(y, np.ones(n) / n, mode="same")


def local_min(ys, i, step):
    """Walk from bin i in direction step (+1/-1) on the smoothed spectrum until it stops falling."""
    s = smooth(ys)
    j = max(range(max(i - 3, 0), min(i + 4, len(s))), key=lambda k: s[k])   # top of the smoothed peak
    top = s[j]
    # keep walking while the spectrum still falls, or while it is still above 60% of the
    # peak top (small dips on the flat top of a peak are not the edge of the peak)
    while 0 < j + step < len(s) - 1 and (s[j + step] <= s[j] or s[j] > EDGE_FRAC * top):
        j += step
    return j


def crossing(xb, net, i, half, step, stop=None):
    """First position where net falls below half, walking from bin i in direction step.
    Returns None if the net counts start rising again (a valley above half) before that,
    or if the stop bin (the other peak of a doublet) is reached."""
    j = i
    while True:
        k = j + step
        if k < 0 or k >= len(net) or (stop is not None and k == stop):
            return None
        if net[k] < half:
            # linear interpolation between bins j and k
            return xb[j] + (half - net[j]) * (xb[k] - xb[j]) / (net[k] - net[j])
        j = k


def analyse_window(y, lo, hi, nb, n, prom_frac, peaks_idx=None):
    """Measure the n photopeaks in channel window [lo, hi). Returns a list of dicts.
    peaks_idx: bin indices of the maxima (found once on the measured spectrum and kept
    fixed in the Poisson replicas, so that every replica measures the same lines)."""
    x = np.arange(len(y), dtype=float)
    xb_all, yb_all = rebin(x, y, nb)
    w = (xb_all >= lo) & (xb_all < hi)
    off = np.argmax(w)
    xb, yb = xb_all, yb_all
    if peaks_idx is None:
        ys = yb[w]
        pk, props = find_peaks(ys, prominence=prom_frac * ys.max())
        if len(pk) < n:
            raise RuntimeError(f"found {len(pk)} peaks in {lo}-{hi}, expected {n}")
        best = sorted(np.argsort(props["prominences"])[::-1][:n], key=lambda k: pk[k])
        peaks_idx = [off + pk[k] for k in best]
    # local background under the peak(s)
    iL = local_min(yb, peaks_idx[0], -1)
    iR = local_min(yb, peaks_idx[-1], +1)
    yL, yR = yb[iL - 1:iL + 2].mean(), yb[iR - 1:iR + 2].mean()
    xL, xR = xb[iL], xb[iR]
    bg = lambda xx: yL + (yR - yL) * (xx - xL) / (xR - xL)          # counts per bin
    net = yb - bg(xb)
    out = []
    for m, i in enumerate(peaks_idx):
        # highest net bin near the found maximum (+-2 bins, the maximum can move in a replica)
        seg = range(max(i - 2, 0), min(i + 3, len(net)))
        i = max(seg, key=lambda k: net[k])
        H = net[i]
        left_stop = peaks_idx[m - 1] if m > 0 else None
        right_stop = peaks_idx[m + 1] if m < len(peaks_idx) - 1 else None
        xl = crossing(xb, net, i, H / 2, -1, left_stop)
        xr = crossing(xb, net, i, H / 2, +1, right_stop)
        r = dict(peak_bin_channel=xb[i], H=H / nb, bg_left=(xL, yL / nb), bg_right=(xR, yR / nb),
                 nb=nb, resolved=(xl is not None and xr is not None))
        # SciPy width at half prominence on the gross spectrum in the search window, at the
        # maximum found by find_peaks, for comparison only
        wp, hp, lp, rp = peak_widths(yb[w], [peaks_idx[m] - off], rel_height=0.5)
        r["halfprom_width_ch"] = wp[0] * (xb[1] - xb[0])
        # centroid range: between the two half-maximum points. For a line that is not
        # resolved from its neighbour, the inner limit is the valley (lowest net bin between
        # the two lines); its FWHM is then not given.
        if not r["resolved"]:
            if xl is None and left_stop is not None:
                xl = xb[left_stop + np.argmin(net[left_stop:i + 1])]
            if xr is None and right_stop is not None:
                xr = xb[i + np.argmin(net[i:right_stop + 1])]
        if xl is not None and xr is not None:
            sel = (x >= xl) & (x <= xr)
            nc = y[sel] - bg(x[sel]) / nb                                 # net counts per channel
            N = nc.sum()
            c = np.sum(x[sel] * nc) / N
            r.update(left_ch=xl, right_ch=xr, channel=c, net_counts=N, gross_counts=y[sel].sum(),
                     channel_err_analytic=np.sqrt(np.sum((x[sel] - c) ** 2 * y[sel])) / N)
            if r["resolved"]:
                r["fwhm_ch"] = xr - xl
        out.append(r)
    return out, peaks_idx


def measure_all(spectra, fixed=None):
    """Run the whole measurement (peaks + calibration) on a dict of spectra."""
    res, idx = {}, {}
    for (det, src), y in spectra.items():
        lines = []
        for k, win in enumerate(SEARCH[(det, src)]):
            pi = None if fixed is None else fixed[(det, src, k)]
            r, pi = analyse_window(y, *win, peaks_idx=pi)
            idx[(det, src, k)] = pi
            lines += r
        res[(det, src)] = lines
    cal = {}
    for det in ("DET2", "DET3"):
        n1, n2 = res[(det, "Na22")]
        a = (E_NA[1] - E_NA[0]) / (n2["channel"] - n1["channel"])
        b = E_NA[0] - a * n1["channel"]
        cal[det] = (a, b)
        for src in ("Na22", "Co60"):
            for r in res[(det, src)]:
                if "channel" in r:
                    r["E"] = a * r["channel"] + b
                if r["resolved"]:
                    r["FWHM_keV"] = a * r["fwhm_ch"]
                r["halfprom_width_keV"] = a * r["halfprom_width_ch"]
    return res, cal, idx


def main(verbose=True):
    spectra, real = {}, {}
    for det in ("DET2", "DET3"):
        for src in ("Na22", "Co60"):
            y, t = load_mca(f"{DATA}/spectra/{det}_{src}.mca")
            spectra[(det, src)], real[(det, src)] = y, t
    res, cal, idx = measure_all(spectra)

    # Poisson replicas: resample every channel, repeat the full measurement and calibration
    rng = np.random.default_rng(SEED)
    keys = ["channel", "fwhm_ch", "E", "FWHM_keV"]
    reps = {(k, i, q): [] for k in res for i in range(len(res[k])) for q in keys}
    reps_cal = {(d, q): [] for d in cal for q in "ab"}
    for _ in range(N_MC):
        sim = {k: rng.poisson(y).astype(float) for k, y in spectra.items()}
        try:
            r2, c2, _ = measure_all(sim, fixed=idx)
        except Exception:
            continue
        for k in res:
            for i, L in enumerate(res[k]):
                for q in keys:
                    if q in L and q in r2[k][i]:
                        reps[(k, i, q)].append(r2[k][i][q])
        for d in c2:
            reps_cal[(d, "a")].append(c2[d][0]); reps_cal[(d, "b")].append(c2[d][1])

    out = {}
    for det in ("DET2", "DET3"):
        a, b = cal[det]
        A = np.array(reps_cal[(det, "a")]); B = np.array(reps_cal[(det, "b")])
        d = dict(a=a, a_err=A.std(ddof=1), b=b, b_err=B.std(ddof=1),
                 cov_ab=np.cov(A, B)[0, 1], n_replicas=len(A), lines=[])
        for src, El in (("Na22", E_NA), ("Co60", E_CO)):
            for i, (L, e) in enumerate(zip(res[(det, src)], El)):
                row = dict(source=src, E_lit=e, resolved=L["resolved"], rebin_channels=L["nb"],
                           peak_height_counts_per_channel=L["H"],
                           background_left=L["bg_left"], background_right=L["bg_right"],
                           halfprom_width_keV=L["halfprom_width_keV"])
                s = {q: np.std(reps[((det, src), i, q)], ddof=1) for q in keys if q in L}
                if "channel" in L:
                    row.update(channel=L["channel"], channel_err=s["channel"],
                               channel_err_analytic=L["channel_err_analytic"],
                               left_ch=L["left_ch"], right_ch=L["right_ch"],
                               net_counts=L["net_counts"], gross_counts=L["gross_counts"],
                               E=L["E"], E_err=(s["E"] if src == "Co60" else 0.0),
                               n_replicas=len(reps[((det, src), i, "E")]))
                if L["resolved"]:
                    row.update(fwhm_ch=L["fwhm_ch"], fwhm_ch_err=s["fwhm_ch"],
                               FWHM_keV=L["FWHM_keV"], FWHM_keV_err=s["FWHM_keV"],
                               resolution_pct=100 * L["FWHM_keV"] / e,
                               resolution_pct_err=100 * s["FWHM_keV"] / e)
                d["lines"].append(row)
        out[det] = d
    out["method"] = dict(N_MC=N_MC, seed=SEED, smoothing_bins_for_background=SMOOTH,
                         note="direct FWHM at half the net height above a local linear background; "
                              "no line-shape fit")
    with open(f"{RES}/spectra_fwhm.json", "w") as f:
        json.dump(out, f, indent=2, default=float)
    if verbose:
        for det in ("DET2", "DET3"):
            c = out[det]
            print(f"{det}: a = {c['a']:.5f} +- {c['a_err']:.5f} keV/ch, b = {c['b']:.1f} +- {c['b_err']:.1f} keV")
            for L in c["lines"]:
                txt = (f"   {L['source']} {L['E_lit']:8.1f}: ch = {L['channel']:7.1f} +- {L['channel_err']:.2f} "
                       f"(analytic {L['channel_err_analytic']:.2f})  E = {L['E']:7.1f} +- {L['E_err']:.1f}  ")
                if L["resolved"]:
                    txt += (f"FWHM = {L['FWHM_keV']:5.1f} +- {L['FWHM_keV_err']:.1f} keV "
                            f"({L['resolution_pct']:.1f} +- {L['resolution_pct_err']:.1f}%)  ")
                else:
                    txt += "not resolved at half maximum (no FWHM; centroid limited by the valley)  "
                print(txt + f"[half-prominence width {L['halfprom_width_keV']:.1f} keV]")
    store = dict(spectra=spectra, real=real, res=res, cal=cal)
    return out, store


if __name__ == "__main__":
    main()
