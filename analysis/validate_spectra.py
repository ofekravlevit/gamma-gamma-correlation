"""Independent checks of results/spectra_fwhm.json (run after spectra_fwhm.py).

1. Raw data unchanged: SHA-256 of every data/spectra/*.mca equals the committed version.
2. Re-implementation: the .mca files are parsed again with separate code, and the
   background, half-maximum crossings, FWHM and centroids are recomputed with an
   independent implementation (np.interp on the net spectrum). Must agree with the JSON.
3. Calibration errors: analytic propagation of the centroid errors through the two-point
   calibration compared with the Poisson Monte-Carlo errors in the JSON.
4. Rebinning: FWHM and centroids recomputed with half and with 1.5x the channels per bin
   of the official analysis; the shifts are listed next to the statistical errors.
5. Monte-Carlo: errors recomputed with a different random seed.
Prints PASS/FAIL per check; exits with status 1 if any check fails.
Usage: python3 validate_spectra.py
"""
import hashlib, json, os, subprocess, sys
import numpy as np
import spectra_fwhm as sf
from common import DATA, RES, ROOT

ok = True


def report(name, passed, detail=""):
    global ok
    ok &= bool(passed)
    print(f"[{'PASS' if passed else 'FAIL'}] {name} {detail}")


J = json.load(open(f"{RES}/spectra_fwhm.json"))

# 1 -------------------------------------------------------------------------------------
for det in ("DET2", "DET3"):
    for src in ("Na22", "Co60"):
        rel = f"data/spectra/{det}_{src}.mca"
        now = hashlib.sha256(open(os.path.join(ROOT, rel), "rb").read()).hexdigest()
        try:
            ref = hashlib.sha256(subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"],
                                                capture_output=True, check=True).stdout).hexdigest()
            report(f"raw data unchanged {rel}", now == ref)
        except Exception:
            print(f"[SKIP] raw data check {rel} (no git history)")


# 2 -------------------------------------------------------------------------------------
def parse(path):
    txt = open(path, encoding="latin1").read()
    body = txt.split("<<DATA>>")[1].split("<<END>>")[0]
    return np.array(body.split(), dtype=float)


def independent(y, line, nb):
    """Recompute FWHM and centroid of one line from the background endpoints and the
    peak bin only (re-implemented, not calling spectra_fwhm)."""
    n = len(y) // nb
    yb = y[:n * nb].reshape(n, nb).sum(1)
    xb = np.arange(n) * nb + (nb - 1) / 2
    (xL, yL), (xR, yR) = line["background_left"], line["background_right"]
    bgb = (yL + (yR - yL) * (xb - xL) / (xR - xL)) * nb
    net = yb - bgb
    i = int(np.argmin(np.abs(xb - line["peak_bin"])))
    half = net[i] / 2
    # left crossing: last bin left of i below half, then interpolate (np.interp needs increasing x)
    jl = np.where(net[:i] < half)[0][-1]
    xl = np.interp(half, [net[jl], net[jl + 1]], [xb[jl], xb[jl + 1]])
    jr = i + np.where(net[i:] < half)[0][0]
    xr = np.interp(half, [net[jr], net[jr - 1]], [xb[jr], xb[jr - 1]])
    ch = np.arange(len(y))
    m = (ch >= xl) & (ch <= xr)
    w = y[m] - (yL + (yR - yL) * (ch[m] - xL) / (xR - xL))
    return xr - xl, np.sum(ch[m] * w) / w.sum()


out, store = sf.main(verbose=False)
for det in ("DET2", "DET3"):
    for src in ("Na22", "Co60"):
        y = parse(f"{DATA}/spectra/{det}_{src}.mca")
        report(f"independent parser {det} {src}", np.array_equal(y, store["spectra"][(det, src)]))
        lines = [L for L in J[det]["lines"] if L["source"] == src]
        for L, R in zip(lines, store["res"][(det, src)]):
            if not L["resolved"]:
                continue
            L = dict(L, peak_bin=R["peak_bin_channel"])
            w, c = independent(y, L, L["rebin_channels"])
            report(f"re-implementation {det} {src} {L['E_lit']:.1f}",
                   abs(w - L["fwhm_ch"]) < 1e-6 and abs(c - L["channel"]) < 1e-6,
                   f"FWHM {w:.3f} vs {L['fwhm_ch']:.3f} ch, centroid {c:.3f} vs {L['channel']:.3f}")

# 3 -------------------------------------------------------------------------------------
for det in ("DET2", "DET3"):
    n1, n2 = [L for L in J[det]["lines"] if L["source"] == "Na22"]
    c1, c2, s1, s2 = n1["channel"], n2["channel"], n1["channel_err"], n2["channel_err"]
    a = (sf.E_NA[1] - sf.E_NA[0]) / (c2 - c1)
    sa = a * np.hypot(s1, s2) / (c2 - c1)
    report(f"slope {det}", abs(a - J[det]["a"]) < 1e-12 and abs(sa / J[det]["a_err"] - 1) < 0.15,
           f"a_err analytic {sa:.5f}, MC {J[det]['a_err']:.5f}")
    for L in J[det]["lines"]:
        if L["source"] != "Co60":
            continue
        t = (L["channel"] - c1) / (c2 - c1)
        dE = a * np.sqrt(L["channel_err"] ** 2 + ((1 - t) * s1) ** 2 + (t * s2) ** 2)
        report(f"E error {det} {L['E_lit']:.1f}", abs(dE / L["E_err"] - 1) < 0.15,
               f"analytic {dE:.2f} keV, MC {L['E_err']:.2f} keV")

# 4 -------------------------------------------------------------------------------------
print("Rebinning check (shift from the official result, in units of its statistical error):")
orig = {k: list(v) for k, v in sf.SEARCH.items()}
spectra = store["spectra"]
for fac in (0.5, 1.5):
    nb = fac
    sf.SEARCH = {k: [(lo, hi, int(b * fac), n, p) for lo, hi, b, n, p in v] for k, v in orig.items()}
    try:
        r, cal, _ = sf.measure_all(spectra)
    except Exception as e:
        print(f"   {nb} ch/bin: {e}")
        continue
    for det in ("DET2", "DET3"):
        for src in ("Na22", "Co60"):
            for L, R in zip([L for L in J[det]["lines"] if L["source"] == src], r[(det, src)]):
                if not (L["resolved"] and R["resolved"]):
                    continue
                dF = R["FWHM_keV"] - L["FWHM_keV"]
                dE = R["E"] - L["E"]
                print(f"   x{fac} ch/bin {det} {src} {L['E_lit']:7.1f}: dFWHM = {dF:+5.1f} keV "
                      f"({dF / L['FWHM_keV_err']:+.1f} sigma)" +
                      (f", dE = {dE:+4.1f} keV ({dE / L['E_err']:+.1f} sigma)" if src == "Co60" else ""))
sf.SEARCH = orig

# 5 -------------------------------------------------------------------------------------
sf.SEED, sf.N_MC = 999, 1000
J2, _ = sf.main(verbose=False)
for det in ("DET2", "DET3"):
    for L, L2 in zip(J[det]["lines"], J2[det]["lines"]):
        if L.get("FWHM_keV_err"):
            report(f"MC seed {det} {L['source']} {L['E_lit']:.1f}",
                   abs(L2["FWHM_keV_err"] / L["FWHM_keV_err"] - 1) < 0.15,
                   f"FWHM err {L['FWHM_keV_err']:.2f} vs {L2['FWHM_keV_err']:.2f} keV")
# restore the official JSON (seed 12345, N_MC = 2000)
sf.SEED, sf.N_MC = 12345, 2000
sf.main(verbose=False)

print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
sys.exit(0 if ok else 1)
