# Directional Correlation of the Gamma Ray Cascade of ⁶⁰Co Measured with NaI(Tl) Detectors — data and analysis

Data and analysis scripts for the paper *Directional Correlation of the Gamma Ray Cascade of ⁶⁰Co Measured with NaI(Tl) Detectors*
(A. Verbitzky Atencio, O. Rav Levit, S. P. Gandelman; Tel Aviv University, Physics Lab C).
We measured the γ–γ directional correlation of the 1173/1332 keV cascade of ⁶⁰Ni with two NaI(Tl) detectors in coincidence, after calibrating the energy scale, the coincidence timing and the 180° position with a ²²Na source.
The anisotropy is ε = W(180°)/W(90°) − 1 = 0.080 ± 0.026, 3.1σ above zero and 2.5σ below the finite-size theory value 0.144 for 4 → 2 → 0.
Every number and figure in the paper's results is produced by the scripts below. The raw data in `data/` are only read, never modified.

## How to run it

```bash
pip install -r requirements.txt
cd analysis
python3 na22_decay_scheme.py
python3 co60_decay_scheme.py
python3 coincidence_timing.py
python3 make_figures.py
python3 validate_spectra.py
python3 co60_angular.py
python3 combined_spectrum.py
```

Each script can also be run on its own from the `analysis/` folder; `co60_angular.py` and `make_figures.py` need the output of `coincidence_timing.py`.
Results are written as JSON to `results/` and figures as PDF and PNG to `figures/`.

## Analysis choices

* **Photopeaks without a line-shape fit.** `spectra_fwhm.py` measures every photopeak directly: a straight-line background between the minima on both sides of the peak is subtracted, the FWHM is the width at half of the net peak height (linear interpolation between bins), and the position is the count-weighted centroid between the two half-maximum points. Errors come from 2000 Poisson replicas of each spectrum and are propagated through the two-point ²²Na calibration. SciPy's half-prominence width is kept only for comparison. The ⁶⁰Co lines of DET2 are not resolved at half maximum, so no FWHM or energy is given for them. `validate_spectra.py` checks these results independently.
* **Fig. 2** (`spectra_2x2.pdf`) shows the measured background, FWHM bars and centroids, not fitted curves.
* **²²Na angular scan:** fitted with a Gaussian (θ₀ = 178.94° ± 0.30°, FWHM = 23.7° ± 0.4°, χ²_red = 2.56), with the background fixed at the no-source value and the 1° angle-reading uncertainty included.
* **Resolving time:** τ = 95 ± 8 ns, half the 190 ns width of the delay-curve plateau (0.1 µs per dial unit).
* **⁶⁰Co angular correlation:** the accidental rate R_acc = 2τR₂R₃ = 0.029 s⁻¹ (SCA singles rates) is subtracted, and the 4 → 2 → 0 theory includes the finite-size factors Q₂ = 0.937, Q₄ = 0.799 (ε_th = 0.144). Result: ε = 0.080 ± 0.026. `co60_angular.py` also makes Fig. 3 (`angular.pdf`).
* **Figures 1 and 4:** `na22_decay_scheme.py` and `co60_decay_scheme.py` draw the decay schemes; `triple_setup.png` (triple-coincidence setup) is a drawing.

## Repository structure

| Path | Description | Inputs → outputs |
|---|---|---|
| `analysis/common.py` | Shared helpers: reading `.mca` and `.csv` files, plot style, rebinning, flat-top model of the delay curve. No photopeak line-shape model. | — |
| `analysis/spectra_fwhm.py` | Energy calibration and detector comparison, measured directly from the spectra **without fitting any line shape** (see *Photopeak analysis* below). | `data/spectra/*.mca` → `results/spectra_fwhm.json` (calibration a, b with errors; per line: centroid, FWHM, net counts, background points, Poisson errors, SciPy half-prominence width for comparison) |
| `analysis/validate_spectra.py` | Independent checks of the spectrum results: raw data unchanged (SHA-256 vs. git), re-implementation of FWHM and centroid, analytic vs. Monte-Carlo calibration errors, rebinning and random-seed stability. Prints PASS/FAIL. | `data/spectra/*.mca`, `results/spectra_fwhm.json` → printout |
| `analysis/coincidence_timing.py` | Delay curves of the coincidence circuit; resolving time τ = half the width of the DET2–DET3 plateau (1.9 dial units × 0.1 µs, so τ = 95 ± 8 ns); Gaussian fit of the ²²Na angular scan (background fixed at the no-source value, 1° angle-reading uncertainty included). | `data/measurements/delay_*.csv`, `na22_angular.csv`, `na22_background.csv`, `singles_rates.csv` → `results/coincidence_timing.json`, `figures/delay_curves.*`, `figures/na22_angular.*` |
| `analysis/make_figures.py` | **Fig. 2**: `figures/spectra_2x2.pdf`, calibrated spectra (1/N dN/dE) of DET2 and DET3 for ²²Na and ⁶⁰Co with the measured background (dashed), FWHM (red bar) and centroid (red line) of each photopeak — no fitted curves. Also the spectra as a rate density (`figures/spectra.pdf`, pgfplots coordinates in `spectra_pgf.json`) and a single-panel ²²Na scan with its Gaussian fit. | `data/spectra/*.mca`, `results/coincidence_timing.json` → `figures/spectra_2x2.*`, `figures/spectra.*`, `figures/na22_angular.*` |
| `analysis/co60_angular.py` | ⁶⁰Co angular correlation: accidentals R_acc = 2τR₂R₃ subtracted (SCA singles rates); fit of W(θ) = C[1 + a₂cos²θ + a₄cos⁴θ] with a₂, a₄ free (ε = a₂ + a₄ and the a₂–a₄ correlation from the covariance matrix); theory 4 → 2 → 0 with the finite-size factors Q₂, Q₄ (geometric half-angle 16.8°) and only the amplitude free; isotropic fit; direct W(180°)/W(90°); symmetry θ ↔ 360° − θ. **Fig. 3**: `figures/angular.pdf`. | `data/measurements/co60_angular.csv`, `singles_rates.csv`, `triple_gamma.csv`, `na22_*.csv`, `results/coincidence_timing.json` → `results/co60_angular.json`, `figures/angular.*`, `figures/co60_angular.*` |
| `analysis/na22_decay_scheme.py` | **Fig. 1(a)**: decay scheme of ²²Na. | — → `figures/na22_decay_scheme.*` |
| `analysis/co60_decay_scheme.py` | **Fig. 1(b)**: decay scheme of ⁶⁰Co. | — → `figures/co60_decay_scheme.*` |
| `analysis/combined_spectrum.py` | Alternative single-panel spectrum figure (all four spectra, log scale), not used in the paper. | `data/spectra/*.mca` → `figures/spectra_combined.*` |
| `data/spectra/DET{2,3}_{Na22,Co60}.mca` | Raw MCA spectra (Amptek Pocket MCA 8000D, 8192 channels), source at 8.4 cm. | — |
| `data/measurements/na22_angular.csv` | ²²Na coincidence counts DET2–DET3 vs. angle θ. | — |
| `data/measurements/na22_background.csv` | Coincidence background without a source (1500 s). | — |
| `data/measurements/singles_rates.csv` | Singles counts of each detector (60 s). For ⁶⁰Co there are two rows per detector: the lower is the SCA (energy-window) output, the higher the total rate. | — |
| `data/measurements/delay_det2_det3_sca3.csv` | Delay curve DET2–DET3 (SCA3 delay scanned), ²²Na at θ = 180°. | — |
| `data/measurements/delay_det1_det2_sca1.csv`, `delay_det1_det2_sca2.csv`, `delay_det1_det3_sca3.csv` | Delay curves of the triple-coincidence setup. | — |
| `data/measurements/co60_angular.csv` | ⁶⁰Co coincidence counts DET2–DET3 vs. angle θ. | — |
| `data/measurements/triple_gamma.csv` | Triple (DET1–DET2–DET3) coincidence counts with ⁶⁰Co. | — |
| `results/*.json` | Numerical results of each script. | — |
| `figures/*.pdf`, `figures/*.png` | Figures. Two are drawings, not produced by the scripts: `na22_decay_scheme_drawing.png` (Fig. 1(a) as used in the paper; `na22_decay_scheme.py` draws the same scheme) and `triple_setup.png` (Fig. 4, triple-coincidence setup). | — |

## Conventions

* DET2 is the fixed detector, DET3 rotates on the angular table, DET1 is the third detector used for triple coincidences only.
* Uncertainties on counts are Poisson (√N). Spectrum centroid and FWHM uncertainties come from 2000 Poisson replicas of each spectrum (every channel resampled, the whole analysis and calibration repeated); the analytic centroid error √(Σ(x−c)²y)/N_net is stored for comparison.
* MCA acquisition times are the real times recorded in the status block of each `.mca` file.
* Delay settings are given in the dial units of the ORTEC 551 SCA (0.1–1.1 µs range, 0.1 µs per dial unit). The 1–11 µs range is excluded: it would give τ = 0.95 µs, longer than the 0.5 µs SCA output pulses seen on the oscilloscope.

## Photopeak analysis (`spectra_fwhm.py`)

No Gaussian or other analytical line shape is assumed. For each photopeak (one common window for the two ⁶⁰Co lines):

1. **Peak search.** The spectrum is rebinned (16 channels for ⁶⁰Co; 32 and 64 channels for the low-statistics ²²Na 511 and 1274.5 keV lines) and the line is located with `scipy.signal.find_peaks` (prominence threshold).
2. **Local background.** From the peak top, walk outward on a 5-bin moving average until the spectrum stops falling and is below 60% of the peak top. The background is the straight line through the mean counts of 3 bins at these two minima.
3. **FWHM.** Net spectrum = counts − background. H = highest net bin. The FWHM is the distance between the two points where the net spectrum crosses H/2, found by linear interpolation between neighbouring bins. If the net spectrum does not drop below H/2 between the two ⁶⁰Co lines (DET2), the lines are reported as *not resolved* and no FWHM is given.
4. **Centroid.** Count-weighted mean channel of the background-subtracted counts in the raw channels between the two half-maximum points (for an unresolved line: between the outer half-maximum point and the valley; this centroid is pulled towards the other line).
5. **Calibration.** E = a·ch + b through the 511 and 1274.537 keV centroids. The errors of the ⁶⁰Co energies and of every FWHM in keV include the errors of a and b (taken from the Poisson replicas; checked analytically in `validate_spectra.py`).

**Physical FWHM vs. SciPy's width.** `scipy.signal.peak_widths(..., rel_height=0.5)` measures the width at half the *prominence*, i.e. relative to the higher of the two minima around the peak, not relative to the background under it. For an isolated peak on a flat continuum the two are close; for overlapping lines they differ strongly (DET2 ⁶⁰Co: 99 and 63 keV half-prominence widths, while the lines are not resolved at half of their net height). The JSON keeps the half-prominence width only for comparison; the paper uses the physical FWHM.

**Bin width.** Because H is the highest bin, too few counts per bin bias H upward and the FWHM downward. The bin widths above were chosen so that the FWHM does not change beyond its error when the bin width is multiplied by 1.5 (`validate_spectra.py` prints the shifts).
* MCA acquisition times are the real times recorded in the status block of each `.mca` file.
* Delay settings are given in the dial units of the ORTEC 551 SCA.
