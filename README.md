# Gamma–Gamma Angular Correlation: ²²Na and ⁶⁰Co — data and analysis

Data and analysis scripts for the paper *Gamma–Gamma Angular Correlation: ²²Na and ⁶⁰Co*
(A. Verbitzky Atencio, O. Rav Levit, S. P. Gandelman; Tel Aviv University, Physics Lab).
Every number and figure in the Results section is produced by the scripts below.

## How to run

```bash
pip install -r requirements.txt
./run_all.sh
```

Each script can also be run on its own from the `analysis/` folder (e.g. `python3 spectra_fwhm.py`).
Results are written as JSON to `results/` and figures as PDF and PNG to `figures/`.

## Repository structure

| Path | Description |
|---|---|
| `analysis/common.py` | Shared helpers: reading `.mca` and `.csv` files, plot style, fit models (flat-top delay curve, disk-overlap angular model). |
| `analysis/spectra_fwhm.py` | Energy calibration and detector comparison. Photopeaks are located with `scipy.signal.find_peaks` (prominence threshold); widths are measured directly as FWHM (`scipy.signal.peak_widths` at half prominence), positions as count-weighted centroids. Linear calibration from the two ²²Na lines, tested on the ⁶⁰Co lines. Output: `results/spectra_fwhm.json`. |
| `analysis/coincidence_timing.py` | Delay curves of the coincidence circuit and fit of the ²²Na angular scan with the disk-overlap model (and a Gaussian for comparison), including a 1° angle-reading uncertainty. Output: `results/coincidence_timing.json`. |
| `analysis/make_figures.py` | Calibrated spectra as a rate density (Fig. 1 of the paper) and the ²²Na angular scan with its fit (described in the text, figure kept here). Writes vector PDFs and the same data as pgfplots coordinates (`*_pgf.json`) used in the LaTeX source. |
| `analysis/combined_spectrum.py` | Alternative single-panel version of Fig. 1 (all four spectra, log scale). Output: `figures/spectra_combined.*`. |
| `analysis/co60_angular.py` | ⁶⁰Co angular correlation: fit of W(θ) = C[1 + a₂cos²θ + a₄cos⁴θ] with a₂, a₄ free and fixed to theory. Output: `results/co60_angular.json`, `figures/co60_angular.*`. |
| `data/spectra/DET{2,3}_{Na22,Co60}.mca` | Raw MCA spectra (Amptek Pocket MCA 8000D, 8192 channels), source at 8.4 cm. |
| `data/measurements/na22_angular.csv` | ²²Na coincidence counts DET2–DET3 vs. angle θ. |
| `data/measurements/na22_background.csv` | Background coincidence count for the ²²Na scan. |
| `data/measurements/singles_rates.csv` | Singles counts of each detector (60 s). |
| `data/measurements/delay_det2_det3_sca3.csv` | Delay curve DET2–DET3 (SCA3 delay scanned), ²²Na at θ = 180°. |
| `data/measurements/delay_det1_det2_sca1.csv`, `delay_det1_det2_sca2.csv`, `delay_det1_det3_sca3.csv` | Delay curves of the triple-coincidence setup. |
| `data/measurements/co60_angular.csv` | ⁶⁰Co coincidence counts DET2–DET3 vs. angle θ. |
| `data/measurements/triple_gamma.csv` | Triple (DET1–DET2–DET3) coincidence counts with ⁶⁰Co. |
| `results/*.json` | Numerical results of each script. |
| `figures/*.pdf`, `figures/*.png` | Figures used in the paper. |

## Conventions

* DET2 is the fixed detector, DET3 rotates on the angular table, DET1 is the third detector used for triple coincidences.
* Uncertainties on counts are Poisson (√N). Peak-position uncertainty: (FWHM/2.355)/√N, N = counts within the FWHM.
* MCA acquisition times are the real times recorded in the status block of each `.mca` file.
* Delay settings are given in the dial units of the ORTEC 551 SCA.
