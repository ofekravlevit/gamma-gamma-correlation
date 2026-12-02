#!/usr/bin/env bash
# Reproduce all results (results/*.json) and figures (figures/*)
set -e
cd "$(dirname "$0")/analysis"
python3 coincidence_timing.py   # delay curve and Na-22 angular fit
python3 make_figures.py         # peak finding, calibration, FWHM; Figs. 1-2
python3 co60_angular.py         # Co-60 angular correlation (Sec. on Co-60)
python3 combined_spectrum.py    # alternative single-panel spectrum figure
