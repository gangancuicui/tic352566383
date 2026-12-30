TIC 352566383 | v1 to v2
Previous record https://doi.org/10.5281/zenodo.25653741

Sector 101 shallow and deep centers move later by 104.88 and 110.58 s. The deep-event difference between the light curve and the cutout falls from 151.84 to 2.25 s. The quality-flagged sector 94 dip is 11.25 min early. Omitting the fitted outer events in turn gives model minus data errors of -67.35 and +159.41 min. Gaia prediction rms falls by 56.1% for contiguous blocks and 59.1% for interleaved visits.

The revision uses target-specific exposure times and a local refit. The historical analyses, broader orbit searches and projections identified as reference calculations retain their earlier solutions. The original tables and scripts remain available alongside the new measurements.

Extract both archives together into an empty directory. Use the Python environment in requirements.txt. Run python check_revision.py --randomize to repeat the six Gaia holdouts, both grouped randomization tests and timing checks using the reduced data. The script checks stored dynamical predictions without repeating the orbit optimization. For the manuscript run pdflatex main.tex three times inside paper/.

Revised measurements are in research/EDVPopulation_20261226/. Times in BTJD are BJD(TDB) minus 2457000 in days. The files ending in _al.csv contain the Gaia transits. holdout.csv at this level gives the six training and test splits. summary.csv reports pooled ratios and randomization probabilities. pixel_audit.csv contains the image checks.
Use clock_events/centres.csv (selection=all, corrected_btjd) for the four revised centers. fitted_delta_s is corrected minus original. new_OC_min is observation minus prediction. cutout_clock.csv gives independent pixel timings. fit_all.json contains the local fit. In clock_events/holdout.csv the sign is model minus data for new_model_new_centre. The earth subdirectory contains an alternative timing calculation.

The clock_events scripts document the original extraction workflow. Re-extraction uses the survey products in inputs.csv and the original project layout. The TESS vector file is supplied in ephemeris/ for placement in ../EDVPopulation/data/meta/. Original archive products retain their respective terms. The following instructions describe the earlier reference analysis only.

TIC 352566383, v1. Extract both ZIPs together. See research/results/ReadMe.txt, research/results/dictionary.csv and README_code.md.
