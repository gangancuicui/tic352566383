TIC 352566383 | v1 to v2
Previous record https://doi.org/10.5281/zenodo.25653741

Sector 101 shallow and deep centers move later by 104.88 and 110.58 s. The deep-event difference between the light curve and the cutout falls from 151.84 to 2.25 s. The quality-flagged sector 94 dip is 11.25 min early. Omitting the fitted outer events in turn gives model minus data errors of -67.35 and +159.41 min. Gaia prediction rms falls by 56.1% for contiguous blocks and 59.1% for interleaved visits.

The revision uses target-specific exposure times and a local refit. The historical analyses, broader orbit searches and projections identified as reference calculations retain their earlier solutions. The original tables and scripts remain available alongside the new measurements.

Extract both archives together into an empty directory. Use the Python environment in requirements.txt. Run python check_revision.py --randomize to repeat the six Gaia holdouts, both grouped randomization tests and timing checks using the reduced data. The script checks stored dynamical predictions without repeating the orbit optimization. For the manuscript run pdflatex main.tex three times inside paper/.

Revised measurements are in research/EDVPopulation_20261226/. Times in BTJD are BJD(TDB) minus 2457000 in days. The files ending in _al.csv contain the Gaia transits. holdout.csv at this level gives the six training and test splits. summary.csv reports pooled ratios and randomization probabilities. pixel_audit.csv contains the image checks.
Use clock_events/centres.csv (selection=all, corrected_btjd) for the four revised centers. fitted_delta_s is corrected minus original. new_OC_min is observation minus prediction. cutout_clock.csv gives independent pixel timings. fit_all.json contains the local fit. In clock_events/holdout.csv the sign is model minus data for new_model_new_centre. The earth subdirectory contains an alternative timing calculation.

The clock_events scripts document the original extraction workflow. Re-extraction uses the survey products in inputs.csv and the original project layout. The TESS vector file is supplied in ephemeris/ for placement in ../EDVPopulation/data/meta/. Original archive products retain their respective terms. The following instructions describe the earlier reference analysis only.

# TIC 352566383 • Reproducing the archival analysis

Sujun Liang, Independent Researcher • ORCID 0009-0002-6782-3901 • Preprint v1

Extract the code and tables ZIPs into **the same empty folder**. The result should contain this file, code.sha256, tables.sha256, requirements.txt, source_inventory.csv and research/. Use Python 3.14 with the versions in requirements.txt. The reference platform was Windows x86-64. A platform-specific wheel or a build toolchain may be needed for REBOUND.

    python -m pip install -r requirements.txt
    python -B research/verify_public.py
    python -B research/verify_public.py --refit --figures

After installation these checks need no network access. The first checks the two manifests, table shapes and the reference solution. The second also refits the 20 parameters starting from the s0 summary fit and recreates all seven figures. The fit writes research/results/photo_replay.json. Plots go to research/submission and research/results/figs. These files are outputs. Floating-point results can differ slightly across platforms. Use a fresh extraction for additional calculations.

## What is reproduced

- The 668 binned TESS losses in 24 windows, 89 Gaia transit summaries, 56 epoch velocities, two stellar priors, five scale terms and 11 late non-detections enter the reference objective. The verifier passes the tabulated arrays to the same flux and dynamics routines used for the original fit. It also integrates each of the 3340 exposure nodes directly. Expect a total weighted score near 663.13 and 0.6345 minutes rms for the 11 primary times.
- The S94 event and the shallow S101 event are outside the fit. The quality-mask experiment uses the measured light curves in outer_curves.csv. The spatial controls, historical results, grouped line fits and long integrations are saved analyses. The verifier checks selected results and uses the tables to draw the figures. It does not reconstruct raw images or recompute the entire search.
- Photometric losses are fractions of total light. The time axis is BJD(TDB) minus 2457000 unless noted. The Jacobi basis points east, north and towards Earth. B is measured relative to A, C relative to the inner centre of mass. The outer angular elements describe the AB side of the orbit. The initial vector of C is reversed in the code. The reference epoch is BTJD 1657.16. The inner node is node + delta. The covariance and sampled percentiles describe a local solution.
- The external comparison retains AllWISE once per frame and omits the overlapping post-cryogenic reduction. It uses 134 visits at 82 primary conjunctions. All measurements in a conjunction share a total weight of one. Direct and difference ASAS-SN measurements of the same exposures are never combined for this score.

## Source products and additional calculations

source_inventory.csv identifies input queries, parameters and hashes. Acquire the original files from their originating archives for extraction-level work. Put them under research/survey with the relative names in the inventory. Use the POST body where request_json is present. TESSCut ZIP containers, TAP ordering and live surveys may change. The 615 IRSA rows give the cutout URL and number of retained FITS extensions including the primary HDU. spx_fetch.py builds the cutouts and their sidecars from spx.csv using full files for the first image of each release and detector and the first five HDUs for the others. Avoid mixing releases. GitHub links point to a fixed snapshot of the R4726 evidence. Obtain those inputs separately for the catalog checks.

The archive includes extraction and analysis scripts for reuse. Each stage writes into research/results. Run these only in a working copy with the required inputs and from the research directory.

1. light.py, shapes.py and scan.py measure the QLP windows and search images. field.py and match_events.py audit the field and the earlier catalog.
2. solve.py, refine.py, photofit.py, deletions.py and uncertainty.py implement the search, local solutions and sensitivity tests. predict.py computes the osculating and averaged quantities and the event histories.
3. spectra.py, external.py, pixels.py, controls.py, plates.py and spx.py reduce the individual datasets. stable.py and gr.py provide the long-term and relativistic checks. figures.py redraws the plots after creating a submission subfolder.

The manuscript lists archive credits, data identifiers, prior work and AI assistance. OpenAI Codex assisted with software, analysis and writing. Cite the preprint and the relevant data providers. Original contributions are offered under CC BY 4.0. Third-party data, external source material and software retain their own terms. No raw survey archive or third-party repository is bundled.
