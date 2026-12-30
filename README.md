# TIC 352566383 — Alternating Inner and Outer Eclipses

Sujun Liang, Independent Researcher · ORCID 0009-0002-6782-3901 · Correspondence: gangancuicuidog@gmail.com

Preprint v2 (30 December 2026, not peer reviewed): `TIC352566383_v2.pdf`, Zenodo DOI: 10.5281/zenodo.25782797, https://zenodo.org/records/25782797 (concept DOI: 10.5281/zenodo.25653740).

The 6.97-day eclipses of TIC 352566383 varied in depth and then disappeared. This repository contains the analysis code and derived tables for a joint three-body test using TESS, Gaia and archival photometry. Snowstar38 previously proposed the inclined triple in *Eclipses by Appointment*, report R4726; this work independently remeasures the events, corrects the 97.32 ppt entry (a sector 67 inner primary, not the sector 102 outer eclipse at 2.473%), and fits a local three-body solution (mutual inclination 10.1°, pole circulation 9.06 yr, conditional). Version 2 corrects the TESS exposure times for the target direction and adds out-of-sample Gaia astrometry tests.

## Reproduce

    python -m pip install -r requirements.txt
    python check_revision.py --randomize

See `README_code.md` for the full reproduction instructions. Original survey products are available from the source archives; no raw survey archive or third-party repository is bundled.

## License

Author-created material is offered under CC BY 4.0. Third-party data, external source material and software retain their own terms.

## AI assistance

GPT-6.3 Astra assisted with the analysis, numerical checks, figures, manuscript and revision.
