TIC 352566383  |  Analysis tables v1  |  26 December 2026

File guide
  dictionary.csv maps each science CSV to its row count, purpose and column names.
  reference.json reports the nominal derived quantities. elements.csv specifies
  the 20 initial values. photo_main.json contains their local covariance.
  fit_*.json files are intermediate summary fits. photo_*.json uses flux bins.
  The five photo_omit* files are local sector-deletion fits.

Identifiers and units
  Preserve 19-digit Gaia source and transit identifiers as strings.
  btjd, tc, mid and event times are days from BJD(TDB) 2457000.
  mjd is the input mission MJD. Historical HJD has an approximate clock.
  A suffix _min denotes minutes, _h or _hr hours, and _ppt parts per thousand.
  Flux, loss, depth, rms and residuals follow the measured quantity. Photometric
  loss is a fraction of total baseline light unless stated in the column.
  A positive loss means dimming. Values can be negative due to measurement noise.
  RV is in km/s, along-scan angles in degrees, centroid shifts in mas, detector
  positions in zero-based pixels, SPHEREx wavelengths in microns, flux in mJy.
  Proper motions are in mas/yr. Projected binary separations are in radii of A.
  The pixel maps retain relative count-rate amplitudes. Pixel photometry and
  the raw aperture scale can have different dilution.

Stars and model conventions
  A is the brighter inner star. B is the fainter inner star. C is the tertiary.
  BonA means B in front of A. AonC means A obscures C. The same rule applies
  to other combinations. In pixel event tags, C_B101 means C crossing B in
  sector 101. A_B13, A_B27 and A_B67 identify the inner pair during a primary.
  k in event records is the integer inner cycle beginning at BTJD 1657.16.
  Secondary 1 marks the opposite conjunction. Signed b uses a projected cross
  product. The initial shape fits report unsigned b. Speed is in A radii/day.
  Model histories include unobserved conjunctions. Only photometry tables
  correspond to samples. outer_history also retains selected near misses.
  The pole file gives radians about the total angular momentum. Angles in
  elements.csv are degrees. The fit uses AU, days and solar masses and radii.
  x0 through x19 in draws.csv follow elements.csv in order. The seven epoch
  tests are BTJD 726.631779, 1290.465348, 3868.26, 4029.559107, 4029.614628,
  4108.94 and 4271.35383. Their numbering begins at zero. Period is in years.
  The covariance is local and conditional on priors and weighting.

Data grouping and comparisons
  AS denotes ASAS-SN direct flux. ASdiff is difference plus reference from
  overlapping frames. Each row of visits.csv pools same-camera, same-field
  measurements within a 0.03 d linkage gap. Images are separated by |.
  Individual archive errors omit common calibration errors. A visit is not
  a new event if another visit falls in the same conjunction.
  In year_holdout, weight sums to one per conjunction. sameP, halfP, doubleP
  are empirical harmonics of the signed chord relative to the pole period.
  frozen is the orbit fitted without external flux. Missing alternative-model
  cells for secondary eclipses indicate tests that were not performed.
  sep and offset are absolute separations. Offset_min in outer_methods is
  measured minus predicted, while omitted uses estimated minus measured.
  Times in time_shifts are displacements in days. Gain is the decrease in
  summed squared residuals relative to zero loss.
  For historical plates dm is magnitude minus the clean series median.
  keep marks exposure, timing, calibration and limiting magnitude cuts.
  ATLAS and APASS rows are alternative reductions of overlapping plates.
  In spx_photometry, aperture, small, quadratic, template and loose_ap are
  relative losses. The psf column is an uncalibrated Gaussian flux proxy.
  Empty fields denote unavailable quantities and must not be interpreted as 0.
  The final paper gives definitions, selection cuts and interpretation.

Public preprint v1
  The reduced inputs in photofit.csv identify 24 windows numbered 0 through 23.
  Offsets and effective bin widths in days retain full numerical precision.
  The first 11 centres come from inner.csv, then 11 from secondary.csv and the
  final two from tess_events.csv. The Gaia DR4 transit summary uses pm_year
  for the proper-motion coefficients, in Julian years relative to J2017.5.
  The rv and sigma columns are Gaia DR4 epoch velocities and errors. The
  along-scan summaries, velocities and spectra derive from ESA Gaia and DPAC.
  See the paper for survey acknowledgments and measurement conventions.

  outer_quality.csv compares quadratic SAP fits with all finite data and with
  zero quality flags. n_fit uses the full segment and n_core the central window.
  The empty S94 row has no quality-zero samples. outer_curves contains short
  target and comparison-star segments for the plotted events, with norm the
  baseline-corrected flux. pixels.corr is a direct correlation. The correlation
  after removing the background plane is in spatial_controls.csv.
  wide.csv uses the Gaia catalog parallax for projected separations. dv is the
  derived tangential speed difference in km/s. vesc_proj assumes an additional
  0.41 solar masses at the projected separation and is illustrative only.
  plate_comparison contains accepted measurements with series medians removed.
  The original plate catalogs and absolute magnitudes are excluded.
  WISE frame IDs show that the 21 post-cryogenic frames are in AllWISE.
  The overlapping reduction is excluded throughout the external tests.

  The catalog_events line numbers refer to Snowstar38, Eclipses by Appointment,
  R4726, events/events.csv, counting its header as line 1. The narrative row
  uses the rounded amplitude in the separate report. Reference quantities from
  that work are included solely to identify the cross-match. See prior.json
  and source_inventory.csv in the companion release for the original sources.
  The deposit license applies to original contributions. The external archives
  retain their own terms. Give credit to the surveys and prior investigators.
