# phytorisk (development version)

* `mec_soilwater()`, `mec_surfacewater()`, `mec_rootcontact()` and
  `mec_zoospread()` gain an optional `buildings` argument. When supplied, they
  warn if `poi` lies within 10 m of a building, which usually means the point is
  a house or farmstead rather than an infection focus.

# phytorisk 0.1.0

* Initial CRAN submission.
