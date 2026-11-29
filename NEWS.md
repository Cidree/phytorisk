# phytorisk (development version)

* Fixed `move_towards_food()`, used by `mec_zoospread()`: it was called without
  `exclusion_area_sf`, and `sf::st_intersects()` with a missing second argument
  intersects the point with itself, so every step used all 10 attempts. Without
  an exclusion area the first move is now accepted (about 10 times fewer
  attempts), and the exclusion test uses `lengths()` instead of `length()`.

# phytorisk 0.1.0

* Initial CRAN submission.
