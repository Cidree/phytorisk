#' @param buildings Optional. An \code{sf} object with building footprints
#' (polygons) or building points, e.g. from the cadastre, OpenStreetMap or
#' LiDAR points classified as buildings. If supplied, the function warns when
#' \code{poi} lies within 10 m of a building, a frequent sign that the point is
#' a house or farmstead rather than an infection focus. Defaults to `NULL`
#' (no check).
