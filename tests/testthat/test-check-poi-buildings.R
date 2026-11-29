library(sf)
library(terra)

# Shared fixtures
dem_sr <- rast(system.file("spatial/dem_light.tiff", package = "phytorisk"))
poi_sf <- st_read(system.file("spatial/poi.geojson", package = "phytorisk"), quiet = TRUE)

## a 10 x 10 m building whose closest edge is `gap` m east of the POI
building_at <- function(gap) {
  xy <- st_coordinates(poi_sf)[1, ]
  x0 <- xy[1] + gap
  y0 <- xy[2] - 5
  square <- st_polygon(list(rbind(
    c(x0, y0), c(x0 + 10, y0), c(x0 + 10, y0 + 10), c(x0, y0 + 10), c(x0, y0)
  )))
  st_sf(geometry = st_sfc(square, crs = st_crs(poi_sf)))
}

test_that("check_poi_buildings() warns when the POI is next to a building", {
  expect_warning(check_poi_buildings(poi_sf, building_at(2)), "from a building")
})

test_that("check_poi_buildings() warns when the POI is inside a building", {
  expect_warning(check_poi_buildings(poi_sf, building_at(-5)), "0 m from a building")
})

test_that("check_poi_buildings() is silent for distant buildings", {
  expect_no_warning(check_poi_buildings(poi_sf, building_at(30)))
})

test_that("check_poi_buildings() does nothing when buildings is NULL or empty", {
  expect_no_warning(check_poi_buildings(poi_sf, NULL))
  expect_no_warning(check_poi_buildings(poi_sf, building_at(2)[0, ]))
})

test_that("check_poi_buildings() transforms buildings to the CRS of the POI", {
  expect_warning(
    check_poi_buildings(poi_sf, st_transform(building_at(2), 4326)),
    "from a building"
  )
})

test_that("check_poi_buildings() errors when buildings is not sf", {
  expect_error(check_poi_buildings(poi_sf, data.frame(x = 1)), "buildings")
})

test_that("mec_soilwater() warns when buildings puts the POI next to a building", {
  skip_if_not_installed("flowdem")
  expect_warning(
    mec_soilwater(dem_sr, poi_sf, quiet = TRUE, buildings = building_at(2)),
    "from a building"
  )
})

test_that("mec_soilwater() gives the same result with and without a distant building", {
  skip_if_not_installed("flowdem")
  without <- mec_soilwater(dem_sr, poi_sf, quiet = TRUE)
  with_far <- mec_soilwater(dem_sr, poi_sf, quiet = TRUE, buildings = building_at(30))
  expect_equal(values(without), values(with_far))
})
