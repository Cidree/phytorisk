library(sf)

animal <- st_sfc(st_point(c(0, 0)), crs = 25830)
food   <- c(100, 0)

test_that("move_towards_food() accepts the first move when there is no exclusion area", {
  ## with one attempt, only one runif() is drawn: the RNG ends where runif(1) leaves it
  withr::with_seed(1, {
    move_towards_food(animal, food, pixel_size = 1)
    after_move <- runif(1)
  })
  withr::with_seed(1, {
    runif(1)
    after_one_draw <- runif(1)
  })
  expect_equal(after_move, after_one_draw)
})

test_that("move_towards_food() moves one pixel towards the food", {
  moved <- withr::with_seed(1, move_towards_food(animal, food, pixel_size = 2))
  xy <- st_coordinates(moved)[1, ]
  expect_equal(sqrt(sum(xy^2)), 2)
  expect_gt(xy[1], 0)
})

test_that("move_towards_food() avoids the exclusion area when it can", {
  ## exclusion area covering every move with y < 0
  half <- st_sfc(
    st_polygon(list(rbind(c(-5, -5), c(5, -5), c(5, 0), c(-5, 0), c(-5, -5)))),
    crs = 25830
  )
  for (seed in 1:20) {
    moved <- withr::with_seed(seed, move_towards_food(animal, food, 1, half))
    expect_equal(lengths(st_intersects(moved, half)), 0)
  }
})
