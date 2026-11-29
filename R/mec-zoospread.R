
#' Dispersion by animals
#'
#' Optional Module. Simulates dispersion by domestic and wild animal movement
#'
#' @template aoi
#' @template poi
#' @param mec_surfacewater The result of \link{mec_surfacewater}
#' @param n_animals Number of simulated animals
#' @param n_steps Number of steps of each animal for the simulations
#' @param pixel_size Size of the movement in pixels
#' @param n_iter Number of random iterations for each animal
#' @param dist Filter trajectories less than the specified meters away of the
#' POI (susceptible to inoculum)
#' @template quiet
#' @template buildings
#'
#' @returns A \code{SpatRaster}
#' @importFrom stats aggregate
#' @export
#'
#' @details
#' This function models animal movement as a series of straight-line steps
#' towards resource sources, while avoiding exclusion areas and staying within
#' defined boundaries. It randomly assigns initial animal positions and calculates
#' movement direction towards resources. The direction is normalized and randomized
#' using a rotation matrix. Animal trajectories are stored in vector format, and
#' those crossing the foci are identified for further analysis. Simulation
#' parameters, such as the number of animals and steps, are set at the start.
#'
#' @references
#'
#' Kliejunas, J.T., Ko, W.H., 1976. Dispersal of Phytophthora cinnamomi on 
#' the island of Hawaii. Phytopathology 66, 457–460.
#'
#' Li, A.Y., Williams, N., Fenwick, S.G., Hardy, G.E.St.J., Adams, P.J., 
#' 2014b. Potential for dissemination of Phytophthora cinnamomi by feral 
#' pigs via ingestion of infected plant material. Biol. Invasions 16, 
#' 765–774. \doi{10.1007/s10530-013-0535-7}
#'
#' Cardillo, E., Acedo, A., Abad, E., 2018. Topographic effects on dispersal 
#' patterns of Phytophthora cinnamomi at a stand scale in a Spanish heathland. 
#' PloS One 13, e0195060.
#'
#' @examples
#' \donttest{
#' ## load packages
#' library(phytorisk)
#' library(sf)
#' library(terra)
#' 
#' ## load data
#' poi_sf <- st_read(
#'   system.file("spatial/poi.geojson", package = "phytorisk"),
#'   quiet = TRUE
#' )
#' dem_sr <- rast(system.file("spatial/dem_light.tiff", package = "phytorisk"))
#' trees_sr <- rast(system.file("spatial/trees_light.tiff", package = "phytorisk"))
#' aoi_sf <- st_read(
#'   system.file("spatial/tejera.geojson", package = "phytorisk"),
#'   quiet = TRUE
#' )
#' 
#' ## first, calculate the soil water and surface water dispersal mechanisms
#' mec_soilwater_sr <- mec_soilwater(dem_sr, poi_sf)
#' mec_surface_sr   <- mec_surfacewater(dem_sr, mec_soilwater_sr, poi_sf)
#' 
#' ## calculate the spread by animals (dummy example)
#' mec_zoospread_sr <- mec_zoospread(
#'   aoi = aoi_sf,
#'   poi = poi_sf,
#'   mec_surface = mec_surface_sr,
#'   n_animals = 5,
#'   n_steps = 5,
#'   pixel_size = 1,
#'   n_iter = 2,
#'   dist = 5
#' )
#' }
mec_zoospread <- function(
  aoi,
  poi,
  mec_surfacewater,
  n_animals = 5,
  n_steps = 100,
  pixel_size = 1,
  n_iter = 10,
  dist = 5,
  quiet = FALSE,
  buildings = NULL) {
  
  # 0. Validate inputs
  
  ## Abort if it's not a list
  if (typeof(mec_surfacewater) != "list")
    cli::cli_abort("{.arg mec_surfacewater} argument must be the output of {.fun mec_surfacewater}")

  ## Abort if it does not contain the expected inputs
  if (!inherits(mec_surfacewater$mec_surfacewater, "SpatRaster") || !inherits(mec_surfacewater$surface_water, "sf")) 
    cli::cli_abort("{.arg mec_surfacewater} argument must be the output of {.fun mec_surfacewater}")
  
  ## Rest of validations
  assert_sf(aoi, "aoi", c("POLYGON", "MULTIPOLYGON"))
  assert_sf_point(poi, "poi")
  assert_same_crs(poi, "poi", aoi, "aoi")
  assert_same_crs(mec_surfacewater$mec_surfacewater, "mec_surfacewater", poi, "poi")
  assert_integer_scalar(n_animals, "n_animals")
  assert_integer_scalar(n_steps, "n_steps")
  assert_positive_numeric(pixel_size, "pixel_size")
  assert_integer_scalar(n_iter, "n_iter")
  assert_positive_numeric(dist, "dist")
  assert_logic(quiet, "quiet")
  check_poi_buildings(poi, buildings)

  ## Ensure POI is within the treecover
  if (!terra::is.related(terra::vect(poi), mec_surfacewater$mec_surfacewater, "intersects")) {
    cli::cli_abort("{.arg poi} does not intersect with {.arg mec_surfacewater}.")
  }


  # 1. Generate animal trajectories

  trajectory_lst <- list()
  if (!quiet) cli::cli_h2("Starting animal movement simulation")
  if (!quiet) cli::cli_progress_bar("Simulating trajectories", total = n_iter)
  for (iteration in 1:n_iter) {

    ## user feedback
    if (!quiet) cli::cli_progress_update()

    ## initialize the animal's position randomly within the study area
    withr::with_seed(iteration, {
      random_points <- sf::st_sample(aoi, size = n_animals)
      animals <- lapply(1:n_animals, function(i) {
        coords <- sf::st_coordinates(random_points[i])
        Animal(coords[1], coords[2], sf::st_crs(aoi))
      })

      ## randomly select a source of food for each animal
      food_coords_list <- lapply(1:n_animals, function(i) {
        food_coords <- sf::st_coordinates(
          mec_surfacewater$surface_water[sample(nrow(mec_surfacewater$surface_water), 1), ]
        )[1, ]
        return(food_coords)
      })
    })

    ## store animal positions in each step
    animal_positions_df <- data.frame(
      step      = rep(1:n_steps, each = n_animals),
      x         = numeric(n_animals * n_steps),
      y         = numeric(n_animals * n_steps),
      animal_id = rep(1:n_animals, each = n_steps)
    )

    ## simulate animals movement
    for (step in 1:n_steps) {
      for (i in 1:n_animals) {
        ## move animals towards food source in pixels
        animals[[i]] <- move_towards_food(animals[[i]], food_coords_list[[i]], pixel_size)

        ## stay within the study area
        animals[[i]] <- stay_within_area(animals[[i]], aoi)

        ## store animal's positions in the data frame
        index <- (step - 1) * n_animals + i
        animal_positions_df[index, ] <- c(
          step, 
          sf::st_coordinates(animals[[i]])[1], 
          sf::st_coordinates(animals[[i]])[2], 
          i
        )
      }
    }

    ## convert positions to points
    animal_positions_sf <- sf::st_as_sf(
      animal_positions_df, 
      coords = c("x", "y"), 
      crs = sf::st_crs(aoi)
    )

    ## group by animal and create trajectory lines
    trajectory_union_sf <- aggregate(
      animal_positions_sf["geometry"],
      by = list(animal_positions_sf$animal_id),
      FUN = function(x) sf::st_union(x)
    )

    ## rename grouping column
    names(trajectory_union_sf)[1] <- "animal_id"

    ## cast geometries to LINESTRING
    trajectory_lines_sf <- sf::st_cast(trajectory_union_sf, "LINESTRING")
    trajectory_lst[[iteration]] <- trajectory_lines_sf

  }

  ## completed simulation
  if (!quiet) cli::cli_progress_done()
  if (!quiet) cli::cli_alert_success("Simulation completed. {n_iter} trajectories generated.")


  # 2. Prepare data

  if (!quiet) cli::cli_progress_step("Preparing results", "Success", "Failed")

  ## bind in a single file
  trajectory_sf <- do.call(rbind, trajectory_lst)

  ## calculate distances between trajectories and POI
  trajectory_sf$dist <- as.numeric(sf::st_distance(trajectory_sf, poi))

  ## filter trajectories less than X meters away of the POI (susceptible to inoculum)
  trajectory_sf <- trajectory_sf[trajectory_sf$dist < dist, ]

  ## if there are no trajectories, exit function
  if (nrow(trajectory_sf) == 0) {
    cli::cli_alert_warning("There are no trajectories within {dist} meters of the inoculum")
    return(NULL)
  }

  ## create a raster template for the study area
  risk_pc_sr <- terra::rast(mec_surfacewater$mec_surfacewater, vals = 0)

  ## rasterize trajectories
  for (i in 1:nrow(trajectory_sf)) {
    new_line_sr <- terra::rasterize(
      trajectory_sf[i,], 
      risk_pc_sr, 
      field = 1, 
      update = TRUE, 
      fun = 'sum'
    )
    risk_pc_sr <- max(risk_pc_sr, new_line_sr, na.rm = TRUE)
  }

  ## stablish the pixel values no intercepted at 0
  risk_pc_sr[risk_pc_sr[] > 1] <- 1

  ## return
  names(risk_pc_sr) <- "mec_zoospread"
  return(risk_pc_sr)


}


