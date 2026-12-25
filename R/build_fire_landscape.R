# Where in the desert fires burn: the study area as a 240 m grid with distance to the uplands, elevation, slope and
# desert type, and the burned acres (MTBS) and fire starts (FPA FOD) in each kind of place.
# Read by analyses/03_where_desert_fires_burn.qmd. Settings: config.yml fire_landscape.
#
# Uplands = land outside the exploratory polygon at or above upland_ft, including mountains surrounded by desert.
# Desert type = the two Sonoran desertscrub subdivisions of the study area map (Brown & Lowe): Arizona Upland
# (higher, wetter, more plant cover) and Lower Colorado River (lower, drier, mostly plains).
#
# Files, in <processed_dir>/fire_landscape:
#   landscape_240m.tif  distance_mi, elevation_ft, slope_deg, upland_type (1 = Arizona Upland, 0 = Lower Colorado River)
#   land_acres.csv      acres of study area by class
#   burned_acres.csv    acres burned inside the study area by fire and class (MTBS wildfires)
#   starts.csv          one row per FPA FOD fire that started inside the study area, with its classes
#                       (no names or coordinates; only when FPA FOD is on this machine)
#
# Usage (a few minutes; needs MTBS, terrain and the study area, FPA FOD for the starts):
#   source("R/build_fire_landscape.R"); build_fire_landscape()

source(here::here("R/setup.R"))
suppressPackageStartupMessages({
  library(terra)
  library(sf)
  library(dplyr)
})
invisible(sf::sf_proj_network(FALSE))   # see R/geo_common.R

landscape_file <- function(name, cfg = load_config()) file.path(cfg$processed_dir, "fire_landscape", name)
landscape_inputs <- function(cfg = load_config()) c(
  mtbs = data_path("mtbs_fires", "mtbs_fires.gpkg", cfg = cfg), elevation = data_path("terrain", "elevation_30m.tif", cfg = cfg),
  study_area = study_area_file("exploratory", cfg = cfg), fpa_fod = data_path("fpa_fod", "fpa_fod_studybox.gpkg", cfg = cfg))

# Class labels from break points, e.g. c(0, 3, 10, Inf) -> "Under 3", "3 to 10", "10 or more"
band_labels <- function(b) {
  f <- function(x) format(x, big.mark = ",", trim = TRUE); n <- length(b) - 1
  c(paste("Under", f(b[2])), if (n > 2) paste(f(b[2:(n - 1)]), "to", f(b[3:n])), paste(f(b[n]), "or more"))
}
band <- function(x, breaks) { b <- as.numeric(unlist(breaks)); as.character(cut(x, b, band_labels(b), right = FALSE)) }

# Classes of a table with the grid's columns
landscape_classes <- function(x, s) data.frame(
  distance = band(x$distance_mi, s$distance_mi), elevation = band(x$elevation_ft, s$elevation_ft), slope = band(x$slope_deg, s$slope_deg),
  type = ifelse(x$upland_type == 1, "Arizona Upland", "Lower Colorado River"))

# The grid, cells outside the study area empty
build_landscape_grid <- function(cfg = load_config()) {
  s <- cfg$fire_landscape; p <- landscape_inputs(cfg)
  a <- study_area_sf("exploratory", cfg = cfg)
  dem <- terra::rast(p[["elevation"]])
  e <- terra::intersect(terra::align(terra::ext(terra::vect(a)) + s$margin_km * 1000, dem), terra::ext(dem))
  z <- terra::aggregate(terra::crop(dem, e), s$cell_m / terra::res(dem)[1], "mean", na.rm = TRUE)
  inside <- terra::rasterize(terra::vect(sf::st_union(a)), z, field = 1, background = 0)
  ft <- z / 0.3048
  upland <- terra::ifel(inside == 0 & ft >= s$upland_ft, 1, NA)
  a$upland_type <- as.integer(grepl("UPLAND", a$COMMUNITY, ignore.case = TRUE))
  g <- c(terra::distance(upland) / 1609.344, ft, terra::terrain(z, "slope", unit = "degrees"),
         terra::rasterize(terra::vect(a), z, field = "upland_type"))
  names(g) <- c("distance_mi", "elevation_ft", "slope_deg", "upland_type")
  g <- terra::mask(g, inside, maskvalues = 0)
  f <- landscape_file("landscape_240m.tif", cfg)
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  terra::writeRaster(g, f, overwrite = TRUE, gdal = c("COMPRESS=DEFLATE", "TILED=YES"))
  terra::rast(f)
}

build_fire_landscape <- function(cfg = load_config()) {
  s <- cfg$fire_landscape; p <- landscape_inputs(cfg)
  miss <- p[c("mtbs", "elevation", "study_area")]; miss <- miss[!file.exists(miss)]
  if (length(miss)) stop("Missing: ", paste(names(miss), collapse = ", "), " (see the header of R/build_fire_landscape.R)")
  f <- landscape_file("landscape_240m.tif", cfg)
  need <- c(p[c("elevation", "study_area")], here::here(c("config.yml", "R/build_fire_landscape.R")))
  g <- if (file.exists(f) && file.mtime(f) > max(file.mtime(need))) terra::rast(f) else build_landscape_grid(cfg)
  ac <- prod(terra::res(g)) / 4046.8564
  v <- terra::values(g, dataframe = TRUE); inside <- !is.na(v$upland_type) & !is.na(v$slope_deg)
  cl <- landscape_classes(v, s); cl[!inside, ] <- NA
  save <- function(x, name) utils::write.csv(x, landscape_file(name, cfg), row.names = FALSE)
  save(count(cl[inside, ], distance, elevation, slope, type, name = "acres") |> mutate(acres = acres * ac), "land_acres.csv")

  m <- sf::st_read(p[["mtbs"]], quiet = TRUE)
  # Test the perimeters themselves: in_exploratory is empty in tables built before the study area file was there
  m <- sf::st_make_valid(sf::st_transform(m[m$incid_type %in% "Wildfire", ], 5070))
  m <- m[lengths(sf::st_intersects(m, sf::st_union(study_area_sf("exploratory", cfg = cfg)))) > 0, ]
  if (!nrow(m)) stop("No MTBS wildfires inside the study area: check ", p[["mtbs"]])
  m <- sf::st_transform(m, terra::crs(g))
  k <- terra::cells(g[[1]], terra::vect(m)); k <- k[inside[k[, 2]], ]
  save(cbind(event_id = m$event_id[k[, 1]], year = m$year[k[, 1]], cl[k[, 2], ]) |>
         count(event_id, year, distance, elevation, slope, type, name = "acres") |> mutate(acres = acres * ac), "burned_acres.csv")

  if (file.exists(p[["fpa_fod"]])) {
    d <- sf::st_drop_geometry(sf::st_read(p[["fpa_fod"]], quiet = TRUE)); names(d) <- toupper(names(d))
    d <- d[!is.na(d$LONGITUDE) & !is.na(d$LATITUDE), ]
    xy <- sf::st_transform(sf::st_as_sf(d[c("LONGITUDE", "LATITUDE")], coords = 1:2, crs = 4326), terra::crs(g))
    i <- terra::cellFromXY(g, sf::st_coordinates(xy)); ok <- !is.na(i) & inside[i] %in% TRUE
    cause <- as.character(d$NWCG_CAUSE_CLASSIFICATION)
    save(cbind(year = as.integer(d$FIRE_YEAR), acres = as.numeric(d$FIRE_SIZE),
               cause = ifelse(grepl("natural", cause, TRUE), "Lightning", ifelse(grepl("human", cause, TRUE), "Human", "Unknown")),
               cl[i, ])[ok, ], "starts.csv")
    message(sum(ok), " FPA FOD fires started inside the study area")
  }
  invisible(TRUE)
}
