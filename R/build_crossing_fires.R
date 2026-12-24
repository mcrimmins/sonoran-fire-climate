# Fires that cross the edge of the study area: how much of each large fire burned inside and outside the
# exploratory desert polygon, at what elevation, where it started and in which season.
# Read by analyses/02_crossing_fires.qmd. Settings: config.yml crossing_fires.
#
# Fires = MTBS wildfires (R/download_mtbs.R) whose perimeter touches the polygon. Each gets a group from the
# share of its mapped acres inside the polygon:
#   desert    at least 1 - min_share inside
#   crossing  at least min_share on both sides
#   edge      less than min_share inside: burned almost entirely outside
#
# "Outside" is not always "above": the polygon also ends at mountains inside it, on its California side and at the
# edge of the ecoregion, and river bottoms are cut out of it. So elevation is measured on both sides of every fire,
# and each fire has a `kind` (medians of the two sides):
#   uphill  the outside part is higher by at least min_rise_ft
#   river   both sides below river_max_ft and within river_flat_ft of each other (Colorado and Bill Williams river bottoms)
#   level   everything else: the edge runs through land of similar height
#
# Where a fire started (origin_*):
#   1. FPA FOD location of the linked record (the largest, when there are several), good to about a mile.
#   2. No FOD record: the location in the MTBS Event_ID, only for fires from 2011 on and only when it isn't the
#      middle of the burned area. For many earlier fires the Event_ID location is that middle point, not the origin.
#   Dropped when farther than origin_max_km from the perimeter. A start within near_edge_km of the desert edge
#   can't be assigned to a side.
#
# Dates are MTBS ignition dates. Where the linked FPA FOD discovery date is more than date_gap_days away the FOD date
# is used (date_source): MTBS dates the King Valley Fire of October 2005 to January 1.
#
# Files, in <processed_dir>/crossing_fires:
#   crossing_fires.csv      one row per fire
#   crossing_elevation.csv  acres by fire, side (inside / outside) and elevation band
#
# Usage (a minute or two; needs MTBS, terrain and the study area, FPA FOD for the starts):
#   source("R/build_crossing_fires.R"); build_crossing_fires()

source(here::here("R/seasons.R"))
suppressPackageStartupMessages({
  library(terra)
  library(sf)
  library(dplyr)
})
invisible(sf::sf_proj_network(FALSE))   # see R/geo_common.R

ac_per_m2 <- 1 / 4046.8564
ft_per_m <- 1 / 0.3048

crossing_file <- function(name, cfg = load_config()) file.path(cfg$processed_dir, "crossing_fires", paste0(name, ".csv"))
crossing_inputs <- function(cfg = load_config()) c(
  mtbs = data_path("mtbs_fires", "mtbs_fires.gpkg", cfg = cfg), elevation = data_path("terrain", "elevation_30m.tif", cfg = cfg),
  study_area = study_area_file("exploratory", cfg = cfg), fpa_fod = data_path("fpa_fod", "fpa_fod_studybox.gpkg", cfg = cfg))

# Points (EPSG:5070) from lon / lat vectors; rows without a location come back empty
lonlat_5070 <- function(lon, lat, crs = 4326) {
  p <- lapply(seq_along(lon), function(i) if (is.na(lon[i]) || is.na(lat[i])) sf::st_point() else sf::st_point(c(lon[i], lat[i])))
  sf::st_transform(sf::st_sfc(p, crs = crs), 5070)
}
pair_km <- function(a, b) as.numeric(sf::st_distance(a, b, by_element = TRUE)) / 1000

# Location in an MTBS Event_ID, e.g. AZ3362611156220200613 = 33.626 N, 111.562 W, 2020-06-13
event_id_lonlat <- function(id) {
  ok <- grepl("^[A-Z]{2}[0-9]{19}$", id)
  data.frame(lon = ifelse(ok, -as.numeric(substr(id, 8, 13)) / 1000, NA), lat = ifelse(ok, as.numeric(substr(id, 3, 7)) / 1000, NA))
}

# Where each fire started: lon, lat, origin_source (see header)
crossing_origins <- function(f, fod_file, s) {
  out <- data.frame(origin_lon = rep(NA_real_, nrow(f)), origin_lat = NA_real_, origin_source = NA_character_)
  if (file.exists(fod_file)) {
    d <- sf::st_drop_geometry(sf::st_read(fod_file, quiet = TRUE))
    names(d) <- toupper(names(d))
    d$MTBS_ID <- toupper(trimws(as.character(d$MTBS_ID)))
    d <- d[d$MTBS_ID %in% f$event_id & !is.na(d$LONGITUDE) & !is.na(d$LATITUDE), ]
    d <- d[order(-as.numeric(d$FIRE_SIZE)), ]
    i <- match(f$event_id, d$MTBS_ID)
    out$origin_lon <- as.numeric(d$LONGITUDE)[i]; out$origin_lat <- as.numeric(d$LATITUDE)[i]
    out$origin_source[!is.na(i)] <- "FPA FOD"
  }
  e <- event_id_lonlat(f$event_id)
  middle <- pair_km(lonlat_5070(e$lon, e$lat), lonlat_5070(f$lon, f$lat))
  use <- is.na(out$origin_source) & f$year >= s$event_id_from & !is.na(middle) & middle > s$event_id_min_km
  out$origin_lon[use] <- e$lon[use]; out$origin_lat[use] <- e$lat[use]; out$origin_source[use] <- "MTBS Event_ID"
  out
}

# Acres by side and elevation band for one fire, from the 30 m elevation pixels in its perimeter
fire_elevation <- function(fire, desert, dem, band_ft) {
  v <- terra::vect(fire)
  r <- terra::crop(dem, terra::ext(v) + 60)
  x <- data.frame(ft = terra::values(r)[, 1] * ft_per_m,
                  fire = terra::values(terra::rasterize(v, r, field = 1, background = 0))[, 1],
                  desert = terra::values(terra::rasterize(desert, r, field = 1, background = 0))[, 1])
  x <- x[x$fire == 1 & !is.na(x$ft), ]
  x$side <- ifelse(x$desert == 1, "inside", "outside")
  x$band_ft <- floor(x$ft / band_ft) * band_ft
  med <- function(side) if (any(x$side == side)) stats::median(x$ft[x$side == side]) else NA_real_
  list(bands = count(x, side, band_ft, name = "acres") |> mutate(acres = acres * prod(terra::res(r)) * ac_per_m2),
       summary = data.frame(elev_inside_ft = med("inside"), elev_outside_ft = med("outside"), elev_max_ft = max(x$ft)))
}

build_crossing_fires <- function(cfg = load_config(), write = TRUE) {
  s <- cfg$crossing_fires
  need <- crossing_inputs(cfg)
  miss <- need[c("mtbs", "elevation", "study_area")]; miss <- miss[!file.exists(miss)]
  if (length(miss)) stop("Missing: ", paste(names(miss), collapse = ", "), " (see the header of R/build_crossing_fires.R)")

  area <- sf::st_union(study_area_sf("exploratory", cfg = cfg))
  # The same area without the holes: tells mountains inside the desert from land beyond its outer edge
  filled <- sf::st_union(sf::st_sfc(lapply(sf::st_cast(area, "POLYGON"), function(p) sf::st_polygon(p[1])), crs = 5070))
  f <- sf::st_read(need[["mtbs"]], quiet = TRUE)
  f <- f[f$incid_type %in% "Wildfire", ] |> sf::st_transform(5070) |> sf::st_make_valid()
  f <- f[lengths(sf::st_intersects(f, area)) > 0, ]
  if (anyDuplicated(f$event_id)) stop("An MTBS fire has more than one row: join its perimeters first")
  m2 <- function(g) as.numeric(sf::st_area(g))
  part <- function(a) vapply(seq_len(nrow(f)), function(i) sum(m2(sf::st_intersection(sf::st_geometry(f)[i], a))), 0)
  total <- m2(f)

  # Shares come from the polygons and are applied to the MTBS acres, so inside + outside = published acres
  d <- sf::st_drop_geometry(f) |> select(event_id, fire_name, ig_date, year, fire_year, acres, lon, lat, any_of("fod_cause"))
  d$share_inside <- pmin(1, part(area) / total)
  d$acres_inside <- d$acres * d$share_inside
  d$acres_outside <- d$acres - d$acres_inside
  d$acres_in_holes <- pmax(0, d$acres * part(filled) / total - d$acres_inside)     # mountains surrounded by desert
  d$group <- crossing_group(d$share_inside, s$min_share)
  # Arizona holds the desert's northern and eastern edge, California its western one
  d$state <- substr(d$event_id, 1, 2)
  d$ig_date <- as.Date(d$ig_date)
  fod <- if ("fod_discovery_date" %in% names(f)) as.Date(f$fod_discovery_date) else rep(as.Date(NA), nrow(f))
  swap <- (abs(as.numeric(fod - d$ig_date)) > s$date_gap_days) %in% TRUE
  d$date_source <- ifelse(swap, "FPA FOD", "MTBS")
  d$ig_date[swap] <- fod[swap]
  d$year <- as.integer(format(d$ig_date, "%Y")); d$fire_year <- as.integer(fire_year(d$ig_date))
  d$season <- as.character(season_of(d$ig_date))

  dem <- terra::rast(need[["elevation"]]); desert <- terra::vect(area)
  e <- lapply(seq_len(nrow(f)), function(i) fire_elevation(f[i, "event_id"], desert, dem, s$band_ft))
  d <- cbind(d, bind_rows(lapply(e, `[[`, "summary")))
  bands <- bind_rows(lapply(seq_along(e), function(i) cbind(event_id = d$event_id[i], e[[i]]$bands)))
  d$rise_ft <- d$elev_outside_ft - d$elev_inside_ft
  d$kind <- case_when(
    is.na(d$rise_ft) ~ NA_character_, d$rise_ft >= s$min_rise_ft ~ "uphill",
    pmax(d$elev_inside_ft, d$elev_outside_ft) < s$river_max_ft & abs(d$rise_ft) <= s$river_flat_ft ~ "river", TRUE ~ "level")

  o <- crossing_origins(d, need[["fpa_fod"]], s)
  p <- lonlat_5070(o$origin_lon, o$origin_lat)
  o$origin_to_fire_km <- pair_km(p, sf::st_geometry(f))
  o$origin_to_edge_km <- as.numeric(sf::st_distance(p, sf::st_boundary(area))) / 1000
  inside <- lengths(sf::st_intersects(p, area)) > 0
  o$origin_side <- case_when(is.na(o$origin_source) ~ "unknown", o$origin_to_fire_km > s$origin_max_km ~ "unknown",
                             o$origin_to_edge_km < s$near_edge_km ~ "near the edge", inside ~ "desert", TRUE ~ "outside")
  g <- terra::extract(dem, terra::vect(p[!is.na(o$origin_source)]))[, 2] * ft_per_m
  o$origin_ft <- NA_real_; o$origin_ft[!is.na(o$origin_source)] <- g
  d <- cbind(d, o) |> arrange(desc(acres))

  if (write) {
    dir.create(dirname(crossing_file("crossing_fires", cfg)), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(d, crossing_file("crossing_fires", cfg), row.names = FALSE)
    utils::write.csv(bands, crossing_file("crossing_elevation", cfg), row.names = FALSE)
  }
  message(nrow(d), " wildfires touch the study area: ", paste(names(table(d$group)), table(d$group), collapse = ", "))
  invisible(list(fires = d, bands = bands))
}

# Group from the share of a fire inside the desert polygon
crossing_group <- function(share_inside, min_share) {
  factor(ifelse(share_inside >= 1 - min_share, "desert", ifelse(share_inside >= min_share, "crossing", "edge")),
         levels = c("desert", "crossing", "edge"))
}
