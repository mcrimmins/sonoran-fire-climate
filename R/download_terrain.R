# Elevation, slope and aspect at 30 m over the download box, from the USGS 3D Elevation Program (3DEP) 1 arc-second
# seamless DEM (public domain, public AWS bucket, no key; about 60 tiles read over HTTP).
#
# Files, in datasets: terrain (raw), all on one 30 m CONUS Albers grid:
#   elevation_30m.tif (m)   slope_30m.tif (degrees)   aspect_30m.tif (degrees clockwise from north; flat = no data)
# Elevation is resampled (bilinear) from the geographic grid to Albers, so slopes are in true metres.
# Covers northern Mexico too, unlike most of the other layers.
#
# Usage:  source("R/download_terrain.R"); get_terrain()

source(here::here("R/geo_common.R"))

terrain_file <- function(what, cfg = load_config()) data_path("terrain", paste0(what, "_30m.tif"), cfg = cfg)

get_terrain <- function(cfg = load_config()) {
  dem <- terrain_file("elevation", cfg)
  dir.create(dirname(dem), recursive = TRUE, showWarnings = FALSE)
  if (!file.exists(dem)) {
    e <- as.vector(terra::ext(geo_grid30(cfg)))
    part <- sub("\\.tif$", ".part.tif", dem); unlink(part)
    geo_log("terrain", "Reading 3DEP elevation")
    sf::gdal_utils("warp", paste0("/vsicurl/", cfg$terrain$url), part, quiet = TRUE,
                   options = c("-t_srs", "EPSG:5070", "-te", e[1], e[3], e[2], e[4], "-tr", "30", "30", "-r", "bilinear",
                               "-dstnodata", "-9999", "-ot", "Float32", "-wm", "1000",
                               as.vector(rbind("-co", geo_tif("PREDICTOR=3")))),
                   config_options = c(GDAL_DISABLE_READDIR_ON_OPEN = "EMPTY_DIR", GDAL_HTTP_MAX_RETRY = "10",
                                      GDAL_HTTP_RETRY_DELAY = "10", GDAL_CACHEMAX = "1000"))
    r <- terra::rast(part)
    # Empty is normal at sea and in parts of Mexico, but not in the study area
    gap <- terra::extract(r, terra::vect(sf::st_sample(study_area_sf("exploratory", cfg = cfg), 5000)))[, 2]
    if (anyNA(gap)) { unlink(part); stop(sprintf("%.1f%% of the study area has no elevation; run again", 100 * mean(is.na(gap)))) }
    file.rename(part, dem)
  }
  for (v in c("slope", "aspect")) {
    out <- terrain_file(v, cfg)
    if (file.exists(out)) next
    part <- sub("\\.tif$", ".part.tif", out)
    sf::gdal_utils("demprocessing", dem, part, processing = v, quiet = TRUE,
                   options = c("-compute_edges", as.vector(rbind("-co", geo_tif("PREDICTOR=3")))))
    file.rename(part, out)
    geo_log("terrain", v, " done")
  }
  write_data_readme(
    data_path("terrain", cfg = cfg), dataset = "USGS 3DEP elevation, slope and aspect", source_url = cfg$terrain$url,
    version = "1 arc-second seamless DEM, current tiles on the download date", call = "R/download_terrain.R :: get_terrain()",
    notes = "30 m, EPSG:5070. Elevation in m; slope in degrees; aspect in degrees clockwise from north (flat ground = no data).")
  invisible(TRUE)
}
