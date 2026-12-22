# Annual NLCD land cover (USGS, Collection 1), 30 m, one map per year from 1985, clipped to the download box.
#
# Source: https://www.mrlc.gov/data (project Annual NLCD), doi:10.5066/P94UXNTS, public domain. One zip per
# year covers the lower 48 (~1.5 GB). Each is downloaded, clipped on its own pixels and deleted.
# Files, in datasets: nlcd (raw): nlcd_landcover_<year>.tif (class codes as published, 250 = no data).
#
# Things to know:
# - Each map stands for July 1. A change in the second half of a year shows in the next year's map.
# - Collection 1.3 (December 2026) added Hawaii only; the lower-48 files are still named C1V2.
# - The user guide reports blocky shrub/grassland edges in the desert Southwest, so don't read a switch between
#   shrub and grass at a place as real change without checking.
# - The lower 48 only: the Mexican part of the box is empty.
#
# Usage:  source("R/download_nlcd.R"); get_nlcd(2024); get_nlcd()

source(here::here("R/geo_common.R"))

nlcd_file <- function(year, cfg = load_config()) data_path("nlcd", sprintf("nlcd_landcover_%d.tif", year), cfg = cfg)

nlcd_years_on_disk <- function(cfg = load_config()) {
  f <- list.files(data_path("nlcd", cfg = cfg), "^nlcd_landcover_[0-9]{4}\\.tif$")
  sort(as.integer(substr(f, 16, 19)))
}

get_nlcd <- function(years = NULL, cfg = load_config()) {
  nc <- cfg$nlcd
  years <- years %||% seq(nc$start_year, nc$end_year)
  failed <- integer(0)
  for (y in years) {
    out <- nlcd_file(y, cfg)
    if (file.exists(out)) next
    tmp <- data_path("nlcd", "tmp", y, cfg = cfg)
    ok <- tryCatch({
      zip <- file.path(tmp, "nlcd.zip")
      geo_download(gsub("{year}", y, nc$url, fixed = TRUE), zip)
      tif <- geo_unzip(zip, "\\.tif$", tmp)
      if (length(tif) != 1) stop("expected one .tif in the zip, found ", length(tif))
      geo_clip(tif, out, cfg)
      TRUE
    }, error = function(e) { geo_log("nlcd", "FAILED ", y, ": ", conditionMessage(e)); FALSE })
    if (ok) {
      unlink(tmp, recursive = TRUE)
      geo_log("nlcd", y, ": ", round(file.size(out) / 1e6), " MB")
    } else failed <- c(failed, y)
  }
  write_data_readme(
    data_path("nlcd", cfg = cfg), dataset = "Annual NLCD land cover, Collection 1",
    source_url = "https://www.mrlc.gov/data (doi:10.5066/P94UXNTS)", version = basename(nc$url),
    call = "R/download_nlcd.R :: get_nlcd()",
    notes = paste0("nlcd_landcover_<year>.tif: 30 m class codes as published, clipped to the download box on the native ",
                   "grid (250 = no data). US only.\nEach map stands for July 1. Shrub/grassland edges can be blocky in the ",
                   "desert Southwest (user guide)."))
  if (length(failed)) stop("NLCD years not downloaded: ", paste(failed, collapse = ", "), ". Run again to retry them.", call. = FALSE)
  invisible(TRUE)
}
