# Download the USFS Fire Program Analysis Fire-Occurrence Database (FPA FOD),
# 7th edition (1992-2024), and save a clipped subset for the study box:
#   <raw_dir>/fpa_fod/RDS-2013-0009.7_Data_Format3_GPKG.zip      (original, untouched)
#   <raw_dir>/fpa_fod/fpa_fod_studybox.gpkg                       (clipped subset)
#
# Source: Short, K.C. Spatial wildfire occurrence data for the United States, 1992-2024
#   (7th ed.). Forest Service Research Data Archive.
#   https://doi.org/10.2737/RDS-2013-0009.7
# The direct file URL below follows the RDS archive pattern; if it fails, download the
# GeoPackage zip by hand from the landing page and put it in <raw_dir>/fpa_fod/.
#
# Usage:
#   source("R/download_fpa_fod.R")
#   fod <- get_fpa_fod()

source(here::here("R/setup.R"))
suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
})

fod_zip_url <- "https://www.fs.usda.gov/rds/archive/products/RDS-2013-0009.7/RDS-2013-0009.7_Data_Format3_GPKG.zip"

get_fpa_fod <- function(overwrite = FALSE) {
  cfg <- load_config()
  out_dir <- data_path("fpa_fod")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  zip <- file.path(out_dir, basename(fod_zip_url))
  clip_file <- file.path(out_dir, "fpa_fod_studybox.gpkg")

  if (!file.exists(zip)) {
    message("Downloading FPA FOD GeoPackage (~230 MB)...")
    old <- options(timeout = max(3600, getOption("timeout")))
    on.exit(options(old), add = TRUE)
    utils::download.file(fod_zip_url, zip, mode = "wb")
  }

  if (!file.exists(clip_file) || overwrite) {
    exdir <- file.path(tempdir(), "fpa_fod")
    utils::unzip(zip, exdir = exdir)
    gpkg <- list.files(exdir, pattern = "\\.gpkg$", recursive = TRUE, full.names = TRUE)[1]
    lyr <- sf::st_layers(gpkg)
    message("Layers: ", paste(lyr$name, collapse = ", "))
    # Use the largest point layer (the fire records)
    fires_layer <- lyr$name[which.max(lyr$features)]

    b <- cfg$bbox
    box <- sf::st_as_sfc(sf::st_bbox(c(xmin = b$xmin, xmax = b$xmax, ymin = b$ymin, ymax = b$ymax),
                                     crs = 4326))
    fires <- sf::st_read(gpkg, layer = fires_layer, quiet = TRUE)
    box <- sf::st_transform(box, sf::st_crs(fires))
    fires <- fires[sf::st_intersects(fires, box, sparse = FALSE)[, 1], ]
    message(nrow(fires), " fires in study box")
    message("Fields: ", paste(names(fires), collapse = ", "))
    sf::st_write(fires, clip_file, delete_dsn = TRUE, quiet = TRUE)

    write_data_readme(
      out_dir,
      dataset = "FPA FOD, Spatial wildfire occurrence data for the United States, 1992-2024 (7th ed.)",
      source_url = "https://doi.org/10.2737/RDS-2013-0009.7",
      version = "7th edition (RDS-2013-0009.7), GeoPackage format",
      call = "R/download_fpa_fod.R :: get_fpa_fod()",
      notes = paste0(
        "fpa_fod_studybox.gpkg = records inside clip box ",
        paste(unlist(cfg$bbox), collapse = ", "), " (layer '", fires_layer, "').\n",
        "Limitations: point locations accurate to ~1 mi2 (PLSS section) historically; ",
        "reporting completeness changes over time (check inhomogeneities); discovery time ",
        "field completeness varies; cause uses NWCG standard."))
  }
  sf::st_read(clip_file, quiet = TRUE)
}
