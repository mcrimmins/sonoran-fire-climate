# Download the official project boundaries (from the project manager, 2026-12-14):
# EPA Level III ecoregion 81, Sonoran Basin and Range (Arizona portion), minus land above
# 3000 ft and above 4000 ft. Two ArcGIS Online feature services, one polygon each:
#   <datasets: study_area>/EPA_eco_l3_Sonoran_minus3000plus.geojson
#   <datasets: study_area>/EPA_eco_l3_Sonoran_minus4000plus.geojson
#   <datasets: study_area>/EPA_eco_l3_Sonoran_minus<cutoff>plus_service.json  (layer metadata)
# Saved as served, in lon/lat (EPSG:4326; the services store UTM 12N, EPSG:26912).
# Layer URLs are in config.yml (study_area: official_layers). The primary analysis domain stays
# the exploratory polygon; these layers refine analyses: study_area_sf("official", 3000|4000).
#
# Usage:
#   source("R/download_study_boundaries.R")
#   get_study_boundaries()                 # both layers; skips files already there
#   get_study_boundaries(overwrite = TRUE) # re-download (e.g. the PM edited a layer)

source(here::here("R/setup.R"))

# Query URL for every feature of a FeatureServer layer as GeoJSON in lon/lat.
arcgis_geojson_url <- function(layer_url) {
  paste0(sub("/$", "", layer_url),
         "/query?where=1%3D1&outFields=*&returnGeometry=true&outSR=4326&f=geojson")
}

get_study_boundaries <- function(overwrite = FALSE, cutoffs = NULL) {
  cfg <- load_config()
  layers <- cfg$study_area$official_layers
  if (is.null(layers)) stop("config.yml has no study_area: official_layers")
  if (!is.null(cutoffs)) layers <- layers[as.character(cutoffs)]
  out_dir <- data_path("study_area")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  old <- options(timeout = max(300, getOption("timeout")))
  on.exit(options(old), add = TRUE)

  files <- character()
  for (cutoff in names(layers)) {
    url <- layers[[cutoff]]
    f <- official_boundary_file(cutoff, cfg)
    files[cutoff] <- f
    if (file.exists(f) && !overwrite) {
      message("Have ", basename(f))
      next
    }
    # Layer metadata (fields, last edit date), kept next to the data as a record of the version
    meta_f <- sub("\\.geojson$", "_service.json", f)
    utils::download.file(paste0(url, "?f=json"), meta_f, mode = "wb", quiet = TRUE)

    tmp <- paste0(f, ".part")
    utils::download.file(arcgis_geojson_url(url), tmp, mode = "wb", quiet = TRUE)
    txt <- readLines(tmp, warn = FALSE)
    if (any(grepl('"error"', txt[1:min(5, length(txt))])))
      stop("ArcGIS returned an error for ", url, ":\n", substr(paste(txt, collapse = ""), 1, 500))
    if (any(grepl('"exceededTransferLimit"\\s*:\\s*true', txt)))
      stop("Layer has more features than one request returns; paging needed: ", url)
    g <- sf::st_read(tmp, quiet = TRUE)
    if (nrow(g) == 0) stop("No features returned from ", url)
    file.rename(tmp, f)

    a <- sum(as.numeric(sf::st_area(sf::st_transform(sf::st_make_valid(g), 5070)))) / 1e6
    bb <- sf::st_bbox(g)
    message(sprintf("%s: %d feature(s), %s km2, %.2f to %.2f E, %.2f to %.2f N", basename(f),
                    nrow(g), format(round(a), big.mark = ","),
                    bb["xmin"], bb["xmax"], bb["ymin"], bb["ymax"]))
  }

  edits <- vapply(names(layers), function(cutoff) {
    m <- sub("\\.geojson$", "_service.json", files[[cutoff]])
    if (!file.exists(m)) return(NA_character_)
    j <- paste(readLines(m, warn = FALSE), collapse = "")
    ms <- suppressWarnings(as.numeric(sub('.*"lastEditDate"\\s*:\\s*([0-9]+).*', "\\1", j)))
    if (is.na(ms)) NA_character_ else format(as.POSIXct(ms / 1000, origin = "1970-01-01", tz = "UTC"), "%Y-%m-%d")
  }, "")

  write_data_readme(
    out_dir,
    dataset = "Study area boundaries",
    source_url = paste(unlist(layers), collapse = " ; "),
    version = paste0("Official layers last edited (service metadata): ",
                     paste0(names(layers), " ft ", edits, collapse = ", ")),
    call = "R/download_study_boundaries.R :: get_study_boundaries()",
    notes = paste0(
      "Official project boundary (project manager, 2026-12-14): EPA Level III ecoregion 81 ",
      "Sonoran Basin and Range, Arizona only, minus land above 3000 ft or 4000 ft. ",
      "EPA_eco_l3_Sonoran_minus<cutoff>plus.geojson = one MultiPolygon, lon/lat (EPSG:4326), as served.\n",
      "Sonoran_Fire_Study_Area.gpkg (if present) = earlier exploratory polygon: Brown & Lowe ",
      "Sonoran desertscrub (AZ Upland + Lower Colorado River), clipped to EPA L3 Sonoran + Mojave; ",
      "covers California too; primary analysis domain (Mike, 2026-12-14). Official layers refine analyses.\n",
      "Settings: config.yml study_area: (boundary, elevation_cutoff_ft)."))
  invisible(files)
}
