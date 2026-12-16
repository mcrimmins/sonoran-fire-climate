# RAP 16-day herbaceous production on the PRISM 4 km grid, exported from Google Earth Engine.
#
# Why Earth Engine: RAP publishes 16-day production as rasters only there (asset
# npp-partitioned-16day-v3: 16-day NPP of annual and perennial forbs and grasses, 30 m). The
# RAP API (R/download_rap.R) gives only area means for polygons, i.e. 0.25 deg cells.
#
# What it does: for each year, converts 16-day NPP to aboveground biomass (lbs/acre) with RAP's
# own conversion (as in RAP's export scripts, Jones et al. 2021):
#     lbs/acre = NPP * 0.0001 (scale) * 2.20462 (kg C -> lb C) * 4046.86 (m2 -> acre)
#                * fANPP * 2.1276 (C -> biomass),   fANPP = 0.0129 * MAT (deg C) + 0.171
# with MAT from RAP's gridmet-MAT asset; then averages all 30 m pixels in each PRISM 4 km cell
# (Earth Engine reduceResolution, mean) and exports one GeoTIFF per year to Google Drive
# (23 periods x AFG, PFG). Nothing is fitted or corrected: RAP values, coarser grid.
# Area: the window around the exploratory polygon + rap: buffer_km (same as download_rap.R).
#
# Output (after collect): datasets: rap_16day_grid (processed)
#   rap_production16day_<afg|pfg|her>_4km.nc   one layer per 16-day period, 1986-last year,
#                                              lbs/acre, PRISM 4 km grid (EPSG:4269)
#   gee_raw/rap16_<year>.tif + rap16_<year>_bands.csv   the files as exported
#
# One-time setup (Mike):
#   1. Earth Engine access for noncommercial use: sign in at https://code.earthengine.google.com
#      with a Google account and register a Google Cloud project for noncommercial/academic use
#      (free). Put the project id in config_local.yml:  default: gee: project: "my-project-id"
#   2. Python Earth Engine API for R (reticulate), on the machine that runs this (nimbus):
#        install.packages(c("reticulate", "googledrive"))
#        reticulate::virtualenv_create("ee", packages = "earthengine-api")
#      and in ~/.Renviron:  RETICULATE_PYTHON_ENV=ee
#   3. Authenticate once (headless works: it prints a URL to open on any computer):
#        Rscript -e 'reticulate::use_virtualenv("ee"); ee <- reticulate::import("ee"); ee$Authenticate(auth_mode = "notebook")'
#   4. Google Drive token for the download step: run googledrive::drive_auth() once in an
#      interactive R session on nimbus (or download the files from Drive by hand into gee_raw/).
#
# Usage:
#   Rscript R/export_rap16day_gee.R start          # submit one export task per year (1986-last year)
#   Rscript R/export_rap16day_gee.R start 2024     # one year: test first
#   Rscript R/export_rap16day_gee.R status         # task states
#   Rscript R/export_rap16day_gee.R collect        # download from Drive, build the NetCDF stacks
# Earth Engine runs the tasks on its side (minutes to an hour or two each, a few at a time for
# noncommercial projects); nothing needs to stay running on nimbus between start and collect.
#
# The rgee package wraps the same Python API with extra setup steps; plain reticulate is used
# here because it needs only the earthengine-api Python package.

source(here::here("R/download_rap.R"))

gee_cfg <- function(cfg = load_config()) {
  g <- cfg$gee %||% list()
  g$npp16_asset <- g$npp16_asset %||% "projects/rap-data-365417/assets/npp-partitioned-16day-v3"
  g$mat_asset <- g$mat_asset %||% "projects/rap-data-365417/assets/gridmet-MAT"
  g$drive_folder <- g$drive_folder %||% "rap16day_prism4km"
  g
}

gee_dir <- function(cfg = load_config()) {
  d <- data_path("rap_16day_grid", "gee_raw", cfg = cfg)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

gee_init <- function(cfg = load_config()) {
  g <- gee_cfg(cfg)
  if (is.null(g$project)) stop("Set gee: project (your Earth Engine Cloud project id) in config_local.yml")
  if (nzchar(Sys.getenv("RETICULATE_PYTHON_ENV"))) reticulate::use_virtualenv(Sys.getenv("RETICULATE_PYTHON_ENV"), required = TRUE)
  ee <- reticulate::import("ee")
  ee$Initialize(project = g$project)
  for (a in c(g$npp16_asset, g$mat_asset)) {
    ok <- tryCatch({ ee$data$getAsset(a); TRUE }, error = function(e) FALSE)
    if (!ok) stop("Earth Engine asset not found or not readable: ", a, " (check gee: assets in config.yml)")
  }
  ee
}

# PRISM 4 km lattice (1/24 deg, NAD83) and the export window snapped to it
gee_grid <- function(cfg = load_config()) {
  w <- rap_domain(cfg)$window
  x0 <- -125.0208333333333; y1 <- 49.9375; r <- 1 / 24
  snap <- function(v, o, f) o + f((v - o) / r) * r
  list(crs = "EPSG:4269",
       transform = list(r, 0, x0, 0, -r, y1),
       region = c(snap(w[["xmin"]], x0, floor), snap(w[["ymin"]], y1, floor),
                  snap(w[["xmax"]], x0, ceiling), snap(w[["ymax"]], y1, ceiling)))
}

gee_year_image <- function(ee, year, cfg = load_config()) {
  g <- gee_cfg(cfg)
  npp <- ee$ImageCollection(g$npp16_asset)$select(list("afgNPP", "pfgNPP"))
  mat <- ee$ImageCollection(g$mat_asset)
  # MAT of that year; the latest one if RAP hasn't added that year yet
  m1 <- mat$filterDate(sprintf("%d-01-01", year), sprintf("%d-01-01", year + 1))
  matYear <- ee$Image(ee$Algorithms$If(m1$size()$gt(0), m1$first(),
                                       mat$sort("system:time_start", FALSE)$first()))
  fANPP <- matYear$multiply(0.0129)$add(0.171)
  col <- npp$filterDate(sprintf("%d-01-01", year), sprintf("%d-01-01", year + 1))
  n <- col$size()$getInfo()
  if (n == 0) stop("No 16-day images for ", year)
  bio <- col$map(reticulate::py_func(function(img) {
    img$multiply(0.0001)$multiply(2.20462)$multiply(4046.86)$multiply(fANPP)$multiply(2.1276)$
      rename(list("AFG", "PFG"))$toFloat()$copyProperties(img, list("system:time_start"))
  }))
  dates <- as.Date(as.POSIXct(unlist(bio$aggregate_array("system:time_start")$getInfo()) / 1000,
                              origin = "1970-01-01", tz = "UTC"))
  img <- ee$ImageCollection(bio)$toBands()$
    reduceResolution(reducer = ee$Reducer$mean(), maxPixels = 65535L)
  list(image = img, dates = dates, bands = unlist(img$bandNames()$getInfo()))
}

gee_tasks_file <- function(cfg = load_config()) file.path(gee_dir(cfg), "tasks.csv")

gee_start <- function(years = NULL, cfg = load_config()) {
  ee <- gee_init(cfg)
  g <- gee_cfg(cfg)
  rc <- rap_cfg(cfg)
  years <- years %||% seq(rc$start_year, rap_last_year(rc))
  grid <- gee_grid(cfg)
  region <- ee$Geometry$Rectangle(as.list(grid$region), "EPSG:4326", FALSE)
  tf <- gee_tasks_file(cfg)
  tasks <- if (file.exists(tf)) utils::read.csv(tf, stringsAsFactors = FALSE) else NULL
  for (y in years) {
    yi <- gee_year_image(ee, y, cfg)
    name <- sprintf("rap16_%d", y)
    utils::write.csv(data.frame(band = yi$bands,
                                date = rep(format(yi$dates), each = 2),
                                var = sub(".*_", "", yi$bands)),
                     file.path(gee_dir(cfg), paste0(name, "_bands.csv")), row.names = FALSE)
    task <- ee$batch$Export$image$toDrive(
      image = yi$image, description = name, folder = g$drive_folder, fileNamePrefix = name,
      region = region, crs = grid$crs, crsTransform = grid$transform, maxPixels = 1e13)
    task$start()
    rap_log("GEE: started ", name, " (", length(yi$dates), " periods), task ", task$id)
    if (!is.null(tasks)) tasks <- tasks[tasks$name != name, , drop = FALSE]
    tasks <- rbind(tasks, data.frame(name = name, year = y, task_id = task$id,
                              started = format(Sys.time(), "%Y-%m-%d %H:%M"), stringsAsFactors = FALSE))
  }
  utils::write.csv(tasks, tf, row.names = FALSE)
  invisible(tasks)
}

gee_status <- function(cfg = load_config()) {
  ee <- gee_init(cfg)
  tasks <- utils::read.csv(gee_tasks_file(cfg), stringsAsFactors = FALSE)
  tasks$state <- vapply(tasks$task_id, function(id) {
    s <- ee$data$getTaskStatus(id)[[1]]
    paste0(s$state, if (!is.null(s$error_message)) paste0(": ", s$error_message) else "")
  }, "")
  print(tasks[c("name", "state")], row.names = FALSE)
  invisible(tasks)
}

# Download finished files from Drive (googledrive) and build the NetCDF stacks.
gee_collect <- function(download = TRUE, cfg = load_config()) {
  g <- gee_cfg(cfg)
  dir <- gee_dir(cfg)
  if (download) {
    files <- googledrive::drive_ls(googledrive::drive_get(g$drive_folder), pattern = "^rap16_[0-9]{4}.*\\.tif$")
    for (i in seq_len(nrow(files))) {
      dest <- file.path(dir, files$name[i])
      if (!file.exists(dest)) googledrive::drive_download(files[i, ], dest, overwrite = TRUE)
    }
  }
  tifs <- sort(list.files(dir, "^rap16_[0-9]{4}.*\\.tif$", full.names = TRUE))
  if (length(tifs) == 0) stop("No exported files in ", dir)
  years <- sort(unique(as.integer(sub("^rap16_([0-9]{4}).*", "\\1", basename(tifs)))))
  layers <- list(AFG = list(), PFG = list())
  for (y in years) {
    # large exports can arrive split into tiles (rap16_<year>-0000000000-0000000000.tif)
    parts <- tifs[grepl(sprintf("^rap16_%d", y), basename(tifs))]
    r <- if (length(parts) > 1) terra::merge(terra::sprc(lapply(parts, terra::rast))) else terra::rast(parts)
    b <- utils::read.csv(file.path(dir, sprintf("rap16_%d_bands.csv", y)), stringsAsFactors = FALSE)
    if (terra::nlyr(r) != nrow(b)) stop(basename(parts[1]), ": ", terra::nlyr(r), " bands, expected ", nrow(b))
    for (v in c("AFG", "PFG")) {
      x <- r[[which(b$var == v)]]
      terra::time(x) <- as.Date(b$date[b$var == v])
      layers[[v]][[length(layers[[v]]) + 1]] <- x
    }
  }
  out_dir <- data_path("rap_16day_grid", cfg = cfg)
  stk <- lapply(layers, function(l) do.call(c, l))
  stk$HER <- stk$AFG + stk$PFG
  terra::time(stk$HER) <- terra::time(stk$AFG)
  for (v in names(stk)) {
    out <- file.path(out_dir, sprintf("rap_production16day_%s_4km.nc", tolower(v)))
    names(stk[[v]]) <- paste0(v, "_", format(terra::time(stk[[v]])))
    terra::writeCDF(stk[[v]], out, varname = v, unit = "lbs/acre", overwrite = TRUE, compression = 5,
                    longname = paste("RAP v3 16-day production,", v, "(mean of 30 m pixels per PRISM 4 km cell)"))
    rap_log("GEE collect: ", basename(out), " (", terra::nlyr(stk[[v]]), " periods, ", min(years), "-", max(years), ")")
  }
  invisible(out_dir)
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  what <- if (length(args)) args[1] else "status"
  yrs <- if (length(args) >= 2) as.integer(args[2]):as.integer(args[length(args)]) else NULL
  host <- Sys.info()[["nodename"]]
  tryCatch(switch(what,
    start = { gee_start(yrs); notify(sprintf("Started Earth Engine RAP 16-day exports on %s", host),
                                     title = "RAP 16-day GEE export started", important = TRUE) },
    status = gee_status(),
    collect = { gee_collect(); notify(sprintf("RAP 16-day 4 km stacks built on %s", host),
                                      title = "RAP 16-day GEE collect done", important = TRUE) },
    stop("Use start, status or collect")),
    error = function(e) {
      rap_log("GEE STOPPED: ", conditionMessage(e))
      notify(conditionMessage(e), title = "RAP 16-day GEE ERROR", priority = "high")
      stop(e)
    })
}
