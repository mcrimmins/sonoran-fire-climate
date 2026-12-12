# Download PRISM 4 km daily grids, clip to the study box, and save one
# multi-layer NetCDF per element per year:
#   <raw_dir>/prism_4km_daily/<element>/prism_<element>_4km_daily_<year>.nc
#
# Source: PRISM web service, https://services.nacse.org/prism/data/get/us/4km/<element>/<YYYYMMDD>
#   (returns one zipped COG per day; see PRISM_downloads_web_service.pdf)
# PRISM rules: a file may be downloaded at most twice in 24 h; pause between requests.
# At ~2-3 s per request, one element-year takes ~15-20 min, and the full 1981-present
# archive for 6 elements is ~2-3 days of run time. The script resumes where it stopped,
# so run it in the background over several sessions, or start with ppt only.
#
# Usage:
#   source("R/download_prism_daily.R")
#   get_prism_year("ppt", 2024)
#   get_prism_range(elements = "ppt", years = 1981:2025)

source(here::here("R/setup.R"))
suppressPackageStartupMessages(library(terra))

prism_url <- function(element, date, res = "4km") {
  sprintf("https://services.nacse.org/prism/data/get/us/%s/%s/%s",
          res, element, format(as.Date(date), "%Y%m%d"))
}

# Download one day, return a SpatRaster cropped to the bbox (or NULL on failure).
fetch_prism_day <- function(element, date, cfg, tmp_dir) {
  zip <- file.path(tmp_dir, sprintf("%s_%s.zip", element, format(date, "%Y%m%d")))
  ok <- tryCatch({
    utils::download.file(prism_url(element, date, cfg$prism$resolution), zip,
                         mode = "wb", quiet = TRUE)
    TRUE
  }, error = function(e) { message("  failed ", date, ": ", conditionMessage(e)); FALSE })
  Sys.sleep(cfg$prism$pause_seconds)
  if (!ok || !file.exists(zip) || file.size(zip) < 1000) {   # tiny file = error message, not data
    unlink(zip); return(NULL)
  }
  exdir <- file.path(tmp_dir, sub("\\.zip$", "", basename(zip)))
  utils::unzip(zip, exdir = exdir)
  tif <- list.files(exdir, pattern = "\\.tif$", full.names = TRUE)
  if (length(tif) == 0) tif <- list.files(exdir, pattern = "\\.bil$", full.names = TRUE)
  if (length(tif) == 0) return(NULL)
  r <- terra::rast(tif[1])
  b <- cfg$bbox
  r <- terra::crop(r, terra::ext(b$xmin, b$xmax, b$ymin, b$ymax))
  r <- r * 1   # force into memory before temp files are removed
  unlink(c(zip, exdir), recursive = TRUE)   # keep temp space small (/tmp may be RAM-backed)
  names(r) <- format(date, "%Y-%m-%d")
  terra::time(r) <- date
  r
}

get_prism_year <- function(element, year, overwrite = FALSE) {
  cfg <- load_config()
  out_dir <- raw_path("prism_4km_daily", element)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_file <- file.path(out_dir, sprintf("prism_%s_4km_daily_%d.nc", element, year))
  if (file.exists(out_file) && !overwrite) {
    message("exists, skipping: ", basename(out_file)); return(invisible(out_file))
  }
  start <- max(as.Date(sprintf("%d-01-01", year)), as.Date(cfg$prism$start_date))
  end <- min(as.Date(sprintf("%d-12-31", year)), Sys.Date() - 2)
  if (start > end) return(invisible(NULL))
  dates <- seq(start, end, by = "day")

  tmp_dir <- file.path(tempdir(), paste0("prism_", element, "_", year))
  dir.create(tmp_dir, showWarnings = FALSE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  message(sprintf("PRISM %s %d: %d days", element, year, length(dates)))
  days <- vector("list", length(dates))
  for (i in seq_along(dates)) {
    days[[i]] <- fetch_prism_day(element, dates[i], cfg, tmp_dir)
    if (i %% 30 == 0) message(sprintf("  %s done", format(dates[i])))
  }
  missing <- dates[vapply(days, is.null, logical(1))]
  days <- Filter(Negate(is.null), days)
  if (length(days) == 0) stop("No days downloaded for ", element, " ", year)
  stack <- terra::rast(days)

  terra::writeCDF(stack, out_file, varname = element, overwrite = TRUE, compression = 5,
                  longname = paste("PRISM daily", element, cfg$prism$resolution),
                  unit = if (element == "ppt") "mm" else if (grepl("^vpd", element)) "hPa" else "degC")
  if (length(missing) > 0) {
    writeLines(format(missing), sub("\\.nc$", "_missing_days.txt", out_file))
    warning(length(missing), " days missing for ", element, " ", year, "; rerun with overwrite = TRUE")
    notify(sprintf("%s %d saved with %d missing days (see *_missing_days.txt)", element, year, length(missing)),
           title = "PRISM download: missing days", priority = "high", tags = "warning",
           important = FALSE)   # counts toward notify$max_per_run
  } else if (isTRUE(load_config()$notify$per_year)) {
    notify(sprintf("%s %d done (%d days)", element, year, length(dates)),
           title = "PRISM download", priority = "low")
  }
  invisible(out_file)
}

get_prism_range <- function(elements = load_config()$prism$elements,
                            years = 1981:as.integer(format(Sys.Date(), "%Y"))) {
  for (el in elements) for (yr in years) get_prism_year(el, yr)
  cfg <- load_config()
  write_data_readme(
    raw_path("prism_4km_daily"),
    dataset = "PRISM daily, 4 km (AN81d), clipped to study bbox",
    source_url = "https://services.nacse.org/prism/data/get/us/4km/<element>/<YYYYMMDD>",
    version = "PRISM web service (COG), stability status as of download date",
    call = "R/download_prism_daily.R :: get_prism_range()",
    notes = paste0(
      "Clip box: ", paste(unlist(cfg$bbox), collapse = ", "), "\n",
      "One NetCDF per element per year. PRISM day = 1200 UTC to 1200 UTC (ending on the date).\n",
      "Recent months are provisional and are revised by PRISM; re-download the last ~6 months before final analyses.\n",
      "Limitations: gauge-interpolated; smooths monsoon convection in gauge-sparse desert."))
}
