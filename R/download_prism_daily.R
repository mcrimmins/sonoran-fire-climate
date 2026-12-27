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
#   prism_missing_days()       # days left out of the files on disk
#   fill_prism_days()          # download just those days and add them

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

write_prism_year <- function(stack, file, element, cfg)
  terra::writeCDF(stack, file, varname = element, overwrite = TRUE, compression = 5,
                  longname = paste("PRISM daily", element, cfg$prism$resolution),
                  unit = if (element == "ppt") "mm" else if (grepl("^vpd", element)) "hPa" else "degC")

get_prism_year <- function(element, year, overwrite = FALSE) {
  cfg <- load_config()
  out_dir <- data_path("prism", element)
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

  write_prism_year(stack, out_file, element, cfg)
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

# Days left out of the yearly files on disk (element, date, file); reads the headers only
prism_missing_days <- function(elements = load_config()$prism$elements) {
  out <- data.frame(element = character(), date = as.Date(character()), file = character())
  for (el in elements) for (f in list.files(data_path("prism", el), "_daily_[0-9]{4}\\.nc$", full.names = TRUE)) {
    y <- sub(".*_([0-9]{4})\\.nc$", "\\1", f)
    days <- seq(as.Date(paste0(y, "-01-01")), min(as.Date(paste0(y, "-12-31")), Sys.Date() - 2), by = "day")
    have <- as.Date(terra::time(terra::rast(f)))
    if (anyNA(have)) { warning("no dates in ", basename(f)); next }
    gap <- days[!days %in% have]
    if (length(gap)) out <- rbind(out, data.frame(element = el, date = gap, file = f))
  }
  out
}

# Download only the missing days and add them to their files. A file is replaced once its new version is complete.
fill_prism_days <- function(elements = load_config()$prism$elements) {
  cfg <- load_config()
  gaps <- prism_missing_days(elements)
  if (!nrow(gaps)) { message("No missing days"); return(invisible(gaps)) }
  message(nrow(gaps), " missing day(s) in ", length(unique(gaps$file)), " file(s)")
  tmp_dir <- file.path(tempdir(), "prism_fill"); dir.create(tmp_dir, showWarnings = FALSE)
  on.exit(unlink(tmp_dir, recursive = TRUE))
  for (f in unique(gaps$file)) {
    g <- gaps[gaps$file == f, ]
    new <- Filter(Negate(is.null), lapply(seq_len(nrow(g)), function(i) fetch_prism_day(g$element[i], g$date[i], cfg, tmp_dir)))
    if (length(new)) {
      old <- terra::rast(f)
      if (!terra::compareGeom(old, new[[1]], crs = FALSE, stopOnError = FALSE)) stop("The new days are on another grid than ", basename(f))
      new <- terra::rast(new); terra::crs(new) <- terra::crs(old)
      all <- c(old, new); all <- all[[order(terra::time(all))]]
      part <- sub("\\.nc$", ".part.nc", f)
      write_prism_year(all, part, g$element[1], cfg)
      if (terra::nlyr(terra::rast(part)) != terra::nlyr(old) + terra::nlyr(new)) stop("Incomplete file: ", part)
      file.rename(part, f)
    }
    left <- nrow(g) - (if (length(new)) terra::nlyr(new) else 0)
    note <- sub("\\.nc$", "_missing_days.txt", f)
    if (left == 0) unlink(note)
    message(basename(f), ": ", nrow(g) - left, " day(s) added", if (left) paste0(", ", left, " still missing"))
  }
  invisible(gaps)
}

get_prism_range <- function(elements = load_config()$prism$elements,
                            years = 1981:as.integer(format(Sys.Date(), "%Y"))) {
  for (el in elements) for (yr in years) get_prism_year(el, yr)
  cfg <- load_config()
  write_data_readme(
    data_path("prism"),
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
