# Download PRISM 4 km monthly grids back to January 1895, clip to the study box, and save one
# NetCDF per element per year (12 layers, one per month):
#   <datasets: prism_monthly>/<element>/prism_<element>_4km_monthly_<year>.nc
# Same elements, grid and clip box as the daily data (R/download_prism_daily.R). ppt is the monthly
# total (mm); the other elements are monthly means (degC, hPa). Layers are dated the 1st of the month.
#
# Source: PRISM web service, https://services.nacse.org/prism/data/get/us/4km/<element>/<YYYYMM>
#   (one zipped grid per month; https://www.prism.oregonstate.edu/documents/PRISM_downloads_web_service.pdf)
# PRISM rules: after a file has been downloaded twice in 24 h it is blocked for that period, and
# repeated excess can block the IP address; pause between requests.
#
# Rerunning is safe and is also how the data are updated. Each year file has a list of its months and
# when each was downloaded (<file>_months.csv), and a rerun downloads only:
#   - months not in the file yet (failed before, or released since: the current year fills up), and
#   - months that PRISM could still have been revising when we downloaded them (younger than
#     prism_monthly: stable_after_months), unless they were downloaded in the last 24 h.
# overwrite = TRUE downloads everything again (for a new PRISM version).
#
# Usage:
#   source("R/download_prism_monthly.R")
#   get_prism_monthly_year("ppt", 1895)
#   get_prism_monthly_range(elements = "ppt", years = 1895:2026)
#   prism_monthly_gaps()     # months missing from the files on disk
#   x <- prism_monthly("ppt", 1895:2025)   # one SpatRaster, one layer per month

source(here::here("R/setup.R"))
suppressPackageStartupMessages(library(terra))

.pm_state <- new.env()   # failed requests in a row

prism_monthly_url <- function(element, month, res = "4km") {
  sprintf("https://services.nacse.org/prism/data/get/us/%s/%s/%s", res, element, format(month, "%Y%m"))
}

prism_monthly_file <- function(element, year, cfg = load_config()) {
  data_path("prism_monthly", element, sprintf("prism_%s_%s_monthly_%d.nc", element, cfg$prism$resolution, year),
            cfg = cfg)
}

pm_months_file <- function(nc) sub("\\.nc$", "_months.csv", nc)

# First day of the month n months after the month of d
add_months <- function(d, n) {
  m <- as.integer(format(d, "%Y")) * 12L + as.integer(format(d, "%m")) - 1L + as.integer(n)
  as.Date(sprintf("%d-%02d-01", m %/% 12L, m %% 12L + 1L))
}

# Months PRISM should have for a year: from start_month to the last finished month
expected_months <- function(year, cfg = load_config(), today = Sys.Date()) {
  m <- as.Date(sprintf("%d-%02d-01", as.integer(year), 1:12))
  m[m >= as.Date(paste0(cfg$prism_monthly$start_month, "-01")) & m <= add_months(today, -1)]
}

# Download one month: a SpatRaster cropped to the box, or NULL. newest = TRUE for the month that
# PRISM may simply not have released yet, which is not counted as a failure.
fetch_prism_month <- function(element, month, cfg, tmp_dir, newest = FALSE) {
  id <- paste(element, format(month, "%Y-%m"))
  url <- prism_monthly_url(element, month, cfg$prism$resolution)
  zip <- file.path(tmp_dir, sprintf("%s_%s.zip", element, format(month, "%Y%m")))
  exdir <- sub("\\.zip$", "", zip)
  on.exit(unlink(c(zip, exdir), recursive = TRUE))
  why <- NULL
  # One retry, and only when the connection failed: a second full download would count toward
  # PRISM's limit of two per file per day.
  for (attempt in 1:2) {
    why <- tryCatch({
      suppressWarnings(utils::download.file(url, zip, mode = "wb", quiet = TRUE))
      NULL
    }, error = function(e) conditionMessage(e), warning = function(w) conditionMessage(w))
    Sys.sleep(cfg$prism$pause_seconds)
    if (is.null(why) || grepl("HTTP status was '4", why)) break
  }
  r <- NULL
  if (is.null(why)) {
    # An error comes back as a short text or web page instead of a zip
    if (!identical(readBin(zip, "raw", 2), charToRaw("PK"))) {
      why <- paste("not a zip file; the server said:",
                   substr(gsub("[^[:print:]]+", " ", rawToChar(Filter(function(b) b != 0, readBin(zip, "raw", 300)))), 1, 200))
    } else {
      r <- tryCatch({
        utils::unzip(zip, exdir = exdir)
        f <- list.files(exdir, pattern = "\\.(tif|bil)$", full.names = TRUE)
        if (length(f) == 0) stop("no grid in the zip file")
        b <- cfg$bbox
        x <- terra::crop(terra::rast(f[1]), terra::ext(b$xmin, b$xmax, b$ymin, b$ymax)) * 1   # * 1: into memory
        if (all(is.na(terra::values(x)))) stop("grid has no values in the box")
        names(x) <- format(month, "%Y-%m")
        terra::time(x) <- month
        x
      }, error = function(e) { why <<- conditionMessage(e); NULL })
    }
  }
  if (!is.null(r)) {
    .pm_state$failed <- 0
  } else if (newest) {
    message("  ", id, " not available yet (", why, ")")
  } else {
    message("  failed ", id, ": ", why)
    .pm_state$failed <- (.pm_state$failed %||% 0) + 1
  }
  r
}

# Months already in a year file: data.frame(month, downloaded). A file without its list counts as
# downloaded when it was written.
pm_on_disk <- function(nc) {
  if (!file.exists(nc)) return(data.frame(month = as.Date(character()), downloaded = as.POSIXct(character(), tz = "UTC")))
  have <- as.Date(terra::time(terra::rast(nc)))
  when <- rep(as.POSIXct(format(file.mtime(nc), tz = "UTC", "%Y-%m-%d %H:%M:%S"), tz = "UTC"), length(have))
  if (file.exists(pm_months_file(nc))) {
    log <- utils::read.csv(pm_months_file(nc), stringsAsFactors = FALSE)
    i <- match(format(have, "%Y-%m"), log$month)
    t <- as.POSIXct(log$downloaded_utc[i], format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
    when[!is.na(t)] <- t[!is.na(t)]
  }
  data.frame(month = have, downloaded = when)
}

# Months of a year to download now, given what is on disk
pm_months_needed <- function(year, disk, cfg = load_config(), now = Sys.time()) {
  want <- expected_months(year, cfg, as.Date(now))
  i <- match(want, disk$month)
  settled <- as.Date(disk$downloaded[i]) >= add_months(want, cfg$prism_monthly$stable_after_months + 1)
  recent <- difftime(now, disk$downloaded[i], units = "hours") < 24
  want[is.na(i) | !(settled | recent)]
}

get_prism_monthly_year <- function(element, year, overwrite = FALSE, cfg = load_config()) {
  out_file <- prism_monthly_file(element, year, cfg)
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  disk <- pm_on_disk(out_file)
  need <- if (overwrite) expected_months(year, cfg) else pm_months_needed(year, disk, cfg)
  if (length(need) == 0) return(invisible(out_file))

  old_timeout <- options(timeout = max(120, getOption("timeout")))
  tmp_dir <- tempfile(paste0("prism_monthly_", element, "_", year, "_"))
  dir.create(tmp_dir)
  on.exit({ options(old_timeout); unlink(tmp_dir, recursive = TRUE) }, add = TRUE)

  message(sprintf("PRISM monthly %s %d: %d months", element, year, length(need)))
  newest <- add_months(Sys.Date(), -1)
  max_failed <- cfg$prism_monthly$max_failures
  new <- list(); when <- list()
  for (m in as.list(need)) {
    if ((.pm_state$failed %||% 0) >= max_failed) break
    r <- fetch_prism_month(element, m, cfg, tmp_dir, newest = m == newest)
    if (!is.null(r)) {
      new[[format(m, "%Y-%m")]] <- r
      when[[format(m, "%Y-%m")]] <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
    }
  }

  if (length(new) > 0) {
    log <- data.frame(month = names(new), downloaded_utc = unlist(when, use.names = FALSE))
    # Keep the months that were not downloaded again
    keep <- which(!format(disk$month, "%Y-%m") %in% names(new))
    if (length(keep) > 0) {
      old <- terra::rast(out_file)[[keep]] * 1
      if (!terra::compareGeom(old, new[[1]], stopOnError = FALSE)) {
        stop(basename(out_file), " is on a different grid or box than the new months; ",
             "download the year again with overwrite = TRUE")
      }
      for (k in seq_along(keep)) new[[format(disk$month[keep[k]], "%Y-%m")]] <- old[[k]]
      log <- rbind(log, data.frame(month = format(disk$month[keep], "%Y-%m"),
                                   downloaded_utc = format(disk$downloaded[keep], "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")))
    }
    new <- new[order(names(new))]
    log <- log[order(log$month), ]
    stack <- terra::rast(unname(new))
    names(stack) <- log$month
    terra::time(stack) <- as.Date(paste0(log$month, "-01"))
    part <- sub("\\.nc$", ".part.nc", out_file)   # finished files only ever appear whole
    terra::writeCDF(stack, part, varname = element, overwrite = TRUE, compression = 5,
                    longname = paste("PRISM monthly", if (element == "ppt") "total" else "mean", element, cfg$prism$resolution),
                    unit = if (element == "ppt") "mm" else if (grepl("^vpd", element)) "hPa" else "degC")
    if (!file.rename(part, out_file)) stop("could not write ", out_file)
    utils::write.csv(log, pm_months_file(out_file), row.names = FALSE)
  }
  if ((.pm_state$failed %||% 0) >= max_failed) {
    .pm_state$failed <- 0
    stop(max_failed, " requests in a row failed, last at ", element, " ", year,
         ". PRISM may be down or refusing this computer; wait a day, then run the same command to resume")
  }
  invisible(out_file)
}

# Months missing from the files on disk (the newest month only counts once PRISM has released it).
prism_monthly_gaps <- function(elements = load_config()$prism$elements, years = NULL, cfg = load_config()) {
  first <- as.integer(substr(cfg$prism_monthly$start_month, 1, 4))
  years <- years %||% first:as.integer(format(Sys.Date(), "%Y"))
  newest <- add_months(Sys.Date(), -1)
  out <- lapply(elements, function(el) lapply(years, function(y) {
    miss <- setdiff(format(expected_months(y, cfg), "%Y-%m"), format(pm_on_disk(prism_monthly_file(el, y, cfg))$month, "%Y-%m"))
    miss <- setdiff(miss, format(newest, "%Y-%m"))
    if (length(miss) > 0) data.frame(element = el, month = miss)
  }))
  out <- do.call(rbind, unlist(out, recursive = FALSE))
  if (is.null(out)) data.frame(element = character(), month = character()) else out
}

# All months of one element as one SpatRaster (layer names "1895-01", time = 1st of the month)
prism_monthly <- function(element, years = NULL, cfg = load_config()) {
  f <- list.files(data_path("prism_monthly", element, cfg = cfg), "_monthly_[0-9]{4}\\.nc$", full.names = TRUE)
  y <- as.integer(sub(".*_([0-9]{4})\\.nc$", "\\1", f))
  if (!is.null(years)) f <- f[y %in% years]
  if (length(f) == 0) stop("no PRISM monthly files for ", element)
  r <- terra::rast(sort(f))
  names(r) <- format(as.Date(terra::time(r)), "%Y-%m")
  r
}

get_prism_monthly_range <- function(elements = load_config()$prism$elements, years = NULL, overwrite = FALSE) {
  cfg <- load_config()
  years <- years %||% as.integer(substr(cfg$prism_monthly$start_month, 1, 4)):as.integer(format(Sys.Date(), "%Y"))
  b <- unlist(cfg$bbox)
  write_data_readme(
    data_path("prism_monthly"),
    dataset = "PRISM monthly, 4 km (AN81m to 2020, AN91m from 2021), clipped to study bbox",
    source_url = "https://services.nacse.org/prism/data/get/us/4km/<element>/<YYYYMM>",
    version = "PRISM web service; download time of every month in <file>_months.csv",
    call = "R/download_prism_monthly.R :: get_prism_monthly_range()",
    notes = paste0(
      "Clip box: ", paste(b, collapse = ", "), "\n",
      "One NetCDF per element per year, one layer per month dated the 1st. ppt = monthly total (mm); others = monthly means.\n\n",
      "Cautions (PRISM_datasets.pdf):\n",
      "- Dew point and VPD station data start in the 1930s at the earliest, most in the 1940s. Earlier values are\n",
      "  estimated from temperature and precipitation, so they are not independent evidence about humidity.\n",
      "- Stations, instruments and observation times changed; PRISM says multi-decadal trends need care.\n",
      "- Precipitation is version M2 before 1981 and M3 from 1981; temperature uses new normals from 2021.\n",
      "- Months less than about 6 months old are still revised; rerunning the script replaces them.\n"))
  for (el in elements) for (yr in years) get_prism_monthly_year(el, yr, overwrite = overwrite, cfg = cfg)
  invisible(prism_monthly_gaps(elements, years, cfg))
}
