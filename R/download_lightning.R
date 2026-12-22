# Download NCEI SWDI daily lightning tiles (cloud-to-ground flash counts per 0.1 deg tile per
# day, from the NLDN), clip to the study box, and save one NetCDF per year:
#   <lightning>/national/nldn-tiles-<YYYY or YYYYMM>.csv.gz        files as served (~500 MB in all)
#   <lightning>/flashes/lightning_flashes_daily_<year>.nc          0.1 deg grid, one layer per day
#   <lightning>/days/lightning_days_<year>.csv                     per day: national tile count (0 = no
#                                                                  data) and the repeat factor removed
#
# Source: https://www.ncei.noaa.gov/pub/data/swdi/database-csv/v2 : one file per year, and one per
# month for the year in progress. No login. The full lists of strikes (times, exact locations)
# are restricted NLDN data; these daily tile counts are the public version.
#
# Zero vs missing: the source lists only tiles with at least one flash. A day that appears
# anywhere in the national file is taken as observed, so box tiles not listed that day are 0.
# A day with no flash anywhere in the national file is NA for the whole box (no data, not zero).
#
# Repeated records: on some days every count in the country is a multiple of the same number
# (3 on 2018-08-15 to 08-31, 190 on 2022-01-20 to 01-24, 2 on some days in 2009-2017), while
# normally 25-65% of tiles have a count of 1. The source evidently holds each flash that many times.
# Those days are divided by the factor (config lightning: undo_repeats); national/ is untouched.
# Days where only part of the records are repeated cannot be recognised this way.
#
# DAYS ARE UTC (column ZDAY): 1700 MST the day before to 1700 MST on the stated date. Storms after
# 5 pm in Arizona are therefore counted on the NEXT date. Match fires to the flash date and the
# day after. PRISM days end at 1200 UTC, so the two days overlap by only half.
#
# Period: 1987 on. The server's 1986 file (16 KB) holds a stray file listing, not lightning data.
# Some years have days with no national data, including monsoon days (e.g. 53 days in 2025);
# see download_log.txt and the catalog page.
#
# Resumable: a file is downloaded when it is missing here or its size differs from the server's
# listing (NCEI reissues files), and a year is rebuilt only when a source file changed.
#
# Usage:
#   source("R/download_lightning.R")
#   get_lightning(2024)            # one year
#   get_lightning()                # 1987 to now
# Headless: Rscript R/run_lightning_download.R  (see that file)

source(here::here("R/setup.R"))
suppressPackageStartupMessages(library(terra))
for (p in c("data.table", "R.utils", "ncdf4")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Install the '", p, "' package first")
}

# Timestamped progress log: to the console and appended to <lightning>/download_log.txt
lightning_log <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste0(...))
  message(line)
  log_file <- data_path("lightning", "download_log.txt")
  dir.create(dirname(log_file), recursive = TRUE, showWarnings = FALSE)
  cat(line, "\n", file = log_file, append = TRUE, sep = "")
}

# Download url to dest (via dest.part) with retries; stops if every attempt fails. A file whose
# size is not `bytes` (from the server's listing) counts as a failed attempt.
lightning_fetch <- function(url, dest, cfg = load_config(), bytes = NA) {
  op <- options(timeout = max(1800, getOption("timeout"))); on.exit(options(op), add = TRUE)
  part <- paste0(dest, ".part")
  for (attempt in seq_len(cfg$lightning$retries)) {
    err <- NULL
    tryCatch(utils::download.file(url, part, mode = "wb", quiet = TRUE, method = "libcurl"),
             error = function(e) err <<- conditionMessage(e),
             warning = function(w) err <<- conditionMessage(w))
    Sys.sleep(cfg$lightning$pause_seconds)
    if (is.null(err) && !is.na(bytes) && !isTRUE(file.size(part) == bytes)) {
      err <- paste0("got ", file.size(part), " bytes, server lists ", bytes)
    }
    if (is.null(err) && isTRUE(file.size(part) > 0)) {
      if (!file.rename(part, dest)) stop("could not write ", dest)
      return(invisible(dest))
    }
    unlink(part)
    lightning_log("  attempt ", attempt, " failed for ", basename(url), ": ", err %||% "empty file")
    if (attempt < cfg$lightning$retries) Sys.sleep(20 * attempt)
  }
  stop("download failed: ", url)
}

# Files on the server: name, bytes, year, month (NA for yearly files). Where a year has a yearly file,
# its monthly files are dropped.
lightning_index <- function(cfg = load_config()) {
  f <- tempfile(fileext = ".html"); on.exit(unlink(f))
  lightning_fetch(paste0(cfg$lightning$base_url, "/"), f, cfg)
  txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
  # One table row per file: name, date modified, size in bytes
  rows <- strsplit(txt, "<tr", fixed = TRUE)[[1]]
  name_re <- "nldn-tiles-[0-9]{4}([0-9]{2})?\\.csv\\.gz"
  rows <- rows[grepl(name_re, rows)]
  if (length(rows) == 0) stop("no nldn-tiles files listed at ", cfg$lightning$base_url)
  nm <- regmatches(rows, regexpr(name_re, rows))
  size <- regmatches(rows, regexec(">\\s*([0-9]+)\\s*</td>", rows))
  size <- vapply(size, function(m) if (length(m) == 2) as.numeric(m[2]) else NA_real_, 0)
  if (anyNA(size)) lightning_log("  no file sizes in the server listing; cannot check for reissued files")
  id <- gsub("[^0-9]", "", nm)
  x <- data.frame(name = nm, bytes = size, year = as.integer(substr(id, 1, 4)),
                  month = suppressWarnings(as.integer(substr(id, 5, 6))))
  x <- x[is.na(x$month) | !x$year %in% x$year[is.na(x$month)], ]
  x[order(x$year, x$month), ]
}

# Read one national file: data.table(date, lon, lat, flashes). The header line may start with "#"
# and follow comment lines; columns are found by name.
read_lightning_tiles <- function(path) {
  con <- gzfile(path, "rt"); top <- readLines(con, n = 50, warn = FALSE); close(con)
  h <- grep("ZDAY", top, ignore.case = TRUE)
  h <- h[grepl(",", top[h])][1]
  if (is.na(h)) stop("no ZDAY header line in ", basename(path))
  cols <- toupper(trimws(strsplit(sub("^#\\s*", "", top[h]), ",")[[1]]))
  need <- c("ZDAY", "CENTERLON", "CENTERLAT", "TOTAL_COUNT")
  if (!all(need %in% cols)) stop("unexpected columns in ", basename(path), ": ", paste(cols, collapse = ", "))
  x <- data.table::fread(path, skip = h, header = FALSE, sep = ",", showProgress = FALSE)
  if (ncol(x) != length(cols)) stop(basename(path), ": ", ncol(x), " columns, header names ", length(cols))
  data.table::setnames(x, cols)
  z <- gsub("-", "", substr(as.character(x$ZDAY), 1, 10))
  u <- unique(z)
  out <- data.table::data.table(date = as.Date(u, "%Y%m%d")[match(z, u)], lon = as.numeric(x$CENTERLON),
                                lat = as.numeric(x$CENTERLAT), flashes = as.numeric(x$TOTAL_COUNT))
  if (anyNA(out)) stop(basename(path), ": ", sum(!stats::complete.cases(out)), " rows could not be read")
  out
}

# One row per day in `days`: tiles listed nationally and the number every count that day is a
# multiple of (1 = normal). Days with under 50 tiles are left at 1: too few to tell.
lightning_days <- function(x, days) {
  gcd <- function(v) { g <- v[1]; for (b in v[-1]) { while (b > 0) { t <- g %% b; g <- b; b <- t }; if (g == 1) break }; g }
  s <- x[, list(tiles = .N, factor = if (.N >= 50) gcd(unique(flashes)) else 1), by = "date"]
  k <- match(days, s$date)
  data.frame(date = days, national_tiles = ifelse(is.na(k), 0L, s$tiles[k]),
             repeat_factor = ifelse(is.na(k), 1, s$factor[k]))
}

# Tile records -> SpatRaster on the 0.1 deg grid covering the box, one layer per day in `days`.
# Every tile centre must sit on one 0.1 deg lattice (whole tenths); anything else stops the run.
grid_lightning <- function(x, days, bbox) {
  ix <- round(x$lon * 10); iy <- round(x$lat * 10)
  if (any(abs(x$lon * 10 - ix) > 0.01 | abs(x$lat * 10 - iy) > 0.01)) {
    stop("tile centres are not at whole tenths of a degree; check the source format")
  }
  cx <- seq(ceiling(bbox$xmin * 10 - 1e-6), floor(bbox$xmax * 10 + 1e-6))
  cy <- seq(floor(bbox$ymax * 10 + 1e-6), ceiling(bbox$ymin * 10 - 1e-6))   # north to south
  observed <- days %in% unique(x$date)
  m <- matrix(0, length(cx) * length(cy), length(days))
  m[, !observed] <- NA
  k <- which(ix %in% cx & iy %in% cy & x$date %in% days)
  cell <- (match(iy[k], cy) - 1) * length(cx) + match(ix[k], cx)
  id <- cbind(cell, match(x$date[k], days))
  if (anyDuplicated(id) > 0) stop("a tile is listed twice for the same day; check the source file")
  m[id] <- x$flashes[k]
  r <- terra::rast(nrows = length(cy), ncols = length(cx), nlyrs = length(days), crs = "EPSG:4326",
                   xmin = min(cx) / 10 - 0.05, xmax = max(cx) / 10 + 0.05,
                   ymin = min(cy) / 10 - 0.05, ymax = max(cy) / 10 + 0.05)
  terra::values(r) <- m
  terra::time(r) <- days
  names(r) <- format(days, "%Y-%m-%d")
  r
}

get_lightning_year <- function(year, index = lightning_index(), overwrite = FALSE) {
  cfg <- load_config()
  src <- index[index$year == year, ]
  if (nrow(src) == 0) { lightning_log("  ", year, ": no files on the server"); return(invisible(NULL)) }
  nat <- data_path("lightning", "national"); out_dir <- data_path("lightning", "flashes")
  for (d in c(nat, out_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  out_file <- file.path(out_dir, sprintf("lightning_flashes_daily_%d.nc", year))

  today <- as.Date(format(Sys.time(), "%Y-%m-%d", tz = "UTC"))
  files <- file.path(nat, src$name)
  for (i in seq_along(files)) {
    # Size unknown: fetch monthly files again (they grow), keep yearly ones
    changed <- if (is.na(src$bytes[i])) !is.na(src$month[i]) else !isTRUE(file.size(files[i]) == src$bytes[i])
    if (!file.exists(files[i]) || changed || overwrite) {
      lightning_fetch(paste0(cfg$lightning$base_url, "/", src$name[i]), files[i], cfg, src$bytes[i])
    }
  }
  if (file.exists(out_file) && !overwrite && all(file.mtime(files) <= file.mtime(out_file))) {
    message("up to date, skipping: ", basename(out_file)); return(invisible(out_file))
  }

  x <- data.table::rbindlist(lapply(files, read_lightning_tiles))
  # Today's UTC day is still filling in: leave it out
  last <- if (all(is.na(src$month))) as.Date(sprintf("%d-12-31", year)) else max(x$date)
  days <- seq(as.Date(sprintf("%d-01-01", year)), min(last, today - 1), by = "day")
  info <- lightning_days(x, days)
  if (!isTRUE(cfg$lightning$undo_repeats)) info$repeat_factor <- 1
  f <- info$repeat_factor[match(x$date, info$date)]
  x$flashes <- x$flashes / ifelse(is.na(f), 1, f)
  r <- grid_lightning(x, days, cfg$bbox)
  no_data <- days[info$national_tiles == 0]
  repeated <- info[info$repeat_factor > 1, ]
  dir.create(data_path("lightning", "days"), showWarnings = FALSE)
  utils::write.csv(info, data_path("lightning", "days", sprintf("lightning_days_%d.csv", year)), row.names = FALSE)
  if (nrow(repeated) > 0) lightning_log("  ", year, ": repeated records undone on ", nrow(repeated), " days (",
                                        paste0(repeated$date, " /", repeated$repeat_factor, collapse = ", "), ")")

  part <- sub("\\.nc$", ".part.nc", out_file)   # renamed when complete
  terra::writeCDF(r, part, varname = "flashes", overwrite = TRUE, compression = 5, prec = "integer",
                  longname = "cloud-to-ground lightning flashes per 0.1 deg tile per UTC day", unit = "count")
  if (!file.rename(part, out_file)) stop("could not write ", out_file)
  lightning_log(sprintf("  %d: %d days, %s flashes in the box, %d days without national data%s", year,
                        length(days), format(sum(terra::values(r), na.rm = TRUE), big.mark = ","), length(no_data),
                        if (length(no_data) > 0) paste0(" (", paste(utils::head(no_data, 5), collapse = ", "),
                                                        if (length(no_data) > 5) ", ..." else "", ")") else ""))
  invisible(out_file)
}

get_lightning <- function(years = NULL, overwrite = FALSE) {
  cfg <- load_config()
  index <- lightning_index(cfg)
  if (is.null(years)) years <- unique(index$year[index$year >= cfg$lightning$start_year])
  # A failed year is logged and the rest still run
  failed <- integer(0)
  for (y in years) {
    tryCatch(get_lightning_year(y, index, overwrite), error = function(e) {
      failed <<- c(failed, y); lightning_log("  ", y, " FAILED: ", conditionMessage(e)) })
  }
  write_data_readme(
    data_path("lightning"),
    dataset = "NCEI SWDI daily lightning tiles (cloud-to-ground flash counts, 0.1 deg)",
    source_url = cfg$lightning$base_url,
    version = "SWDI database-csv v2 nldn-tiles, as served on download date",
    call = "R/download_lightning.R :: get_lightning()",
    notes = paste0(
      "national/ = files as served (whole country). flashes/ = one NetCDF per year, clipped to ",
      paste(unlist(cfg$bbox), collapse = ", "), " (xmin, xmax, ymin, ymax).\n",
      "0 = no flash in that tile; NA (whole day) = the national file has no flash anywhere that day, so no data.\n",
      "Days are UTC: 1700 MST the day before to 1700 MST. Evening storms fall on the next date.\n",
      "days/ = per day: tiles listed nationally, and the factor removed where every count that day was a multiple of it (repeated records).\n",
      "Limitations: daily counts only, no times, strike points or polarity; network upgrades change ",
      "detection over the years, so do not read trends in raw counts as climate trends."))
  if (length(failed) > 0) stop("years failed: ", paste(failed, collapse = ", "), " (see download_log.txt); run again to retry")
  invisible(years)
}
