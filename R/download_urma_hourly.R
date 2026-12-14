# Download hourly URMA (with RTMA as fallback) 2.5 km surface analyses for chosen local days,
# crop to the study box, and save one NetCDF per local day:
#   <raw_dir>/urma/<year>/urma_<YYYY-MM-DD>.nc      one variable per field, 24 hourly layers each
#   <raw_dir>/urma/inventory.csv                   which product and file served each hour
#   <raw_dir>/urma/download_log.txt                progress log
#
# Source: NOAA Open Data Dissemination on AWS, public buckets, no account or key needed:
#   URMA  s3://noaa-urma-pds  (urma2p5.YYYYMMDD/urma2p5.tHHz.2dvaranl_ndfd.grb2*, from 2014-01-28)
#   RTMA  s3://noaa-rtma-pds  (rtma2p5.YYYYMMDD/rtma2p5.tHHz.2dvaranl_ndfd.grb2*, from 2013-03-19)
# URMA is the same analysis system as RTMA, rerun about 6 h later with late-arriving
# observations, so it is the better choice for looking back. RTMA fills hours URMA lacks
# (including all of 2013-03-19 to 2014-01-27). Earth Engine's NOAA/NWS/RTMA goes back to 2011
# if we ever need 2011-2013; not used here.
#
# Files changed name and grid over time; the script handles all of them:
#   *.grb2 (2013-14), *.grb2_ext (about 2014-2017, no .idx index), *.grb2_wexp (2017-, with .idx).
#   With an .idx the script fetches only the wanted fields by HTTP byte range (~6 MB per field
#   per hour); without one it downloads the whole CONUS file (~45-70 MB) and picks the fields.
#   The 2013-14 grid is a smaller CONUS domain; later grids extend it west and north on the same
#   2.54 km Lambert conformal lattice. Every hour is cropped to one fixed extent on that lattice
#   (see urma_target_grid()), so all files share one grid. WGS84 lon/lat is NOT used; the native
#   LCC grid is kept (no resampling), like gridMET and PRISM.
#   GUST is missing in early files; those hours are saved as NA for GUST and logged.
#
# Local days: a "day" here is a local standard-time day (config urma: utc_offset_hours, -7 =
# Arizona MST, no daylight time), so local day D = UTC hours D 07:00 to D+1 06:00. Layers are
# labelled with their UTC valid time.
#
# Which days: hourly data are only pulled in windows around fire dates (decision log 12/10).
# Pass dates directly, or a CSV with a `date` column plus a window (days_before/days_after).
#
# Resumable: finished days are skipped. Files are written to *.part.nc and renamed when complete.
#
# Usage:
#   source("R/download_urma_hourly.R")
#   get_urma_day(as.Date("2024-06-15"))
#   get_urma_dates(seq(as.Date("2024-06-01"), as.Date("2024-06-30"), by = "day"))
#   get_urma_dates(fire_window_dates("my_fire_dates.csv"))
# Headless: Rscript R/run_urma_download.R  (see that file)

source(here::here("R/setup.R"))
suppressPackageStartupMessages(library(terra))

urma_log <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste0(...))
  message(line)
  log_file <- data_path("urma", "download_log.txt")
  dir.create(dirname(log_file), recursive = TRUE, showWarnings = FALSE)
  cat(line, "\n", file = log_file, append = TRUE, sep = "")
}

# GRIB element -> level string as it appears in the .idx files
urma_levels <- c(TMP = "2 m above ground", DPT = "2 m above ground", SPFH = "2 m above ground",
                 UGRD = "10 m above ground", VGRD = "10 m above ground",
                 WIND = "10 m above ground", WDIR = "10 m above ground",
                 GUST = "10 m above ground", PRES = "surface", HGT = "surface",
                 TCDC = "entire atmosphere (considered as a single layer)", VIS = "surface")

urma_bucket_url <- function(product) sprintf("https://noaa-%s-pds.s3.amazonaws.com", product)

# The fixed output grid: the study bbox projected to the RTMA/URMA Lambert conformal grid and
# snapped outward to its 2539.703 m lattice (lattice origin from the 2017- "wexp" grid).
urma_target_grid <- function(cfg = load_config()) {
  crs <- "+proj=lcc +lat_0=25 +lon_0=-95 +lat_1=25 +lat_2=25 +x_0=0 +y_0=0 +R=6371200 +units=m +no_defs"
  res <- 2539.703; x0 <- -3272417.0; y0 <- -265067.4   # wexp grid corner (xmin, ymin)
  b <- cfg$bbox
  # Densify the box edges so the projected extent covers the curved edges
  s <- seq(0, 1, length.out = 50)
  lon <- c(b$xmin + s * (b$xmax - b$xmin), rep(b$xmax, 50), b$xmax - s * (b$xmax - b$xmin), rep(b$xmin, 50))
  lat <- c(rep(b$ymin, 50), b$ymin + s * (b$ymax - b$ymin), rep(b$ymax, 50), b$ymax - s * (b$ymax - b$ymin))
  p <- terra::project(cbind(lon, lat), from = "EPSG:4326", to = crs)
  e <- c(x0 + floor((min(p[, 1]) - x0) / res) * res, x0 + ceiling((max(p[, 1]) - x0) / res) * res,
         y0 + floor((min(p[, 2]) - y0) / res) * res, y0 + ceiling((max(p[, 2]) - y0) / res) * res)
  terra::rast(terra::ext(e), resolution = res, crs = crs)
}

# List the analysis files for one UTC date in one bucket: data.frame(hour, key, has_idx)
.urma_listing <- new.env()
urma_list_day <- function(product, date_utc) {
  id <- paste(product, date_utc)
  if (!is.null(.urma_listing[[id]])) return(.urma_listing[[id]])
  ymd <- format(date_utc, "%Y%m%d")
  url <- sprintf("%s/?list-type=2&prefix=%s2p5.%s/%s2p5.t", urma_bucket_url(product), product, ymd, product)
  keys <- character(0)
  for (attempt in 1:3) {
    txt <- tryCatch(paste(readLines(url, warn = FALSE), collapse = ""), error = function(e) NULL)
    if (!is.null(txt)) {
      keys <- regmatches(txt, gregexpr("(?<=<Key>)[^<]+", txt, perl = TRUE))[[1]]
      break
    }
    Sys.sleep(10 * attempt)
  }
  if (is.null(txt)) stop("could not list ", product, " files for ", ymd)
  pat <- "\\.t([0-9]{2})z\\.2dvaranl_ndfd\\.grb2(_wexp|_ext)?$"
  dat <- keys[grepl(pat, keys)]
  out <- data.frame(hour = as.integer(sub(paste0(".*", pat), "\\1", dat)), key = dat,
                    has_idx = if (length(dat)) paste0(dat, ".idx") %in% keys else logical(0), stringsAsFactors = FALSE)
  # If an hour has more than one file, prefer _wexp, then _ext, then plain .grb2
  rank <- ifelse(grepl("_wexp$", out$key), 1, ifelse(grepl("_ext$", out$key), 2, 3))
  out <- out[order(out$hour, rank), ]
  out <- out[!duplicated(out$hour), ]
  .urma_listing[[id]] <- out
  out
}

urma_fetch <- function(url, dest, range = NULL, timeout = 600) {
  h <- curl::new_handle(timeout = timeout, connecttimeout = 30)
  if (!is.null(range)) curl::handle_setopt(h, range = range)
  for (attempt in 1:3) {
    ok <- tryCatch({ curl::curl_download(url, dest, handle = h, quiet = TRUE); TRUE },
                   error = function(e) { urma_log("    fetch attempt ", attempt, " failed: ",
                                                  conditionMessage(e)); FALSE })
    if (ok && file.exists(dest) && file.size(dest) > 1000) return(TRUE)
    Sys.sleep(15 * attempt)
  }
  FALSE
}

# Fetch the wanted fields for one hour into a small GRIB2 file. Returns list(path, vars) or NULL.
urma_get_hour_grib <- function(product, row, vars, tmp_dir) {
  base <- urma_bucket_url(product)
  dest <- file.path(tmp_dir, sprintf("%s_%02d.grb2", product, row$hour))
  if (row$has_idx) {
    idx_txt <- tryCatch(readLines(paste0(base, "/", row$key, ".idx"), warn = FALSE), error = function(e) NULL)
    if (!is.null(idx_txt) && length(idx_txt) > 0) {
      f <- do.call(rbind, lapply(strsplit(idx_txt, ":"), function(z) z[1:5]))
      idx <- data.frame(n = as.integer(f[, 1]), start = as.numeric(f[, 2]), var = f[, 4], level = f[, 5],
                        stringsAsFactors = FALSE)
      idx$end <- c(idx$start[-1] - 1, NA)
      want <- which(idx$var %in% vars & idx$level == urma_levels[idx$var])
      want <- want[!duplicated(idx$var[want])]
      if (length(want) == 0) return(NULL)
      # Merge neighbouring records into single byte ranges (S3 serves one range per request)
      runs <- split(want, cumsum(c(1, diff(want) != 1)))
      parts <- character(0)
      for (k in seq_along(runs)) {
        r <- runs[[k]]
        rng <- paste0(format(idx$start[min(r)], scientific = FALSE), "-",
                      ifelse(is.na(idx$end[max(r)]), "", format(idx$end[max(r)], scientific = FALSE)))
        pf <- paste0(dest, ".", k)
        if (!urma_fetch(paste0(base, "/", row$key), pf, range = rng)) return(NULL)
        parts <- c(parts, pf)
      }
      con <- file(dest, "wb")
      for (pf in parts) writeBin(readBin(pf, "raw", file.size(pf)), con)
      close(con); unlink(parts)
      return(list(path = dest, vars = idx$var[want]))
    }
  }
  # No index: whole file, fields picked when read
  if (!urma_fetch(paste0(base, "/", row$key), dest, timeout = 1200)) return(NULL)
  list(path = dest, vars = NULL)
}

# Read one hour's GRIB, keep wanted fields, crop to the target grid. Returns named list of SpatRaster.
urma_read_hour <- function(g, vars, target) {
  r <- terra::rast(g$path)
  meta <- paste(terra::describe(g$path, options = "json"), collapse = "")
  el <- regmatches(meta, gregexpr('(?<="GRIB_ELEMENT":")[^"]*', meta, perl = TRUE))[[1]]
  if (length(el) != terra::nlyr(r)) stop("could not read GRIB element names")
  out <- list()
  for (v in vars) {
    i <- which(el == v)[1]
    if (is.na(i)) next
    x <- r[[i]]
    # Same lattice across grid versions; earth radius in the CRS differs slightly (6371229 vs
    # 6371200 m, < 10 m shift here), so crop in the file's own CRS, then stamp the target grid.
    x <- terra::crop(x, terra::ext(target), snap = "near")
    if (terra::nrow(x) != terra::nrow(target) || terra::ncol(x) != terra::ncol(target)) {
      stop(sprintf("cropped %s is %dx%d, expected %dx%d", v, terra::nrow(x), terra::ncol(x),
                   terra::nrow(target), terra::ncol(target)))
    }
    x <- terra::rast(target, vals = terra::values(x, mat = FALSE))
    out[[v]] <- x
  }
  out
}

get_urma_day <- function(day, overwrite = FALSE) {
  cfg <- load_config(); uc <- cfg$urma
  day <- as.Date(day)
  vars <- unlist(uc$vars)
  out_dir <- data_path("urma", format(day, "%Y"))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_file <- file.path(out_dir, sprintf("urma_%s.nc", format(day, "%Y-%m-%d")))
  if (file.exists(out_file) && !overwrite) {
    message("exists, skipping: ", basename(out_file)); return(invisible(out_file))
  }
  target <- urma_target_grid(cfg)
  t0 <- Sys.time()
  # UTC valid times for local day D (standard time, no DST)
  times <- as.POSIXct(paste(day, "00:00"), tz = "UTC") - uc$utc_offset_hours * 3600 + (0:23) * 3600
  tmp_dir <- file.path(tempdir(), paste0("urma_", day))
  dir.create(tmp_dir, showWarnings = FALSE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  layers <- setNames(vector("list", length(vars)), vars)
  inv <- data.frame()
  for (k in seq_along(times)) {
    tt <- times[k]
    d_utc <- as.Date(tt, tz = "UTC"); hr <- as.integer(format(tt, "%H", tz = "UTC"))
    got <- NULL; src <- NA_character_; key <- NA_character_
    for (product in unlist(uc$products)) {
      lst <- tryCatch(urma_list_day(product, d_utc), error = function(e) {
        urma_log("  ", conditionMessage(e)); NULL })
      if (is.null(lst)) next
      row <- lst[lst$hour == hr, ]
      if (nrow(row) == 0) next
      g <- urma_get_hour_grib(product, row[1, ], vars, tmp_dir)
      if (is.null(g)) next
      got <- tryCatch(urma_read_hour(g, vars, target), error = function(e) {
        urma_log("    ", product, " ", format(tt, "%Y-%m-%d %HZ"), " unreadable: ", conditionMessage(e)); NULL })
      unlink(g$path)
      if (!is.null(got) && length(got) > 0) { src <- product; key <- row$key[1]; break }
    }
    missing_vars <- setdiff(vars, names(got))
    for (v in vars) {
      x <- if (v %in% names(got)) got[[v]] else terra::rast(target, vals = NA_real_)
      terra::time(x) <- tt
      layers[[v]] <- c(layers[[v]], list(x))
    }
    inv <- rbind(inv, data.frame(local_date = format(day), valid_time_utc = format(tt, "%Y-%m-%d %H:%M"),
                                 product = src, key = key,
                                 missing = paste(missing_vars, collapse = " "), stringsAsFactors = FALSE))
    if (is.na(src)) urma_log("  ", format(tt, "%Y-%m-%d %HZ"), ": no URMA or RTMA analysis found")
  }
  n_ok <- sum(!is.na(inv$product))
  if (n_ok == 0) {
    urma_log("  ", day, ": no hours available; nothing saved")
    return(invisible(NULL))
  }

  s <- terra::sds(lapply(layers, function(l) { x <- terra::rast(l); names(x) <- format(terra::time(x), "%Y-%m-%dT%HZ"); x }))
  names(s) <- vars
  units <- c(TMP = "degC", DPT = "degC", SPFH = "kg/kg", UGRD = "m/s", VGRD = "m/s", WIND = "m/s",
             WDIR = "degrees_from", GUST = "m/s", PRES = "Pa", HGT = "m", TCDC = "%", VIS = "m")
  terra::units(s) <- unname(units[vars])
  terra::longnames(s) <- paste("URMA/RTMA 2.5 km analysis", vars)
  part <- sub("\\.nc$", ".part.nc", out_file)
  terra::writeCDF(s, part, overwrite = TRUE, compression = 5)
  file.rename(part, out_file)

  inv_file <- data_path("urma", "inventory.csv")
  utils::write.table(inv, inv_file, sep = ",", row.names = FALSE, append = file.exists(inv_file),
                     col.names = !file.exists(inv_file))
  mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  prods <- paste(names(table(inv$product)), table(inv$product), sep = " x", collapse = ", ")
  gaps <- sum(nzchar(inv$missing))
  urma_log(sprintf("  %s: %d of 24 hours (%s)%s in %s min", day, n_ok, prods,
                   if (gaps > 0) sprintf(", %d hours missing some fields", gaps) else "", mins))
  invisible(out_file)
}

# Dates to download: every fire date in a CSV (column `date`) plus a window around it.
fire_window_dates <- function(csv, before = load_config()$urma$days_before,
                              after = load_config()$urma$days_after, date_col = "date") {
  d <- as.Date(utils::read.csv(csv, stringsAsFactors = FALSE)[[date_col]])
  d <- d[!is.na(d)]
  out <- unique(as.Date(unlist(lapply(d, function(x) seq(x - before, x + after, by = "day"))),
                        origin = "1970-01-01"))
  sort(out[out >= as.Date(load_config()$urma$start_date)])
}

get_urma_dates <- function(dates) {
  dates <- sort(unique(as.Date(dates)))
  for (i in seq_along(dates)) {
    get_urma_day(dates[i])
    if (i %% 100 == 0) notify(sprintf("%d of %d days done (through %s)", i, length(dates), dates[i]),
                              title = "URMA download: progress", priority = "low")
  }
  cfg <- load_config()
  write_data_readme(
    data_path("urma"),
    dataset = "URMA (RTMA fallback) hourly 2.5 km surface analyses, local days around fire dates",
    source_url = "s3://noaa-urma-pds and s3://noaa-rtma-pds (NOAA Open Data Dissemination, AWS)",
    version = "Operational analyses as archived; system version changes over time (see inventory.csv keys)",
    call = "R/download_urma_hourly.R :: get_urma_dates()",
    notes = paste0(
      "One NetCDF per local standard-time day (UTC offset ", cfg$urma$utc_offset_hours, " h), ",
      "variables ", paste(unlist(cfg$urma$vars), collapse = ", "), ", 24 hourly layers each, ",
      "labelled by UTC valid time.\n",
      "Grid: native NDFD 2.5 km Lambert conformal (lat_0 25, lon_0 -95, lat_1 = lat_2 = 25), ",
      "fixed extent covering bbox ", paste(unlist(cfg$bbox), collapse = ", "), ". Not resampled.\n",
      "Units: TMP/DPT degC, winds m/s, WDIR degrees (from), SPFH kg/kg.\n",
      "inventory.csv: which product (urma or rtma) and file served each hour; missing fields.\n",
      "Limitations: analysis leans on the model first guess where stations are sparse (much of the ",
      "low desert), so RH and wind extremes are smoothed; analysis system versions change over time ",
      "(inhomogeneous, not for trends); GUST absent in early files."))
}
