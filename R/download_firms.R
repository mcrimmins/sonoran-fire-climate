# Download NASA FIRMS active fire detections (MODIS 1 km, VIIRS 375 m) for the study box: where and
# when a satellite saw something burning, up to several times a day.
#   <firms>/pieces/<SOURCE>/<year>/<SOURCE>_<yyyymmdd>_<days>.csv.gz   files as served, lower 48 states
#   <firms>/detections/firms_<SENSOR>_<year>.csv.gz                    detections in the download box
#   <firms>/days/firms_days_<SENSOR>_<year>.csv                        per day: detections in the lower
#                                                                      48 and in the box (0 and 0 = no data)
#
# Source: FIRMS area API, https://firms.modaps.eosdis.nasa.gov/api/area/ . Needs a free MAP_KEY
# (https://firms.modaps.eosdis.nasa.gov/api/map_key/) in ~/.Renviron as FIRMS_MAP_KEY=... ; never in
# git (this repo is public). The key is part of the request address, so messages here are masked.
#
# Sensors (config firms: sensors) and first day in FIRMS:
#   MODIS         2000-11-01  Terra (about 10:30 am/pm) + Aqua (about 1:30 am/pm), 1 km pixels.
#                             Terra stopped 2026-12-01.
#   VIIRS_SNPP    2012-01-20  about 1:30 am/pm, 375 m. Ended 2026-11-02.
#   VIIRS_NOAA20  2018-04-01  same orbit, about 50 minutes from S-NPP.
#   VIIRS_NOAA21  2023-03-01 or later (whatever FIRMS lists)  same orbit.
# Overpass times above are nominal solar times. In the 2021 data for our box, detections fall at 1-4 am and
# 12-3 pm MST (S-NPP, NOAA-20, Aqua) and at 10 am-1 pm and 9 pm-midnight MST (Terra).
# Science-quality data (source SP) are used where FIRMS has them; later dates come from the
# near-real-time feed (NRT) and are replaced on a later run, about 5 months on.
#
# Why the lower 48 and not just our box: FIRMS lists detections only. A day with none in the box can be
# a quiet day or a satellite outage. A day with none in the whole lower 48 is almost surely an outage.
#
# Times: FIRMS gives the overpass time in UTC. date_local / time_local are Arizona time (MST, UTC-7,
# all year), for matching to local fire dates and hourly weather. An evening overpass falls on the next
# UTC date.
#
# What a detection is: the centre of a pixel that held something hot at the overpass, not a fire
# perimeter or a burned area. Fires that are small, short, under cloud or active between overpasses are
# missed. Column type (SP only): 0 vegetation fire, 1 volcano, 2 other static land source (smelters,
# industry), 3 offshore. Farm burning counts as type 0 (Imperial, Yuma and Gila valleys stand out).
# Nothing is dropped here; read_firms() filters.
#
# Resumable: pieces on disk are never fetched again, and a year's table is rebuilt only when it has
# newer pieces. gsi-pheno-regions step 62 names its pieces the same way over the same box, so
# its <data_root>/_shared/raw/fire/firms/<SOURCE>/ folders can be copied into pieces/ to save time.
#
# Usage:
#   source("R/download_firms.R")
#   get_firms(2024, "VIIRS_SNPP")          # one sensor-year
#   get_firms()                            # every sensor, full record
#   d <- read_firms(2020:2024)             # likely vegetation fires, low confidence dropped
# Headless: Rscript R/run_firms_download.R  (see that file)

source(here::here("R/setup.R"))
for (p in c("data.table", "R.utils", "httr")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Install the '", p, "' package first")
}

# Timestamped progress log: to the console and appended to <firms>/download_log.txt
firms_log <- function(...) {
  line <- firms_mask(paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste0(...)))
  message(line)
  log_file <- data_path("firms", "download_log.txt")
  dir.create(dirname(log_file), recursive = TRUE, showWarnings = FALSE)
  cat(line, "\n", file = log_file, append = TRUE, sep = "")
}

# ---- API ---------------------------------------------------------------------------------

firms_key <- function() {
  key <- Sys.getenv("FIRMS_MAP_KEY")
  if (!nzchar(key)) stop("FIRMS_MAP_KEY is not set. Get a free key at ",
                         "https://firms.modaps.eosdis.nasa.gov/api/map_key/, add FIRMS_MAP_KEY=<key> to ",
                         "~/.Renviron and restart R", call. = FALSE)
  key
}
firms_mask <- function(x) {
  key <- Sys.getenv("FIRMS_MAP_KEY")
  if (nzchar(key)) gsub(key, "<MAP_KEY>", x, fixed = TRUE) else x
}

# Text of one API address. `ok` is the pattern a good answer starts with. Server trouble is retried;
# reaching the key's limit (5,000 transactions per 10 minutes) waits; any other answer stops the run,
# because every later request would fail the same way (class firms_rejected).
firms_get <- function(url, ok, cfg = load_config()) {
  fc <- cfg$firms; waits <- 0; attempt <- 0; err <- ""
  while (attempt < fc$retries) {
    r <- tryCatch(httr::GET(url, httr::timeout(fc$timeout_seconds),
                            httr::user_agent("sonoran-fire-climate/R")),
                  error = function(e) e)
    Sys.sleep(fc$pause_seconds)
    if (inherits(r, "error")) {
      err <- conditionMessage(r)
    } else {
      txt <- httr::content(r, as = "text", encoding = "UTF-8")
      if (is.na(txt) || is.null(txt)) txt <- ""
      code <- httr::status_code(r)
      if (code == 200 && grepl(ok, txt)) return(txt)
      err <- paste0("HTTP ", code, ": ", substr(gsub("\\s+", " ", txt), 1, 200))
      if (code == 429 || grepl("transaction limit|exceed", txt, ignore.case = TRUE)) {
        waits <- waits + 1
        if (waits > 6) stop("FIRMS transaction limit still reached after an hour", call. = FALSE)
        firms_log("  transaction limit reached; waiting 10 min"); Sys.sleep(600)
        next
      }
      if (code < 500) {
        stop(structure(class = c("firms_rejected", "error", "condition"),
                       list(message = firms_mask(paste("FIRMS rejected the request:", err)), call = NULL)))
      }
    }
    attempt <- attempt + 1
    firms_log("  attempt ", attempt, " failed: ", err)
    if (attempt < fc$retries) Sys.sleep(fc$retry_wait_seconds * attempt)
  }
  stop(firms_mask(paste("FIRMS request failed:", err)), call. = FALSE)
}

# Dates FIRMS holds per source: data.frame(data_id, min_date, max_date)
firms_availability <- function(cfg = load_config()) {
  txt <- firms_get(sprintf("%s/data_availability/csv/%s/ALL", cfg$firms$api_url, firms_key()), "^data_id", cfg)
  a <- utils::read.csv(text = txt, stringsAsFactors = FALSE)
  a$min_date <- as.Date(a$min_date); a$max_date <- as.Date(a$max_date)
  a
}

# ---- Which pieces make up a sensor-year --------------------------------------------------

# Request windows for one sensor-year: data.frame(source, start, days, file), or NULL if FIRMS has
# nothing. SP to its last day, NRT after it. The last two days are left for a later run (still filling).
firms_plan <- function(sensor, year, avail, cfg = load_config(), today = Sys.Date()) {
  y0 <- as.Date(sprintf("%d-01-01", year)); y1 <- min(as.Date(sprintf("%d-12-31", year)), today - 2)
  sp <- avail[avail$data_id == paste0(sensor, "_SP"), ]
  nrt <- avail[avail$data_id == paste0(sensor, "_NRT"), ]
  win <- function(src, from, to) {
    if (from > to) return(NULL)
    s <- seq(from, to, by = cfg$firms$window_days)
    n <- as.integer(pmin(cfg$firms$window_days, as.numeric(to - s) + 1))
    data.frame(source = src, start = s, days = n,
               file = data_path("firms", "pieces", src, format(s, "%Y"),
                                sprintf("%s_%s_%02d.csv.gz", src, format(s, "%Y%m%d"), n), cfg = cfg))
  }
  rbind(if (nrow(sp) == 1) win(sp$data_id, max(y0, sp$min_date), min(y1, sp$max_date)),
        if (nrow(nrt) == 1) win(nrt$data_id, max(y0, nrt$min_date, if (nrow(sp) == 1) sp$max_date + 1),
                                min(y1, nrt$max_date)))
}

fetch_firms_piece <- function(source, start, days, file, cfg = load_config()) {
  a <- cfg$firms$area
  url <- sprintf("%s/area/csv/%s/%s/%s/%d/%s", cfg$firms$api_url, firms_key(), source,
                 paste(a$xmin, a$ymin, a$xmax, a$ymax, sep = ","), days, format(start, "%Y-%m-%d"))
  txt <- firms_get(url, "^latitude", cfg)
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  part <- paste0(file, ".part")
  con <- gzfile(part, "w"); writeLines(txt, con, sep = ""); close(con)
  if (!file.rename(part, file)) stop("could not write ", file)
  invisible(file)
}

# ---- Tables ------------------------------------------------------------------------------

# One piece as served -> common columns for MODIS and VIIRS (NULL if it has no detections)
read_firms_piece <- function(file, sensor, source) {
  x <- data.table::fread(file, colClasses = list(character = c("acq_time", "acq_date", "satellite", "confidence", "version")),
                         showProgress = FALSE)
  modis <- sensor == "MODIS"
  need <- c("latitude", "longitude", "scan", "track", "acq_date", "acq_time", "satellite", "confidence",
            "version", "frp", "daynight", if (modis) c("brightness", "bright_t31") else c("bright_ti4", "bright_ti5"))
  if (!all(need %in% names(x))) stop("unexpected columns in ", basename(file), ": ", paste(names(x), collapse = ", "))
  if (nrow(x) == 0) return(NULL)
  hhmm <- sprintf("%04d", as.integer(x$acq_time))   # served without leading zeros
  utc <- as.POSIXct(paste(x$acq_date, hhmm), format = "%Y-%m-%d %H%M", tz = "UTC")
  if (anyNA(utc)) stop(sum(is.na(utc)), " unreadable dates or times in ", basename(file))
  # MODIS confidence is 0-100 (classes: low < 30, high >= 80); VIIRS is l / n / h
  conf <- if (modis) {
    as.character(cut(as.numeric(x$confidence), c(-Inf, 30, 80, Inf), c("low", "nominal", "high"), right = FALSE))
  } else {
    unname(c(l = "low", n = "nominal", h = "high")[tolower(substr(x$confidence, 1, 1))])
  }
  local <- utc - 7 * 3600
  data.table::data.table(
    sensor = sensor,
    satellite = if (modis) ifelse(substr(x$satellite, 1, 1) == "T", "Terra", "Aqua") else sub("^VIIRS_", "", sensor),
    longitude = x$longitude, latitude = x$latitude,
    date_utc = format(utc, "%Y-%m-%d"), time_utc = format(utc, "%H:%M"),
    date_local = format(local, "%Y-%m-%d"), time_local = format(local, "%H:%M"),
    daynight = x$daynight, confidence = conf, confidence_raw = x$confidence, frp_mw = x$frp,
    bright_mir_k = if (modis) x$brightness else x$bright_ti4,
    bright_tir_k = if (modis) x$bright_t31 else x$bright_ti5,
    scan_km = x$scan, track_km = x$track,
    type = if ("type" %in% names(x)) as.integer(x$type) else NA_integer_,
    source = source, version = x$version)
}

get_firms_year <- function(sensor, year, avail = firms_availability(), overwrite = FALSE) {
  cfg <- load_config()
  plan <- firms_plan(sensor, year, avail, cfg)
  if (is.null(plan)) { firms_log("  ", sensor, " ", year, ": nothing in FIRMS"); return(invisible(NULL)) }
  todo <- which(!file.exists(plan$file))
  if (length(todo) > 0) firms_log("  ", sensor, " ", year, ": downloading ", length(todo), " of ", nrow(plan), " pieces")
  for (i in todo) fetch_firms_piece(plan$source[i], plan$start[i], plan$days[i], plan$file[i], cfg)

  out <- data_path("firms", "detections", sprintf("firms_%s_%d.csv.gz", sensor, year))
  days_file <- data_path("firms", "days", sprintf("firms_days_%s_%d.csv", sensor, year))
  if (!overwrite && all(file.exists(out, days_file)) && all(file.mtime(plan$file) <= file.mtime(out))) {
    message("up to date, skipping: ", basename(out)); return(invisible(out))
  }
  x <- data.table::rbindlist(Map(read_firms_piece, plan$file, sensor, sub(".*_", "", plan$source)))
  if (nrow(x) == 0) { firms_log("  ", sensor, " ", year, ": no detections at all"); return(invisible(NULL)) }
  b <- cfg$bbox
  inbox <- x$longitude >= b$xmin & x$longitude <= b$xmax & x$latitude >= b$ymin & x$latitude <= b$ymax

  # Detections per satellite and UTC day. Aqua data start 2002-07-04.
  days <- seq(min(plan$start), max(plan$start + plan$days - 1), by = "day")
  sats <- if (sensor == "MODIS") c("Terra", "Aqua") else sub("^VIIRS_", "", sensor)
  n <- data.table::CJ(satellite = sats, date_utc = format(days), sorted = FALSE)
  n <- n[!(n$satellite == "Aqua" & n$date_utc < "2002-07-04"), ]
  id <- paste(x$satellite, x$date_utc); key <- paste(n$satellite, n$date_utc)
  n$detections_lower48 <- tabulate(match(id, key), nrow(n))
  n$detections_box <- tabulate(match(id[inbox], key), nrow(n))

  x <- x[inbox, ]
  data.table::setorderv(x, c("date_utc", "time_utc", "satellite", "latitude", "longitude"))
  for (d in dirname(c(out, days_file))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(n, days_file, row.names = FALSE)
  part <- sub("\\.csv\\.gz$", ".part.csv.gz", out)
  data.table::fwrite(x, part)
  if (!file.rename(part, out)) stop("could not write ", out)
  gaps <- n[n$detections_lower48 == 0, ]
  firms_log(sprintf("  %s %d: %s detections in the box, %d satellite-days without any in the lower 48%s", sensor, year,
                    format(nrow(x), big.mark = ","), nrow(gaps),
                    if (any(plan$source == paste0(sensor, "_NRT"))) " (part near-real-time)" else ""))
  invisible(out)
}

get_firms <- function(years = NULL, sensors = NULL, overwrite = FALSE) {
  cfg <- load_config()
  sensors <- sensors %||% unlist(cfg$firms$sensors)
  avail <- firms_availability(cfg)
  ids <- sub("_(SP|NRT)$", "", avail$data_id)
  if (!all(sensors %in% ids)) stop("not in FIRMS: ", paste(setdiff(sensors, ids), collapse = ", "))
  failed <- character(0)
  for (s in sensors) {
    a <- avail[ids == s, ]
    firms_log(s, ": ", paste(sprintf("%s %s to %s", sub(".*_", "", a$data_id), a$min_date, a$max_date), collapse = "; "))
    have <- seq(as.integer(format(min(a$min_date), "%Y")), as.integer(format(max(a$max_date), "%Y")))
    for (y in if (is.null(years)) have else intersect(years, have)) {
      # A failed year is logged and the rest still run; a rejected request (bad key) stops everything.
      # Checked inside the one handler: a stop() from a second handler would be caught by this one.
      tryCatch(get_firms_year(s, y, avail, overwrite), error = function(e) {
        if (inherits(e, "firms_rejected")) stop(e)
        failed <<- c(failed, paste(s, y)); firms_log("  ", s, " ", y, " FAILED: ", conditionMessage(e)) })
    }
  }
  write_data_readme(
    data_path("firms"),
    dataset = "NASA FIRMS active fire detections, MODIS C6.1 1 km and VIIRS 375 m",
    source_url = "https://firms.modaps.eosdis.nasa.gov/api/area/",
    version = "Standard (SP) data where available, near-real-time (NRT) after; see columns source and version",
    call = "R/download_firms.R :: get_firms()",
    notes = paste0(
      "pieces/ = files as served (lower 48 states). detections/ = one table per sensor and year, clipped to ",
      paste(unlist(cfg$bbox), collapse = ", "), " (xmin, xmax, ymin, ymax).\n",
      "days/ = detections per satellite and UTC day; 0 in the lower 48 = no data that day (outage), not a day without fire.\n",
      "Each row is the centre of a hot pixel at an overpass, not a perimeter. Times: UTC as served, plus Arizona time (MST).\n",
      "type (SP only): 0 vegetation fire, 1 volcano, 2 other static land source, 3 offshore. Nothing is dropped.\n",
      "Limitations: small, short, cloud-covered fires and fires between overpasses are missed; no trends from raw counts, ",
      "because the satellites change (MODIS 2000, S-NPP 2012-2026, NOAA-20 2018, NOAA-21 2023)."))
  if (length(failed) > 0) stop("failed: ", paste(failed, collapse = ", "), " (see download_log.txt); run again to retry")
  invisible(sensors)
}

# ---- Reading -----------------------------------------------------------------------------

# Detections on disk as one data.table, with POSIXct `utc` added.
#   vegetation_only: drop volcanoes, static land sources and offshore (types 1-3). NRT rows have no
#                    type and are kept, so recent data can still hold industrial sites.
#   drop_low:        drop low-confidence detections (mostly sun glint by day)
read_firms <- function(years = NULL, sensors = NULL, vegetation_only = TRUE, drop_low = TRUE) {
  f <- list.files(data_path("firms", "detections"), pattern = "^firms_.*_[0-9]{4}\\.csv\\.gz$", full.names = TRUE)
  yr <- as.integer(sub(".*_([0-9]{4})\\.csv\\.gz$", "\\1", f))
  sn <- sub("^firms_(.*)_[0-9]{4}\\.csv\\.gz$", "\\1", basename(f))
  f <- f[(is.null(years) | yr %in% years) & (is.null(sensors) | sn %in% sensors)]
  if (length(f) == 0) stop("no FIRMS tables on disk for those years and sensors (run get_firms())")
  x <- data.table::rbindlist(lapply(f, data.table::fread, showProgress = FALSE,
                                    colClasses = list(character = c("date_utc", "time_utc", "date_local", "time_local",
                                                                    "confidence_raw", "version"))))
  if (vegetation_only) x <- x[is.na(x$type) | x$type == 0, ]
  if (drop_low) x <- x[!x$confidence %in% "low", ]
  x$utc <- as.POSIXct(paste(x$date_utc, x$time_utc), format = "%Y-%m-%d %H:%M", tz = "UTC")
  for (v in c("date_utc", "date_local")) x[[v]] <- as.Date(x[[v]])
  x
}

# Detections (from read_firms()) that belong to one fire: inside its perimeter plus buffer_m (pixel size and
# location error), from the day before ignition to `days` after. perimeter = one-feature sf.
firms_for_fire <- function(x, perimeter, ig_date, days = 60, buffer_m = 750) {
  x <- x[x$date_local >= as.Date(ig_date) - 1 & x$date_local <= as.Date(ig_date) + days, ]
  if (nrow(x) == 0) return(x)
  p <- sf::st_buffer(sf::st_union(sf::st_make_valid(sf::st_transform(sf::st_geometry(perimeter), 5070))), buffer_m)
  pts <- sf::st_transform(sf::st_as_sf(as.data.frame(x), coords = c("longitude", "latitude"), crs = 4326), 5070)
  x[lengths(sf::st_intersects(pts, p)) > 0, ]
}
