# Download station weather from the Synoptic Weather API for non-RAWS networks (airports, AZMet, Maricopa
# County flood control, SRP, Yuma Proving Ground, ADOT, JE Fuller), full record, at the interval each
# station reports (5 minutes to 1 hour). RAWS come from FEMS instead (R/download_raws_hourly.R).
#   <synoptic>/stations_all.csv     every station in the box that measures wind, with keep = TRUE/FALSE
#   <synoptic>/obs/<stid>/synoptic_<stid>_<year>.csv.gz    one file per station and UTC year
#   <synoptic>/usage_log.csv        per station-year: rows, seconds, sizes
#   <synoptic>/download_log.txt     progress log
#
# Token: SYNOPTIC_TOKEN in ~/.Renviron (the token, not the API key). Never in git: this repo is public.
# The token is part of the request address, so messages here are masked.
#
# TERMS (https://synopticdata.com/tcs): public data are for internal use unless Synoptic agrees in writing.
# Do not commit these files or publish them on the project site; credit Synoptic Data.
#
# What is saved: columns as served, metric (degC, %, m/s, degrees, W/m2, mm), utc = observation time.
# Column names keep Synoptic's sensor number: wind_speed_set_1, air_temp_set_2 (a second sensor);
# names ending in d (set_1d) are derived by Synoptic, e.g. dew point from temperature and humidity.
# Synoptic's default range check is on: physically impossible values arrive as missing. No other QC.
# Precipitation comes in whatever form a network reports (since midnight, running total, last 5 min or
# last hour), each in its own column. Convert to amounts per interval in processed/, not here.
# Reporting intervals changed over the years (Phoenix airport: hourly in 2015, 5 min by 2020), so compare
# years on hourly values, and don't read trends in gusts or maxima from the raw reports.
#
# Years are UTC: the last 7 local hours of Dec 31 (MST) sit in the next year's file.
#
# Resumable: finished station-years are skipped; the current year is fetched again on each run. Years
# without data are saved as header-only files. An empty answer can also mean the account lost access, so
# it is only believed when a control station (config synoptic: control) still returns data.
#
# Usage:
#   source("R/download_synoptic.R")
#   st <- get_synoptic_stations()                 # list and filter stations (cached)
#   get_synoptic_station_year("AZM01", 2024)      # one station-year
#   get_synoptic_range()                          # everything
#   x <- read_synoptic("AZM01", 2020:2024)
# Headless: Rscript R/run_synoptic_download.R  (see that file)

source(here::here("R/setup.R"))
for (p in c("data.table", "R.utils", "httr", "jsonlite", "sf")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Install the '", p, "' package first")
}

synoptic_token <- function() {
  tok <- Sys.getenv("SYNOPTIC_TOKEN")
  if (!nzchar(tok)) stop("SYNOPTIC_TOKEN is not set. Add SYNOPTIC_TOKEN=<token> to ~/.Renviron and restart R",
                         call. = FALSE)
  tok
}
synoptic_mask <- function(x) {
  tok <- Sys.getenv("SYNOPTIC_TOKEN")
  if (nzchar(tok)) gsub(tok, "<TOKEN>", x, fixed = TRUE) else x
}

# Timestamped progress log: to the console and appended to <synoptic>/download_log.txt
synoptic_log <- function(...) {
  line <- synoptic_mask(paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste0(...)))
  message(line)
  log_file <- data_path("synoptic", "download_log.txt")
  dir.create(dirname(log_file), recursive = TRUE, showWarnings = FALSE)
  cat(line, "\n", file = log_file, append = TRUE, sep = "")
}

# ---- API ---------------------------------------------------------------------------------

# Errors that would repeat on every later request (bad token, access lost): stop the whole run
synoptic_fatal <- function(msg) {
  stop(structure(class = c("synoptic_fatal", "error", "condition"),
                 list(message = synoptic_mask(msg), call = NULL)))
}

# One request. Returns the parsed reply, or NULL when Synoptic has no data for it (RESPONSE_CODE 2, "no
# stations found"). attr "bytes" = size of the reply. Codes: https://docs.synopticdata.com/services/errors
synoptic_get <- function(service, query, cfg = load_config()) {
  sc <- cfg$synoptic; err <- ""; attempt <- 0; waits <- 0
  query$token <- synoptic_token()
  while (attempt < sc$retries) {
    r <- tryCatch(httr::GET(paste0(sc$api_url, "/", service), query = query, httr::timeout(sc$timeout_seconds),
                            httr::user_agent("sonoran-fire-climate/R")),
                  error = function(e) e)
    Sys.sleep(sc$pause_seconds)
    if (inherits(r, "error")) {
      err <- conditionMessage(r)
    } else {
      http <- httr::status_code(r)
      txt <- httr::content(r, as = "text", encoding = "UTF-8")
      x <- tryCatch(jsonlite::fromJSON(txt, simplifyVector = TRUE, simplifyDataFrame = FALSE,
                                       simplifyMatrix = FALSE), error = function(e) NULL)
      code <- x$SUMMARY$RESPONSE_CODE %||% NA
      msg <- x$SUMMARY$RESPONSE_MESSAGE %||% ""
      if (http == 200 && code %in% 1) { attr(x, "bytes") <- nchar(txt, "bytes"); return(x) }
      if (http == 200 && code %in% 2 && grepl("no stations found", msg, ignore.case = TRUE)) return(NULL)
      err <- sprintf("HTTP %d, code %s: %s", http, code, substr(msg, 1, 250))
      if (http == 429) {             # another request is still being processed
        waits <- waits + 1
        if (waits > 20) stop("Synoptic still busy (HTTP 429) after 20 waits", call. = FALSE)
        synoptic_log("  too many requests queued; waiting 60 s"); Sys.sleep(60); next
      }
      if (http == 401 || grepl("invalid token|not enabled|for the contract|for this contract|contract info", msg, ignore.case = TRUE))
        synoptic_fatal(paste("Synoptic refused the account or token:", err))
      # Wrong parameters or a station this account can't see: no point retrying
      if (code %in% c(-1, 403) || (http >= 400 && http < 500 && http != 408))
        stop(synoptic_mask(paste("Synoptic rejected the request:", err)), call. = FALSE)
    }
    attempt <- attempt + 1
    synoptic_log("  attempt ", attempt, " failed: ", err)
    if (attempt < sc$retries) Sys.sleep(sc$retry_wait_seconds * attempt)
  }
  stop(synoptic_mask(paste("Synoptic request failed:", err)), call. = FALSE)
}

# Does the account still return data? Asks for one day at the control station (at most every 10 min per year).
.synoptic_state <- new.env()
synoptic_check_access <- function(year, cfg = load_config()) {
  k <- paste0("y", year); last <- .synoptic_state[[k]]
  if (!is.null(last) && difftime(Sys.time(), last, units = "mins") < 10) return(invisible(TRUE))
  day <- min(as.Date(sprintf("%d-06-15", year)), Sys.Date() - 7)
  x <- synoptic_get("stations/timeseries", list(stid = cfg$synoptic$control, start = format(day, "%Y%m%d0000"),
                                                end = format(day, "%Y%m%d2359"), vars = "wind_speed"), cfg)
  if (is.null(x)) synoptic_fatal(paste0("The control station ", cfg$synoptic$control, " returned nothing for ", day,
                                        ": the account may have lost access to these years. Empty years were not saved."))
  assign(k, Sys.time(), envir = .synoptic_state)
  invisible(TRUE)
}

# ---- Stations ----------------------------------------------------------------------------

# Stations of the configured networks in the box that measure wind. keep = TRUE for those within buffer_km
# of the exploratory study area and at or below max_elevation_ft. Cached; refresh = TRUE asks again.
get_synoptic_stations <- function(refresh = FALSE, all = FALSE) {
  cfg <- load_config(); sc <- cfg$synoptic
  f <- data_path("synoptic", "stations_all.csv")
  if (!file.exists(f) || refresh) {
    b <- cfg$bbox; nets <- unlist(sc$networks)
    x <- synoptic_get("stations/metadata", list(bbox = paste(b$xmin, b$ymin, b$xmax, b$ymax, sep = ","),
                                                network = paste(nets, collapse = ","), vars = "wind_speed"), cfg)
    if (is.null(x)) stop("Synoptic returned no stations")
    one <- function(s) data.frame(
      stid = s$STID, name = s$NAME %||% NA, network_id = as.integer(s$MNET_ID), state = s$STATE %||% NA,
      latitude = as.numeric(s$LATITUDE), longitude = as.numeric(s$LONGITUDE),
      elevation_ft = as.numeric(s$ELEVATION %||% NA), status = s$STATUS %||% NA,
      restricted = isTRUE(s$RESTRICTED),
      record_start = substr(s$PERIOD_OF_RECORD$start %||% NA, 1, 10),
      record_end = substr(s$PERIOD_OF_RECORD$end %||% NA, 1, 10))
    st <- do.call(rbind, lapply(x$STATION, one))
    st$network <- names(nets)[match(st$network_id, nets)]
    area <- study_area_sf("exploratory", cfg = cfg)
    if (is.null(area)) stop("Study area file not found: ", study_area_file("exploratory", cfg = cfg))
    pts <- sf::st_transform(sf::st_as_sf(st, coords = c("longitude", "latitude"), crs = 4326), 5070)
    st$km_to_study_area <- round(as.numeric(sf::st_distance(pts, sf::st_union(area))[, 1]) / 1000, 1)
    st$keep <- st$km_to_study_area <= sc$buffer_km & (is.na(st$elevation_ft) | st$elevation_ft <= sc$max_elevation_ft)
    st <- st[order(st$network, st$stid), ]
    dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(st, f, row.names = FALSE)
    synoptic_log(nrow(st), " stations in the box, ", sum(st$keep), " kept (within ", sc$buffer_km,
                 " km of the study area, at or below ", sc$max_elevation_ft, " ft)")
  }
  st <- utils::read.csv(f, stringsAsFactors = FALSE)
  if (all) st else st[st$keep, ]
}

# UTC years of a station's record, never before config start_year
synoptic_years <- function(row, cfg = load_config()) {
  this <- as.integer(format(Sys.time(), "%Y", tz = "UTC"))
  y <- suppressWarnings(as.integer(substr(c(row$record_start, row$record_end), 1, 4)))
  y0 <- max(cfg$synoptic$start_year, y[1], na.rm = TRUE)
  y1 <- min(this, y[2], na.rm = TRUE)
  if (y0 > y1) integer(0) else y0:y1
}

# ---- Observations ------------------------------------------------------------------------

# OBSERVATIONS of one station -> data.table(utc, <variable>_set_<n>, ...). A sensor that reported nothing
# comes back shorter than the times or not at all; missing values are null.
synoptic_table <- function(obs) {
  n <- length(obs$date_time)
  if (n == 0) return(NULL)
  cols <- lapply(obs[setdiff(names(obs), "date_time")], function(v) {
    if (length(v) != n) return(NULL)
    if (is.list(v)) v <- unlist(lapply(v, function(e) if (is.null(e)) NA else e))
    v
  })
  bad <- vapply(cols, is.null, logical(1)) & lengths(obs[names(cols)]) > 0
  if (any(bad)) stop("columns of unequal length: ", paste(names(cols)[bad], collapse = ", "))
  data.table::as.data.table(c(list(utc = unlist(obs$date_time)), Filter(Negate(is.null), cols)))
}

get_synoptic_station_year <- function(stid, year, overwrite = FALSE) {
  cfg <- load_config(); sc <- cfg$synoptic
  out <- data_path("synoptic", "obs", stid, sprintf("synoptic_%s_%d.csv.gz", stid, year))
  now <- as.POSIXlt(Sys.time(), tz = "UTC")
  current <- year == now$year + 1900
  # A file written during its own year is partial, so fetch it again once the year is over
  partial <- file.exists(out) && format(file.mtime(out), "%Y", tz = "UTC") <= as.character(year)
  if (file.exists(out) && !overwrite && !current && !partial) {
    message("exists, skipping: ", basename(out)); return(invisible(out))
  }
  t0 <- Sys.time(); bytes <- 0; parts <- list()
  starts <- seq(as.Date(sprintf("%d-01-01", year)), by = paste(sc$chunk_months, "months"), length.out = 12 / sc$chunk_months)
  ends <- c(starts[-1] - 1, as.Date(sprintf("%d-12-31", year)))
  for (i in which(starts <= as.Date(now))) {
    x <- synoptic_get("stations/timeseries",
                      list(stid = stid, start = format(starts[i], "%Y%m%d0000"), end = format(ends[i], "%Y%m%d2359"),
                           vars = paste(unlist(sc$vars), collapse = ",")), cfg)
    if (is.null(x)) next
    got <- vapply(x$STATION, function(s) s$STID, "")
    if (!identical(toupper(got), toupper(stid))) stop("asked for ", stid, ", got ", paste(got, collapse = ", "))
    bytes <- bytes + attr(x, "bytes")
    parts[[length(parts) + 1]] <- synoptic_table(x$STATION[[1]]$OBSERVATIONS)
  }
  d <- data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)
  if (nrow(d) == 0) {
    synoptic_check_access(year, cfg)
    d <- data.table::data.table(utc = character(0))
  } else {
    if (anyDuplicated(d$utc)) d <- d[!duplicated(d$utc), ]
    if (any(substr(d$utc, 1, 4) != as.character(year))) stop("observations outside ", year)
    d <- d[order(d$utc), ]
  }
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  part <- sub("\\.csv\\.gz$", ".part.csv.gz", out)
  data.table::fwrite(d, part)
  if (!file.rename(part, out)) stop("could not write ", out)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  use <- data.table::data.table(run = format(t0, "%Y-%m-%d %H:%M:%S"), stid = stid, year = year, rows = nrow(d),
                                seconds = round(secs, 1), mb_received = round(bytes / 1e6, 2),
                                mb_saved = round(file.size(out) / 1e6, 3))
  data.table::fwrite(use, data_path("synoptic", "usage_log.csv"), append = TRUE)
  synoptic_log(sprintf("  %s %d: %s rows, %.1f MB received, %.2f MB saved, %.0f s", stid, year,
                       format(nrow(d), big.mark = ","), bytes / 1e6, file.size(out) / 1e6, secs))
  invisible(use)
}

# All station-years (newest year first within a station). A failed station-year is logged and skipped;
# a refused token or lost access stops everything, and so do max_failures failures in a row.
get_synoptic_range <- function(stations = NULL, years = NULL, overwrite = FALSE) {
  cfg <- load_config(); st <- get_synoptic_stations(all = !is.null(stations))
  if (!is.null(stations)) {
    if (!all(stations %in% st$stid)) stop("not in the station list: ", paste(setdiff(stations, st$stid), collapse = ", "))
    st <- st[match(stations, st$stid), ]
  }
  failed <- character(0); in_a_row <- 0
  for (i in seq_len(nrow(st))) {
    yrs <- synoptic_years(st[i, ], cfg)
    if (!is.null(years)) yrs <- intersect(yrs, years)
    if (length(yrs) == 0) next
    synoptic_log(sprintf("Station %s %s, %s (%d of %d): %d-%d", st$stid[i], st$name[i], st$network[i], i, nrow(st),
                         min(yrs), max(yrs)))
    for (y in rev(sort(yrs))) {
      ok <- tryCatch({ get_synoptic_station_year(st$stid[i], y, overwrite); TRUE },
                     error = function(e) {
                       # Checked here: a stop() in a separate synoptic_fatal handler would be caught by this one
                       if (inherits(e, "synoptic_fatal")) return(e)
                       synoptic_log("  ", st$stid[i], " ", y, " FAILED: ", conditionMessage(e)); FALSE })
      if (inherits(ok, "error")) stop(ok)
      in_a_row <- if (ok) 0 else in_a_row + 1
      if (!ok) failed <- c(failed, paste(st$stid[i], y))
      if (in_a_row >= cfg$synoptic$max_failures) synoptic_fatal(paste(in_a_row, "station-years failed in a row; see download_log.txt"))
    }
    if (i %% cfg$synoptic$notify_every_n_stations == 0)
      notify(sprintf("%d of %d stations done", i, nrow(st)), title = "Synoptic download")
  }
  write_data_readme(
    data_path("synoptic"), dataset = "Station weather from the Synoptic Weather API (non-RAWS networks)",
    source_url = "https://api.synopticdata.com/v2/stations/timeseries", version = "as served; range check only",
    call = "R/download_synoptic.R :: get_synoptic_range()",
    notes = paste0("INTERNAL USE: Synoptic's terms do not allow sharing the data without written consent. Credit Synoptic Data.\n",
                   "obs/ = one file per station and UTC year, metric units, times in UTC. See the header of the script."))
  invisible(failed)
}

# Trial: a few station-years from different networks and years, then a projection for the full download
synoptic_trial <- function() {
  cfg <- load_config(); st <- get_synoptic_stations()
  pick <- st$stid[!duplicated(st$network)]
  if (cfg$synoptic$control %in% st$stid) pick <- union(cfg$synoptic$control, pick)
  res <- list()
  for (s in pick) {
    y <- synoptic_years(st[st$stid == s, ], cfg)
    y <- y[y < as.integer(format(Sys.Date(), "%Y"))]      # whole years only
    if (length(y) == 0) next
    for (yy in unique(c(max(y), y[ceiling(length(y) / 2)], min(y)))) {
      r <- tryCatch(get_synoptic_station_year(s, yy, overwrite = TRUE), error = function(e) e)
      if (inherits(r, "synoptic_fatal")) stop(r)
      if (inherits(r, "error")) { synoptic_log("  ", s, " ", yy, " FAILED: ", conditionMessage(r)); next }
      r$network <- st$network[st$stid == s]; res[[length(res) + 1]] <- r
    }
  }
  if (length(res) == 0) stop("no trial station-year worked; see download_log.txt")
  res <- do.call(rbind, res)
  print(as.data.frame(res[, c("network", "stid", "year", "rows", "seconds", "mb_received", "mb_saved")]), row.names = FALSE)
  n_net <- tapply(vapply(seq_len(nrow(st)), function(i) length(synoptic_years(st[i, ], cfg)), 1L), st$network, sum)
  m <- function(v) { a <- tapply(res[[v]], res$network, mean); a <- a[names(n_net)]; a[is.na(a)] <- mean(res[[v]]); sum(a * n_net) }
  synoptic_log(sprintf("Projection: %d stations, %s station-years; about %.0f h, %.1f GB on disk (%.0f GB transferred)",
                       nrow(st), format(sum(n_net), big.mark = ","), m("seconds") / 3600, m("mb_saved") / 1000, m("mb_received") / 1000))
  invisible(res)
}

# ---- Reading -----------------------------------------------------------------------------

# Saved observations of some stations and years, with stid and POSIXct utc
read_synoptic <- function(stations, years) {
  g <- expand.grid(y = years, s = stations, stringsAsFactors = FALSE)
  f <- data_path("synoptic", "obs", g$s, sprintf("synoptic_%s_%d.csv.gz", g$s, g$y))
  ok <- file.exists(f)
  if (!any(ok)) stop("no Synoptic files on disk for those stations and years")
  x <- data.table::rbindlist(Map(function(file, s) {
    d <- data.table::fread(file, colClasses = list(character = "utc"), showProgress = FALSE)
    if (nrow(d) == 0) return(NULL)
    cbind(stid = s, d)
  }, f[ok], g$s[ok]), use.names = TRUE, fill = TRUE)
  if (nrow(x) > 0) x$utc <- as.POSIXct(x$utc, format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  x
}
