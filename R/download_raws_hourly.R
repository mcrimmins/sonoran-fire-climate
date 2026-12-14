# Download hourly RAWS weather observations from the FEMS read-only GraphQL API for every
# station in the study box, full period of record, one compressed CSV per station per year:
#   <raw_dir>/raws/hourly/<station_id>/raws_<station_id>_<year>.csv.gz
#   <raw_dir>/raws/stations.csv          station list (FEMS stationMetaData, filtered to bbox)
#   <raw_dir>/raws/download_log.txt      progress log
#
# Source: FEMS (Fire Environment Mapping System), https://fems.fs2c.usda.gov
#   Endpoint https://fems.fs2c.usda.gov/api/ext-climatology/graphql, queries stationMetaData
#   and weatherObs (see "FEMS Read Only API User Guide"). Client code adapted from the
#   NFDRSChartBuilder project (R/fems_api.R), which was tested against the live API.
#
# Credentials (this repo is PUBLIC, never put them in a file in the project):
#   ~/.Renviron on each machine:
#     FEMS_USER=<your FEMS account username, the one the key was generated under>
#     FEMS_KEY=<your FEMS API key>
#   Restart R after editing. Generating a new key in FEMS invalidates the old one, so every
#   machine needs the new key.
#
# What is saved: values as served, in FEMS units (temperature degF, RH %, precip inches,
# wind mph, solar W/m2, VPD in Pa). No QC or unit conversion here; that happens in processed/.
# Time columns: observation_time (UTC instant), observation_time_lst (station local),
# display_hour / display_hour_lst (rounded to the hour, UTC / local). Years are UTC years:
# a station-year file runs Jan 1 00:00 UTC to Dec 31 23:59 UTC, so the first ~7 local hours
# of Jan 1 (MST) sit in the previous year's file. Bind adjacent years before local-day sums.
#
# Resumable: finished station-years are skipped. Years with no data are saved as header-only
# files so they are not requested again. Files are written to *.part and renamed only when
# complete. The current year is re-downloaded on each run (refresh_current = FALSE to skip).
#
# Usage:
#   source("R/download_raws_hourly.R")
#   st <- get_raws_stations()                    # list stations in the box (cached)
#   get_raws_station_year("21202", 2024)         # one station-year (21202 = Saguaro NP)
#   get_raws_range()                             # everything
# Headless: Rscript R/run_raws_download.R  (see that file)

source(here::here("R/setup.R"))

# Timestamped progress log: to the console and appended to <raw_dir>/raws/download_log.txt
raws_log <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste0(...))
  message(line)
  log_file <- data_path("raws", "download_log.txt")
  dir.create(dirname(log_file), recursive = TRUE, showWarnings = FALSE)
  cat(line, "\n", file = log_file, append = TRUE, sep = "")
}

# ---- FEMS client ---------------------------------------------------------------

fems_credentials <- function() {
  user <- Sys.getenv("FEMS_USER"); key <- Sys.getenv("FEMS_KEY")
  if (!nzchar(user) || !nzchar(key)) {
    stop("FEMS_USER and/or FEMS_KEY not set. Add them to ~/.Renviron and restart R ",
         "(see the header of R/download_raws_hourly.R).", call. = FALSE)
  }
  list(user = user, key = key)
}

# Errors that must stop the whole run rather than be skipped (bad or expired credentials)
fems_auth_error <- function(msg) {
  structure(class = c("fems_auth_error", "error", "condition"),
            list(message = msg, call = NULL))
}

# One GraphQL POST with retries. Returns the parsed `data` object.
# GraphQL errors (HTTP 200 with an `errors` array) are not retried: they mean the query is wrong.
# HTTP 5xx, 429, timeouts and dropped connections are retried with back-off.
fems_gql <- function(query, variables = list(), cfg = load_config()) {
  creds <- fems_credentials()
  rc <- cfg$raws
  body <- as.character(jsonlite::toJSON(list(query = query, variables = variables),
                                        auto_unbox = TRUE, null = "null", digits = NA))
  n_cool <- 0
  repeat {
  server_down <- TRUE   # stays TRUE only if every attempt failed on the server side
  for (attempt in seq_len(rc$retries)) {
    res <- tryCatch(
      httr::POST(rc$endpoint,
                 httr::authenticate(creds$user, creds$key, type = "basic"),
                 httr::content_type_json(), httr::accept_json(),
                 httr::user_agent("sonoran-fire-climate/R (github.com/mcrimmins/sonoran-fire-climate)"),
                 httr::timeout(rc$timeout_seconds),
                 body = body, encode = "raw"),
      error = function(e) e)
    if (inherits(res, "error")) {
      err <- conditionMessage(res)
    } else {
      status <- httr::status_code(res)
      txt <- httr::content(res, as = "text", encoding = "UTF-8")
      if (status %in% c(401, 403)) {
        stop(fems_auth_error(paste0(
          "FEMS rejected the credentials (HTTP ", status, "). Check FEMS_USER is the account ",
          "the key was generated under and FEMS_KEY is the current key. Server said: ",
          substr(txt, 1, 300))))
      }
      if (status < 400) {
        parsed <- tryCatch(jsonlite::fromJSON(txt, simplifyVector = TRUE, flatten = TRUE),
                           error = function(e) NULL)
        if (is.null(parsed)) {
          err <- paste0("non-JSON response: ", substr(txt, 1, 200))
          server_down <- FALSE
        } else {
          errs <- parsed$errors
          if (length(errs) > 0) {
            msgs <- if (is.data.frame(errs)) errs$message else
              vapply(errs, function(e) as.character(e$message %||% "?"), "")
            stop("FEMS GraphQL error: ", paste(msgs, collapse = " | "), call. = FALSE)
          }
          return(parsed$data)
        }
      } else {
        # Gateway pages are HTML: log the <title> only, on one line
        title <- regmatches(txt, regexpr("(?<=<title>)[^<]*", txt, perl = TRUE))
        err <- paste0("HTTP ", status, ": ", if (length(title) == 1) title else
                        substr(trimws(gsub("\\s+", " ", gsub("<[^>]*>", " ", txt))), 1, 120))
        if (status < 500 && status != 429) server_down <- FALSE
      }
    }
    raws_log("    FEMS request attempt ", attempt, " failed: ", err)
    if (attempt < rc$retries) Sys.sleep((rc$retry_wait_seconds %||% 30) * attempt)   # back off: 30, 60, 90 s ...
  }
  # Every attempt failed with a gateway error, timeout or dropped connection: FEMS is down or
  # overloaded. Wait it out (cooldown_minutes, up to max_cooldowns times) instead of moving on
  # and marking the next many station-years failed.
  if (!server_down || n_cool >= (rc$max_cooldowns %||% 8)) break
  n_cool <- n_cool + 1
  mins <- rc$cooldown_minutes %||% 15
  raws_log(sprintf("    FEMS looks down or overloaded; waiting %s min (cooldown %d of %d)",
                   mins, n_cool, rc$max_cooldowns %||% 8))
  if (n_cool == 1) notify(sprintf("FEMS not responding (%s); pausing %s min and retrying", err, mins),
                          title = "RAWS download: FEMS down", priority = "default", tags = "hourglass")
  Sys.sleep(60 * mins)
  }
  stop("FEMS request failed after ", rc$retries, " attempts",
       if (n_cool > 0) paste0(" and ", n_cool, " cooldowns"), ": ", err, call. = FALSE)
}

# Split a year into chunks of cfg$raws$chunk_months months (start and end dates).
# Full-year requests can exceed the FEMS gateway's ~60 s timeout (HTTP 504) when the server
# is busy; month or quarter requests stay well under it.
raws_year_chunks <- function(year, months = 3) {
  months <- max(1L, min(12L, as.integer(months %||% 3)))
  starts <- seq(as.Date(sprintf("%d-01-01", year)), by = paste(months, "months"), length.out = ceiling(12 / months))
  ends <- c(starts[-1] - 1, as.Date(sprintf("%d-12-31", year)))
  data.frame(start = format(starts), end = format(ends), stringsAsFactors = FALSE)
}

# Bind chunk results that may differ in columns (e.g. optional fields dropped mid-year).
raws_bind <- function(parts) {
  parts <- Filter(function(p) is.data.frame(p) && nrow(p) > 0, parts)
  if (length(parts) == 0) return(data.frame())
  cols <- Reduce(intersect, lapply(parts, names))
  out <- do.call(rbind, lapply(parts, function(p) p[, cols, drop = FALSE]))
  rownames(out) <- NULL
  out
}

# Walk the 0-indexed pages of a query until page_count is reached; bind once at the end.
# Always pass an explicit sortBy/sortOrder (paging an unpinned sort can drop or repeat rows).
fems_gql_paged <- function(query, variables, root, cfg = load_config()) {
  parts <- list(); page <- 0
  repeat {
    v <- variables; v$page <- page; v$perPage <- cfg$raws$per_page
    node <- fems_gql(query, v, cfg)[[root]]
    if (is.null(node)) stop("FEMS response has no '", root, "' field", call. = FALSE)
    rows <- node$data
    if (is.data.frame(rows) && nrow(rows) > 0) parts[[length(parts) + 1]] <- rows
    n_pages <- suppressWarnings(as.integer(node[["_metadata"]]$page_count))
    page <- page + 1
    if (length(n_pages) == 0 || is.na(n_pages) || page >= n_pages || page >= 1000) break
    Sys.sleep(cfg$raws$pause_seconds)
  }
  if (length(parts) == 0) return(data.frame())
  out <- do.call(rbind, lapply(parts, function(p) p[, names(parts[[1]]), drop = FALSE]))
  rownames(out) <- NULL
  out
}

# Build a query for a field list. If FEMS rejects a field name (introspection is disabled, so
# the PDF guide is the only schema reference), fall back to fields already confirmed to work.
fems_query_fields <- function(make_query, fields, fallback, variables, root, cfg) {
  tryCatch(fems_gql_paged(make_query(fields), variables, root, cfg),
           error = function(e) {
             if (inherits(e, "fems_auth_error") ||
                 !grepl("Cannot query field|Unknown|not defined", conditionMessage(e))) stop(e)
             raws_log("  FEMS rejected an optional field (", conditionMessage(e),
                      "); retrying with the confirmed field set")
             fems_gql_paged(make_query(fallback), variables, root, cfg)
           })
}

# ---- Stations --------------------------------------------------------------------

# stationMetaData fields. The confirmed set returned data in NFDRSChartBuilder tests (2026-08);
# the rest are listed in the FEMS guide and used if the server accepts them.
.station_fields_confirmed <- c("station_id", "station_name", "state", "latitude", "longitude",
                               "elevation", "time_zone", "time_zone_offset",
                               "period_record_start", "period_record_stop", "station_status")
.station_fields <- c(.station_fields_confirmed, "wrcc_id", "nesdis_id", "network_name",
                     "agency", "station_type", "class", "first_observation",
                     "last_observation", "has_historic_data", "weather_hourly_download")

.station_query <- function(fields) paste0('
  query StationMetaData($returnAll: Boolean, $hasHistoricData: TriState,
                        $sortBy: StationMetadataSortBy, $sortOrder: SortOrder,
                        $page: Int, $perPage: Int) {
    stationMetaData(returnAll: $returnAll, hasHistoricData: $hasHistoricData,
                    sortBy: $sortBy, sortOrder: $sortOrder, page: $page, per_page: $perPage) {
      _metadata { page per_page total_count page_count }
      data { ', paste(fields, collapse = " "), ' }
    }
  }')

# Stations inside cfg$bbox (plus cfg$raws$bbox_buffer_deg), from FEMS station metadata.
# Cached in <raw_dir>/raws/stations.csv; refresh = TRUE asks FEMS again.
# Adds in_study_area (TRUE/FALSE) when the study-area file (study_area_sf()) and sf are present.
get_raws_stations <- function(refresh = FALSE) {
  cfg <- load_config()
  f <- data_path("raws", "stations.csv")
  if (file.exists(f) && !refresh) {
    return(utils::read.csv(f, colClasses = c(station_id = "character"), stringsAsFactors = FALSE))
  }
  raws_log("Requesting FEMS station list")
  st <- fems_query_fields(.station_query, .station_fields, .station_fields_confirmed,
                          list(returnAll = TRUE, hasHistoricData = "ALL",
                               sortBy = "station_id", sortOrder = "asc"),
                          "stationMetaData", cfg)
  if (nrow(st) == 0) stop("FEMS returned no stations")
  st$latitude <- suppressWarnings(as.numeric(st$latitude))
  st$longitude <- suppressWarnings(as.numeric(st$longitude))
  b <- cfg$bbox; buf <- cfg$raws$bbox_buffer_deg %||% 0
  keep <- !is.na(st$latitude) & !is.na(st$longitude) &
    st$longitude >= b$xmin - buf & st$longitude <= b$xmax + buf &
    st$latitude >= b$ymin - buf & st$latitude <= b$ymax + buf
  raws_log("  ", nrow(st), " stations nationally, ", sum(keep), " in the box")
  st <- st[keep, , drop = FALSE]
  st$station_id <- as.character(st$station_id)

  area <- if (requireNamespace("sf", quietly = TRUE) && nrow(st) > 0) study_area_sf(cfg = cfg) else NULL
  if (!is.null(area)) {
    raws_log("  Study area: ", attr(area, "source_file"))
    area <- sf::st_union(sf::st_transform(area, 5070))   # planar: avoids s2 validity issues
    pts <- sf::st_as_sf(st, coords = c("longitude", "latitude"), crs = 4326, remove = FALSE)
    pts <- sf::st_transform(pts, sf::st_crs(area))
    st$in_study_area <- lengths(sf::st_intersects(pts, area)) > 0
    raws_log("  ", sum(st$in_study_area), " of them inside the study-area polygon")
  }
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(st, f, row.names = FALSE)
  st
}

# First and last year to request for one station (row of the station table).
# Uses the station's period of record when FEMS gives one; otherwise cfg$raws$start_year to now.
raws_station_years <- function(row, cfg = load_config()) {
  this_year <- as.integer(format(Sys.Date(), "%Y"))
  yr <- function(x) {
    x <- as.character(x %||% NA)[1]
    if (is.na(x) || !nzchar(x)) return(NA_integer_)
    d <- as.Date(substr(x, 1, 10), optional = TRUE)               # 2012-03-13 or ...T...
    if (is.na(d)) d <- as.Date(x, format = "%m/%d/%Y", optional = TRUE)   # 3/13/2012
    if (is.na(d)) NA_integer_ else as.integer(format(d, "%Y"))
  }
  y0 <- suppressWarnings(min(yr(row$first_observation), yr(row$period_record_start), na.rm = TRUE))
  y1 <- suppressWarnings(max(yr(row$last_observation), yr(row$period_record_stop), na.rm = TRUE))
  floor_year <- cfg$raws$start_year
  y0 <- if (is.finite(y0)) max(y0, floor_year) else floor_year
  y1 <- if (is.finite(y1)) min(y1, this_year) else this_year
  if (y1 < y0) y1 <- y0
  c(y0, y1)
}

# ---- Hourly observations ---------------------------------------------------------

# weatherObs fields. Confirmed set returned data in NFDRSChartBuilder tests (2026-08); the QC
# flags are listed in the FEMS guide and kept if the server accepts them.
.wx_fields_confirmed <- c("station_id", "observation_time", "observation_time_lst",
                          "display_hour", "display_hour_lst", "observation_type",
                          "temperature", "relative_humidity", "hourly_precip", "wind_speed",
                          "wind_direction", "peak_gust_speed", "peak_gust_dir", "sol_rad",
                          "vapor_press_def", "snow_flag")
.wx_fields <- c(.wx_fields_confirmed, "t_flag", "rh_flag", "pcp_flag", "ws_flag", "wa_flag",
                "sr_flag", "gs_flag", "ga_flag")

.wx_query <- function(fields) paste0('
  query WeatherObs($startDateTimeRange: DateTime!, $endDateTimeRange: DateTime!,
                   $stationIds: String, $hasHistoricData: TriState,
                   $sortBy: WxObsSortBy, $sortOrder: SortOrder, $page: Int, $perPage: Int) {
    weatherObs(startDateTimeRange: $startDateTimeRange, endDateTimeRange: $endDateTimeRange,
               stationIds: $stationIds, hasHistoricData: $hasHistoricData,
               sortBy: $sortBy, sortOrder: $sortOrder, page: $page, per_page: $perPage) {
      _metadata { page per_page total_count page_count }
      data { ', paste(fields, collapse = " "), ' }
    }
  }')

.raws_state <- new.env()   # remembers if the optional fields were rejected, per R session

get_raws_station_year <- function(station_id, year, overwrite = FALSE, refresh_current = TRUE) {
  cfg <- load_config()
  station_id <- as.character(station_id)
  out_dir <- data_path("raws", "hourly", station_id)
  out_file <- file.path(out_dir, sprintf("raws_%s_%d.csv.gz", station_id, year))
  is_current <- year >= as.integer(format(Sys.Date(), "%Y"))
  if (file.exists(out_file) && !overwrite && !(is_current && refresh_current)) {
    message("exists, skipping: ", basename(out_file)); return(invisible(out_file))
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  t0 <- Sys.time()

  chunks <- raws_year_chunks(year, cfg$raws$chunk_months)
  parts <- list()
  for (k in seq_len(nrow(chunks))) {
    fields <- if (isTRUE(.raws_state$confirmed_only)) .wx_fields_confirmed else .wx_fields
    vars <- list(startDateTimeRange = paste0(chunks$start[k], "T00:00:00Z"),
                 endDateTimeRange   = paste0(chunks$end[k], "T23:59:59Z"),
                 stationIds = station_id, hasHistoricData = "ALL",
                 sortBy = "observation_time", sortOrder = "asc")
    d <- fems_query_fields(.wx_query, fields, .wx_fields_confirmed, vars, "weatherObs", cfg)
    if (nrow(d) > 0 && !all(.wx_fields %in% names(d))) .raws_state$confirmed_only <- TRUE
    parts[[k]] <- d
    Sys.sleep(cfg$raws$pause_seconds)
  }
  wx <- raws_bind(parts)
  fields <- if (isTRUE(.raws_state$confirmed_only)) .wx_fields_confirmed else .wx_fields

  if (nrow(wx) == 0) {
    wx <- as.data.frame(setNames(replicate(length(fields), character(0), simplify = FALSE), fields))
  } else {
    wx <- wx[!duplicated(wx[, c("observation_time", "observation_type")]), , drop = FALSE]
  }

  part <- paste0(out_file, ".part")
  con <- gzfile(part, "w")
  utils::write.csv(wx, con, row.names = FALSE, na = "")
  close(con)
  file.rename(part, out_file)

  secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
  if (nrow(wx) == 0) {
    raws_log(sprintf("  %s %d: no data (empty file saved) in %d s", station_id, year, secs))
  } else {
    raws_log(sprintf("  %s %d: %d rows (%s to %s UTC) in %d s", station_id, year, nrow(wx),
                     substr(min(wx$observation_time), 1, 16),
                     substr(max(wx$observation_time), 1, 16), secs))
  }
  invisible(out_file)
}

# Loop over stations and years, calling fetch(station_id, year, refresh_current) for each.
# A station-year that fails after retries is logged, alerted and skipped (the next run tries
# it again); bad credentials stop the run. Shared by the weather and NFDRS downloads.
# Returns the failed station-years.
raws_loop <- function(fetch, label, station_ids = NULL, years = NULL, refresh_current = TRUE,
                      refresh_stations = FALSE) {
  cfg <- load_config()
  st <- get_raws_stations(refresh = refresh_stations)
  ids <- as.character(station_ids %||% unlist(cfg$raws$station_ids) %||% st$station_id)
  failed <- character(0)
  for (i in seq_along(ids)) {
    id <- ids[i]
    row <- st[st$station_id == id, , drop = FALSE]
    yrs <- if (!is.null(years)) years else if (nrow(row) == 1) {
      r <- raws_station_years(row, cfg); r[1]:r[2]
    } else cfg$raws$start_year:as.integer(format(Sys.Date(), "%Y"))
    nm <- if (nrow(row) == 1) row$station_name else "?"
    raws_log(sprintf("%s: station %s %s (%d of %d): %d-%d", label, id, nm, i, length(ids),
                     min(yrs), max(yrs)))
    n_fail <- 0
    for (yr in yrs) {
      ok <- tryCatch({ fetch(id, yr, refresh_current); TRUE },
                     error = function(e) {
                       if (inherits(e, "fems_auth_error")) stop(e)   # bad key: stop the run
                       raws_log("  FAILED ", label, " ", id, " ", yr, ": ", conditionMessage(e))
                       FALSE
                     })
      if (!ok) { failed <- c(failed, paste(id, yr)); n_fail <- n_fail + 1 }
    }
    if (n_fail > 0) {
      notify(sprintf("%s station %s %s: %d year(s) failed; rerun to retry", label, id, nm, n_fail),
             title = paste("RAWS", label, "download: failures"), priority = "high", tags = "warning",
             important = FALSE)   # can repeat per station; counts toward notify$max_per_run
    } else if (i %% (cfg$notify$raws_every_n_stations %||% 25) == 0) {
      notify(sprintf("%s: %d of %d stations done (last: %s %s)", label, i, length(ids), id, nm),
             title = paste("RAWS", label, "download"), priority = "low")
    }
  }
  if (length(failed) > 0) raws_log(label, " failed station-years (rerun to retry): ",
                                   paste(failed, collapse = ", "))
  invisible(failed)
}

# Hourly weather for all stations (or station_ids), each over its own period of record
# unless years is given.
get_raws_range <- function(station_ids = NULL, years = NULL, refresh_current = TRUE,
                           refresh_stations = FALSE) {
  cfg <- load_config()
  failed <- raws_loop(function(id, yr, rc) get_raws_station_year(id, yr, refresh_current = rc),
                      "weather", station_ids, years, refresh_current, refresh_stations)
  write_data_readme(
    data_path("raws"),
    dataset = "RAWS hourly weather and NFDRS observations from FEMS, stations in the study box",
    source_url = paste0(cfg$raws$endpoint, " (stationMetaData, weatherObs)"),
    version = "FEMS as served on download date (current year provisional)",
    call = "R/download_raws_hourly.R :: get_raws_range()",
    notes = paste0(
      "Box: ", paste(unlist(cfg$bbox), collapse = ", "), " plus ", cfg$raws$bbox_buffer_deg,
      " deg. Station list: stations.csv (in_study_area = inside the study area in config.yml study_area:, as of the station-list download).\n",
      "Weather: one gzipped CSV per station per UTC year in hourly/<station_id>/; header-only file = no data that year.\n",
      "NFDRS: one gzipped CSV per station per local-station-time year in nfdrs/<station_id>/ ",
      "(R/download_raws_nfdrs.R; fuel models in the fuel_model column).\n",
      "Units as served: temperature degF, relative_humidity %, hourly_precip in, wind/gust mph, ",
      "directions deg (peak_gust_dir may be tens of degrees; check), sol_rad W/m2, vapor_press_def Pa.\n",
      "observation_type O = observed. *_flag columns are FEMS QC flags (when served). No QC applied here.\n",
      "Progress log: download_log.txt in this folder.\n",
      "Limitations: sparse in the low desert; station moves and sensor changes are not adjusted."))
  invisible(failed)
}
