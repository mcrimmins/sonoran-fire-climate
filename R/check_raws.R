#!/usr/bin/env Rscript
# Completeness of the RAWS hourly weather (FEMS), and which stations have enough years for normals, by the same
# rules as R/check_synoptic.R (cutoffs in R/station_screen.R). Then the combined RAWS + Synoptic list.
#   Rscript R/check_raws.R            # on the machine with the data; run again any time
# Reads <raws>/hourly and writes to <processed_dir>/raws_check/ the files described in R/check_synoptic.R
# (station_years, station_months, stations, normals_stations, completeness.pdf), and
# <processed_dir>/station_list/normals_stations.csv (internal use only: it includes Synoptic results).
#
# A station's record runs from its first to its last report. Values outside the ranges below count as missing,
# and only observed rows count (observation_type O, or none given).

source(here::here("R/station_screen.R"))

RAWS_RANGES <- list(temperature = c(-20, 130), relative_humidity = c(0, 100), wind_speed = c(0, 100))  # degF, %, mph

read_raws_year <- function(f) {
  none <- list(rows = 0L, hours = list(wind = integer(0), temp = integer(0), rh = integer(0)))
  d <- fread(f, select = c("observation_time", "observation_type", names(RAWS_RANGES)), colClasses = "character",
             showProgress = FALSE)
  d <- d[is.na(observation_type) | observation_type %in% c("", "O")]
  if (nrow(d) == 0) return(none)
  h <- hour_index(d$observation_time)
  if (anyNA(h)) stop("unreadable observation_time in ", basename(f))
  has <- function(v) {
    x <- suppressWarnings(as.numeric(d[[v]])); r <- RAWS_RANGES[[v]]
    unique(h[!is.na(x) & x >= r[1] & x <= r[2]])
  }
  mins <- sort(h * 60 + as.integer(substr(d$observation_time, 15, 16)))
  list(rows = nrow(d), first = min(h), last = max(h),
       hours = list(wind = has("wind_speed"), temp = has("temperature"), rh = has("relative_humidity")),
       minutes = if (nrow(d) > 1) as.numeric(median(diff(mins))) else NA_real_)
}

check_raws_station <- function(row) {
  sf <- station_files(data_path("raws", "hourly", row$stid), "^raws_.+_[0-9]{4}\\.csv\\.gz$")
  if (length(sf$f) == 0) return(NULL)
  x <- lapply(sf$f, read_raws_year)
  first <- unlist(lapply(x, `[[`, "first")); last <- unlist(lapply(x, `[[`, "last"))
  if (length(first) == 0) return(NULL)   # no data in any year
  assess_station(row, sf$f, sf$yrs, x, min(first), max(last))
}

check_raws <- function() {
  cfg <- load_config(); setDTthreads(1)
  st <- raws_station_table(cfg)
  out <- file.path(cfg$processed_dir, "raws_check")
  res <- assess_all(st, check_raws_station)
  w <- write_completeness(res, out, "Data: FEMS.")
  sy <- res$years
  cat(sprintf("\n%d RAWS stations in the list, %d with data, %s station-years on disk\n", nrow(st),
              uniqueN(sy$stid), format(nrow(sy), big.mark = ",")))
  cat(sprintf("%d are within %s km of the study area and at or below %s ft (elevations read as %s)\n", sum(st$keep),
              cfg$synoptic$buffer_km, format(cfg$synoptic$max_elevation_ft, big.mark = ","), attr(st, "elevation_unit")))
  d <- sy[rows > 0]
  cat(sprintf("Thin (wind in under %d%% of the station's hours): %d of %d station-years with data; median %s%% of hours with wind, %s%% with all three\n",
              THIN_PCT, sum(d$thin), nrow(d), median(d$pct_wind, na.rm = TRUE), median(d$pct_all3, na.rm = TRUE)))
  norm <- copy(w$normals)[, network := fifelse(stid %in% st$stid[st$keep], "RAWS, in siting rule", "RAWS, too far or high")]
  report_normals(norm)
  cat("\nTables and heatmaps: ", out, "\n", sep = "")
  build_station_list(cfg)
  invisible(sy)
}

if (sys.nframe() == 0L) check_raws()
