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
#
# Only measured hours count. FEMS fills missing hours with estimates based on ERA5-Land (documented for 2005-2022,
# https://www.wildfire.gov/page/fems-climatology-data) and flags every value: 0 = original kept, 1 = missing,
# replaced with an estimate, 2 = suspicious, original kept. Values flagged 1 count as missing here. The newest
# values have no flag yet; they count as measured, and the screen is repeated without them to show if that matters.

source(here::here("R/station_screen.R"))

RAWS_RANGES <- list(temperature = c(-20, 130), relative_humidity = c(0, 100), wind_speed = c(0, 100))  # degF, %, mph
RAWS_FLAGS <- c(temperature = "t_flag", relative_humidity = "rh_flag", wind_speed = "ws_flag")

read_raws_year <- function(f) {
  cols <- names(fread(f, nrows = 0))
  d <- fread(f, select = intersect(c("observation_time", "observation_type", names(RAWS_RANGES), RAWS_FLAGS), cols),
             colClasses = "character", showProgress = FALSE)
  d <- d[is.na(observation_type) | observation_type %in% c("", "O")]
  h <- hour_index(d$observation_time)
  if (anyNA(h)) stop("unreadable observation_time in ", basename(f))
  v <- lapply(names(RAWS_RANGES), function(k) {
    x <- suppressWarnings(as.numeric(d[[k]])); r <- RAWS_RANGES[[k]]; fk <- RAWS_FLAGS[[k]]
    flag <- if (fk %in% cols) suppressWarnings(as.integer(d[[fk]])) else rep(NA_integer_, nrow(d))
    ok <- !is.na(x) & x >= r[1] & x <= r[2]
    list(measured = unique(h[ok & !(flag %in% 1L)]), flagged = unique(h[ok & flag %in% c(0L, 2L)]),
         n = c(all = sum(ok), est = sum(ok & flag %in% 1L), susp = sum(ok & flag %in% 2L), blank = sum(ok & is.na(flag))),
         last_flag = if (any(ok & !is.na(flag))) max(h[ok & !is.na(flag)]) else NA_integer_)
  })
  names(v) <- c("temp", "rh", "wind")
  tally <- as.data.table(as.list(unlist(lapply(v, `[[`, "n"))))   # temp.all, temp.est, ... wind.blank
  tally[, last_flag := v$wind$last_flag]
  mins <- sort(h * 60 + as.integer(substr(d$observation_time, 15, 16)))
  list(rows = nrow(d), first = if (nrow(d)) min(h), last = if (nrow(d)) max(h),
       hours = lapply(v, `[[`, "measured"), hours_flagged = lapply(v, `[[`, "flagged"), tally = tally,
       minutes = if (nrow(d) > 1) as.numeric(median(diff(mins))) else NA_real_)
}

check_raws_station <- function(row) {
  sf <- station_files(data_path("raws", "hourly", row$stid), "^raws_.+_[0-9]{4}\\.csv\\.gz$")
  if (length(sf$f) == 0) return(NULL)
  x <- lapply(sf$f, read_raws_year)
  first <- unlist(lapply(x, `[[`, "first")); last <- unlist(lapply(x, `[[`, "last"))
  if (length(first) == 0) return(NULL)   # no data in any year
  r <- assess_station(row, sf$f, sf$yrs, x, min(first), max(last))
  # The same without the values that have no flag
  s <- assess_station(row, sf$f, sf$yrs, lapply(x, function(z) { z$hours <- z$hours_flagged; z }), min(first), max(last))
  r$years[, pct_all3_flagged := s$years$pct_all3]
  r$months[, pct_all3_flagged := s$months$pct_all3]
  r$years <- cbind(r$years, rbindlist(lapply(x, `[[`, "tally")))
  r
}

report_flags <- function(sy) {
  p <- function(a, b) round(100 * sum(a) / sum(b), 1)
  cat("\nPercent of hourly values by FEMS flag (est = estimated, counted as missing; susp = suspicious, kept; blank = no flag):\n")
  print(as.data.frame(sy[, .(stations = .N, est_temp = p(temp.est, temp.all), est_rh = p(rh.est, rh.all),
                             est_wind = p(wind.est, wind.all), susp_wind = p(wind.susp, wind.all),
                             blank_wind = p(wind.blank, wind.all)), keyby = year]), row.names = FALSE)
  z <- sy[!is.na(last_flag), .(last_flag = max(last_flag)), by = stid]$last_flag
  if (length(z)) {
    d <- format(as.Date(floor(as.numeric(quantile(z, c(0, 0.5, 1), names = FALSE)) / 24), origin = "1970-01-01"))
    cat(sprintf("Last flagged wind value per station: earliest %s, median %s, latest %s\n", d[1], d[2], d[3]))
  }
}

check_raws <- function() {
  cfg <- load_config(); setDTthreads(1)
  st <- raws_station_table(cfg)
  out <- file.path(cfg$processed_dir, "raws_check")
  res <- assess_all(st, check_raws_station)
  w <- write_completeness(res, out, "Measured hours only. Data: FEMS.")
  sy <- res$years
  cat(sprintf("\n%d RAWS stations in the list, %d with data, %s station-years on disk\n", nrow(st),
              uniqueN(sy$stid), format(nrow(sy), big.mark = ",")))
  cat(sprintf("%d are within %s km of the study area and at or below %s ft (elevations read as %s)\n", sum(st$keep),
              cfg$synoptic$buffer_km, format(cfg$synoptic$max_elevation_ft, big.mark = ","), attr(st, "elevation_unit")))
  report_flags(sy)
  d <- sy[rows > 0]
  cat(sprintf("\nMeasured hours only, from here on\nThin (wind in under %d%% of the station's hours): %d of %d station-years with data; median %s%% of hours with wind, %s%% with all three\n",
              THIN_PCT, sum(d$thin), nrow(d), median(d$pct_wind, na.rm = TRUE), median(d$pct_all3, na.rm = TRUE)))
  place <- function(n) copy(n)[, network := fifelse(stid %in% st$stid[st$keep], "RAWS, in siting rule", "RAWS, too far or high")]
  norm <- place(w$normals)
  report_normals(norm)

  # Would the answer change if values without a flag were not trusted?
  strict <- place(screen_normals(copy(sy)[, pct_all3 := pct_all3_flagged], copy(res$months)[, pct_all3 := pct_all3_flagged]))
  a <- norm[stid %in% st$stid[st$keep] & pass_years & pass_months, stid]
  b <- strict[stid %in% a & pass_years & pass_months, stid]
  cat(sprintf("\nIf values without a flag also counted as missing, %d of the %d core RAWS stations would still pass\n", length(b), length(a)))
  lost <- strict[stid %in% setdiff(a, b), .(stid, name = substr(name, 1, 30), years_ok, short_months)]
  if (nrow(lost)) print(as.data.frame(lost), row.names = FALSE)

  cat("\nTables and heatmaps: ", out, "\n", sep = "")
  build_station_list(cfg)
  invisible(sy)
}

if (sys.nframe() == 0L) check_raws()
