#!/usr/bin/env Rscript
# Completeness of the Synoptic station data, by station and year:
#   Rscript R/check_synoptic.R            # on the machine with the data; run again any time
# Reads <synoptic>/obs and writes to <processed_dir>/synoptic_check/:
#   station_years.csv   one row per station and UTC year (columns below)
#   station_months.csv  one row per station, year and month: % of the month's hours with wind, temperature and humidity
#   stations.csv        one row per station
#   normals_stations.csv  per station: usable years overall and for each month, and which stations qualify for normals
#   completeness.pdf    one heatmap per network: share of hours with a wind report
#
# INTERNAL USE: these results come from Synoptic data, and Synoptic's terms (section 2.2(d), checked
# 2026-12-22, https://synopticdata.com/tcs) limit all use to internal purposes without written consent. Keep
# them out of git and off the project site.
#
# Stations report every 1 to 60 minutes and change over the years, so rows can't be compared. An hour counts
# here if it has at least one report with a value.
#   pct_wind, pct_temp, pct_rh   % of the station's hours with a value. "The station's hours" are those of the year
#                                between the start and end of its record (listed dates, or first and last
#                                report when those lie outside the listed dates)
#   pct_all3                     % of those hours with wind, temperature and humidity
#   pct_wind_of_year             wind hours as % of the whole year (low in a station's first and last year)
#   longest_gap_days             longest stretch without a wind value within the station's hours
#   minutes_between              median time between reports
#   rows_before_listed_start     reports earlier than the start date in Synoptic's station list
#   thin                         TRUE when pct_wind is below THIN_PCT

source(here::here("R/download_synoptic.R"))
source(here::here("R/station_screen.R"))   # cutoffs, the normals rule and the shared code

# One file: hours (since 1970) with a value for each variable, and the reporting interval
read_station_year <- function(f, listed_start) {
  cols <- names(fread(f, nrows = 0))
  sets <- lapply(c(wind = "wind_speed", temp = "air_temp", rh = "relative_humidity"),
                 function(v) grep(paste0("^", v, "_set_"), cols, value = TRUE))
  d <- fread(f, select = c("utc", unlist(sets, use.names = FALSE)), colClasses = list(character = "utc"),
             showProgress = FALSE)
  if (nrow(d) == 0) return(list(rows = 0L, hours = list(wind = integer(0), temp = integer(0), rh = integer(0))))
  h <- hour_index(d$utc)
  has <- function(cc) if (length(cc)) unique(h[rowSums(!is.na(d[, ..cc])) > 0]) else integer(0)
  mins <- as.numeric(as.POSIXct(d$utc, format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")) / 60
  list(rows = nrow(d), first = min(h), last = max(h), hours = lapply(sets, has),
       minutes = if (nrow(d) > 1) median(diff(mins)) else NA_real_,
       early = if (is.na(listed_start)) NA_integer_ else sum(h < day_index(listed_start)))
}

check_station <- function(row) {
  sf <- station_files(data_path("synoptic", "obs", row$stid), "^synoptic_.+_[0-9]{4}\\.csv\\.gz$")
  if (length(sf$f) == 0) return(NULL)
  x <- lapply(sf$f, read_station_year, listed_start = row$record_start)
  first <- unlist(lapply(x, `[[`, "first")); last <- unlist(lapply(x, `[[`, "last"))
  # Record of the station, in hours: listed dates widened to the reports actually present
  start <- min(c(if (!is.na(row$record_start)) day_index(row$record_start), first))
  end <- max(c(if (!is.na(row$record_end)) day_index(row$record_end) + 23L, last))
  assess_station(row, sf$f, sf$yrs, x, start, end)
}

check_synoptic <- function() {
  cfg <- load_config(); setDTthreads(1)
  st <- get_synoptic_stations()
  out <- file.path(cfg$processed_dir, "synoptic_check")
  res <- assess_all(st, check_station)
  sy <- res$years

  # Station-years the station list says should exist but have no file
  want <- rbindlist(lapply(seq_len(nrow(st)), function(i) {
    y <- synoptic_years(st[i, ], cfg); if (length(y)) data.table(stid = st$stid[i], year = y) }))
  missing <- want[!sy, on = c("stid", "year")]

  w <- write_completeness(res, out, "Internal use only; data aggregated by Synoptic.")
  stations <- w$stations; norm <- w$normals

  cat(sprintf("\n%d stations, %s station-years on disk; %d expected station-year(s) have no file\n",
              uniqueN(sy$stid), format(nrow(sy), big.mark = ","), nrow(missing)))
  if (nrow(missing)) print(head(missing, 20))
  cat(sprintf("Thin = wind in under %d%% of the station's hours. full_10y = stations with 10 or more nearly full years.\n\n", THIN_PCT))
  a <- sy[, .(stations = uniqueN(stid), station_years = .N, empty = sum(rows == 0), thin = sum(thin),
              median_pct_wind = median(pct_wind, na.rm = TRUE), median_pct_all3 = median(pct_all3, na.rm = TRUE)), by = network]
  b <- stations[, .(full_10y = sum(full_years >= 10)), by = network]
  print(as.data.frame(a[b, on = "network"]), row.names = FALSE)
  cat("\nReports before the listed start date, station-years: ", sum(sy$rows_before_listed_start > 0, na.rm = TRUE), "\n", sep = "")
  report_normals(norm)
  xy <- c("longitude", "latitude")
  report_coverage(list(`Synoptic, whole years` = st[st$stid %in% norm[pass_years == TRUE]$stid, xy],
                       `Synoptic, years and months` = st[st$stid %in% norm[pass_years & pass_months]$stid, xy]), cfg)
  cat("\nTables and heatmaps: ", out, " (internal use only)\n", sep = "")
  invisible(sy)
}

if (sys.nframe() == 0L) check_synoptic()
