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
suppressPackageStartupMessages(library(data.table))

THIN_PCT <- 75   # below this a station-year is flagged as thin (our choice)

# Stations for normals (confirmed by Mike 2026-12-29): wind, temperature and humidity together in at least THIN_PCT of
# the hours, in at least NORMALS_MIN_YEARS of these years. Judged for whole years and for each calendar
# month, because a year can pass while missing a whole season. Months are UTC months.
NORMALS_YEARS <- 2014:2025
NORMALS_MIN_YEARS <- 10

hour_index <- function(utc) {   # hours since 1970 from "2024-06-15T13:05:00Z"
  as.integer(as.Date(substr(utc, 1, 10))) * 24L + as.integer(substr(utc, 12, 13))
}
day_index <- function(d) as.integer(as.Date(d)) * 24L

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
  id <- row$stid
  f <- list.files(data_path("synoptic", "obs", id), pattern = "^synoptic_.+_[0-9]{4}\\.csv\\.gz$", full.names = TRUE)
  f <- f[!grepl("\\.part\\.csv\\.gz$", f)]
  if (length(f) == 0) return(NULL)
  yrs <- as.integer(sub(".*_([0-9]{4})\\.csv\\.gz$", "\\1", f))
  f <- f[order(yrs)]; yrs <- sort(yrs)
  x <- lapply(f, read_station_year, listed_start = row$record_start)
  first <- unlist(lapply(x, `[[`, "first")); last <- unlist(lapply(x, `[[`, "last"))
  # Record of the station, in hours: listed dates widened to the reports actually present
  start <- min(c(if (!is.na(row$record_start)) day_index(row$record_start), first))
  end <- max(c(if (!is.na(row$record_end)) day_index(row$record_end) + 23L, last))
  years <- rbindlist(lapply(seq_along(x), function(i) {
    s <- x[[i]]; y <- yrs[i]
    y0 <- day_index(sprintf("%d-01-01", y)); y1 <- day_index(sprintf("%d-12-31", y)) + 23L
    # The current year ends when its file was written
    a <- max(y0, start); b <- min(y1, end, as.integer(as.numeric(file.mtime(f[i])) %/% 3600))
    n <- max(b - a + 1L, 0L)
    pct <- function(h) if (n == 0) NA_real_ else round(100 * sum(h >= a & h <= b) / n, 1)
    w <- sort(s$hours$wind)
    data.table(stid = id, name = row$name, network = row$network, year = y, rows = s$rows, hours_in_record = n,
               pct_wind = pct(w), pct_temp = pct(s$hours$temp), pct_rh = pct(s$hours$rh),
               pct_all3 = pct(Reduce(intersect, s$hours)),
               pct_wind_of_year = round(100 * length(w) / (y1 - y0 + 1), 1),
               longest_gap_days = if (n == 0) NA_real_ else round(max(diff(c(a - 1L, w[w >= a & w <= b], b + 1L)) - 1L) / 24, 1),
               minutes_between = s$minutes %||% NA_real_, rows_before_listed_start = s$early %||% 0L)
  }))
  # Months are judged against the whole calendar month; months after the file was written are left out
  months <- rbindlist(lapply(seq_along(x), function(i) {
    m0 <- as.Date(sprintf("%d-%02d-01", yrs[i], 1:12)); m1 <- c(m0[-1], as.Date(sprintf("%d-01-01", yrs[i] + 1)))
    all3 <- Reduce(intersect, x[[i]]$hours)
    n <- vapply(1:12, function(m) sum(all3 >= day_index(m0[m]) & all3 < day_index(m1[m])), 0L)
    data.table(stid = id, name = row$name, network = row$network, year = yrs[i], month = 1:12,
               pct_all3 = round(100 * n / (day_index(m1) - day_index(m0)), 1))[m0 <= as.Date(file.mtime(f[i]))]
  }))
  list(years = years, months = months)
}

check_synoptic <- function(cores = max(1L, min(4L, parallel::detectCores() - 1L))) {
  cfg <- load_config(); setDTthreads(1)
  st <- get_synoptic_stations()
  out <- file.path(cfg$processed_dir, "synoptic_check")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  one <- function(i) tryCatch(check_station(st[i, ]), error = function(e) paste(st$stid[i], conditionMessage(e)))
  res <- if (.Platform$OS.type == "windows") lapply(seq_len(nrow(st)), one) else
    parallel::mclapply(seq_len(nrow(st)), one, mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(res, function(r) !is.null(r) && !is.list(r), logical(1))
  if (any(bad)) stop("could not check: ", paste(unlist(res[bad]), collapse = "; "))
  sy <- rbindlist(lapply(res, `[[`, "years")); sm <- rbindlist(lapply(res, `[[`, "months"))
  if (nrow(sy) == 0) stop("no Synoptic files found in ", data_path("synoptic", "obs"))
  sy[, thin := is.na(pct_wind) | pct_wind < THIN_PCT]

  # Station-years the station list says should exist but have no file
  want <- rbindlist(lapply(seq_len(nrow(st)), function(i) {
    y <- synoptic_years(st[i, ], cfg); if (length(y)) data.table(stid = st$stid[i], year = y) }))
  missing <- want[!sy, on = c("stid", "year")]

  this <- as.integer(format(Sys.time(), "%Y", tz = "UTC"))
  stations <- sy[, .(first_year = min(year), last_year = max(year), years = .N, empty_years = sum(rows == 0),
                     thin_years = sum(thin),
                     # years complete enough on a whole-calendar-year basis, as normals need
                     full_years = sum(pct_wind_of_year >= THIN_PCT & year < this),
                     pct_wind = round(sum(pct_wind * hours_in_record, na.rm = TRUE) / sum(hours_in_record), 1),
                     pct_all3 = round(sum(pct_all3 * hours_in_record, na.rm = TRUE) / sum(hours_in_record), 1),
                     longest_gap_days = max(longest_gap_days, na.rm = TRUE)),
                 by = .(stid, name, network)]
  fwrite(sy, file.path(out, "station_years.csv"))
  fwrite(sm, file.path(out, "station_months.csv"))
  fwrite(stations, file.path(out, "stations.csv"))
  norm <- screen_normals(sy, sm)
  fwrite(norm, file.path(out, "normals_stations.csv"))
  plot_synoptic(sy, file.path(out, "completeness.pdf"))

  cat(sprintf("\n%d stations, %s station-years on disk; %d expected station-year(s) have no file\n",
              uniqueN(sy$stid), format(nrow(sy), big.mark = ","), nrow(missing)))
  if (nrow(missing)) print(head(missing, 20))
  cat(sprintf("Thin = wind in under %d%% of the station's hours. full_10y = stations with 10 or more nearly full years.\n\n", THIN_PCT))
  a <- sy[, .(stations = uniqueN(stid), station_years = .N, empty = sum(rows == 0), thin = sum(thin),
              median_pct_wind = median(pct_wind, na.rm = TRUE), median_pct_all3 = median(pct_all3, na.rm = TRUE)), by = network]
  b <- stations[, .(full_10y = sum(full_years >= 10)), by = network]
  print(as.data.frame(a[b, on = "network"]), row.names = FALSE)
  cat("\nReports before the listed start date, station-years: ", sum(sy$rows_before_listed_start > 0, na.rm = TRUE), "\n", sep = "")
  report_normals(norm, st, cfg)
  cat("\nTables and heatmaps: ", out, " (internal use only)\n", sep = "")
  invisible(sy)
}

# Per station: years (of NORMALS_YEARS) that pass on the whole year, and years that pass in each month
screen_normals <- function(sy, sm) {
  hours <- function(y) 24 * as.integer(as.Date(sprintf("%d-01-01", y + 1)) - as.Date(sprintf("%d-01-01", y)))
  a <- sy[, .(years_ok = sum(pct_all3 * hours_in_record / hours(year) >= THIN_PCT & year %in% NORMALS_YEARS, na.rm = TRUE)),
          by = .(stid, name, network)]
  m <- sm[, .(ok = sum(pct_all3 >= THIN_PCT & year %in% NORMALS_YEARS)), by = .(stid, month)]
  w <- dcast(m, stid ~ factor(month.abb[month], levels = month.abb), value.var = "ok", fill = 0L, drop = FALSE)
  a <- a[w, on = "stid"]
  mm <- as.matrix(a[, month.abb, with = FALSE])
  a[, `:=`(months_ok = rowSums(mm >= NORMALS_MIN_YEARS),
           short_months = apply(mm < NORMALS_MIN_YEARS, 1, function(z) paste(month.abb[z], collapse = " ")))]
  a[, `:=`(pass_years = years_ok >= NORMALS_MIN_YEARS, pass_months = months_ok == 12L)]
  a[order(network, stid)]
}

report_normals <- function(norm, st, cfg) {
  cat(sprintf("\nStations for normals: wind, temperature and humidity in %d%% of hours, in %d or more of %d-%d\n",
              THIN_PCT, NORMALS_MIN_YEARS, min(NORMALS_YEARS), max(NORMALS_YEARS)))
  print(as.data.frame(norm[, .(stations = .N, pass_whole_years = sum(pass_years), pass_every_month = sum(pass_months),
                               pass_both = sum(pass_years & pass_months)), by = network]), row.names = FALSE)
  drop <- norm[pass_years & !pass_months, .(network, stid, name = substr(name, 1, 30), years_ok, short_months)]
  if (nrow(drop)) { cat("\nPass on whole years but short in some months:\n"); print(as.data.frame(drop), row.names = FALSE) }
  cat("\nStations with enough years, by month:\n")
  print(vapply(month.abb, function(m) sum(norm[[m]] >= NORMALS_MIN_YEARS), 0L))

  # How far the study area is from the nearest station, on a 5 km grid. RAWS are not screened for completeness.
  area <- study_area_sf("exploratory", cfg = cfg)
  if (is.null(area)) { cat("\nNo study area file here, so no coverage table\n"); return(invisible(NULL)) }
  area <- sf::st_union(sf::st_make_valid(sf::st_transform(area, 5070)))
  g <- sf::st_make_grid(area, cellsize = 5000, what = "centers")
  g <- g[lengths(sf::st_intersects(g, area)) > 0]
  km_to <- function(d) {
    p <- sf::st_transform(sf::st_as_sf(d, coords = c("longitude", "latitude"), crs = 4326), 5070)
    apply(matrix(as.numeric(sf::st_distance(g, p)), nrow = length(g)), 1, min) / 1000
  }
  xy <- c("longitude", "latitude")
  sets <- list(`Synoptic, whole years` = st[st$stid %in% norm[pass_years == TRUE]$stid, xy],
               `Synoptic, years and months` = st[st$stid %in% norm[pass_years & pass_months]$stid, xy])
  rf <- data_path("raws", "stations.csv")
  if (file.exists(rf)) {
    raws <- utils::read.csv(rf)[, xy]; raws <- raws[stats::complete.cases(raws), ]
    sets$`RAWS, all` <- raws
    sets$`RAWS + Synoptic, years and months` <- rbind(raws, sets[[2]])
  }
  cat("\nStudy area by distance to the nearest station:\n")
  print(do.call(rbind, lapply(names(sets), function(n) {
    if (nrow(sets[[n]]) == 0) return(data.frame(set = n, stations = 0, median_km = NA, pct_within_25km = 0, pct_within_50km = 0))
    k <- km_to(sets[[n]])
    data.frame(set = n, stations = nrow(sets[[n]]), median_km = round(stats::median(k)),
               pct_within_25km = round(100 * mean(k <= 25)), pct_within_50km = round(100 * mean(k <= 50)))
  })), row.names = FALSE)
}

plot_synoptic <- function(sy, file) {
  library(ggplot2)
  grDevices::pdf(file, width = 11, height = 8.5)
  on.exit(grDevices::dev.off())
  for (n in sort(unique(sy$network))) {
    d <- sy[network == n]
    d[, label := factor(paste(stid, substr(name, 1, 30)), levels = rev(sort(unique(paste(stid, substr(name, 1, 30))))))]
    print(ggplot(d, aes(year, label, fill = pct_wind)) + geom_tile(colour = "white", linewidth = 0.1) +
            scale_fill_viridis_c(limits = c(0, 100), name = "% of hours") +
            scale_x_continuous(limits = range(sy$year) + c(-0.5, 0.5), oob = scales::oob_keep) +
            labs(x = NULL, y = NULL, title = paste0(n, ": hours with a wind report"),
                 subtitle = "Share of the hours in the station's record each year. Internal use only; data aggregated by Synoptic.") +
            theme_minimal(base_size = 10) + theme(axis.text.y = element_text(size = 6)))
  }
}

if (sys.nframe() == 0L) check_synoptic()
