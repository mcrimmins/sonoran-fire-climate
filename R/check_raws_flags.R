#!/usr/bin/env Rscript
# How many RAWS hours did FEMS estimate, and do the stations for normals still pass on measured hours only?
#   Rscript R/check_raws_flags.R      # from the project folder on the machine with the data; writes nothing
# FEMS fills missing RAWS hours with values estimated from ERA5-Land, documented for 2005-2022, and marks them in
# *_flag: 0 = original kept, 1 = missing, replaced with an estimate, 2 = suspicious, original kept.
# https://www.wildfire.gov/page/fems-climatology-data
# Same rules and ranges as R/check_raws.R, but hours whose value is flagged 1 count as missing.

source(here::here("R/check_raws.R"))   # functions only; does not run the check

FLAG_OF <- c(temperature = "t_flag", relative_humidity = "rh_flag", wind_speed = "ws_flag")

read_raws_flags <- function(f) {
  cols <- names(fread(f, nrows = 0))
  d <- fread(f, select = intersect(c("observation_time", "observation_type", names(FLAG_OF), FLAG_OF), cols),
             colClasses = "character", showProgress = FALSE)
  d <- d[is.na(observation_type) | observation_type %in% c("", "O")]
  h <- hour_index(d$observation_time)
  flag <- lapply(FLAG_OF, function(k) if (k %in% cols) suppressWarnings(as.integer(d[[k]])) else rep(NA_integer_, nrow(d)))
  ok <- lapply(names(FLAG_OF), function(v) {
    x <- suppressWarnings(as.numeric(d[[v]])); r <- RAWS_RANGES[[v]]
    !is.na(x) & x >= r[1] & x <= r[2]
  })
  names(ok) <- names(FLAG_OF)
  measured <- lapply(names(FLAG_OF), function(v) unique(h[ok[[v]] & !(flag[[v]] %in% 1L)]))
  names(measured) <- c("temp", "rh", "wind")
  n <- function(v, code) sum(ok[[v]] & flag[[v]] %in% code)
  tally <- data.table(has_flags = all(FLAG_OF %in% cols), values = sum(ok$wind_speed),
                      est_temp = n("temperature", 1L), est_rh = n("relative_humidity", 1L), est_wind = n("wind_speed", 1L),
                      susp_wind = n("wind_speed", 2L), blank_wind = n("wind_speed", NA_integer_),
                      n_temp = sum(ok$temperature), n_rh = sum(ok$relative_humidity))
  list(rows = nrow(d), first = if (nrow(d)) min(h), last = if (nrow(d)) max(h), hours = measured, tally = tally)
}

flags_station <- function(row) {
  sf <- station_files(data_path("raws", "hourly", row$stid), "^raws_.+_[0-9]{4}\\.csv\\.gz$")
  if (length(sf$f) == 0) return(NULL)
  x <- lapply(sf$f, read_raws_flags)
  first <- unlist(lapply(x, `[[`, "first")); last <- unlist(lapply(x, `[[`, "last"))
  if (length(first) == 0) return(NULL)
  r <- assess_station(row, sf$f, sf$yrs, x, min(first), max(last))
  r$years <- cbind(r$years, rbindlist(lapply(x, `[[`, "tally")))
  r
}

check_raws_flags <- function() {
  cfg <- load_config(); setDTthreads(1)
  st <- raws_station_table(cfg)
  res <- assess_all(st, flags_station)
  sy <- res$years
  cat(sprintf("\nFiles with flag columns: %d of %d\n", sum(sy$has_flags), nrow(sy)))
  cat("\nPercent of hourly values by FEMS flag, all stations (est = estimated, susp = suspicious but kept, blank = no flag):\n")
  p <- function(a, b) round(100 * sum(a) / sum(b), 1)
  print(as.data.frame(sy[, .(stations = .N, est_temp = p(est_temp, n_temp), est_rh = p(est_rh, n_rh),
                             est_wind = p(est_wind, values), susp_wind = p(susp_wind, values),
                             blank_wind = p(blank_wind, values)), keyby = year]), row.names = FALSE)

  norm <- screen_normals(sy, res$months)
  norm[, network := fifelse(stid %in% st$stid[st$keep], "RAWS, in siting rule", "RAWS, too far or high")]
  cat("\nCounting measured hours only:")
  report_normals(norm)

  now <- file.path(cfg$processed_dir, "raws_check", "normals_stations.csv")
  if (file.exists(now)) {
    old <- fread(now, colClasses = list(character = "stid"))
    core <- intersect(old[pass_years & pass_months, stid], st$stid[st$keep])
    k <- norm[stid %in% core]
    cat(sprintf("\nOf the %d core RAWS stations, %d still pass on measured hours only\n", length(core),
                sum(k$pass_years & k$pass_months)))
    lost <- k[!(pass_years & pass_months), .(stid, name = substr(name, 1, 30), years_ok, short_months)]
    if (nrow(lost)) print(as.data.frame(lost), row.names = FALSE)
  } else cat("\nNo ", now, ", so no comparison with the current list\n", sep = "")
  invisible(sy)
}

if (sys.nframe() == 0L) check_raws_flags()
