#!/usr/bin/env Rscript
# Which daily wind is closer to the stations, ERA5-Land or gridMET? Compares both with measured RAWS wind.
#   Rscript R/check_wind.R          # on the machine with the data; it picks up where it left off if stopped
#   Rscript R/check_wind.R fresh    # reads the ERA5-Land files again
# Settings: config.yml wind_check. Writes to <processed_dir>/wind_check/ (shown on catalog/era5.qmd):
#   seasons.csv    per season: mean wind, difference from the stations, agreement from month to month and day to day
#   stations.csv   the same per station
#   monthly.csv    network-average departures by month, for the three sources
#   hours.csv      average wind by hour of the day (stations and ERA5-Land)
#
# Stations: the RAWS that passed the screen for normals (R/check_raws.R). Only values FEMS marks as measured count:
# its estimates come from ERA5-Land, so using them would compare ERA5-Land with itself. Values without a mark (after
# October 2025) are left out for the same reason.
#
# Height: RAWS measure at 20 ft (6.1 m), a 10-minute average once an hour (NWCG fire weather station standards);
# ERA5-Land and gridMET give 10 m wind. Station means are multiplied by height_factor. That changes the
# average difference but not the correlations.
#
# Fair comparison: all three are averaged over the same station days, midnight to midnight Arizona time (gridMET's day
# too). "Month to month" is the correlation of departures from each station's own average for that calendar month.

source(here::here("R/station_screen.R"))
source(here::here("R/build_era5_summary.R"))
suppressPackageStartupMessages(library(data.table))   # catalog.R loads dplyr after it

wind_dir <- function(...) data_path("wind_check", ...)
MPH <- 0.44704

wind_stations <- function(cfg) {
  f <- file.path(cfg$processed_dir, "station_list", "normals_stations.csv")
  if (!file.exists(f)) stop("No station list yet: run Rscript R/check_raws.R first")
  s <- fread(f, colClasses = list(character = "stid"))
  as.data.frame(s[source == "RAWS" & use == "core", .(stid, name, latitude, longitude, elevation_ft)])
}

# Hour axis: local days from Jan 1 of the first year to Dec 31 of the last, as UTC hours since 1970
wind_axis <- function(w, offset) {
  d <- seq(as.Date(sprintf("%d-01-01", w$years[[1]])), as.Date(sprintf("%d-12-31", w$years[[2]])), by = "day")
  list(days = d, hours = as.integer(day_index(d[1]) - offset) + seq_len(24L * length(d)) - 1L)
}

# Measured wind of one station on the hour axis, m/s at 20 ft
station_wind <- function(stid, axis) {
  out <- rep(NA_real_, length(axis$hours)); used <- c(measured = 0, estimated = 0, unmarked = 0)
  sf <- station_files(data_path("raws", "hourly", stid), "^raws_.+_[0-9]{4}\\.csv\\.gz$")
  yr <- as.integer(format(range(axis$days), "%Y"))
  for (f in sf$f[sf$yrs >= yr[1] & sf$yrs <= yr[2] + 1]) {
    cols <- names(fread(f, nrows = 0))
    d <- fread(f, select = intersect(c("observation_time", "observation_type", "wind_speed", "ws_flag"), cols), colClasses = "character", showProgress = FALSE)
    if (!nrow(d) || !"wind_speed" %in% names(d)) next
    if (!"ws_flag" %in% names(d)) d[, ws_flag := NA_character_]
    if ("observation_type" %in% names(d)) d <- d[is.na(observation_type) | observation_type %in% c("", "O")]
    v <- suppressWarnings(as.numeric(d$wind_speed)); k <- suppressWarnings(as.integer(d$ws_flag)); ok <- !is.na(v) & v >= 0 & v <= 100
    used <- used + c(sum(ok & k %in% c(0L, 2L)), sum(ok & k %in% 1L), sum(ok & is.na(k)))
    ok <- ok & k %in% c(0L, 2L)
    h <- hour_index(d$observation_time) + (as.integer(substr(d$observation_time, 15, 16)) >= 30L)   # nearest hour
    x <- data.table(i = match(h[ok], axis$hours), v = v[ok] * MPH)[!is.na(i), .(v = mean(v)), by = i]
    out[x$i] <- x$v
  }
  attr(out, "used") <- used
  out
}

# ERA5-Land 10 m wind speed at the stations, one small file per month so a stopped run can go on
era5_station_wind <- function(st, axis, cfg, fresh = FALSE) {
  files <- era5_file_table(); files <- files[files$product == "land" & files$group == "instant", ]
  files <- files[files$month >= min(axis$days) & files$month <= next_month(as.Date(format(max(axis$days), "%Y-%m-01"))), ]
  if (!nrow(files)) stop("No ERA5-Land files for these years")
  g <- grib_open(files$path[1]); r <- grib_raster(g)
  cell <- terra::cellFromXY(r, as.matrix(st[c("longitude", "latitude")]))
  if (anyNA(cell)) stop("Stations outside the ERA5-Land files: ", paste(st$stid[is.na(cell)], collapse = ", "))
  dir.create(wind_dir("parts"), recursive = TRUE, showWarnings = FALSE)
  one <- function(i) {
    out <- wind_dir("parts", sub("\\.grib$", ".rds", basename(files$path[i])))
    key <- list(cell, files$size[i], as.numeric(files$mtime[i]), unlist(g$grid))
    if (!fresh && file.exists(out)) { p <- tryCatch(readRDS(out), error = function(e) NULL); if (identical(p$key, key)) return(p) }
    x <- grib_open(files$path[i])
    if (!isTRUE(all.equal(unlist(x$grid), unlist(g$grid), tolerance = 1e-6))) stop(basename(files$path[i]), ": grid differs from the other files")
    u <- grib_matrix(x, "128.165", cells = cell); v <- grib_matrix(x, "128.166", cells = cell)
    if (!identical(attr(u, "time"), attr(v, "time"))) stop(basename(files$path[i]), ": the two wind components have different times")
    p <- list(key = key, hours = as.integer(attr(u, "time") / 3600), ws = sqrt(u^2 + v^2))
    saveRDS(p, paste0(out, ".part")); file.rename(paste0(out, ".part"), out)
    p
  }
  n <- if (.Platform$OS.type == "windows") 1 else cfg$era5_summary$workers
  t0 <- Sys.time(); invisible(one(1)); s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  era5_say(nrow(files), " ERA5-Land months, ", n, " at a time; about ", ceiling(s * nrow(files) / n / 60), " min or less")
  res <- parallel::mclapply(seq_len(nrow(files)), function(i) tryCatch(one(i), error = function(e) conditionMessage(e)), mc.cores = n, mc.preschedule = FALSE)
  bad <- !vapply(res, is.list, NA)
  if (any(bad)) stop(sum(bad), " month(s) failed, first ", basename(files$path[bad][1]), ": ", res[bad][[1]] %||% "worker ended early")
  m <- matrix(NA_real_, nrow(st), length(axis$hours))
  for (p in res) { j <- match(p$hours, axis$hours); m[, j[!is.na(j)]] <- p$ws[, !is.na(j)] }
  m
}

# gridMET daily mean wind at the stations, stations x days
gridmet_station_wind <- function(st, axis) {
  inv <- grid_inventory("gridmet", "vs"); yr <- as.integer(format(axis$days, "%Y"))
  m <- matrix(NA_real_, nrow(st), length(axis$days))
  if (!nrow(inv)) stop("No gridMET wind files")
  for (i in which(inv$year %in% yr)) {
    r <- terra::rast(inv$path[i]); d <- layer_dates(r, inv$year[i]); j <- match(as.character(d), as.character(axis$days))
    cell <- terra::cellFromXY(r, as.matrix(st[c("longitude", "latitude")]))
    m[, j[!is.na(j)]] <- as.matrix(r[cell])[, !is.na(j)]
  }
  m
}

day_mean <- function(m, need) {   # stations x hours -> stations x days
  a <- array(m, c(nrow(m), 24, ncol(m) / 24)); n <- apply(!is.na(a), c(1, 3), sum)
  x <- apply(a, c(1, 3), mean, na.rm = TRUE); x[n < need] <- NA
  matrix(x, nrow(m))
}

# The comparison itself. obs, era: stations x hours; grd: stations x days. Returns the four tables.
compare_wind <- function(st, axis, obs, era, grd, w, n_boot = 1000) {
  sources <- c("era5", "gridmet"); f <- w$height_factor
  d <- data.table(stid = rep(st$stid, length(axis$days)), date = rep(axis$days, each = nrow(st)),
                  obs = as.vector(day_mean(obs, w$min_hours)) * f, era5 = as.vector(day_mean(era, 24)), gridmet = as.vector(grd))
  d <- d[!is.na(obs) & !is.na(era5) & !is.na(gridmet)]
  if (!nrow(d)) stop("No station days with all three sources")
  mon_season <- month_seasons()$season
  d[, `:=`(year = year(date), mon = month(date))]
  m <- d[, .(days = .N, obs = mean(obs), era5 = mean(era5), gridmet = mean(gridmet)), by = .(stid, year, mon)][days >= w$min_days]
  m[, years := .N, by = .(stid, mon)]; m <- m[years >= w$min_years]
  if (!nrow(m)) stop("No station has ", w$min_years, " years with enough days in any month")
  m[, `:=`(o = obs - mean(obs), e = era5 - mean(era5), g = gridmet - mean(gridmet)), by = .(stid, mon)]
  m[, season := mon_season[mon]]
  d[, season := mon_season[mon]]; d[, `:=`(o = obs - mean(obs), e = era5 - mean(era5), g = gridmet - mean(gridmet)), by = .(stid, year, mon)]
  r <- function(a, b) if (length(a) >= 10 && sd(a) > 0 && sd(b) > 0) cor(a, b) else NA_real_
  by_st <- m[, .(months = .N, obs = mean(obs), era5 = mean(era5), gridmet = mean(gridmet), r_era5 = r(o, e), r_gridmet = r(o, g)), by = .(stid, season)]
  dd <- d[, .(r_day_era5 = r(o, e), r_day_gridmet = r(o, g)), by = .(stid, season)]
  by_st <- dd[by_st, on = c("stid", "season")]
  net <- m[, .(stations = .N, o = mean(o), e = mean(e), g = mean(g)), by = .(year, mon, season)]
  net <- net[stations >= max(3, 0.3 * uniqueN(m$stid))]
  # network-average agreement, with a range from drawing whole years again
  set.seed(1); ys <- sort(unique(net$year)); q <- function(x) quantile(x, c(0.05, 0.95), na.rm = TRUE, names = FALSE)
  nt <- net[, {
    b <- t(replicate(n_boot, { k <- unlist(split(seq_len(.N), year)[as.character(sample(ys, replace = TRUE))]); c(r(o[k], e[k]), r(o[k], g[k])) }))
    .(net_months = .N, net_r_era5 = r(o, e), net_r_gridmet = r(o, g), era5_lo = q(b[, 1])[1], era5_hi = q(b[, 1])[2],
      gridmet_lo = q(b[, 2])[1], gridmet_hi = q(b[, 2])[2], diff_lo = q(b[, 1] - b[, 2])[1], diff_hi = q(b[, 1] - b[, 2])[2], r_each_other = r(e, g))
  }, by = season]
  se <- by_st[, .(stations = .N, obs = mean(obs), era5 = mean(era5), gridmet = mean(gridmet),
                  dif_era5 = mean(era5 - obs), dif_gridmet = mean(gridmet - obs),
                  dif_era5_lo = mean(era5 - obs / f * w$height_range[[2]]), dif_era5_hi = mean(era5 - obs / f * w$height_range[[1]]),
                  dif_gridmet_lo = mean(gridmet - obs / f * w$height_range[[2]]), dif_gridmet_hi = mean(gridmet - obs / f * w$height_range[[1]]),
                  closer_era5 = sum(abs(era5 - obs) < abs(gridmet - obs)), better_r_era5 = sum(r_era5 > r_gridmet, na.rm = TRUE),
                  r_era5 = median(r_era5, na.rm = TRUE), r_gridmet = median(r_gridmet, na.rm = TRUE),
                  r_day_era5 = median(r_day_era5, na.rm = TRUE), r_day_gridmet = median(r_day_gridmet, na.rm = TRUE)), by = season]
  se <- nt[se, on = "season"][order(season)]
  both <- !is.na(obs) & !is.na(era); hr <- rep(0:23, length(axis$days)); ms <- rep(mon_season[month(axis$days)], each = 24)
  hours <- rbindlist(lapply(levels(mon_season), function(s) rbindlist(lapply(0:23, function(h) {
    j <- which(ms == s & hr == h); o <- obs[, j]; e <- era[, j]; o[!both[, j]] <- NA; e[!both[, j]] <- NA
    data.table(season = s, hour = h, obs = mean(rowMeans(o, na.rm = TRUE), na.rm = TRUE) * f, era5 = mean(rowMeans(e, na.rm = TRUE), na.rm = TRUE)) }))))
  list(seasons = se, stations = merge(as.data.table(st)[, .(stid, name, latitude, longitude, elevation_ft)], by_st, by = "stid"), monthly = net[order(year, mon)], hours = hours)
}

print_wind <- function(x, w) {
  se <- as.data.frame(x$seasons); n2 <- function(v) sprintf("%.2f", v)
  cat("\nMean wind at 10 m, m/s (stations raised from 20 ft by a factor of ", w$height_factor, "):\n", sep = "")
  print(data.frame(season = se$season, stations = se$stations, station_wind = n2(se$obs), ERA5_Land = n2(se$era5), gridMET = n2(se$gridmet),
                   ERA5_minus_stations = sprintf("%.2f (%.2f to %.2f)", se$dif_era5, se$dif_era5_lo, se$dif_era5_hi),
                   gridMET_minus_stations = sprintf("%.2f (%.2f to %.2f)", se$dif_gridmet, se$dif_gridmet_lo, se$dif_gridmet_hi), ERA5_closer_at = se$closer_era5), row.names = FALSE)
  cat("In brackets: the range for smoother and rougher ground around the stations.\n\nMonth to month, average of all stations (r, 90% range):\n")
  print(data.frame(season = se$season, months = se$net_months, ERA5_Land = sprintf("%.2f (%.2f to %.2f)", se$net_r_era5, se$era5_lo, se$era5_hi),
                   gridMET = sprintf("%.2f (%.2f to %.2f)", se$net_r_gridmet, se$gridmet_lo, se$gridmet_hi),
                   ERA5_minus_gridMET = sprintf("%.2f to %.2f", se$diff_lo, se$diff_hi), with_each_other = n2(se$r_each_other)), row.names = FALSE)
  cat("\nAt a single station (median r):\n")
  print(data.frame(season = se$season, ERA5_months = n2(se$r_era5), gridMET_months = n2(se$r_gridmet), ERA5_better_at = se$better_r_era5, of = se$stations,
                   ERA5_days = n2(se$r_day_era5), gridMET_days = n2(se$r_day_gridmet)), row.names = FALSE)
  h <- x$hours[, .(windiest_station = hour[which.max(obs)], windiest_ERA5 = hour[which.max(era5)], station_max = n2(max(obs)), ERA5_max = n2(max(era5)),
                   station_min = n2(min(obs)), ERA5_min = n2(min(era5))), by = season]
  cat("\nThrough the day (hour of the day, Arizona time; m/s at 10 m):\n"); print(as.data.frame(h), row.names = FALSE)
}

check_wind <- function(fresh = FALSE) {
  cfg <- load_config(); setDTthreads(1); w <- cfg$wind_check
  st <- wind_stations(cfg); axis <- wind_axis(w, cfg$era5_summary$utc_offset)
  obs <- lapply(st$stid, station_wind, axis = axis); used <- Reduce(`+`, lapply(obs, attr, "used"))
  obs <- do.call(rbind, obs)
  cat(sprintf("%d RAWS stations, %d-%d. Of their hourly wind values, %.1f%% are measured and used; %.1f%% are FEMS estimates and %.1f%% unmarked (left out)\n",
              nrow(st), w$years[[1]], w$years[[2]], 100 * used[[1]] / sum(used), 100 * used[[2]] / sum(used), 100 * used[[3]] / sum(used)))
  grd <- gridmet_station_wind(st, axis); era <- era5_station_wind(st, axis, cfg, fresh)
  gone <- st$stid[rowSums(!is.na(era)) == 0 | rowSums(!is.na(grd)) == 0]
  if (length(gone)) cat("No grid value at:", paste(gone, collapse = ", "), "(left out)\n")
  x <- compare_wind(st, axis, obs, era, grd, w)
  dir.create(wind_dir(), recursive = TRUE, showWarnings = FALSE)
  for (n in names(x)) fwrite(x[[n]], wind_dir(paste0(n, ".csv")))
  print_wind(x, w)
  cat("\nWritten to ", wind_dir(), "\n", sep = "")
  invisible(x)
}

if (sys.nframe() == 0L) check_wind(fresh = "fresh" %in% commandArgs(trailingOnly = TRUE))
