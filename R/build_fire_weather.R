# Hourly fire weather from ERA5-Land: for each day and 0.1 degree cell since 1979, how many "fire weather hours" there were
# (heat, low humidity and wind together), and how long spells of them lasted. Input for later comparisons with fires, not a
# fire danger index: it says nothing about fuel. Run with R/run_fire_weather.R (heavy: ThinkStation). Settings: config.yml
# fire_weather.
#
# NOT the Hot-Dry-Windy Index (HDW; Srock et al. 2018, doi:10.3390/atmos9070279). HDW is one number per time: the highest wind
# speed times the highest VPD found in the lowest 500 m of air. Ours are counts of hours past each cell's own cutoffs, from
# surface values. Don't name anything here hdw.
#
# Definitions (working choices, docs/working_choices.md):
#   hot, dry, windy   an hour at or beyond the cell's own cutoff: its warmest, driest and windiest quarter of all hours,
#                     day and night, in April to September 1991-2020. Strong wind = its windiest tenth.
#                     Cutoffs belong to the cell because ERA5-Land wind is about 0.8 m/s too low (R/check_wind.R) but
#                     follows changes well. One set for the whole year, so a windy January day is not called "hot".
#   fire weather hour (fwx)      an hour past all three cutoffs
#   dry wind hour (dry_wind)     an hour past the dry and windy cutoffs, at any temperature
#   spell             hours in a row that meet a condition. It counts for the day on which it starts, at its full length,
#                     past midnight if need be.
#   VPD x wind (vpd_wind)        vapor pressure deficit x wind speed of the same hour, kPa m/s. The closest thing here to HDW,
#                     which multiplies the same two, but this uses 2 m air and 10 m wind, and HDW is in hPa m/s. Its rank for
#                     the time of year follows HDW's climatology (McDonald et al. 2018, doi:10.3390/atmos9070285): days up to
#                     7 before or after on the calendar, in the normal years.
# Days are Arizona days (UTC-7), midnight to midnight.
#
# Files, in datasets: fire_weather (processed):
#   <name>/<name>_<year>.nc    one layer per day, ERA5-Land grid; names and units in fire_weather_grids below
#   cutoffs.tif                the four cutoffs of each cell: hot (C), dry (%), windy, strong (m/s)
#   zones/daily.csv            date, region, mean over the cells of each grid, and share_<x>: share of cells with at least
#                              long_hours hours that day
#   zones/clock.csv            year, season, hour (0-23, Arizona time), region: share of the cells' hours meeting each condition
#   zones/spells.csv           year, season, region, condition, hours: number of spells of each length, per cell
#   season_normals.tif         per season: mean yearly hours and days, over the normal years
#   summary.rds                what the page needs: years and cells used, hours missing, settings
# For fires or other points: fire_weather_at(lon, lat, date).
#
# Steps. 1: temperature, humidity and wind of every hour are copied from the GRIB files to a working copy on the local disk
# (datasets: fire_weather_hours), so that trying other cutoffs takes minutes. 2: cutoffs. 3: each year's days. 4: ranks for
# the time of year and the tables. Finished months and years are kept; a change of settings redoes what depends on it.

source(here::here("R/build_drought.R"))      # write_drought_nc(), daily_values_at(), read_daily_matrix(), missing_int
source(here::here("R/build_era5_summary.R")) # era5_file_table(), era5_reader(), era5_grid(), sat_vp(), by_day()

fw_part_version <- 1   # raise when the code below changes results
fire_weather_grids <- list(
  hot_hours      = list(units = "hours", scale = 1, label = "Hours that were hot"),
  dry_hours      = list(units = "hours", scale = 1, label = "Hours that were dry"),
  windy_hours    = list(units = "hours", scale = 1, label = "Hours that were windy"),
  fwx_hours      = list(units = "hours", scale = 1, label = "Fire weather hours: past the hot, dry and windy cutoffs together"),
  fwx_spell      = list(units = "hours", scale = 1, label = "Longest spell of fire weather hours starting that day"),
  fwx_start      = list(units = "hour of day", scale = 1, label = "Hour (Arizona time) at which that spell starts; missing when there is none"),
  dry_wind_hours       = list(units = "hours", scale = 1, label = "Dry wind hours: past the dry and windy cutoffs, at any temperature"),
  dry_wind_spell       = list(units = "hours", scale = 1, label = "Longest spell of dry wind hours starting that day"),
  fwx_strong_hours = list(units = "hours", scale = 1, label = "Fire weather hours with strong wind"),
  fwx_strong_spell = list(units = "hours", scale = 1, label = "Longest spell of them starting that day"),
  dry_wind_strong_hours  = list(units = "hours", scale = 1, label = "Dry wind hours with strong wind"),
  dry_wind_strong_spell  = list(units = "hours", scale = 1, label = "Longest spell of them starting that day"),
  vpd_wind    = list(units = "kPa m/s", scale = 0.01, label = "Highest hourly VPD x wind speed, surface values (not the Hot-Dry-Windy Index)"),
  vpd_wind_rank = list(units = "%", scale = 0.1, label = "Rank of vpd_wind among days at this time of year in the normal years (100 = highest)"))
fw_conditions <- c("fwx", "dry_wind", "fwx_strong", "dry_wind_strong")

fire_weather_file <- function(name, year, dir = data_path("fire_weather")) file.path(dir, name, sprintf("%s_%d.nc", name, year))
fw_settings <- function(cfg = load_config()) { s <- cfg$fire_weather; s$utc_offset <- cfg$era5_summary$utc_offset; s }

# Runs f over x on several cores and stops with the first error
fw_workers <- function(s, n) {
  free <- tryCatch({ m <- readLines("/proc/meminfo"); as.numeric(gsub("[^0-9]", "", grep("^MemAvailable", m, value = TRUE))) / 1024^2 }, error = function(e) 8)
  max(1, if (.Platform$OS.type == "windows") 1 else min(s$workers, n, parallel::detectCores() - 1, floor(free / 4)))
}
fw_parallel <- function(x, f, s, what) {
  n <- fw_workers(s, length(x))
  res <- parallel::mclapply(x, function(i) tryCatch(f(i), error = function(e) structure(conditionMessage(e), class = "fw_error")), mc.cores = n, mc.preschedule = FALSE)
  bad <- vapply(res, function(r) is.null(r) || inherits(r, c("fw_error", "try-error")), NA)
  if (any(bad)) stop(what, ": ", sum(bad), " of ", length(x), " failed; the others are kept, so a rerun picks up from here. First: ", format(x[bad][1]), ": ",
                     if (is.null(res[bad][[1]])) "worker ended early (out of memory?)" else unclass(res[bad][[1]]))
  res
}
fw_save <- function(x, file) { tmp <- paste0(file, ".part"); saveRDS(x, tmp); file.rename(tmp, file); invisible(x) }
fw_read <- function(file) if (file.exists(file)) tryCatch(readRDS(file), error = function(e) NULL) else NULL

# ---- 1. Hourly values ------------------------------------------------------------------------------

fw_scale <- c(temp = 0.01, rh = 0.01, wind = 0.001)     # steps in which the working copy is stored
fw_hours_file <- function(m, ext, dir) file.path(dir, sprintf("hours_%s.%s", format(m, "%Y-%m"), ext))

# One UTC month: file of 2-byte integers, cells x hours for temp, rh, wind in turn, and a small .rds saying what it holds
copy_month <- function(m, files, grid, dir) {
  g <- files[files$month == m, ]; stamp <- list(fw_part_version, basename(g$path), g$size, as.numeric(g$mtime), unlist(grid$grid))
  old <- fw_read(fw_hours_file(m, "rds", dir)); bin <- fw_hours_file(m, "bin", dir)
  if (!is.null(old) && identical(old$stamp, stamp) && isTRUE(file.size(bin) == old$bytes)) return(old)
  t <- seq(secs(m), secs(next_month(m)) - 3600, by = 3600)
  rd <- era5_reader(g, "land", grid); on.exit(rd$close()); lost <- logical(length(t)); odd <- 0
  read <- function(name) {
    x <- rd$get("instant", name, t); lost <<- lost | !attr(x, "seen"); b <- era5_bounds$land[[name]]
    v <- x[grid$zones[[1]], ]; odd <<- odd + sum(v < b[1] | v > b[2], na.rm = TRUE); attributes(x) <- list(dim = dim(x)); x
  }
  tc <- read("t2m") - 273.15; td <- read("d2m") - 273.15
  x <- list(temp = tc, rh = 100 * pmin(sat_vp(td) / sat_vp(tc), 1), wind = sqrt(read("u10")^2 + read("v10")^2))
  tmp <- paste0(bin, ".part"); con <- file(tmp, "wb")
  for (n in names(fw_scale)) { i <- as.integer(round(x[[n]] / fw_scale[[n]])); i[is.na(i)] <- missing_int; writeBin(i, con, size = 2) }
  close(con)
  size <- length(t) * nrow(tc) * 2 * 3
  if (!isTRUE(file.size(tmp) == size)) stop("could not write ", basename(bin), " (disk full?)")
  file.rename(tmp, bin)
  fw_save(list(stamp = stamp, bytes = size, hours = length(t), cells = nrow(tc), lost = sum(lost), odd = odd, land = which(rowSums(!is.na(tc)) > 0)), fw_hours_file(m, "rds", dir))
}

# cells x hours of one variable for hours from, from + 1, ... (UTC hours since 1970). Hours not on file are NA.
read_hours <- function(name, from, n, dir) {
  first <- as.Date(as.POSIXct(from * 3600, tz = "UTC")); last <- as.Date(as.POSIXct((from + n - 1) * 3600, tz = "UTC")); out <- NULL
  for (m in as.list(seq(as.Date(format(first, "%Y-%m-01")), last, by = "month"))) {
    k <- fw_read(fw_hours_file(m, "rds", dir)); if (is.null(k)) next
    if (is.null(out)) out <- matrix(NA_real_, k$cells, n)
    con <- file(fw_hours_file(m, "bin", dir), "rb"); seek(con, (match(name, names(fw_scale)) - 1) * k$hours * k$cells * 2)
    v <- readBin(con, "integer", k$hours * k$cells, size = 2); close(con); v[v == missing_int] <- NA
    j <- secs(m) / 3600 - from + seq_len(k$hours); ok <- j >= 1 & j <= n
    out[, j[ok]] <- matrix(v, k$cells)[, ok] * fw_scale[[name]]
  }
  if (is.null(out)) stop("no hourly values around ", first)
  out
}

# ---- 2. Cutoffs ---------------------------------------------------------------------------------------

# Steps in which values are counted; a cutoff is exact to one step
fw_bins <- list(temp = c(from = -40, step = 0.1, n = 1000), rh = c(from = 0, step = 0.1, n = 1001), wind = c(from = 0, step = 0.02, n = 2000))
fw_bin <- function(x, b) round((x - b[["from"]]) / b[["step"]]) + 1
local_year <- function(year, offset) {            # first UTC hour and days of an Arizona-time year
  d <- seq(as.Date(paste0(year, "-01-01")), as.Date(paste0(year, "-12-31")), by = "day")
  list(days = d, from = as.integer(d[1]) * 24 - offset)
}

count_year <- function(year, s, dir) {
  y <- local_year(year, s$utc_offset); use <- rep(as.character(season_of(y$days)) %in% unlist(s$cutoff_seasons), each = 24)
  lapply(setNames(names(fw_bins), names(fw_bins)), function(n) {
    x <- read_hours(n, y$from, length(use), dir)[, use, drop = FALSE]; b <- fw_bins[[n]]; i <- fw_bin(x, b)
    if (any(i < 1 | i > b[["n"]], na.rm = TRUE)) stop(year, ": ", n, " outside the range counted")
    k <- as.vector((i - 1) * nrow(x) + row(x))
    matrix(tabulate(k[!is.na(k)], nrow(x) * b[["n"]]), nrow(x))
  })
}
# Smallest value that a share p of the counted hours is at or below
count_quantile <- function(n, p, b) {
  tot <- rowSums(n); q <- rep(NA_real_, nrow(n)); run <- numeric(nrow(n))
  for (j in seq_len(ncol(n))) { run <- run + n[, j]; hit <- is.na(q) & tot > 0 & run >= p * tot - 1e-6; q[hit] <- j }
  round(b[["from"]] + (q - 1) * b[["step"]], 3)
}
fw_cutoffs <- function(years, s, dir) {
  total <- NULL
  for (part in split(years, ceiling(seq_along(years) / 8))) for (n in fw_parallel(part, function(y) count_year(y, s, dir), s, "cutoffs"))
    total <- if (is.null(total)) n else Map(`+`, total, n)
  cbind(hot = count_quantile(total$temp, s$hot, fw_bins$temp), dry = count_quantile(total$rh, s$dry, fw_bins$rh),
        windy = count_quantile(total$wind, s$windy, fw_bins$wind), strong = count_quantile(total$wind, s$strong, fw_bins$wind))
}

# ---- 3. Days ------------------------------------------------------------------------------------------

# Conditions of every hour (logical, cells x hours) from hourly values and cutoffs, on the same steps as the cutoffs
hour_conditions <- function(temp, rh, wind, cut) {
  at <- function(x, n) fw_bin(x, fw_bins[[n]])
  hot <- at(temp, "temp") >= at(cut[, "hot"], "temp"); dry <- at(rh, "rh") <= at(cut[, "dry"], "rh")
  w <- at(wind, "wind"); windy <- w >= at(cut[, "windy"], "wind"); strong <- w >= at(cut[, "strong"], "wind")
  list(hot = hot, dry = dry, windy = windy, dry_wind = dry & windy, fwx = hot & dry & windy, dry_wind_strong = dry & strong, fwx_strong = hot & dry & strong)
}

# Spells of one condition. f: cells x hours, where hour 1 is the hour before the first day and the days are followed by
# extra hours, so that spells can run on. Gives, for each cell and day, the longest spell starting that day, the hour it
# starts, and the length of every spell by its starting hour.
day_spells <- function(f, n_days) {
  nc <- nrow(f); nh <- ncol(f); run <- integer(nc); longest <- start <- matrix(NA_integer_, nc, n_days); len <- matrix(0L, nc, n_days * 24)
  for (h in nh:2) {
    now <- f[, h]; before <- f[, h - 1]
    run <- ifelse(now, run + 1L, 0L)                                     # a missing hour ends up as NA: the length isn't known
    if (h <= n_days * 24 + 1) len[, h - 1] <- ifelse(now & !(before %in% TRUE), run, 0L)
  }
  for (d in seq_len(n_days)) {
    k <- len[, (d - 1) * 24 + 1:24, drop = FALSE]; miss <- rowSums(is.na(k)) > 0; k[is.na(k)] <- 0L
    j <- max.col(k, ties.method = "first"); m <- k[cbind(seq_len(nc), j)]
    longest[, d] <- ifelse(miss, NA, m); start[, d] <- ifelse(miss | m == 0, NA, j - 1L)
  }
  list(longest = longest, start = start, each = len)
}

fw_year <- function(year, cut, grid, s, dir, out) {
  y <- local_year(year, s$utc_offset); nd <- length(y$days); n <- nd * 24; pad <- s$spell_days * 24
  x <- lapply(setNames(names(fw_scale), names(fw_scale)), function(v) read_hours(v, y$from - 1, 1 + n + pad, dir))
  own <- 1 + seq_len(n); C <- hour_conditions(x$temp, x$rh, x$wind, cut)
  drying <- sat_vp(x$temp[, own]) * (1 - x$rh[, own] / 100) * x$wind[, own]; rm(x)
  day <- list(vpd_wind = by_day(drying, "max")); rm(drying)
  for (v in names(C)) day[[paste0(v, "_hours")]] <- by_day(C[[v]][, own] + 0, "sum")
  zones <- grid$zones; season <- as.character(season_of(y$days)); hs <- rep(season, each = 24); hr <- rep(0:23, nd); spells <- list()
  clock <- do.call(rbind, lapply(names(zones), function(z) {
    m <- vapply(names(C), function(v) colMeans(C[[v]][zones[[z]], own, drop = FALSE], na.rm = TRUE), numeric(n))
    a <- stats::aggregate(as.data.frame(m), list(hour = hr, season = hs), mean, na.rm = TRUE)
    data.frame(year = year, season = a$season, hour = a$hour, region = z, signif(a[names(C)], 5))
  }))
  for (v in fw_conditions) {
    k <- day_spells(C[[v]], nd); C[[v]] <- NULL
    day[[paste0(v, "_spell")]] <- k$longest; if (v == "fwx") day$fwx_start <- k$start
    for (z in names(zones)) for (sn in unique(season)) {
      a <- k$each[zones[[z]], hs == sn]; a <- a[!is.na(a) & a > 0]; if (!length(a)) next
      t <- table(a); spells[[length(spells) + 1]] <- data.frame(year = year, season = sn, region = z, condition = v, hours = as.integer(names(t)),
                                                               spells = signif(as.vector(t) / length(zones[[z]]), 5))
    }
  }
  for (v in setdiff(names(fire_weather_grids), c("vpd_wind_rank"))) { k <- fire_weather_grids[[v]]

    write_drought_nc(day[[v]], grid$raster, y$days, fire_weather_file(v, year, out), v, k$label, k$units, k$scale) }
  has <- colSums(!is.na(day$fwx_hours)) > 0
  daily <- do.call(rbind, lapply(names(zones), function(z) {
    means <- lapply(day[setdiff(names(fire_weather_grids), c("fwx_start", "vpd_wind_rank"))], function(m) signif(col_means(m, zones[[z]]), 5))
    share <- lapply(setNames(fw_conditions, paste0("share_", fw_conditions)), function(v) signif(col_means((day[[paste0(v, "_hours")]] >= s$long_hours) + 0, zones[[z]]), 5))
    data.frame(date = y$days, region = z, means, share)[has, ]
  }))
  # per season and cell: hours, days with at least long_hours, and days with data
  sums <- lapply(split(seq_len(nd), factor(season, unique(season))), function(j) {
    f <- function(m) rowSums(m[, j, drop = FALSE], na.rm = TRUE)
    cbind(days = rowSums(!is.na(day$fwx_hours[, j, drop = FALSE])), sapply(fw_conditions, function(v) f(day[[paste0(v, "_hours")]])),
          sapply(setNames(fw_conditions, paste0(fw_conditions, "_days")), function(v) f(day[[paste0(v, "_hours")]] >= s$long_hours)))
  })
  capped <- max(day$dry_wind_spell[zones[[1]], ], 0, na.rm = TRUE) >= pad                # only in the study area: over the Gulf a spell can last weeks
  list(year = year, daily = daily, clock = clock, spells = do.call(rbind, spells), sums = sums, days = sum(has), capped = capped)
}

# ---- 4. Rank for the time of year -------------------------------------------------------------------------

# x: cells x days; doy: 1-365 per day; ref: days that belong to the normal years. Percent of the reference days lower than
# each value, ties counted half.
rank_for_season <- function(x, doy, ref, pool) {
  out <- matrix(NA_real_, nrow(x), ncol(x)); step <- 1e5; cell <- seq_len(nrow(x)) * step        # one sorted list for all cells at once
  for (d in sort(unique(doy))) {
    j <- which(doy == d); gap <- abs(doy - d); r <- x[, ref & pmin(gap, 365 - gap) <= pool, drop = FALSE]
    n <- rowSums(!is.na(r)); k <- as.vector(r + cell); k <- sort(k[!is.na(k)]); base <- c(0, cumsum(n))[seq_len(nrow(x))]
    v <- x[, j, drop = FALSE] + cell
    below <- findInterval(as.vector(v), k, left.open = TRUE); upto <- findInterval(as.vector(v), k)
    out[, j] <- 100 * ((below + upto) / 2 - base) / n
  }
  out[is.nan(out)] <- NA
  out
}

# ---- All of it ----------------------------------------------------------------------------------------------

# months: UTC months to use (test); dir, out: where the working copy and results go (test)
build_fire_weather <- function(overwrite = FALSE, months = NULL, cfg = load_config(), dir = data_path("fire_weather_hours", cfg = cfg), out = data_path("fire_weather", cfg = cfg)) {
  s <- fw_settings(cfg); files <- era5_file_table(); files <- files[files$product == "land" & files$group == "instant", ]
  if (!is.null(months)) files <- files[format(files$month) %in% format(months), ]
  if (!nrow(files)) stop("No ERA5-Land files found in ", data_path("era5", cfg = cfg))
  grid <- era5_grid(files$path[1]); all <- sort(unique(files$month))
  gaps <- setdiff(format(seq(min(all), max(all), by = "month")), format(all)); if (length(gaps)) stop("ERA5-Land months missing: ", paste(substr(gaps, 1, 7), collapse = ", "))
  for (d in c(dir, file.path(out, "parts"), file.path(out, "zones"))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  era5_say("1. Hourly values: ", length(all), " months, ", fw_workers(s, length(all)), " at a time")
  parts <- fw_parallel(all, function(m) copy_month(m, files, grid, dir), s, "hourly values")
  lost <- vapply(parts, `[[`, 0, "lost"); odd <- vapply(parts, `[[`, 0, "odd")
  if (any(lost > 0)) era5_say("   hours missing: ", sum(lost), " in ", paste(format(all[lost > 0], "%Y-%m"), collapse = ", "))
  if (any(odd > 0)) era5_say("   values in the study area outside the plausible range: ", sum(odd), " in ", paste(format(all[odd > 0], "%Y-%m"), collapse = ", "))
  land <- Reduce(intersect, lapply(parts, `[[`, "land")); grid$zones <- lapply(grid$zones, intersect, land)
  if (any(!lengths(grid$zones))) stop("A boundary has no cells with data")

  # years with their first hour on file; cutoffs need whole seasons
  years <- as.integer(format(min(all), "%Y")):as.integer(format(max(all), "%Y"))
  if (format(min(all), "%m") != "01") years <- years[-1]
  last <- secs(next_month(max(all))) / 3600 + s$utc_offset                 # Arizona hour at which the files end
  whole <- function(y) { d <- local_year(y, 0)$days; max(as.integer(d[as.character(season_of(d)) %in% unlist(s$cutoff_seasons)])) * 24 + 24 <= last }
  normal <- Filter(function(y) y >= s$normal_years[[1]] && y <= s$normal_years[[2]] && whole(y), years)
  if (!length(normal)) stop("No whole year inside the normal years")
  if (length(normal) < diff(unlist(s$normal_years)) + 1) era5_say("   only ", length(normal), " of the normal years are on file")
  stamps <- lapply(parts, `[[`, "stamp"); names(stamps) <- format(all, "%Y")
  key <- list(fw_part_version, unlist(s[c("cutoff_seasons", "hot", "dry", "windy", "strong", "utc_offset")]), normal, stamps[names(stamps) %in% normal])
  old <- fw_read(file.path(out, "parts", "cutoffs.rds"))
  if (overwrite || is.null(old) || !identical(old$key, key)) {
    era5_say("2. Cutoffs from ", min(normal), "-", max(normal))
    old <- fw_save(list(key = key, cut = fw_cutoffs(normal, s, dir)), file.path(out, "parts", "cutoffs.rds"))
  }
  cut <- old$cut
  r <- terra::rast(grid$raster, nlyrs = 4); terra::values(r) <- cut; names(r) <- colnames(cut)
  terra::writeRaster(r, file.path(out, "cutoffs.tif"), overwrite = TRUE, gdal = "COMPRESS=DEFLATE")

  era5_say("3. Days: ", length(years), " years, ", fw_workers(s, length(years)), " at a time")
  one <- function(y) {
    f <- file.path(out, "parts", sprintf("year_%d.rds", y)); near <- format(all, "%Y") == y | all %in% as.Date(paste0(c(y - 1, y + 1), c("-12-01", "-01-01")))
    key <- list(fw_part_version, cut, unlist(s[c("long_hours", "spell_days")]), stamps[near], grid$zones); p <- fw_read(f)
    nc <- fire_weather_file(setdiff(names(fire_weather_grids), "vpd_wind_rank"), y, out)
    if (!overwrite && !is.null(p) && identical(p$key, key) && all(file.exists(nc))) return(c(p$value, made = FALSE))
    v <- fw_year(y, cut, grid, s, dir, out); fw_save(list(key = key, value = v), f); c(v, made = TRUE)
  }
  res <- fw_parallel(years, one, s, "days"); made <- vapply(res, `[[`, NA, "made")
  if (any(vapply(res, `[[`, NA, "capped"))) era5_say("   a spell was longer than ", s$spell_days, " days and is cut there: raise spell_days")

  rk <- fire_weather_file("vpd_wind_rank", years, out); rk_key <- list(normal, s$pool_days); rf <- file.path(out, "parts", "rank.rds")
  if (any(made) || !all(file.exists(rk)) || !identical(fw_read(rf), rk_key)) {
    era5_say("4. Rank for the time of year")
    d <- lapply(years, function(y) local_year(y, 0)$days); days <- do.call(c, d)
    x <- do.call(cbind, lapply(years, function(y) read_daily_matrix(fire_weather_file("vpd_wind", y, out))))
    yr <- as.integer(format(days, "%Y")); q <- rank_for_season(x, doy365(days), yr %in% normal, s$pool_days); k <- fire_weather_grids$vpd_wind_rank
    for (i in seq_along(years)) write_drought_nc(q[, yr == years[i]], grid$raster, d[[i]], rk[i], "vpd_wind_rank", k$label, k$units, k$scale)
    z <- do.call(rbind, lapply(names(grid$zones), function(z) data.frame(date = days, region = z, vpd_wind_rank = signif(col_means(q, grid$zones[[z]]), 5))))
    fw_save(z, file.path(out, "parts", "rank_zones.rds")); fw_save(rk_key, rf)
  }
  bind <- function(n) do.call(rbind, lapply(res, `[[`, n)); z <- fw_read(file.path(out, "parts", "rank_zones.rds")); daily <- bind("daily")
  daily$vpd_wind_rank <- z$vpd_wind_rank[match(paste(daily$region, daily$date), paste(z$region, z$date))]
  csv <- function(x, n) utils::write.csv(x, file.path(out, "zones", n), row.names = FALSE, na = "")
  csv(daily[order(match(daily$region, names(grid$zones)), daily$date), ], "daily.csv"); csv(bind("clock"), "clock.csv"); csv(bind("spells"), "spells.csv")

  # Mean year of each season over the normal years: hours and days scaled to the season's length
  win <- season_windows(2001); use <- res[years %in% normal]; L <- list()
  for (sn in as.character(win$season)) { m <- Reduce(`+`, lapply(use, function(p) p$sums[[sn]])); v <- m[, -1] / m[, 1] * win$days[win$season == sn]; v[!is.finite(v)] <- NA
    rr <- terra::rast(grid$raster, nlyrs = ncol(v)); terra::values(rr) <- v; names(rr) <- paste(sn, colnames(v), sep = "."); L[[sn]] <- rr }
  terra::writeRaster(terra::rast(unname(L)), file.path(out, "season_normals.tif"), overwrite = TRUE, gdal = "COMPRESS=DEFLATE")
  info <- list(years = years, normal = normal, months = all, hours = sum(vapply(parts, `[[`, 0, "hours")), lost = sum(lost), odd = sum(odd), cells = lengths(grid$zones),
               last_day = max(daily$date), settings = s, cutoffs = cut[grid$zones[[1]], , drop = FALSE])
  fw_save(info, file.path(out, "summary.rds"))
  write_data_readme(out, "Hourly fire weather, daily summaries", "derived: the project's ERA5-Land files", paste("part version", fw_part_version), call = "Rscript R/run_fire_weather.R",
    notes = paste("What each file holds is described at the top of R/build_fire_weather.R.", paste(sprintf("%s: %s (%s)", names(fire_weather_grids), vapply(fire_weather_grids, `[[`, "", "label"), vapply(fire_weather_grids, `[[`, "", "units")), collapse = "; ")))
  invisible(info)
}

# Values at points, on the day itself (days_before = 1: the day before). One column per grid.
fire_weather_at <- function(lon, lat, date, names = base::names(fire_weather_grids), days_before = 0)
  daily_values_at("fire_weather", names, lon, lat, as.Date(date) - days_before)
