# Daily and monthly summaries of the ERA5 files, for catalog/era5.qmd and for anyone who needs daily ERA5 values by
# boundary. Run with R/run_era5_summary.R on the machine that has the files. Settings: config.yml era5_summary.
#
# Three sets, one result file each in data_path("era5_summary"):
#   land.rds        ERA5-Land, hourly, 0.1 degree: temperature, humidity, VPD, wind, soil moisture, rain, sun, evaporation
#   regional.rds    ERA5, hourly, 0.25 degree: instability, mixing height, gusts, precipitable water, rain
#   synoptic.rds    ERA5, 6-hourly, wide area: 850, 700, 500 and 250 hPa, pressure, moisture transport
# each a list:
#   daily     date, region, and one column per variable: mean over the grid cells inside each boundary
#   cycle     year, month, hour (local), region: the average day of each month (land and regional)
#   monthly   cells x variables x calendar month, averaged over the normals years (catalog: climatology_years)
#   checks    month, file group, variable: times expected and found, lowest and highest value in the study area
#   template  empty raster (wrapped) whose cells match monthly;   units, labels, years
# and zones/<set>_daily.csv, the daily table for other languages.
#
# Days are local (Arizona time, UTC-7), from midnight to midnight. A daily maximum is the highest hourly value of each
# cell, then averaged over cells. Local days cross the ends of the monthly files, so each month also reads the start of
# the next file; the last local day on file is left out until the next month arrives. Large-scale fields use UTC days.
#
# Traps handled here (docs/data_cautions.csv):
# - ERA5-Land rain, sun and evaporation are running totals from 00 UTC: hourly amount = value minus the hour before,
#   except at 01 UTC, where the total has just restarted. ERA5 (regional) amounts are already hourly.
# - Amounts and gusts belong to the hour that ends at their time stamp, so 00:00 local belongs to the day before.
# - K index and Total Totals are GRIB2 inside GRIB1 files; R/grib_read.R reads both.
#
# Each month is kept in parts/ and redone only when its files, the boundaries or part_version change, so adding new
# months takes minutes.

source(here::here("R/catalog.R"))
source(here::here("R/grib_read.R"))
source(here::here("R/seasons.R"))

part_version <- 2

era5_param <- list(
  land = list(
    instant = c(t2m = "128.167", d2m = "128.168", u10 = "128.165", v10 = "128.166", sp = "128.134", skt = "128.235",
                sm1 = "128.39", sm2 = "128.40", sm3 = "128.41", sm4 = "128.42"),
    accum = c(tp = "128.228", ssrd = "128.169", e = "128.182", pev = "228.251")),
  regional_sl = list(
    instant = c(cape = "128.59", cin = "228.1", blh = "128.159", kx = "g2.0.7.2", totalx = "g2.0.7.4", tcwv = "128.137", i10fg = "228.29"),
    max = c(fg10 = "128.49"),
    accum = c(cp = "128.143", tp = "128.228")),
  synoptic_pl = list(upper = c(z = "128.129", t = "128.130", q = "128.133", u = "128.131", v = "128.132", w = "128.135")),
  synoptic_sl = list(instant = c(msl = "128.151", tcwv = "128.137", ivte = "162.71", ivtn = "162.72", cape = "128.59")),
  synoptic_jet = list(jet = c(z = "128.129", u = "128.131", v = "128.132")))

era5_sets <- list(land = "land", regional = "regional_sl", synoptic = c("synoptic_pl", "synoptic_sl", "synoptic_jet"))

# Summary variables: units and label. fun = how a day is made from its hours (sum: also totalled over months and years)
era5_vars <- list(
  land = list(
    tmax = list("\u00b0C", "Highest temperature", "max"), tmin = list("\u00b0C", "Lowest temperature", "min"),
    rhmin = list("%", "Lowest relative humidity", "min"), rhmax = list("%", "Highest relative humidity", "max"),
    vpdmax = list("kPa", "Highest VPD", "max"),
    wind = list("m/s", "Mean 10 m wind", "mean"), windmax = list("m/s", "Highest hourly 10 m wind", "max"),
    sktmax = list("\u00b0C", "Highest ground surface temperature", "max"),
    sm1 = list("m\u00b3/m\u00b3", "Soil moisture, 0\u20137 cm", "mean"), sm2 = list("m\u00b3/m\u00b3", "Soil moisture, 7\u201328 cm", "mean"),
    sm3 = list("m\u00b3/m\u00b3", "Soil moisture, 28\u2013100 cm", "mean"), sm4 = list("m\u00b3/m\u00b3", "Soil moisture, 100\u2013289 cm", "mean"),
    ppt = list("mm", "Rain", "sum"), sun = list("MJ/m\u00b2", "Solar radiation", "sum"),
    evap = list("mm", "Evaporation", "sum"), pevap = list("mm", "Potential evaporation (open water)", "sum")),
  regional = list(
    capemax = list("J/kg", "Highest CAPE", "max"), blhmax = list("m", "Highest mixing height", "max"),
    gustmax = list("m/s", "Highest gust", "max"), kxmax = list("\u00b0C", "Highest K index", "max"),
    ttmax = list("\u00b0C", "Highest Total Totals", "max"), pw = list("mm", "Precipitable water", "mean"),
    cppt = list("mm", "Convective rain", "sum"), ppt = list("mm", "Rain", "sum")),
  synoptic = list(
    z500 = list("m", "500 hPa height", "mean"), t850 = list("\u00b0C", "850 hPa temperature", "mean"),
    q700 = list("g/kg", "700 hPa specific humidity", "mean"), w700 = list("Pa/s", "700 hPa vertical motion (negative = rising)", "mean"),
    wind700 = list("m/s", "700 hPa wind speed", "mean"), wind500 = list("m/s", "500 hPa wind speed", "mean"),
    wind250 = list("m/s", "250 hPa wind speed", "mean"), msl = list("hPa", "Sea-level pressure", "mean"),
    pw = list("mm", "Precipitable water", "mean"), ivt = list("kg/m/s", "Moisture transport", "mean"),
    u500 = list("m/s", "500 hPa west-east wind", "mean"), v500 = list("m/s", "500 hPa south-north wind", "mean"),
    u250 = list("m/s", "250 hPa west-east wind", "mean"), v250 = list("m/s", "250 hPa south-north wind", "mean"),
    ivte = list("kg/m/s", "West-east moisture transport", "mean"), ivtn = list("kg/m/s", "South-north moisture transport", "mean")))
# Averages over the hours of the day, for the day-cycle figure
era5_cycle_vars <- list(land = c("temp", "rh", "vpd", "wind", "ppt"), regional = c("gust", "blh", "cape", "ppt"))

# Plausible hourly values in the study area, in the units of the files (checks table)
era5_bounds <- list(
  land = list(t2m = c(248, 328), d2m = c(228, 308), u10 = c(-35, 35), v10 = c(-35, 35), sp = c(75000, 104000), skt = c(243, 350),
              sm1 = c(-1e-6, 0.8), sm2 = c(-1e-6, 0.8), sm3 = c(-1e-6, 0.8), sm4 = c(-1e-6, 0.8),   # GRIB rounding: 0 can come out as -1e-19
              # per hour, after taking differences
              tp = c(-1e-5, 0.1), ssrd = c(-1e3, 4.6e6), e = c(-0.0015, 5e-4), pev = c(-0.012, 5e-4)),
  regional_sl = list(cape = c(0, 7000), cin = c(0, 3000), blh = c(0, 8000), kx = c(-90, 60), totalx = c(-40, 75), tcwv = c(0, 80),
                     i10fg = c(0, 60), fg10 = c(0, 60), cp = c(0, 0.1), tp = c(0, 0.1)),
  synoptic_pl = list(z500 = c(49000, 60000), z700 = c(26500, 33000), z850 = c(12000, 17000), t500 = c(230, 280), t700 = c(248, 300),
                     t850 = c(255, 318), q500 = c(-1e-4, 0.012), q700 = c(-1e-4, 0.018), q850 = c(-1e-4, 0.024),
                     u500 = c(-60, 90), u700 = c(-50, 60), u850 = c(-45, 45), v500 = c(-75, 75), v700 = c(-55, 55), v850 = c(-45, 45),
                     w500 = c(-12, 12), w700 = c(-12, 12), w850 = c(-12, 12)),
  synoptic_sl = list(msl = c(97000, 105000), tcwv = c(0, 80), ivte = c(-1500, 2000), ivtn = c(-1500, 2000), cape = c(0, 7000)),
  synoptic_jet = list(z250 = c(94000, 111000), u250 = c(-60, 120), v250 = c(-100, 100)))

era5_say <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)
era5_summary_file <- function(set) data_path("era5_summary", paste0(set, ".rds"))

# ---- Files and grids -----------------------------------------------------------------

# Data files by product, group and month. A month can be split in pieces (_p01, _p02 ...).
era5_file_table <- function() {
  f <- ds_files("era5", pattern = "^era5_.*\\.grib$")
  m <- regmatches(basename(f$path), regexec("^era5_(.+)_([^_]+)_([0-9]{4})-([0-9]{2})(_p[0-9]+)?\\.grib$", basename(f$path)))
  ok <- lengths(m) > 0; f <- f[ok, ]; m <- m[ok]; g <- function(i) vapply(m, `[`, "", i)
  f$product <- g(2); f$group <- g(3); f$month <- as.Date(paste0(g(4), "-", g(5), "-01"))
  f
}
next_month <- function(m) seq(m, by = "1 month", length.out = 2)[2]
secs <- function(d) as.numeric(as.POSIXct(paste(d, "00:00:00"), tz = "UTC"))

# Grid of a product and the cells inside each boundary. All products of a set share one.
era5_grid <- function(path) {
  g <- grib_open(path); r <- grib_raster(g)
  z <- region_cells(r)
  z <- c(list(`Study area` = area_cells(r)), z)
  if (any(!lengths(z))) stop("No ERA5 grid cells inside: ", paste(names(z)[!lengths(z)], collapse = ", "))
  list(raster = r, zones = z, grid = g$grid)
}

# ---- Reading a month -------------------------------------------------------------------

# Opens files as needed and hands out one variable at a time, cells x times, across several files.
era5_reader <- function(files, product, grid) {
  open <- new.env()
  get_open <- function(p) {
    if (is.null(open[[p]])) {
      g <- grib_open(p)
      if (!isTRUE(all.equal(unname(unlist(g$grid)), unname(unlist(grid$grid)), tolerance = 1e-6))) stop(basename(p), ": grid differs from the other files")
      open[[p]] <- g
    }
    open[[p]]
  }
  # times wanted, in seconds. Times that aren't there come back as NA.
  list(get = function(group, name, times, level = NULL) {
    param <- era5_param[[product]][[group]][[name]]
    m <- matrix(NA_real_, grid$grid$ni * grid$grid$nj, length(times)); seen <- logical(length(times)); dup <- 0
    for (p in files$path[files$product == product & files$group == group]) {
      g <- get_open(p)
      x <- grib_matrix(g, param, level, min(times), max(times)); j <- match(attr(x, "time"), times); k <- !is.na(j)
      dup <- dup + sum(seen[j[k]]); m[, j[k]] <- x[, k]; seen[j[k]] <- TRUE
    }
    attr(m, "seen") <- seen; attr(m, "duplicates") <- dup
    m
  }, close = function() rm(list = ls(open), envir = open))
}

check_row <- function(month, product, group, name, m, cells, own, level = NULL) {
  nm <- paste0(name, level); v <- m[cells, own, drop = FALSE]; b <- era5_bounds[[product]][[nm]]
  has <- any(!is.na(v))
  data.frame(month = month, product = product, group = group, variable = nm, expected = sum(own), found = sum((attr(m, "seen") %||% rep(TRUE, ncol(m)))[own]),
             duplicates = attr(m, "duplicates") %||% 0, all_missing = sum(colSums(!is.na(v)) == 0),
             min = if (has) min(v, na.rm = TRUE) else NA, max = if (has) max(v, na.rm = TRUE) else NA,
             outside = if (has) sum(colSums(v < b[1] | v > b[2], na.rm = TRUE) > 0) else 0)
}

# cells x hours (whole local days, in order) -> cells x days
by_day <- function(m, fun) {
  nd <- ncol(m) / 24; h <- rep(1:24, nd); pick <- function(i) m[, h == i, drop = FALSE]
  out <- pick(1)
  for (i in 2:24) out <- switch(fun, max = pmax(out, pick(i)), min = pmin(out, pick(i)), out + pick(i))
  if (fun == "mean") out <- out / 24
  matrix(out, nrow(m))                                                  # a missing hour leaves the day empty
}
by_hour <- function(m) { nd <- ncol(m) / 24; vapply(1:24, function(i) rowMeans(m[, seq(i, by = 24, length.out = nd), drop = FALSE], na.rm = TRUE), numeric(nrow(m))) }
col_means <- function(m, cells) { x <- colMeans(m[cells, , drop = FALSE], na.rm = TRUE); x[is.nan(x)] <- NA; x }

# Saturation vapour pressure (kPa) over water, Tetens; t in Celsius
sat_vp <- function(t) 0.6108 * exp(17.27 * t / (t + 237.3))

# Tables from the cells x days (day) and cells x 24 (cyc) matrices of a month
collect_part <- function(set, month, days, day, cyc, checks, zones, keep = NULL) {
  daily <- do.call(rbind, lapply(names(zones), function(z) data.frame(date = days, region = z, lapply(day, function(m) signif(col_means(m, zones[[z]]), 6)))))
  cycle <- if (length(cyc)) do.call(rbind, lapply(names(zones), function(z)
    data.frame(month = month, hour = 0:23, region = z, lapply(cyc, function(m) signif(col_means(m, zones[[z]]), 6)))))
  fun <- vapply(era5_vars[[set]], `[[`, "", 3)
  # totals are kept per day here and scaled to the month's length when months are averaged
  grid <- vapply(day, function(m) signif(rowMeans(if (is.null(keep)) m else m[keep, , drop = FALSE], na.rm = TRUE), 6), numeric(if (is.null(keep)) nrow(day[[1]]) else length(keep)))
  grid[is.nan(grid)] <- NA
  list(daily = daily, cycle = cycle, grid = grid[, names(fun)], checks = do.call(rbind, checks), days = length(days), month = month)
}

# Local days that belong to a month, and the UTC times of their hours (00 to 23 local), as seconds
local_hours <- function(month, offset) {
  days <- seq(month, next_month(month) - 1, by = "day")
  list(days = days, t = secs(month) - offset * 3600 + 3600 * (seq_len(24 * length(days)) - 1))
}

# Times that should be there: those past the month's end only once the next month has been downloaded
on_file <- function(files, product, month, times) times < secs(next_month(month)) | any(files$product == product & files$month > month)

part_land <- function(month, files, grid, s) {
  k <- local_hours(month, s$utc_offset); t <- k$t; own <- on_file(files, "land", month, t); cells <- grid$zones[["Study area"]]
  rd <- era5_reader(files, "land", grid); on.exit(rd$close()); checks <- list(); day <- list(); cyc <- list()
  read <- function(name) {
    m <- rd$get("instant", name, t); checks[[length(checks) + 1]] <<- check_row(month, "land", "instant", name, m, cells, own); m
  }
  tc <- read("t2m") - 273.15; td <- read("d2m") - 273.15
  day$tmax <- by_day(tc, "max"); day$tmin <- by_day(tc, "min"); cyc$temp <- by_hour(tc)
  es <- sat_vp(tc); ea <- pmin(sat_vp(td), es); rh <- 100 * ea / es; vpd <- es - ea; rm(tc, td, es, ea)
  day$rhmin <- by_day(rh, "min"); day$rhmax <- by_day(rh, "max"); cyc$rh <- by_hour(rh)
  day$vpdmax <- by_day(vpd, "max"); cyc$vpd <- by_hour(vpd); rm(rh, vpd)
  w <- sqrt(read("u10")^2 + read("v10")^2)
  day$wind <- by_day(w, "mean"); day$windmax <- by_day(w, "max"); cyc$wind <- by_hour(w)
  read("sp")
  day$sktmax <- by_day(read("skt") - 273.15, "max")
  for (n in paste0("sm", 1:4)) day[[n]] <- by_day(read(n), "mean")

  # Running totals: one more time at the start, to take differences. ends = when each local hour ends
  ends <- t + 3600; restart <- (ends / 3600) %% 24 == 1; own_e <- on_file(files, "land", month, ends)
  total <- function(name, scale) {
    x <- rd$get("accum", name, c(ends[1] - 3600, ends)); seen <- attr(x, "seen")[-1]
    prev <- x[, -ncol(x), drop = FALSE]; prev[, restart] <- 0
    m <- x[, -1, drop = FALSE] - prev
    attr(m, "seen") <- seen; attr(m, "duplicates") <- attr(x, "duplicates")
    checks[[length(checks) + 1]] <<- check_row(month, "land", "accum", name, m, cells, own_e)
    m * scale
  }
  # GRIB rounding can make a difference very slightly negative
  p <- pmax(total("tp", 1000), 0); day$ppt <- by_day(p, "sum"); cyc$ppt <- by_hour(p)
  day$sun <- by_day(pmax(total("ssrd", 1e-6), 0), "sum")
  day$evap <- by_day(total("e", -1000), "sum"); day$pevap <- by_day(total("pev", -1000), "sum")   # stored as negative when water leaves
  collect_part("land", month, k$days, day, cyc, checks, grid$zones)
}

part_regional <- function(month, files, grid, s) {
  k <- local_hours(month, s$utc_offset); t <- k$t; ends <- t + 3600; cells <- grid$zones[["Study area"]]
  rd <- era5_reader(files, "regional_sl", grid); on.exit(rd$close()); checks <- list(); day <- list(); cyc <- list()
  read <- function(name, group = "instant", at = t) {
    m <- rd$get(group, name, at)
    if (name == "kx" && any(!is.na(m)) && stats::median(m, na.rm = TRUE) > 150) m[] <- m - 273.15      # in case it is stored in K
    checks[[length(checks) + 1]] <<- check_row(month, "regional_sl", group, name, m, cells, on_file(files, "regional_sl", month, at)); m
  }
  x <- read("cape"); day$capemax <- by_day(x, "max"); cyc$cape <- by_hour(x)
  x <- read("blh"); day$blhmax <- by_day(x, "max"); cyc$blh <- by_hour(x)
  read("cin"); read("i10fg")
  x <- read("kx")
  day$kxmax <- by_day(x, "max"); day$ttmax <- by_day(read("totalx"), "max"); day$pw <- by_day(read("tcwv"), "mean")
  x <- read("fg10", "max", ends); day$gustmax <- by_day(x, "max"); cyc$gust <- by_hour(x)
  day$cppt <- by_day(read("cp", "accum", ends) * 1000, "sum")
  x <- read("tp", "accum", ends) * 1000; day$ppt <- by_day(x, "sum"); cyc$ppt <- by_hour(x)
  collect_part("regional", month, k$days, day, cyc, checks, grid$zones)
}

part_synoptic <- function(month, files, grid, s) {
  days <- seq(month, next_month(month) - 1, by = "day"); t <- secs(month) + 21600 * (seq_len(4 * length(days)) - 1)
  cells <- grid$zones[["Study area"]]; own <- rep(TRUE, length(t)); checks <- list(); day <- list()
  mean4 <- function(m) { i <- rep(1:4, length(days)); (m[, i == 1] + m[, i == 2] + m[, i == 3] + m[, i == 4]) / 4 }
  use <- function(product) {
    rd <- era5_reader(files, product, grid)
    list(close = rd$close, read = function(name, level = NULL) {
      grp <- names(era5_param[[product]])[1]
      m <- rd$get(grp, name, t, level); checks[[length(checks) + 1]] <<- check_row(month, product, grp, name, m, cells, own, level); m
    })
  }
  f <- use("synoptic_pl")
  day$z500 <- mean4(f$read("z", 500)) / 9.80665; day$t850 <- mean4(f$read("t", 850)) - 273.15
  day$q700 <- mean4(f$read("q", 700)) * 1000; day$w700 <- mean4(f$read("w", 700))
  day$wind700 <- mean4(sqrt(f$read("u", 700)^2 + f$read("v", 700)^2))
  u <- f$read("u", 500); v <- f$read("v", 500); day$u500 <- mean4(u); day$v500 <- mean4(v); day$wind500 <- mean4(sqrt(u^2 + v^2))
  for (l in c(700, 850)) f$read("z", l)
  for (l in c(500, 700)) f$read("t", l)
  for (l in c(500, 850)) { f$read("q", l); f$read("w", l) }
  f$read("u", 850); f$read("v", 850); f$close()
  f <- use("synoptic_sl")
  day$msl <- mean4(f$read("msl")) / 100; day$pw <- mean4(f$read("tcwv")); f$read("cape")
  u <- f$read("ivte"); v <- f$read("ivtn"); day$ivte <- mean4(u); day$ivtn <- mean4(v); day$ivt <- mean4(sqrt(u^2 + v^2)); f$close()
  f <- use("synoptic_jet"); f$read("z", 250)
  u <- f$read("u", 250); v <- f$read("v", 250); day$u250 <- mean4(u); day$v250 <- mean4(v); day$wind250 <- mean4(sqrt(u^2 + v^2)); f$close()
  collect_part("synoptic", month, days, day, NULL, checks, grid$zones, keep = map_cells(grid$raster, s$map_step))
}

# Every step-th row and column of a grid, and the raster made of them
map_cells <- function(r, step) terra::cellFromRowColCombine(r, seq(1, terra::nrow(r), step), seq(1, terra::ncol(r), step))
map_grid <- function(r, step) {
  x <- terra::xFromCol(r, seq(1, terra::ncol(r), step)); y <- terra::yFromRow(r, seq(1, terra::nrow(r), step)); d <- terra::res(r) * step / 2
  terra::rast(nrows = length(y), ncols = length(x), xmin = min(x) - d[1], xmax = max(x) + d[1], ymin = min(y) - d[2], ymax = max(y) + d[2], crs = "EPSG:4326")
}

# ---- All months ---------------------------------------------------------------------------

era5_part_fun <- list(land = part_land, regional = part_regional, synoptic = part_synoptic)

# months: only these (test). out_dir: elsewhere (test). Returns the result list, invisibly.
build_era5_set <- function(set, files = era5_file_table(), months = NULL, out_dir = data_path("era5_summary"), overwrite = FALSE) {
  cfg <- load_config(); s <- cfg$era5_summary; prods <- era5_sets[[set]]
  f <- files[files$product %in% prods, ]
  if (!nrow(f)) { era5_say(set, ": no files found"); return(invisible(NULL)) }
  need <- unlist(lapply(prods, function(p) paste(p, names(era5_param[[p]]))))
  got <- split(paste(f$product, f$group), format(f$month))
  all_months <- as.Date(names(got)[vapply(got, function(g) all(need %in% g), NA)])
  short <- setdiff(names(got), format(all_months))
  if (length(short)) era5_say(set, ": skipping ", length(short), " month(s) without all their files: ", paste(utils::head(substr(short, 1, 7), 6), collapse = ", "))
  if (!is.null(months)) all_months <- all_months[format(all_months) %in% format(months)]
  if (!length(all_months)) stop(set, ": no complete month to summarise")
  grid <- era5_grid(f$path[1])
  dir.create(file.path(out_dir, "parts"), recursive = TRUE, showWarnings = FALSE)
  key <- list(part_version, unlist(s[c("utc_offset", "map_step")]), grid$zones)

  one <- function(m) {
    # the next month's files only fill the last local hours; large-scale days are UTC and don't need them
    g <- f[f$month == m | (set != "synoptic" & f$month == next_month(m)), ]
    stamp <- c(key, list(basename(g$path), g$size, as.numeric(g$mtime)))
    out <- file.path(out_dir, "parts", sprintf("%s_%s.rds", set, format(m, "%Y-%m")))
    if (!overwrite && file.exists(out)) {
      old <- tryCatch(readRDS(out), error = function(e) NULL)
      if (!is.null(old) && identical(old$stamp, stamp)) return("kept")
    }
    p <- era5_part_fun[[set]](m, g, grid, s)
    tmp <- paste0(out, ".part"); saveRDS(list(stamp = stamp, value = p), tmp); file.rename(tmp, out)
    if (is.null(months) && format(m, "%m") == "12") era5_say(set, " ", format(m, "%Y"), " done")
    "made"
  }
  n <- if (.Platform$OS.type == "windows") 1 else min(s$workers, length(all_months))
  era5_say(set, ": ", length(all_months), " months, ", format(min(all_months), "%Y-%m"), " to ", format(max(all_months), "%Y-%m"), ", ", n, " at a time")
  res <- parallel::mclapply(all_months, function(m) tryCatch(one(m), error = function(e) paste("ERROR", conditionMessage(e))),
                            mc.cores = n, mc.preschedule = FALSE)
  res <- vapply(res, function(x) if (is.character(x)) x[1] else "ERROR worker ended early (out of memory?)", "")
  bad <- !res %in% c("made", "kept")
  if (any(bad)) stop(set, ": ", sum(bad), " month(s) failed; the others are kept, so a rerun picks up from here. First: ",
                     format(all_months[bad][1], "%Y-%m"), ": ", sub("^ERROR ", "", res[bad][1]))
  era5_say(set, ": ", sum(res == "made"), " months read, ", sum(res == "kept"), " already up to date")
  invisible(combine_era5_set(set, all_months, grid, out_dir, cfg))
}

combine_era5_set <- function(set, months, grid, out_dir, cfg) {
  vars <- era5_vars[[set]]; fun <- vapply(vars, `[[`, "", 3)
  normals <- unlist(cfg$catalog$climatology_years); yr <- as.integer(format(months, "%Y")); mon <- as.integer(format(months, "%m"))
  use <- yr >= normals[1] & yr <= normals[2]
  if (!any(use)) use[] <- TRUE
  daily <- cycle <- checks <- vector("list", length(months)); total <- count <- NULL
  for (i in seq_along(months)) {
    p <- readRDS(file.path(out_dir, "parts", sprintf("%s_%s.rds", set, format(months[i], "%Y-%m"))))$value
    daily[[i]] <- p$daily; cycle[[i]] <- p$cycle; checks[[i]] <- p$checks
    if (is.null(total)) total <- count <- array(0, c(dim(p$grid), 12), list(NULL, colnames(p$grid), NULL))
    if (use[i]) {
      g <- p$grid; sums <- fun[colnames(g)] == "sum"; g[, sums] <- g[, sums] * p$days
      ok <- !is.na(g); total[, , mon[i]][ok] <- total[, , mon[i]][ok] + g[ok]; count[, , mon[i]] <- count[, , mon[i]] + ok
    }
  }
  daily <- do.call(rbind, daily); cycle <- do.call(rbind, cycle)
  if (!is.null(cycle)) cycle <- data.frame(year = as.integer(format(cycle$month, "%Y")), mon = as.integer(format(cycle$month, "%m")), cycle[-1])
  # days without a value for any variable: the last one, which needs the next month's file
  daily <- daily[rowSums(!is.na(daily[names(vars)])) > 0, ]
  monthly <- total / count; monthly[count == 0] <- NA
  step <- if (set == "synoptic") cfg$era5_summary$map_step else 1
  out <- list(set = set, daily = daily, cycle = cycle, monthly = monthly, checks = do.call(rbind, checks),
              template = suppressWarnings(terra::wrap(if (step > 1) map_grid(grid$raster, step) else grid$raster)),   # no values, on purpose
              region_cells = lengths(grid$zones), normals = range(yr[use]), months = months,
              units = vapply(vars, `[[`, "", 1), labels = vapply(vars, `[[`, "", 2), fun = fun)
  dir.create(file.path(out_dir, "zones"), showWarnings = FALSE)
  utils::write.csv(daily, file.path(out_dir, "zones", paste0(set, "_daily.csv")), row.names = FALSE, na = "")
  tmp <- file.path(out_dir, paste0(set, ".rds.part")); saveRDS(out, tmp); file.rename(tmp, file.path(out_dir, paste0(set, ".rds")))
  out
}

build_era5_summary <- function(sets = names(era5_sets), overwrite = FALSE) {
  files <- era5_file_table()
  for (x in sets) build_era5_set(x, files, overwrite = overwrite)
  write_data_readme(data_path("era5_summary"), "Daily and monthly summaries of ERA5 and ERA5-Land", "derived: the project's ERA5 files",
    paste("part version", part_version), call = "Rscript R/run_era5_summary.R",
    notes = paste("What each file holds is described at the top of R/build_era5_summary.R. zones/<set>_daily.csv has one row per day and",
                  "boundary. Units:", paste(unlist(lapply(names(era5_vars), function(x) sprintf("%s: %s", x, paste(names(era5_vars[[x]]), vapply(era5_vars[[x]], `[[`, "", 1), collapse = ", ")))), collapse = "; ")))
}

# ---- Using the results --------------------------------------------------------------------

read_era5_set <- function(set) { f <- era5_summary_file(set); if (file.exists(f)) readRDS(f) else NULL }

# Season of each calendar month (by its middle day) and days in it, for the monthly grids
month_seasons <- function() data.frame(season = season_of(as.Date(sprintf("2001-%02d-15", 1:12))), days = c(31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31))

# Map values of one variable by season: x, y, season, value. Totals for amounts, means for the rest.
era5_season_map <- function(r, var) {
  k <- month_seasons(); m <- r$monthly[, var, ]; g <- terra::unwrap(r$template); xy <- terra::xyFromCell(g, seq_len(terra::ncell(g)))
  do.call(rbind, lapply(levels(k$season), function(s) {
    i <- which(k$season == s); v <- m[, i, drop = FALSE]
    if (r$fun[[var]] == "sum") v <- rowSums(v) else { i2 <- colSums(!is.na(v)) > 0; v <- v[, i2, drop = FALSE] %*% k$days[i][i2] / sum(k$days[i][i2]) }
    data.frame(x = xy[, 1], y = xy[, 2], season = factor(s, levels(k$season)), value = as.vector(v))
  }))
}

# Season values for each boundary: the mean day, or the season's total for amounts
era5_season_table <- function(r, years) {
  d <- r$daily; y <- as.integer(format(d$date, "%Y")); if (any(y >= years[1] & y <= years[2])) d <- d[y >= years[1] & y <= years[2], ]
  len <- season_windows(2001); s <- season_of(d$date); v <- names(r$fun)
  a <- stats::aggregate(d[v], list(region = d$region, season = s), mean, na.rm = TRUE)
  for (n in v[r$fun[v] == "sum"]) a[[n]] <- a[[n]] * len$days[match(a$season, len$season)]
  a
}

# ---- Check of the reader (Rscript R/run_era5_summary.R test) -----------------------------------

# The same fields through GDAL, as an independent check of R/grib_read.R. Each GDAL band is found by the variable name
# and time in its own metadata, never by its position. The bands are copied out by GDAL itself, because terra can keep
# fewer layers than the file has bands (it skips K index and Total Totals), and then its layer numbers are shifted.
gdal_names <- list(t2m = "2T", d2m = "2D", u10 = "10U", v10 = "10V", sp = "SP", skt = "SKT", sm1 = "SWVL1", sm4 = "SWVL4", cape = "CAPE",
                   blh = "BLH", tcwv = c("TCWV", "PWC"), z = "Z", t = "T", q = "Q", u = "U", v = "V", w = "W", msl = "MSL")
compare_gdal_file <- function(p, product) {
  g <- grib_open(p); x <- g$index; prm <- unlist(unname(era5_param[[product]])); r <- suppressWarnings(terra::rast(p))
  d <- suppressWarnings(terra::describe(p)); band <- cumsum(grepl("^Band [0-9]+", d))
  pick <- function(key) { i <- grep(paste0("^ *", key, "="), d); i <- i[band[i] > 0]; v <- rep(NA_character_, max(band)); v[band[i]] <- trimws(sub("^[^=]*=", "", d[i])); v }
  el <- pick("GRIB_ELEMENT"); vt <- as.numeric(sub("[^0-9].*$", "", pick("GRIB_VALID_TIME"))); lev <- suppressWarnings(as.numeric(sub("-.*$", "", pick("GRIB_SHORT_NAME"))))
  lev <- ifelse(lev > 1100, lev / 100, lev)                         # hPa in GRIB1, Pa in GRIB2
  cat("  ", basename(p), ": ", nrow(x), " fields here, ", length(el), " bands in GDAL, ", terra::nlyr(r), " layers in terra",
      if (length(el) != nrow(x) || !isTRUE(all(vt == x$time))) " (GDAL has another order or left some out)", "\n", sep = "")
  ok <- TRUE; e <- max(abs(as.vector(terra::ext(r)) - as.vector(terra::ext(grib_raster(g)))))
  if (e > 0.01) { ok <- FALSE; cat("    the two place the grid differently, by up to", signif(e, 3), "degrees\n") }
  times <- sort(unique(x$time)); times <- times[unique(round(seq(1, length(times), length.out = 4)))]
  k <- which(x$param %in% prm[names(prm) %in% names(gdal_names)] & x$time %in% times); k <- k[!duplicated(x[k, c("param", "level", "time")])]
  if (!length(k)) return(list(ok = ok, n = 0, worst = 0))
  var <- names(prm)[match(x$param[k], prm)]; label <- ifelse(x$level[k] >= 100, paste(var, x$level[k]), var)
  b <- vapply(seq_along(k), function(j) { l <- x$level[k[j]]
    m <- which(el %in% gdal_names[[var[j]]] & vt == x$time[k[j]] & (l < 100 | is.na(lev) | abs(lev - l) < 0.5)); if (length(m) == 1) m else NA_integer_ }, 0L)
  if (anyNA(b)) cat("    not found in GDAL:", paste(unique(label[is.na(b)]), collapse = ", "), "- it has", paste(unique(el), collapse = " "), "\n")
  k <- k[!is.na(b)]; var <- var[!is.na(b)]; label <- label[!is.na(b)]; b <- b[!is.na(b)]
  if (!length(b)) return(list(ok = ok, n = 0, worst = 0))
  tif <- tempfile(fileext = ".tif"); on.exit(unlink(tif))
  sf::gdal_utils("translate", p, tif, options = c("-q", "-of", "GTiff", "-ot", "Float64", as.vector(rbind("-b", b))), quiet = TRUE)
  m <- terra::values(terra::rast(tif)); if (ncol(m) != length(b)) stop("GDAL copied ", ncol(m), " bands, not ", length(b))
  res <- lapply(seq_along(b), function(j) {
    ours <- grib_field(g, k[j]); theirs <- m[, j]
    if (var[j] %in% c("t2m", "d2m", "skt", "t") && stats::median(theirs, na.rm = TRUE) < 150) theirs <- theirs + 273.15     # GDAL turns K into C
    data.frame(dif = max(abs(ours - theirs), 0, na.rm = TRUE) / max(abs(ours), 1e-9, na.rm = TRUE), mask = identical(is.na(ours), is.na(theirs)))
  })
  res <- do.call(rbind, res)
  for (v in unique(label[!res$mask | res$dif > 1e-5])) { ok <- FALSE; i <- label == v
    cat("   ", v, ": DIFFERENT, by up to", signif(100 * max(res$dif[i]), 3), "%", if (!all(res$mask[i])) "and in which cells are empty", "\n") }
  list(ok = ok, n = nrow(res), worst = max(res$dif))
}
compare_gdal <- function(files, set, month) {
  cat("\n", set, " against GDAL:\n", sep = "")
  f <- files[files$product %in% era5_sets[[set]] & files$group %in% c("instant", "upper", "jet") & files$month == month, ]
  out <- lapply(seq_len(nrow(f)), function(i) tryCatch(compare_gdal_file(f$path[i], f$product[i]), error = function(e) {
    cat("    could not compare", basename(f$path[i]), ":", conditionMessage(e), "\n"); list(ok = FALSE, n = 0, worst = 0) }))
  n <- sum(vapply(out, `[[`, 0, "n"))
  cat(sprintf("  %d fields compared, largest difference %.1e of the value\n", n, max(0, vapply(out, `[[`, 0, "worst"))))
  all(vapply(out, `[[`, NA, "ok")) && n > 0
}
