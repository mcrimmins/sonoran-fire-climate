# Ignitions and weather of every fire season, to see why some years with plenty of fuel had little fire. Read by
# analyses/08_quiet_years.qmd. Settings: config.yml quiet_years, with the years, fuel and fire settings of curing_fire and
# fire_climate.
#
# Files, in <processed_dir>/quiet_years:
#   weather_daily.csv   daily means over each desert zone (zones of R/build_fire_climate.R) for the fire seasons, April to
#                       September: vpd (kPa), wind (m/s), erc, drying_wind (vpd x wind, multiplied cell by cell) from gridMET,
#                       and rain (mm) from PRISM
# Starts by cause come from fire_climate/starts.csv (build_starts()).
#
# Usage (ThinkCentre, a few minutes the first time; needs gridMET vpd, vs and erc, PRISM rain, and what page 07 needs,
# FPA FOD included):
#   source("R/build_quiet_years.R"); build_quiet_years()     # makes only what is missing or out of date

source(here::here("R/build_curing_fire.R"))

quiet_years_file <- function(name, cfg = load_config()) file.path(cfg$processed_dir, "quiet_years", name)

quiet_years_weather <- function(year, w, cfg = load_config()) {
  get <- function(key, var) { f <- yearly_files(key, var, year)$file; r <- terra::rast(f); d <- file_dates(r, year)
    k <- which(as.character(season_of(d)) %in% unlist(cfg$fire_climate$fire_seasons)); list(m = read_daily_matrix(f, r)[, k, drop = FALSE], d = d[k]) }
  dry <- get("gridmet", "vpd"); blow <- get("gridmet", "vs"); burn <- get("gridmet", "erc"); wet <- get("prism", "ppt"); day <- dry$d
  if (!identical(day, blow$d) || !identical(day, burn$d)) stop("gridMET files for ", year, " have different days")
  if (ncol(w$gridmet) != nrow(dry$m) || ncol(w$prism) != nrow(wet$m)) stop("grid changed in ", year)
  g <- function(m) as.vector(zone_means(m, w$gridmet)); z <- rownames(w$gridmet)
  out <- data.table(zone = rep(z, length(day)), date = rep(day, each = length(z)), vpd = g(dry$m), wind = g(blow$m), erc = g(burn$m), drying_wind = g(dry$m * blow$m))
  merge(out, data.table(zone = rep(z, length(wet$d)), date = rep(wet$d, each = length(z)), rain = as.vector(zone_means(wet$m, w$prism))), by = c("zone", "date"), all.x = TRUE)
}

# What the page needs and is missing, by name
quiet_years_missing <- function(cfg = load_config()) {
  p <- landscape_inputs(cfg); yy <- cfg$curing_fire$years[[1]]:cfg$curing_fire$years[[2]]
  has <- function(key, var) all(file.exists(file.path(data_path(key, var, cfg = cfg), sprintf(if (key == "prism") "prism_%s_4km_daily_%d.nc" else "gridmet_%s_daily_%d.nc", var, yy))))
  ok <- c(file.exists(p), curing = length(Sys.glob(curing_file("curing_4km_*.csv", cfg = cfg))) > 0, rap_4km = length(list.files(data_path("rap_4km", cfg = cfg), "^rap_production_4km_")) > 0,
          `gridMET vpd` = has("gridmet", "vpd"), `gridMET wind` = has("gridmet", "vs"), `gridMET ERC` = has("gridmet", "erc"), `PRISM rain` = has("prism", "ppt"))
  names(ok)[seq_along(p)] <- names(p); names(ok)[!ok]
}

build_quiet_years <- function(cfg = load_config()) {
  miss <- quiet_years_missing(cfg); if (length(miss)) stop("Missing: ", paste(miss, collapse = ", "), " (see the header of R/build_quiet_years.R)")
  build_curing_fire(cfg); dir.create(quiet_years_file("", cfg), recursive = TRUE, showWarnings = FALSE); dir.create(fire_climate_file("", cfg), recursive = TRUE, showWarnings = FALSE)
  p <- landscape_inputs(cfg); yy <- cfg$curing_fire$years[[1]]:cfg$curing_fire$years[[2]]; old <- function(f, from) !file.exists(f) || file.mtime(f) < max(file.mtime(from))
  if (old(fire_climate_file("starts.csv", cfg), p)) build_starts(cfg)
  f <- quiet_years_file("weather_daily.csv", cfg); src <- c(lapply(c("vpd", "vs", "erc"), function(v) yearly_files("gridmet", v, yy)), list(yearly_files("prism", "ppt", yy)))
  if (old(f, c(unlist(lapply(src, `[[`, "file")), p[["study_area"]], here::here(c("R/build_quiet_years.R", "seasons.yml"))))) {
    grid <- function(d) terra::rast(terra::rast(d$file[1]), nlyrs = 1)
    w <- list(gridmet = zone_weights(grid(src[[1]]), cfg), prism = zone_weights(grid(src[[4]]), cfg))
    x <- parallel::mclapply(yy, quiet_years_weather, w = w, cfg = cfg, mc.cores = if (.Platform$OS.type == "windows") 1 else cfg$fire_climate$workers)
    bad <- which(!vapply(x, is.data.frame, TRUE)); if (length(bad)) stop(yy[bad[1]], ": ", trimws(paste(as.character(x[[bad[1]]]), collapse = " ")))
    save_csv(rbindlist(x)[order(zone, date)][, (c("vpd", "wind", "erc", "drying_wind", "rain")) := lapply(.SD, round, 3), .SDcols = c("vpd", "wind", "erc", "drying_wind", "rain")], f)
  }
  invisible(TRUE)
}

# ---- Analysis ------------------------------------------------------------------------------------------------

# What is compared. good = +1 when a high value favors fire, -1 when a low one does. against, favor: the weather in words
quiet_measures <- data.frame(
  item = c("starts", "human", "lightning", "starts_spring", "grow", "erc_spring", "vpd_spring", "wind_spring", "bad_spring", "rain_spring", "bad_monsoon", "rain_monsoon"),
  label = c("All fire starts", "Human-caused starts", "Lightning starts", "All starts, April\u2013June", "Starts that reached 100 acres (%)", "Energy Release Component, April\u2013June", "Dryness of the air, April\u2013June (kPa)", "Wind, April\u2013June (m/s)",
            "Drying-wind days, April\u2013June", "Rain, April\u2013June (mm)", "Drying-wind days, July\u2013September", "Rain, July\u2013September (mm)"),
  group = c(rep("Ignitions", 4), "Growth of fires", rep("Weather", 7)), digits = c(0, 0, 0, 0, 1, 0, 2, 2, 0, 0, 0, 0), good = c(1, 1, 1, 1, 1, 1, 1, 1, 1, -1, 1, -1),
  against = c(rep("", 5), "a low Energy Release Component in April\u2013June", "moist air in April\u2013June", "light wind in April\u2013June", "few drying-wind days in April\u2013June", "a rainy April\u2013June", "few drying-wind days in July\u2013September", "a rainy July\u2013September"),
  favor = c(rep("", 5), "a high Energy Release Component in April\u2013June", "dry air in April\u2013June", "strong wind in April\u2013June", "many drying-wind days in April\u2013June", "little rain in April\u2013June", "many drying-wind days in July\u2013September", "little rain in July\u2013September"))

# One row per zone and fire year: starts by cause, the share that grew large, and the season's weather. Every start of the
# fire seasons counts, whatever its size.
quiet_years_table <- function(starts, daily, cfg = load_config()) {
  q <- cfg$quiet_years; ss <- unlist(cfg$fire_climate$fire_seasons); yy <- cfg$curing_fire$years[[1]]:cfg$curing_fire$years[[2]]
  lab <- band_labels(as.numeric(unlist(cfg$fire_landscape$size_ac))); low <- as.numeric(unlist(cfg$fire_landscape$size_ac)); big <- lab[low[seq_along(lab)] >= cfg$fire_climate$small_fire_ac]
  stopifnot(cfg$fire_climate$small_fire_ac %in% low)
  s <- as.data.table(starts)[season %in% ss & fire_year %in% yy]; s <- rbind(s, copy(s)[, zone := "all"])
  s <- s[, .(starts = sum(fires), human = sum(fires[cause == "Human"]), lightning = sum(fires[cause == "Lightning"]), unknown = sum(fires[cause == "Unknown"]),
             starts_spring = sum(fires[season == "foresummer"]), large = sum(fires[size %in% big]), large_spring = sum(fires[size %in% big & season == "foresummer"])), by = .(zone, fire_year)]
  d <- as.data.table(daily)[, date := as.Date(date)][, `:=`(fire_year = fire_year(date), season = as.character(season_of(date)))]
  d[, bad := drying_wind > stats::quantile(drying_wind, q$bad_day, na.rm = TRUE), by = zone]
  d <- d[, .(erc_spring = mean(erc[season == "foresummer"], na.rm = TRUE), vpd_spring = mean(vpd[season == "foresummer"], na.rm = TRUE), wind_spring = mean(wind[season == "foresummer"], na.rm = TRUE),
             bad_spring = sum(bad[season == "foresummer"], na.rm = TRUE), rain_spring = sum(rain[season == "foresummer"], na.rm = TRUE),
             bad_monsoon = sum(bad[season == "monsoon"], na.rm = TRUE), rain_monsoon = sum(rain[season == "monsoon"], na.rm = TRUE)), by = .(zone, fire_year)]
  x <- merge(CJ(zone = unique(d$zone), fire_year = yy), s, by = c("zone", "fire_year"), all.x = TRUE); for (n in setdiff(names(s), c("zone", "fire_year"))) set(x, which(is.na(x[[n]])), n, 0)
  x <- merge(x, d, by = c("zone", "fire_year"), all.x = TRUE); x[, grow := fifelse(starts > 0, 100 * large / starts, NA_real_)][]
}

# Where each year falls among all years, from 0 (least in favor of fire) to 1 (most)
quiet_years_place <- function(x) {
  m <- quiet_measures; rbindlist(lapply(seq_len(nrow(m)), function(i) { v <- x[[m$item[i]]]; n <- sum(!is.na(v))
    data.table(item = m$item[i], fire_year = x$fire_year, value = v, place = (rank(m$good[i] * v, na.last = "keep") - 1) / (n - 1)) }))
}
