# Fires and climate by desert zone and fire year, for comparing the climate before big and quiet fire years.
# Read by analyses/05_climate_before_big_fire_years.qmd. Settings: config.yml fire_climate.
#
# Zones: land near the uplands and the open desert (the first and last distance classes of R/build_fire_landscape.R),
# plus the land in between and the whole desert, for context.
#
# Files, in <processed_dir>/fire_climate:
#   large_fires.csv     acres burned inside each zone by each MTBS wildfire, with its start date, fire year, season, cause
#   starts.csv          FPA FOD fires by zone of the start, fire year, season, cause and size class: count and acres
#                       (only when FPA FOD is on this machine)
#   climate_<index>.csv daily mean SPI, SPEI or EDDI over each zone, one column per window
#   climate_daily.csv   the daily indices (R/build_daily_indices.R) over each zone, one value per season, as made on the grid
#                       (variant "grid") and rebuilt with other thresholds (config.yml fire_climate: daily_variants)
#
# Usage (first run about 10 minutes for the drought indices and 5 to 10 for the daily ones; needs MTBS, terrain, the study
# area, the drought and daily index grids, and PRISM rain and minimum temperature and gridMET pet for the other thresholds):
#   source("R/build_fire_climate.R"); build_fire_climate()     # makes only what is missing or out of date

source(here::here("R/build_fire_landscape.R"))
source(here::here("R/build_daily_indices.R"))      # also loads R/build_drought.R
source(here::here("R/download_mtbs.R"))

fire_climate_file <- function(name, cfg = load_config()) file.path(cfg$processed_dir, "fire_climate", name)
zone_names <- c(near = "Near the uplands", open = "Open desert", between = "In between", all = "Whole desert")

# Zone of a distance class made by band()
zone_of <- function(distance, cfg = load_config()) {
  l <- band_labels(as.numeric(unlist(cfg$fire_landscape$distance_mi)))
  ifelse(is.na(distance), NA, ifelse(distance == l[1], "near", ifelse(distance == l[length(l)], "open", "between")))
}

cause_of <- function(x) ifelse(grepl("natural|lightning", x, TRUE), "Lightning", ifelse(grepl("human", x, TRUE), "Human", "Unknown"))

# ---- Fires ----------------------------------------------------------------------------

build_large_fires <- function(cfg = load_config()) {
  p <- landscape_inputs(cfg); f <- landscape_file(c("landscape_240m.tif", "burned_acres.csv"), cfg)
  if (!all(file.exists(f)) || min(file.mtime(f[2])) < max(file.mtime(c(p[file.exists(p)], here::here("R/build_fire_landscape.R"))))) build_fire_landscape(cfg)
  b <- utils::read.csv(f[2]); b$zone <- zone_of(b$distance, cfg)
  m <- sf::st_drop_geometry(sf::st_read(p[["mtbs"]], quiet = TRUE))
  m <- m[!duplicated(m$event_id), ]
  m$start <- mtbs_start_date(m, cfg$crossing_fires$date_gap_days)
  m$cause <- if (is.null(m$fod_cause)) "Unknown" else cause_of(m$fod_cause)
  out <- b |> group_by(event_id, zone) |> summarise(acres = sum(acres), .groups = "drop") |>
    left_join(m[c("event_id", "fire_name", "start", "cause")], by = "event_id")
  if (anyNA(out$start)) stop(sum(is.na(out$start)), " burned pieces have no start date in the MTBS table")
  out$fire_year <- fire_year(out$start); out$season <- as.character(season_of(out$start))
  utils::write.csv(out, fire_climate_file("large_fires.csv", cfg), row.names = FALSE)
}

build_starts <- function(cfg = load_config()) {
  d <- sf::st_drop_geometry(sf::st_read(landscape_inputs(cfg)[["fpa_fod"]], quiet = TRUE)); names(d) <- toupper(names(d))
  d <- d[!is.na(d$LONGITUDE) & !is.na(d$LATITUDE), ]
  g <- terra::rast(landscape_file("landscape_240m.tif", cfg))
  xy <- sf::st_transform(sf::st_as_sf(d[c("LONGITUDE", "LATITUDE")], coords = 1:2, crs = 4326), terra::crs(g))
  v <- terra::extract(g, sf::st_coordinates(xy))
  day <- as.Date(sprintf("%d-01-01", as.integer(d$FIRE_YEAR))) + as.integer(d$DISCOVERY_DOY) - 1
  x <- data.frame(zone = ifelse(is.na(v$upland_type), NA, zone_of(band(v$distance_mi, cfg$fire_landscape$distance_mi), cfg)),
                  fire_year = fire_year(day), season = as.character(season_of(day)), cause = cause_of(d$NWCG_CAUSE_CLASSIFICATION),
                  size = band(as.numeric(d$FIRE_SIZE), cfg$fire_landscape$size_ac), acres = as.numeric(d$FIRE_SIZE))
  x <- x[!is.na(x$zone), ]
  x |> group_by(zone, fire_year, season, cause, size) |> summarise(fires = n(), acres = sum(acres), .groups = "drop") |>
    utils::write.csv(fire_climate_file("starts.csv", cfg), row.names = FALSE)
}

# ---- Climate over the zones --------------------------------------------------------------

# Weights of the climate grid's cells for each zone: how many 240 m cells of the zone lie in each. zones x cells
zone_weights <- function(grid, cfg = load_config()) {
  g <- terra::rast(landscape_file("landscape_240m.tif", cfg))
  v <- terra::values(g, dataframe = TRUE); i <- which(!is.na(v$upland_type) & !is.na(v$distance_mi))
  xy <- terra::project(terra::xyFromCell(g, i), terra::crs(g), terra::crs(grid))
  cell <- terra::cellFromXY(grid, xy); z <- zone_of(band(v$distance_mi[i], cfg$fire_landscape$distance_mi), cfg)
  w <- vapply(names(zone_names)[1:3], function(k) tabulate(cell[z == k], terra::ncell(grid)), numeric(terra::ncell(grid)))
  t(cbind(w, all = rowSums(w)))
}

# Weighted mean of a cells x days matrix over each zone; missing where less than half of the zone has a value
zone_means <- function(m, w) {
  k <- colSums(w) > 0; m <- m[k, , drop = FALSE]; w <- w[, k, drop = FALSE]
  ok <- !is.na(m); m[!ok] <- 0
  n <- w %*% ok; out <- (w %*% m) / n
  out[n < rowSums(w) / 2] <- NA
  out
}

# w = zone_weights() of the drought grid
build_zone_climate <- function(w, cfg = load_config()) {
  s <- cfg$fire_climate
  for (ix in cfg$drought$indices) {
    files <- lapply(s$windows, function(d) list.files(data_path("drought", drought_name(ix, d), cfg = cfg), "_[0-9]{4}\\.nc$", full.names = TRUE))
    if (!all(lengths(files))) stop("No ", ix, " grids for every window in config.yml fire_climate: run R/run_drought.R")
    one <- function(f) {
      r <- terra::rast(f)
      if (terra::ncell(r) != ncol(w)) stop("grid changed in ", basename(f))
      d <- file_dates(r, as.integer(sub(".*_([0-9]{4})\\.nc$", "\\1", f))); m <- zone_means(read_daily_matrix(f, r), w)
      data.frame(date = rep(d, each = nrow(m)), zone = rep(rownames(w), length(d)), value = round(as.vector(m), 3))
    }
    out <- NULL
    for (j in seq_along(s$windows)) {
      x <- parallel::mclapply(files[[j]], one, mc.cores = if (.Platform$OS.type == "windows") 1 else s$workers)
      bad <- which(!vapply(x, is.data.frame, TRUE))
      if (length(bad)) stop(basename(files[[j]][bad[1]]), ": ", trimws(paste(as.character(x[[bad[1]]]), collapse = " ")))
      x <- bind_rows(x); names(x)[3] <- paste0("d", s$windows[[j]])
      out <- if (is.null(out)) x else full_join(out, x, by = c("date", "zone"))
      drought_log(drought_name(ix, s$windows[[j]]), " averaged over the zones")
    }
    f <- fire_climate_file(paste0("climate_", ix, ".csv"), cfg)
    utils::write.csv(out[order(out$date), ], paste0(f, ".part"), row.names = FALSE); file.rename(paste0(f, ".part"), f)
  }
}

# ---- Daily indices over the zones, one value per season --------------------------------------------

# What each season is described by. growth_days = those gained during the season; memory and clock = on its last day.
daily_measures <- c(growth_days = "Growth days", growth_memory = "Growth memory", drying_clock = "Drying clock", soaks = "Soaking rains", longest_gap = "Longest gap")
# The settings each one depends on, so other thresholds are tried only where they matter
daily_depends <- list(growth_days = c("soil_mm", "wet_ramp", "tmin_ramp"), growth_memory = c("soil_mm", "wet_ramp", "tmin_ramp", "fade_days"),
                      drying_clock = c("soil_mm", "wet_ramp"), soaks = "soak_mm", longest_gap = "soak_mm")

# One changed setting at a time: name ("soil_mm 25"), setting, and the full settings
daily_variants <- function(cfg = load_config()) {
  out <- list(list(name = "default", setting = "", s = cfg$daily_indices))
  for (k in names(cfg$fire_climate$daily_variants)) for (v in cfg$fire_climate$daily_variants[[k]]) {
    s <- cfg$daily_indices; s[[k]] <- unlist(v); out <- c(out, list(list(name = paste(k, paste(unlist(v), collapse = " to ")), setting = k, s = s)))
  }
  out
}

# Values on each season's last day -> one row per zone and season. v = zones x seasons; growth days are counted from
# October 1, so the count at the end of the season before is taken off, except in the season that starts the fire year.
season_rows <- function(v, w, measure, variant) {
  if (measure == "growth_days") {
    start <- format(w$start, "%m-%d") == load_seasons()$fire_year_start
    before <- cbind(NA, v[, -ncol(v), drop = FALSE]); before[, start] <- 0
    v <- v - before
  }
  data.frame(variant = variant, measure = measure, zone = rownames(v), season = rep(as.character(w$season), each = nrow(v)),
             season_year = rep(w$season_year, each = nrow(v)), value = round(as.vector(v), 4))
}

daily_from_grids <- function(w, cfg = load_config()) {
  files <- lapply(names(daily_grids), function(n) list.files(data_path("daily_indices", n, cfg = cfg), "_[0-9]{4}\\.nc$", full.names = TRUE))
  names(files) <- names(daily_grids)
  yy <- as.integer(sub(".*_([0-9]{4})\\.nc$", "\\1", files[[1]]))
  k <- season_windows(yy); k <- k[order(k$start), ]
  if (format(k$start[1], "%m-%d") == load_seasons()$fire_year_start) k <- k[-1, ]
  out <- lapply(names(files), function(n) {
    v <- matrix(NA_real_, nrow(w), nrow(k), dimnames = list(rownames(w), NULL))
    for (f in files[[n]]) {
      r <- terra::rast(f); if (terra::ncell(r) != ncol(w)) stop("grid changed in ", basename(f))
      j <- match(k$end, file_dates(r, as.integer(sub(".*_([0-9]{4})\\.nc$", "\\1", f))))
      if (any(!is.na(j))) v[, !is.na(j)] <- zone_means(read_daily_matrix(f, r)[, j[!is.na(j)], drop = FALSE], w)
    }
    season_rows(v, k, n, "grid")
  })
  for (ms in intersect(names(rhythm_measures), names(daily_measures))) for (sn in unique(as.character(k$season))) {
    r <- terra::rast(rhythm_file(ms, sn)); if (terra::ncell(r) != ncol(w)) stop("grid changed in rain rhythm")
    end <- as.Date(terra::time(r)); q <- k[match(end, k$end), ]; u <- !is.na(q$end)
    out <- c(out, list(season_rows(zone_means(read_daily_matrix(rhythm_file(ms, sn), r)[, u, drop = FALSE], w), q[u, ], ms, "grid")))
  }
  drought_log("Daily indices averaged over the zones")
  bind_rows(out)
}

# The same from the daily weather, for the cells of the two zones compared, once per set of thresholds. Follows
# build_daily_indices(); the default thresholds must give the same values as the grids, which build_zone_daily() checks.
daily_from_weather <- function(w, cfg = load_config(), variants = daily_variants(cfg)) {
  src <- daily_sources(); yrs <- src$ppt$year; k <- drought_cells(src, Inf); grid <- k$grid
  if (terra::ncell(grid) != ncol(w)) stop("PRISM grid and zones differ")
  w <- w[c("near", "open"), ]; cells <- intersect(k$cells, which(colSums(w) > 0)); wc <- w[, cells]
  wt <- bilinear_weights(terra::rast(src$pet$file[1]), grid)
  sw <- season_windows(yrs[1]:(max(yrs) + 1)); sw <- sw[order(sw$start), ]
  if (format(sw$start[1], "%m-%d") == load_seasons()$fire_year_start) sw <- sw[-1, ]
  day0 <- as.Date(sprintf("%d-01-01", yrs[1])); n0 <- length(cells)
  end_of <- function() matrix(NA_real_, 2, nrow(sw), dimnames = list(rownames(w), NULL))
  acc <- lapply(variants, function(v) list(wet = numeric(n0), growth = rep(NA_real_, n0), memory = numeric(n0), clock = rep(NA_real_, n0),
    out = sapply(names(daily_measures), function(m) if (v$setting == "" || v$setting %in% daily_depends[[m]]) end_of(), simplify = FALSE)))
  last <- NULL; keep_p <- NULL; keep_d <- as.Date(character())
  for (i in seq_along(yrs)) {
    y <- yrs[i]; ends <- lapply(src, function(d) max(file_dates(terra::rast(d$file[i]), y)))
    days <- seq(as.Date(sprintf("%d-01-01", y)), if (i < length(yrs)) as.Date(sprintf("%d-12-31", y)) else do.call(min, ends), by = "day")
    p <- read_filled(src$ppt$file[i], "ppt", y, days, cells)
    tn <- read_filled(src$tmin$file[i], "tmin", y, days, cells, before = last$tmin)
    e <- read_filled(src$pet$file[i], "pet", y, days, cells, wt, before = last$pet)
    n <- length(days); last <- list(tmin = tn[, n], pet = e[, n])
    p2 <- cbind(keep_p, p); d2 <- c(keep_d, days)
    hit <- which(sw$end %in% days); full <- hit[sw$start[hit] >= min(d2)]; j <- match(sw$end[hit], days)
    for (b in seq_along(variants)) {
      v <- variants[[b]]; a <- acc[[b]]; o <- a$out
      if (!is.null(o$drying_clock) || !is.null(o$growth_memory)) {
        wet <- soil_wetness(p, e, v$s$soil_mm, a$wet); g <- growth_days(wet, tn, v$s)
        x <- list(growth_days = growth_so_far(g, days, a$growth), growth_memory = growth_memory(g, v$s$fade_days, a$memory),
                  drying_clock = drying_clock(wet, e, v$s$wet_ramp[1], a$clock))
        a$wet <- wet[, n]; a$growth <- x$growth_days[, n]; a$memory <- x$growth_memory[, n]; a$clock <- x$drying_clock[, n]
        x$growth_memory[, days < day0 + memory_spin_up] <- NA
        for (m in names(x)) if (!is.null(o[[m]]) && length(hit)) a$out[[m]][, hit] <- zone_means(x[[m]][, j, drop = FALSE], wc)
      }
      if (!is.null(o$soaks)) for (h in full) {
        u <- which(d2 >= sw$start[h] & d2 <= sw$end[h]); q <- season_rhythm(p2[, u, drop = FALSE], d2[u], v$s)
        for (m in c("soaks", "longest_gap")) a$out[[m]][, h] <- zone_means(q[, m, drop = FALSE], wc)
      }
      acc[[b]] <- a
    }
    keep_p <- p; keep_d <- days
    if (y %% 5 == 0) drought_log("Other thresholds: ", y, " done")
  }
  bind_rows(lapply(seq_along(variants), function(b) bind_rows(lapply(names(daily_measures), function(m) {
    v <- acc[[b]]$out[[m]]; if (!is.null(v)) season_rows(v, sw, m, variants[[b]]$name) }))))
}

build_zone_daily <- function(w, cfg = load_config()) {
  a <- daily_from_grids(w, cfg); b <- daily_from_weather(w, cfg)
  # the default thresholds must reproduce the grids: same gaps, and values apart by no more than the files' rounding
  d <- inner_join(a, b[b$variant == "default", ], by = c("measure", "zone", "season", "season_year")); off <- abs(d$value.x - d$value.y)
  if (!nrow(d) || any(is.na(d$value.x) != is.na(d$value.y)) || max(off / c(growth_days = 0.05, growth_memory = 0.05, drying_clock = 1, soaks = 0.01, longest_gap = 0.01)[d$measure], na.rm = TRUE) > 1)
    stop("The daily index grids don't match what today's settings and weather files give. Run Rscript R/run_daily_indices.R fresh, then try again.")
  f <- fire_climate_file("climate_daily.csv", cfg)
  utils::write.csv(bind_rows(a, b[b$variant != "default", ]), paste0(f, ".part"), row.names = FALSE); file.rename(paste0(f, ".part"), f)
  drought_log("Default thresholds match the grids")
}

# ---- All of it ------------------------------------------------------------------------------

build_fire_climate <- function(cfg = load_config()) {
  p <- landscape_inputs(cfg)
  miss <- c(p[c("mtbs", "elevation", "study_area")], drought = data_path("drought", "settings.txt", cfg = cfg), daily_indices = data_path("daily_indices", "settings.txt", cfg = cfg))
  miss <- miss[!file.exists(miss)]
  if (length(miss)) stop("Missing: ", paste(names(miss), collapse = ", "), " (see the header of R/build_fire_climate.R)")
  dir.create(fire_climate_file("", cfg), recursive = TRUE, showWarnings = FALSE)
  code <- here::here(c("R/build_fire_climate.R", "config.yml", "seasons.yml"))
  old <- function(out, from) !all(file.exists(out)) || min(file.mtime(out)) < max(file.mtime(from))
  if (old(fire_climate_file("large_fires.csv", cfg), c(p[file.exists(p)], code))) build_large_fires(cfg)
  if (file.exists(p[["fpa_fod"]]) && old(fire_climate_file("starts.csv", cfg), c(p[["fpa_fod"]], landscape_file("landscape_240m.tif", cfg), code))) build_starts(cfg)
  # The slow part is redone only when the windows, the zones themselves or the drought grids change, not with every edit
  # of config.yml (which remakes the 240 m grid): remember what it was made with
  first <- list.files(data_path("drought", drought_name(cfg$drought$indices[[1]], cfg$fire_climate$windows[[1]]), cfg = cfg), "_[0-9]{4}\\.nc$", full.names = TRUE)
  if (!length(first)) stop("No drought grids for the windows in config.yml fire_climate: run R/run_drought.R")
  w <- zone_weights(terra::rast(first[1]), cfg)
  stamp <- c(paste("windows:", paste(cfg$fire_climate$windows, collapse = " ")),
             paste("zone cells:", paste(rownames(w), rowSums(w), format(drop(w %*% seq_len(ncol(w))), scientific = FALSE, trim = TRUE), collapse = ", ")),
             paste("drought:", format(file.mtime(data_path("drought", "settings.txt", cfg = cfg)))))
  sf <- fire_climate_file("climate_made_with.txt", cfg)
  if (!all(file.exists(fire_climate_file(paste0("climate_", cfg$drought$indices, ".csv"), cfg))) || !file.exists(sf) || !identical(readLines(sf), stamp)) {
    unlink(sf); build_zone_climate(w, cfg); writeLines(stamp, sf)
  }
  ds <- data_path("daily_indices", "settings.txt", cfg = cfg)
  stamp <- c(stamp[2], readLines(ds), paste("daily indices:", format(file.mtime(ds))), vapply(daily_variants(cfg), `[[`, "", "name"))
  sf <- fire_climate_file("daily_made_with.txt", cfg)
  if (!file.exists(fire_climate_file("climate_daily.csv", cfg)) || !file.exists(sf) || !identical(readLines(sf), stamp)) {
    unlink(sf); build_zone_daily(w, cfg); writeLines(stamp, sf)
  }
  invisible(TRUE)
}

read_zone_climate <- function(index, cfg = load_config()) {
  x <- utils::read.csv(fire_climate_file(paste0("climate_", index, ".csv"), cfg)); x$date <- as.Date(x$date); x
}

# ---- Comparing years ---------------------------------------------------------------------------

# Acres burned per fire year in each zone by fires that start in the seasons `seasons`, and each year's class: big (the top
# share of years), quiet (the bottom share, with ties) or middle. One row per zone and fire year.
classify_years <- function(large, s = load_config()$fire_climate, seasons = s$fire_seasons) {
  yrs <- s$years[1]:s$years[2]
  bind_rows(lapply(names(zone_names), function(z) {
    x <- large[large$season %in% seasons & (z == "all" | large$zone == z), ]
    a <- as.vector(tapply(x$acres, factor(x$fire_year, yrs), sum)); a[is.na(a)] <- 0
    n <- length(yrs); big <- rank(-a, ties.method = "min") <= round(s$big_share * n) & a > 0
    quiet <- a <= sort(a)[round(s$quiet_share * n)] & !big
    data.frame(zone = z, fire_year = yrs, acres = a, class = factor(ifelse(big, "big", ifelse(quiet, "quiet", "middle")), c("big", "middle", "quiet")))
  }))
}

# The seasons before the fire season of each year (back = 1 is the last one before it, 0 the first fire season itself),
# with the drought window that fits each best. The index value on `end` covers that season.
seasons_before <- function(years, s = load_config()$fire_climate) {
  w <- season_windows((min(years) - 4):max(years)); w <- w[order(w$start), ]
  nm <- load_seasons()$table
  bind_rows(lapply(years, function(y) {
    i <- which(w$season == s$fire_seasons[1] & w$season_year == y)
    k <- w[i - 0:s$seasons_before, ]
    data.frame(fire_year = y, back = 0:s$seasons_before, season = as.character(k$season), end = k$end,
               window = vapply(k$days, function(d) s$windows[[which.min(abs(unlist(s$windows) - d))]], 0),
               label = paste0(nm$name[match(k$season, nm$key)], ", ",
                              c("during", "just before", rep("", s$seasons_before))[seq_len(nrow(k))],
                              c("", "year before", "two years before", "three years before")[y - k$season_year + 1]))
  }))
}

# Index values for those seasons: one row per zone, index, fire year and season
season_climate <- function(clim, years, s = load_config()$fire_climate) {
  k <- seasons_before(years, s)
  bind_rows(lapply(names(clim), function(ix) bind_rows(lapply(names(zone_names), function(z) {
    x <- clim[[ix]][clim[[ix]]$zone == z, ]; i <- match(k$end, x$date)
    v <- as.matrix(x[paste0("d", unlist(s$windows))])
    cbind(k, zone = z, index = ix, value = v[cbind(i, match(k$window, unlist(s$windows)))])
  }))))
}

# The daily indices in the same layout, for one set of thresholds. raw = in the index's own units; value = departure from the
# baseline years' mean for that zone and season, in standard deviations, so it reads like the drought indices.
season_daily <- function(daily, years, s = load_config()$fire_climate, base = load_config()$drought$baseline_years, variant = "grid") {
  k <- seasons_before(years, s); k$season_year <- as.integer(format(k$end, "%Y")); d <- daily[daily$variant == variant, ]
  bind_rows(lapply(unique(d$measure), function(m) bind_rows(lapply(intersect(names(zone_names), d$zone), function(z) {
    x <- d[d$measure == m & d$zone == z, ]; u <- x$season_year >= base[1] & x$season_year <= base[2]
    mu <- tapply(x$value[u], x$season[u], mean, na.rm = TRUE); sd <- tapply(x$value[u], x$season[u], stats::sd, na.rm = TRUE)
    raw <- x$value[match(paste(k$season, k$season_year), paste(x$season, x$season_year))]
    cbind(k[names(k) != "season_year"], zone = z, index = m, value = as.vector((raw - mu[k$season]) / sd[k$season]), raw = raw)
  }))))
}

# Difference in means, big minus quiet years, for every column of X (years x measures), and how it holds up. A year without a
# value in one column is left out of that column only.
#   lo, hi   90% range from resampling the years within each class
#   p        share of shuffled years with a difference at least as large
#   p_all    the same, against the largest difference over all columns: allows for having looked at all of them
compare_years <- function(X, class, shuffles = 5000, bootstrap = 2000) {
  ok <- !is.na(class) & rowSums(!is.na(X)) > 0; X <- scale(X[ok, , drop = FALSE]); class <- class[ok]
  b <- which(class == "big"); q <- which(class == "quiet"); u <- attr(X, "scaled:scale"); n <- nrow(X)
  has <- !is.na(X); X0 <- X; X0[!has] <- 0
  gap <- function(B, Q) (B %*% X0) / (B %*% has) - (Q %*% X0) / (Q %*% has)       # B, Q: one row per draw, how often each year counts
  one <- function(i) { v <- numeric(n); v[i] <- 1; v }
  obs <- drop(gap(t(one(b)), t(one(q))))
  lab <- one(b) - one(q); sh <- t(replicate(shuffles, sample(lab)))
  sh <- abs(gap((sh > 0) + 0, (sh < 0) + 0)); most <- apply(sh, 1, max, na.rm = TRUE); a <- abs(obs) - 1e-9
  count <- function(i) tabulate(i[sample.int(length(i), length(i), replace = TRUE)], n)
  bt <- gap(t(replicate(bootstrap, count(b))), t(replicate(bootstrap, count(q))))
  ci <- apply(bt, 2, stats::quantile, c(.05, .95), na.rm = TRUE)
  data.frame(diff = obs * u, lo = ci[1, ] * u, hi = ci[2, ] * u, p = (colSums(sweep(sh, 2, a, ">="), na.rm = TRUE) + 1) / (shuffles + 1),
             p_all = vapply(a, function(v) (sum(most >= v) + 1) / (shuffles + 1), 0), n = colSums(has), row.names = colnames(X))
}

# Columns of X with their straight-line trend over the years taken out (the mean stays)
take_out_trend <- function(X, years) apply(X, 2, function(x) { m <- stats::lm(x ~ years, na.action = stats::na.exclude); stats::residuals(m) + mean(x, na.rm = TRUE) })

# Rank correlation of y with each column of X, after taking a straight-line trend out of both sets of ranks
rank_cor <- function(X, y, years) apply(X, 2, function(x) {
  ok <- !is.na(x) & !is.na(y); if (sum(ok) < 10 || length(unique(y[ok])) < 3) return(NA)
  f <- function(v) stats::residuals(stats::lm(rank(v[ok]) ~ years[ok])); stats::cor(f(x), f(y))
})

# The same rank correlations with their chances: p for one test, p_all against the largest correlation over all columns.
# Years are shuffled after the trends are taken out. Columns with missing years get a correlation but no chance.
rank_cor_test <- function(X, y, years, shuffles = 5000) {
  r <- rank_cor(X, y, years); full <- colSums(is.na(X)) == 0 & !is.na(r)
  f <- function(v) { e <- stats::residuals(stats::lm(rank(v) ~ years)); e / sqrt(sum(e^2)) }
  p <- p_all <- rep(NA_real_, ncol(X))
  if (any(full)) {
    E <- apply(X[, full, drop = FALSE], 2, f); e <- f(y)
    sh <- t(replicate(shuffles, sample(e))); d <- years - mean(years); d <- d / sqrt(sum(d^2))
    sh <- abs(sh %*% E) / sqrt(1 - drop(sh %*% d)^2)          # a shuffled series can have a trend again: take that out too
    most <- apply(sh, 1, max); a <- abs(r[full]) - 1e-9
    p[full] <- (colSums(sweep(sh, 2, a, ">=")) + 1) / (shuffles + 1)
    p_all[full] <- vapply(a, function(v) (sum(most >= v) + 1) / (shuffles + 1), 0)
  }
  data.frame(r = r, p = p, p_all = p_all, row.names = colnames(X))
}

# X with what y explains in a straight line taken out, column by column (years with a gap stay missing)
take_out <- function(x, y) stats::residuals(stats::lm(x ~ y, na.action = stats::na.exclude))
