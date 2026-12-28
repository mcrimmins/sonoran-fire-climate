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
#
# Usage (first run about 10 minutes, for the climate part; needs MTBS, terrain, the study area and the drought grids):
#   source("R/build_fire_climate.R"); build_fire_climate()     # makes only what is missing or out of date

source(here::here("R/build_fire_landscape.R"))
source(here::here("R/build_drought.R"))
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

# ---- All of it ------------------------------------------------------------------------------

build_fire_climate <- function(cfg = load_config()) {
  p <- landscape_inputs(cfg)
  miss <- c(p[c("mtbs", "elevation", "study_area")], drought = data_path("drought", "settings.txt", cfg = cfg))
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

# Difference in means, big minus quiet years, for every column of X (years x measures), and how it holds up.
#   lo, hi   90% range from resampling the years within each class
#   p        share of shuffled years with a difference at least as large
#   p_all    the same, against the largest difference over all columns: allows for having looked at all of them
compare_years <- function(X, class, shuffles = 5000, bootstrap = 2000) {
  ok <- stats::complete.cases(X) & !is.na(class); X <- scale(X[ok, , drop = FALSE]); class <- class[ok]
  b <- which(class == "big"); q <- which(class == "quiet"); u <- attr(X, "scaled:scale")
  con <- numeric(nrow(X)); con[b] <- 1 / length(b); con[q] <- -1 / length(q)
  obs <- drop(con %*% X)
  sh <- abs(t(replicate(shuffles, sample(con))) %*% X)
  most <- apply(sh, 1, max); a <- abs(obs) - 1e-9
  count <- function(i, n) tabulate(i[sample.int(length(i), length(i), replace = TRUE)], n) / length(i)
  bt <- t(replicate(bootstrap, count(b, nrow(X)) - count(q, nrow(X)))) %*% X
  ci <- apply(bt, 2, stats::quantile, c(.05, .95))
  data.frame(diff = obs * u, lo = ci[1, ] * u, hi = ci[2, ] * u, p = (colSums(sweep(sh, 2, a, ">=")) + 1) / (shuffles + 1),
             p_all = vapply(a, function(v) (sum(most >= v) + 1) / (shuffles + 1), 0), n = nrow(X), row.names = colnames(X))
}

# Columns of X with their straight-line trend over the years taken out (the mean stays)
take_out_trend <- function(X, years) apply(X, 2, function(x) { m <- stats::lm(x ~ years, na.action = stats::na.exclude); stats::residuals(m) + mean(x, na.rm = TRUE) })

# Rank correlation of y with each column of X, after taking a straight-line trend out of both sets of ranks
rank_cor <- function(X, y, years) apply(X, 2, function(x) {
  ok <- !is.na(x) & !is.na(y); if (sum(ok) < 10 || length(unique(y[ok])) < 3) return(NA)
  f <- function(v) stats::residuals(stats::lm(rank(v[ok]) ~ years[ok])); stats::cor(f(x), f(y))
})
