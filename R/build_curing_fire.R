# Spring drying dates and leftover fuel beside the fire record, for every PRISM 4 km cell and fire year: did years and places
# with plenty of fuel but little fire dry out late? Read by analyses/07_curing_and_fire.qmd. Settings: config.yml curing_fire.
#
# Fuel comes in two parts, both known before the fire season:
#   spring growth   NDVI above the dry level (R/build_curing.R): this year's growth, all plants
#   leftover fuel   RAP grass and forb production (AFG + PFG, lb/acre) of the calendar year before. It is what grew, not what
#                   still stands: grazing and decay are not known. RAP's figure for the fire year itself is not used, because
#                   it includes growth after the fire season.
#
# A fire can itself turn a cell brown and so bring its "drying date" forward. Dates therefore never come from burned land: in
# year totals, cells that burned before the monsoon are left out, and each cell takes the middle date of the unburned cells
# around it (curing_fire_cells()). Growth relative to usual is taken from unburned cells in the same way.
#
# Files, in <processed_dir>/curing_fire. Every table uses `cell` as in geo_4km.csv:
#   land.csv    desert acres by cell and zone (zones of R/build_fire_climate.R)
#   fires.csv   by cell, zone, fire year and season of the start: acres burned inside the desert (MTBS), and FPA FOD starts,
#               all and those that reached small_fire_ac (fire_climate). Starts are missing (NA) without FPA FOD
#   fuel.csv    leftover fuel by cell and fire year
#
# Usage (ThinkCentre, a few minutes; needs curing, rap_4km, MTBS, terrain, the study area, and FPA FOD for the starts):
#   source("R/build_curing_fire.R"); build_curing_fire()     # makes only what is missing or out of date

source(here::here("R/build_curing.R"))
source(here::here("R/build_fire_climate.R"))      # zones, classify_years(), and R/build_fire_landscape.R

curing_fire_file <- function(..., cfg = load_config()) file.path(cfg$processed_dir, "curing_fire", ...)
save_csv <- function(x, f) { data.table::fwrite(x, paste0(f, ".part")); file.rename(paste0(f, ".part"), f) }

# PRISM cell, zone and acres of every 240 m cell of the desert
desert_cells <- function(cfg = load_config()) {
  g <- terra::rast(landscape_file("landscape_240m.tif", cfg)); v <- terra::values(g, dataframe = TRUE)
  i <- which(!is.na(v$upland_type) & !is.na(v$slope_deg))          # the same cells as burned_acres.csv
  xy <- sf::sf_project(terra::crs(g), "EPSG:4269", terra::xyFromCell(g, i))
  cell <- zone <- rep(NA, terra::ncell(g))
  cell[i] <- terra::cellFromXY(geo_prism_grid(cfg), xy); zone[i] <- zone_of(band(v$distance_mi[i], cfg$fire_landscape$distance_mi), cfg)
  list(grid = g[[1]], cell = cell, zone = zone, acres = prod(terra::res(g)) / 4046.8564)
}

build_cell_fires <- function(z, cfg = load_config()) {
  p <- landscape_inputs(cfg); m <- sf::st_read(p[["mtbs"]], quiet = TRUE); m <- m[m$incid_type %in% "Wildfire" & !duplicated(m$event_id), ]
  m$start <- mtbs_start_date(m, cfg$crossing_fires$date_gap_days)
  m <- sf::st_transform(sf::st_make_valid(sf::st_transform(m, 5070)), terra::crs(z$grid))
  k <- terra::cells(z$grid, terra::vect(m)); k <- k[!is.na(z$zone[k[, 2]]), ]
  if (anyNA(m$start[k[, 1]])) stop("A fire in the desert has no start date in the MTBS table")
  b <- data.table(cell = z$cell[k[, 2]], zone = z$zone[k[, 2]], fire_year = fire_year(m$start[k[, 1]]), season = as.character(season_of(m$start[k[, 1]])))
  b <- b[, .(acres = .N * z$acres), keyby = .(cell, zone, fire_year, season)]
  if (!file.exists(p[["fpa_fod"]])) return(b[, `:=`(starts = NA_integer_, starts_large = NA_integer_)][])
  d <- sf::st_drop_geometry(sf::st_read(p[["fpa_fod"]], quiet = TRUE)); names(d) <- toupper(names(d)); d <- d[!is.na(d$LONGITUDE) & !is.na(d$LATITUDE), ]
  i <- terra::cellFromXY(z$grid, sf::sf_project("EPSG:4326", terra::crs(z$grid), as.matrix(d[c("LONGITUDE", "LATITUDE")])))
  day <- as.Date(sprintf("%d-01-01", as.integer(d$FIRE_YEAR))) + as.integer(d$DISCOVERY_DOY) - 1
  s <- data.table(cell = z$cell[i], zone = z$zone[i], fire_year = fire_year(day), season = as.character(season_of(day)), large = as.numeric(d$FIRE_SIZE) >= cfg$fire_climate$small_fire_ac)
  s <- s[!is.na(zone), .(starts = .N, starts_large = sum(large, na.rm = TRUE)), keyby = .(cell, zone, fire_year, season)]
  a <- merge(b, s, all = TRUE); for (n in c("acres", "starts", "starts_large")) set(a, which(is.na(a[[n]])), n, 0)
  a[]
}

# Leftover fuel: last calendar year's production, for the cells of the desert
build_leftover <- function(cells, cfg = load_config()) {
  f <- list.files(data_path("rap_4km", cfg = cfg), "^rap_production_4km_[0-9]{4}\\.tif$", full.names = TRUE)
  y <- as.integer(sub(".*_([0-9]{4})\\.tif$", "\\1", f)) + 1L; p <- geo_prism_grid(cfg); k <- y >= cfg$curing_fire$years[[1]] - 1
  rbindlist(lapply(which(k), function(i) {
    r <- terra::rast(f[i]); v <- terra::values(r); id <- terra::cellFromXY(p, terra::xyFromCell(r, seq_len(nrow(v))))
    x <- data.table(cell = id, fire_year = y[i], leftover = round(v[, "AFG"] + v[, "PFG"], 1)); x[v[, "valid_frac"] < 0.5, leftover := NA]
    x[cell %in% cells]
  }))
}

build_curing_fire <- function(cfg = load_config()) {
  p <- landscape_inputs(cfg); rap <- list.files(data_path("rap_4km", cfg = cfg), "^rap_production_4km_[0-9]{4}\\.tif$", full.names = TRUE)
  miss <- c(names(which(!file.exists(p[c("mtbs", "elevation", "study_area")]))), if (!length(rap)) "rap_4km", if (!length(Sys.glob(curing_file("curing_4km_*.csv", cfg = cfg)))) "curing")
  if (length(miss)) stop("Missing: ", paste(miss, collapse = ", "), " (see the header of R/build_curing_fire.R)")
  dir.create(curing_fire_file(cfg = cfg), recursive = TRUE, showWarnings = FALSE)
  f <- curing_fire_file(c("land.csv", "fires.csv", "fuel.csv"), cfg = cfg); p <- p[file.exists(p)]
  code <- here::here(c("R/build_curing_fire.R", "config.yml", "seasons.yml")); old <- function(out, from) !all(file.exists(out)) || min(file.mtime(out)) < max(file.mtime(from))
  if (old(f[1:2], c(p, code))) {
    build_fire_landscape(cfg); z <- desert_cells(cfg)
    save_csv(data.table(cell = z$cell, zone = z$zone)[!is.na(zone), .(acres = round(.N * z$acres, 1)), keyby = .(cell, zone)], f[1])
    x <- build_cell_fires(z, cfg); save_csv(x[, acres := round(acres, 1)], f[2])
  }
  if (old(f[3], c(rap, f[1], code))) save_csv(build_leftover(unique(fread(f[1])$cell), cfg), f[3])
  invisible(TRUE)
}

# ---- Analysis ------------------------------------------------------------------------------------------------

# Everything by cell and fire year. Days later than usual = half-dried date minus the cell's own median, as on page 06.
#   usable    the cell's own date can be used: enough dated pixels, and not burned before the monsoon
#   near      days later than usual around the cell: the median of usable cells within window_cells of it, itself included.
#             Missing where fewer than 3 cells have one, which mostly means too little spring growth
#   grew      spring growth around the cell, as a multiple of each cell's own median: the median of cells within window_cells
#             that had not burned before the monsoon
curing_fire_cells <- function(cfg = load_config()) {
  s <- cfg$curing_fire; c4 <- as.data.table(read_curing_4km(cfg = cfg)); land <- fread(curing_fire_file("land.csv", cfg = cfg))
  fires <- fread(curing_fire_file("fires.csv", cfg = cfg)); fuel <- fread(curing_fire_file("fuel.csv", cfg = cfg))
  desert <- land[, .(desert = sum(acres)), by = cell]
  d <- merge(c4, desert, by = "cell"); d[, natural := desert * (1 - excluded)]
  d <- d[pixels * (1 - excluded) >= 0.1 * max(pixels)]             # the cells of page 06
  early <- fires[season != "monsoon", .(before = sum(acres)), by = .(cell, fire_year)]
  d <- merge(d, early, by = c("cell", "fire_year"), all.x = TRUE); d[is.na(before), before := 0]
  d[, `:=`(has = dated >= cfg$curing$min_share, burned = before > s$burned_max * desert)]
  d[, `:=`(years = sum(has), usual = stats::median(half_day[has])), by = cell]
  d[, shift := fifelse(has & years >= 5, half_day - usual, NA_real_)][, usable := !is.na(shift) & !burned]
  d[, rel := { m <- stats::median(amount[!burned], na.rm = TRUE); if (is.finite(m) && m > 0) amount / m else rep(NA_real_, .N) }, by = cell]
  g <- geo_prism_grid(cfg); w <- 2 * s$window_cells + 1
  around <- function(cell, x, use) { use <- use & !is.na(x); v <- rep(NA_real_, terra::ncell(g)); v[cell[use]] <- x[use]; r <- terra::setValues(g, v)
    m <- terra::values(terra::focal(r, w, stats::median, na.rm = TRUE), mat = FALSE); n <- terra::values(terra::focal(!is.na(r), w, "sum", na.rm = TRUE), mat = FALSE)
    fifelse(n[cell] >= 3, m[cell], NA_real_) }
  d[, `:=`(near = around(cell, shift, usable), grew = around(cell, rel, !burned)), by = fire_year]
  d <- merge(d, fuel, by = c("cell", "fire_year"), all.x = TRUE)
  d[, typical := stats::median(leftover[fire_year %in% s$years[[1]]:s$years[[2]]], na.rm = TRUE), by = cell]
  d[]
}

# Classes of a place in a year
drying_classes <- c("Dried early", "Usual date", "Dried late", "Too little growth to date")
amount_classes <- c("Less than usual", "Usual", "More than usual")

# Every cell, zone and year of the comparison, with its fires (fire_climate's seasons), the kind of place it is (zone, and how
# much grass and forb it usually grows), and its classes: drying, left (leftover fuel) and grown (spring growth)
curing_fire_places <- function(d, land, fires, cfg = load_config()) {
  s <- cfg$curing_fire; lim <- c(-Inf, unlist(s$leftover_ratio), Inf); fod <- !anyNA(fires$starts)
  typ <- unique(d[!is.na(typical), .(cell, typical)]); typ[, fuel_kind := cut(rank(typical) / .N, c(0, 1/3, 2/3, 1), c("low", "middle", "high"))]
  f <- fires[season %in% unlist(cfg$fire_climate$fire_seasons), .(acres = sum(acres), starts = sum(starts_large)), by = .(cell, zone, fire_year)]
  P <- merge(d[fire_year %in% s$years[[1]]:s$years[[2]], .(cell, fire_year, near, grew, leftover, typical)], land[, .(cell, zone, land = acres)], by = "cell", allow.cartesian = TRUE)
  P <- merge(merge(P, typ[, .(cell, fuel_kind)], by = "cell"), f, by = c("cell", "zone", "fire_year"), all.x = TRUE)
  P[is.na(acres), acres := 0]; if (fod) P[is.na(starts), starts := 0]
  P[, kind := paste(zone, fuel_kind)]
  dl <- drying_classes; P[, drying := factor(fifelse(is.na(near), dl[4], fifelse(near <= -s$late_days, dl[1], fifelse(near >= s$late_days, dl[3], dl[2]))), dl)]
  P[, `:=`(left = cut(leftover / pmax(typical, 1), lim, amount_classes), grown = cut(grew, lim, amount_classes))]
  P[]
}

# The leftover fuel that enough_share of the burned acres had at least
enough_fuel <- function(P, cfg = load_config()) {
  b <- P[acres > 0 & !is.na(leftover)][order(leftover)]; b$leftover[which(cumsum(b$acres) >= (1 - cfg$curing_fire$enough_share) * sum(b$acres))[1]]
}

# Fuel-rich years over the whole desert: in the top third for spring growth (green) or for the share of land with enough
# leftover fuel (widespread). class: big, middle or quiet fire year, as on page 05.
fuel_years <- function(d, land, fires, P = curing_fire_places(d, land, fires, cfg), cfg = load_config()) {
  yy <- cfg$curing_fire$years[[1]]:cfg$curing_fire$years[[2]]; top <- function(x) rank(-x, ties.method = "min") <= ceiling(length(yy) / 3)
  a <- curing_fire_years(d, land)[zone == "all" & fire_year %in% yy]; e <- enough_fuel(P, cfg)
  w <- P[!is.na(leftover), .(wide = sum(land * (leftover >= e)) / sum(land)), keyby = fire_year]
  k <- classify_years(as.data.frame(fires[acres > 0]), cfg$fire_climate); k <- k[k$zone == "all", ]
  a[, `:=`(wide = w$wide[match(fire_year, w$fire_year)], class = k$class[match(fire_year, k$fire_year)])][, `:=`(green = top(growth), widespread = top(wide))]
  a[]
}

# One row per zone and fire year: growth, days later than usual (same places), share of natural land with growth still not
# half dried on May 1, leftover fuel
curing_fire_years <- function(d, land, share = 0.1) {
  wq <- function(x, w) { k <- !is.na(x) & w > 0; if (!any(k)) return(NA_real_); x <- x[k]; w <- w[k]; o <- order(x); x[o][which(cumsum(w[o]) >= sum(w) / 2)[1]] }
  a <- rbind(land, land[, .(zone = "all", acres = sum(acres)), by = cell])
  x <- merge(d, a, by = "cell", allow.cartesian = TRUE)[, w := acres * (1 - excluded)]
  x[, { u <- usable & !is.na(shift); ok <- !is.na(leftover)
    .(growth = stats::weighted.mean(amount, w, na.rm = TRUE), shift = if (sum(w[u]) >= share * sum(w)) wq(shift[u], w[u]) else NA_real_,
      green_may = sum(w * growth / pixels * (1 - by_0501)) / sum(w), leftover = if (any(ok)) sum(leftover[ok] * w[ok]) / sum(w[ok]) else NA_real_, dated = sum(w[u]) / sum(w)) }, keyby = .(zone, fire_year)]
}

# Rank correlation of every column of Y (fire outcomes) with every column of X over the years both have, trends taken out, as
# rank_cor() does. p: chance for one test. p_all: chance of a correlation this large anywhere in the table. Whole years are
# shuffled, the same way for every pair.
rank_cor_table <- function(X, Y, years, shuffles = 2000) {
  n <- length(years); perm <- rbind(seq_len(n), t(replicate(shuffles, sample(n))))
  res <- expand.grid(x = colnames(X), y = colnames(Y), stringsAsFactors = FALSE)
  M <- vapply(seq_len(nrow(res)), function(i) {
    x <- X[, res$x[i]]; y <- Y[, res$y[i]]; ok <- !is.na(x) & !is.na(y)
    if (sum(ok) < 10 || length(unique(y[ok])) < 3) return(rep(NA_real_, shuffles + 1))
    Q <- qr.Q(qr(cbind(1, years[ok]))); ex <- rank(x[ok]); ex <- ex - drop(Q %*% crossprod(Q, ex)); o <- which(ok)
    # a shuffled year can bring a missing value: it is skipped, with the year it landed on
    R <- t(apply(perm[, o, drop = FALSE], 1, function(j) rank(y[j], na.last = "keep"))); R[is.na(R)] <- mean(R, na.rm = TRUE)
    E <- R - (R %*% Q) %*% t(Q); drop(E %*% ex) / sqrt(rowSums(E^2) * sum(ex^2))
  }, numeric(shuffles + 1))
  most <- apply(abs(M), 1, max, na.rm = TRUE); a <- abs(M[1, ])
  res$r <- M[1, ]; res$p <- vapply(seq_along(a), function(j) if (is.na(a[j])) NA else mean(abs(M[, j]) >= a[j] - 1e-9, na.rm = TRUE), 0)
  res$p_all <- vapply(a, function(v) if (is.na(v)) NA else mean(most >= v - 1e-9), 0); res$n <- vapply(seq_len(nrow(res)), function(i) sum(!is.na(X[, res$x[i]]) & !is.na(Y[, res$y[i]])), 0)
  res
}

# Fire in each class of cell-years against what is usual for that kind of place. d: kind, class, fire_year, land (acres) and
# fire (acres burned or starts). ratio 2 = twice the fire expected from the land's kind alone. The range comes from
# resampling whole years, because one fire year brings many cells at once.
fire_ratio <- function(d, bootstrap = 500) {
  d <- as.data.table(d)[, .(land = sum(land), fire = sum(fire)), by = .(kind, class, fire_year)]
  yy <- sort(unique(d$fire_year)); cl <- sort(unique(d$class)); kd <- unique(d$kind)
  arr <- function(v) { a <- array(0, c(length(kd), length(cl), length(yy))); a[cbind(match(d$kind, kd), match(d$class, cl), match(d$fire_year, yy))] <- d[[v]]; matrix(a, ncol = length(yy)) }
  L <- arr("land"); F <- arr("fire"); K <- rep(seq_along(kd), length(cl)); C <- rep(seq_along(cl), each = length(kd))
  one <- function(w) { l <- drop(L %*% w); f <- drop(F %*% w); rate <- rowsum(f, K) / pmax(rowsum(l, K), 1e-9); e <- l * rate[K]; drop(rowsum(f, C) / rowsum(e, C)) }
  b <- vapply(seq_len(bootstrap), function(i) one(tabulate(sample.int(length(yy), replace = TRUE), length(yy))), numeric(length(cl)))
  ci <- apply(matrix(b, length(cl)), 1, function(v) if (mean(is.finite(v)) < 0.9) c(NA, NA) else stats::quantile(v, c(0.05, 0.95), na.rm = TRUE))
  tot <- d[, .(land = sum(land), fire = sum(fire), years = uniqueN(fire_year[fire > 0])), keyby = class]
  data.frame(class = cl, ratio = one(rep(1, length(yy))), lo = ci[1, ], hi = ci[2, ], land_share = tot$land / sum(tot$land), fire_share = tot$fire / sum(tot$fire), fire = tot$fire, years_with_fire = tot$years)
}
