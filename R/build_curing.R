# When spring growth dried out ("cured") at every 250 m pixel of the study area, each fire year from 2001, from the
# MODIS NDVI already on disk (R/download_modis_ndvi.R). An input for the climate and fire analyses, not a fuel model.
#
# Method. The rules are those of NASA's yearly land surface phenology product (MCD12Q2 v6.1 user guide,
# https://lpdaac.usgs.gov/documents/1417/MCD12Q2_User_Guide_V61.pdf): smooth each pixel's greenness, find the peak, and date
# the fall by how much of the peak-to-dry difference is left. Mid-greendown is 50% left, dormancy 15% left. That
# product needs a rise of 0.1 in EVI2 and has no fixed spring season, so it leaves most of the desert blank; here the bar is
# set from each pixel's own noise, and the search is limited to the spring growing season.
#   1. Observations: cloudy and snowy values dropped, marginal ones at half weight, each on the day it was seen (doy band).
#   2. Smoothing: weighted Whittaker smoother (Eilers 2003, doi:10.1021/ac034173t) on a 5-day grid. Sudden dips below the
#      curve (missed cloud) then get a low weight and the curve is fitted once more.
#   3. Peak: the most prominent high between peak_from and peak_to (config): the one with the largest rise since the cool
#      season began AND fall before the monsoon. So greenness left over from the monsoon is not taken for spring growth.
#   4. Dry level: the pixel's usual foresummer low (median over dry_years), or this year's own low if that is lower.
#   5. Half cured: greenness has fallen halfway from the peak to the dry level. Cured: 15% is left.
#      The usual dry level matters: against each year's own low, every year would be "cured" by July 1, however green.
# NDVI sees all plants, not only grass: shrubs greening and drying count too. analyses/06 compares with the USGS grass maps.
#
# Every pixel and year gets a status; days are given only for status 1:
#   1 half cured before the monsoon      2 too little spring growth to date      3 spring growth, not half cured by the
#   monsoon      4 too few clear views around the peak and the fall      5 farmland, town or water
#
# Files, in datasets: curing (processed). Days count from January 1 of the fire year (1 = January 1; negative = the year before):
#   dates/curing_<fire year>.tif    250 m, MODIS grid, Int16: status, peak_day, half_day, cured_day, amount (peak minus dry
#                                   level), peak_ndvi, low_ndvi (lowest from peak to monsoon), noise (these 4 are NDVI x 10000)
#   dry_level.tif                   usual foresummer low, NDVI x 10000;   lows/low_<fire year>.tif   the yearly lows behind it
#   domain.tif                      1 = observed in at least one year: the same pixels are counted every year
#   curing_4km_<fire year>.csv      one row per PRISM cell (`cell` as in geo_4km.csv): columns in curing_to_4km()
#   examples.csv                    observations and curves of a few pixels, for the lab book page
#   check_usgs.csv                  comparison with the USGS weekly maps (check step; needs rcmap_eag_4km)
#
# Headless: Rscript R/run_curing.R (see that file). Settings: config.yml curing. Heavy step: ThinkStation.

source(here::here("R/geo_common.R"))
source(here::here("R/seasons.R"))

curing_file <- function(..., cfg = load_config()) data_path("curing", ..., cfg = cfg)
curing_log <- function(...) geo_log("curing", ...)
curing_bands <- c("status", "peak_day", "half_day", "cured_day", "amount", "peak_ndvi", "low_ndvi", "noise")
curing_status <- c("Half cured before the monsoon", "Too little spring growth to date", "Not half cured by the monsoon",
                   "Too few clear views", "Farmland, town or water")

# Dates of one fire year. Seasons come from seasons.yml: the cool season's start and the monsoon's.
curing_window <- function(year, s = load_config()$curing) {
  w <- season_windows((year - 1):year)
  cool <- w$start[w$season == "cool" & w$season_year == year]; monsoon <- w$start[w$season == "monsoon" & w$season_year == year]
  fore <- w$start[w$season == "foresummer" & w$season_year == year]
  md <- function(x) { y <- year - (x >= format(cool, "%m-%d")); as.Date(paste0(y, "-", x)) }
  jan1 <- as.Date(paste0(year, "-01-01")); d <- function(x) as.integer(x - jan1) + 1L
  list(year = year, jan1 = jan1, start = d(cool), fore = d(fore), end = d(monsoon) - 1L, peak = c(d(md(s$peak_from)), d(md(s$peak_to))),
       nodes = seq(d(cool) - s$margin_days, d(monsoon) + s$margin_days + s$node_days, by = s$node_days))
}

# Composites on disk that can hold an observation inside the fitted period
curing_composites <- function(w, cfg = load_config()) {
  f <- list.files(data_path("modis_ndvi", cfg = cfg), "^modis_ndvi_[0-9]{4}_[0-9]{3}_(terra|aqua)\\.tif$", recursive = TRUE, full.names = TRUE)
  m <- regmatches(basename(f), regexec("_([0-9]{4})_([0-9]{3})_(terra|aqua)", basename(f)))
  x <- data.frame(path = f, sensor = vapply(m, `[`, "", 4), start_doy = as.integer(vapply(m, `[`, "", 3)))
  first <- as.Date(paste0(vapply(m, `[`, "", 2), "-01-01")) + x$start_doy - 1
  x$start <- as.integer(first - w$jan1) + 1L
  x$year_days <- ifelse(as.integer(format(first, "%Y")) %% 4 == 0, 366L, 365L)
  x <- x[x$start + 15 >= min(w$nodes) & x$start <= max(w$nodes) - 1, ]
  x[order(x$start), ]
}

# Fire years with composites from the cool season's start to the monsoon. The first one is 2001: MODIS began in February 2000.
curing_years <- function(cfg = load_config()) {
  s <- cfg$curing; last <- s$fire_years[[2]] %||% as.integer(format(Sys.Date(), "%Y"))
  Filter(function(y) { w <- curing_window(y, s); x <- curing_composites(w, cfg); nrow(x) > 0 && min(x$start) <= w$start && max(x$start) + 15 >= w$end },
         s$fire_years[[1]]:last)
}

# ---- Curves -------------------------------------------------------------------------------------------------

# Weighted Whittaker smoother for many pixels at once. day, z, wt = pixels x observations; the curve is linear between nodes,
# so each value counts on its own day. Returns pixels x nodes.
whittaker <- function(day, z, wt, nodes, lambda) {
  n <- nrow(z); m <- length(nodes); h <- nodes[2] - nodes[1]
  a <- b <- y <- matrix(0, n, m)
  for (j in seq_len(ncol(z))) {
    p <- (day[, j] - nodes[1]) / h
    i <- which(wt[, j] > 0 & p >= 0 & p < m - 1)
    if (!length(i)) next
    k <- floor(p[i]) + 1; f <- p[i] - k + 1; w <- wt[i, j]; v <- w * z[i, j]
    k0 <- i + (k - 1) * n; k1 <- k0 + n
    a[k0] <- a[k0] + w * (1 - f)^2; a[k1] <- a[k1] + w * f^2; b[k0] <- b[k0] + w * f * (1 - f)
    y[k0] <- y[k0] + v * (1 - f); y[k1] <- y[k1] + v * f
  }
  # penalty on second differences (its three diagonals), then an LDL' solve along the nodes
  D <- crossprod(diff(diag(m), differences = 2)) * lambda
  p0 <- diag(D) + 1e-9; p1 <- c(D[cbind(1:(m - 1), 2:m)], 0); p2 <- c(D[cbind(1:(m - 2), 3:m)], 0, 0)
  d <- cc <- e <- x <- matrix(0, n, m)
  for (i in seq_len(m)) {
    di <- a[, i] + p0[i]; ci <- b[, i] + p1[i]; xi <- y[, i]
    if (i > 1) { di <- di - d[, i - 1] * cc[, i - 1]^2; ci <- ci - d[, i - 1] * cc[, i - 1] * e[, i - 1]; xi <- xi - cc[, i - 1] * x[, i - 1] }
    if (i > 2) { di <- di - d[, i - 2] * e[, i - 2]^2; xi <- xi - e[, i - 2] * x[, i - 2] }
    d[, i] <- di; cc[, i] <- ci / di; e[, i] <- p2[i] / di; x[, i] <- xi
  }
  x <- x / d
  for (i in (m - 1):1) x[, i] <- x[, i] - cc[, i] * x[, i + 1] - (if (i < m - 1) e[, i] * x[, i + 2] else 0)
  x
}

# Value of each pixel's curve on the days of its observations
curve_at <- function(S, day, nodes) {
  n <- nrow(S); p <- pmin(pmax((day - nodes[1]) / (nodes[2] - nodes[1]), 0), length(nodes) - 1 - 1e-6)
  k <- floor(p); f <- p - k; i <- as.vector(row(day)) + as.vector(k) * n
  matrix(S[i] * (1 - as.vector(f)) + S[i + n] * as.vector(f), n)
}

# Smoothed curves and the noise around them. Dips far below the first curve are missed cloud: low weight, second fit.
fit_curves <- function(day, z, wt, nodes, s) {
  z[wt == 0] <- 0; day[wt == 0] <- nodes[1]
  S <- whittaker(day, z, wt, nodes, s$lambda)
  r <- z - curve_at(S, day, nodes)
  noise <- function(r, wt) sqrt(rowSums(wt * r^2) / pmax(rowSums(wt), 1e-9))
  sd1 <- noise(r, wt)
  dip <- wt > 0 & r < -pmax(2 * sd1, 0.01)
  wt2 <- wt; wt2[dip] <- wt[dip] * 0.1
  i <- which(rowSums(dip) > 0)
  if (length(i)) S[i, ] <- whittaker(day[i, , drop = FALSE], z[i, , drop = FALSE], wt2[i, , drop = FALSE], nodes, s$lambda)
  list(S = S, noise = noise(z - curve_at(S, day, nodes), wt2), views = rowSums(wt > 0))
}

row_cummin <- function(X) { for (j in seq_len(ncol(X))[-1]) X[, j] <- pmin(X[, j], X[, j - 1]); X }
rev_cols <- function(X) X[, ncol(X):1, drop = FALSE]
row_min <- function(X) do.call(pmin, lapply(seq_len(ncol(X)), function(j) X[, j]))
row_max_at <- function(X) max.col(X, ties.method = "first")

# Peak, half-cured and cured days from smoothed curves. dry = usual foresummer low (NA: use this year's own low).
curing_dates <- function(fit, day, wt, w, dry, s) {
  k <- which(w$nodes >= w$start & w$nodes <= w$end); x <- w$nodes[k]; S <- fit$S[, k, drop = FALSE]; n <- nrow(S); m <- length(k)
  rise <- S - row_cummin(S)
  after <- rev_cols(row_cummin(rev_cols(S)))                      # lowest from each day to the monsoon
  dry <- ifelse(is.na(dry), after[, m], dry); need <- pmax(s$min_amount, s$min_noise * fit$noise)
  can <- x >= w$peak[1] & x <= w$peak[2]
  pick <- function(fall) { P <- pmin(rise, fall); P[, !can] <- -1; i <- row_max_at(P); list(i = i, p = P[cbind(seq_len(n), i)]) }
  # first the most prominent peak followed by a fall this spring; if none is large enough, one that stands out from the usual dry level
  one <- pick(S - after); two <- pick(S - pmin(after, dry)); own <- one$p >= need
  i <- ifelse(own, one$i, two$i); prom <- ifelse(own, one$p, two$p); r <- seq_len(n)
  peak <- S[cbind(r, i)]; low <- after[cbind(r, i)]; base <- pmin(low, dry); amount <- peak - base
  # last day above a level between the peak and the low that follows it, as in MCD12Q2
  L <- S; L[outer(i, seq_len(m), ">")] <- Inf; at_low <- row_max_at(-L)
  crossing <- function(left) {
    level <- base + left * amount
    A <- S > level; A[outer(i, seq_len(m), ">") | outer(at_low, seq_len(m), "<=")] <- FALSE; A[cbind(r, i)] <- TRUE
    j <- max.col(A * 1, ties.method = "last"); j2 <- pmin(j + 1L, m); v0 <- S[cbind(r, j)]; v1 <- S[cbind(r, j2)]
    out <- x[j] + (v0 - level) / (v0 - v1) * s$node_days
    out[low > level | j == m] <- NA
    out
  }
  half <- crossing(0.5); cured <- crossing(s$cured_left)
  # longest time without a clear view from the peak to the half-cured day (or the monsoon)
  from <- x[i] - 8; to <- ifelse(is.na(half), w$end, half) + 8
  last <- rep(min(w$nodes), n); gap <- numeric(n)
  for (j in seq_len(ncol(day))) {
    ok <- wt[, j] > 0; d <- ifelse(ok, day[, j], last); g <- ifelse(d > from & last < to, d - last, 0)
    gap <- pmax(gap, g); last <- pmax(last, d)
  }
  gap <- pmax(gap, ifelse(last < to, w$end - last, 0))
  status <- ifelse(gap > s$max_gap_days | fit$views < 10, 4L, ifelse(prom < need, 2L, ifelse(is.na(half), 3L, 1L)))
  no <- status != 1L
  half[no] <- NA; cured[no] <- NA; pk <- as.numeric(x[i]); pk[!status %in% c(1L, 3L)] <- NA
  amount[status == 4L] <- NA; peak[status == 4L] <- NA; low[status == 4L] <- NA; fit$noise[status == 4L] <- NA      # nothing to go on
  cbind(status = status, peak_day = pk, half_day = half, cured_day = cured, amount = amount * 1e4, peak_ndvi = peak * 1e4, low_ndvi = low * 1e4, noise = fit$noise * 1e4)
}

# ---- One fire year ---------------------------------------------------------------------------------------------

# Observations of one block of rows, only pixels inside the domain: day (from January 1), NDVI and weight, pixels x composites
read_block <- function(r, x, row, nrows, good) {
  v <- lapply(r, terra::values, row = row, nrows = nrows, mat = TRUE)
  inside <- which(Reduce(`|`, lapply(v, function(m) !is.na(m[, 3]))))
  get <- function(b) matrix(vapply(v, function(m) m[inside, b], numeric(length(inside))), length(inside))
  z <- get(1); q <- get(2); doy <- get(3)
  late <- sweep(doy, 2, x$start_doy); late <- late + rep(x$year_days, each = length(inside)) * (late < 0)    # late December composites run into January
  day <- sweep(late, 2, x$start, "+")
  wt <- (q == 0) + 0.5 * (q == 1); wt[!q %in% good] <- 0
  wt[is.na(wt) | is.na(z) | is.na(late) | late > 16 | z < -2000 | z > 10000] <- 0
  z[is.na(z)] <- 0; day[is.na(day)] <- 0
  list(cells = inside + (row - 1) * terra::ncol(r[[1]]), z = z / 1e4, day = day, wt = wt)
}

# step "low": the foresummer low of the year. step "dates": the curing dates. rows = c(first, number), for tests.
run_curing_year <- function(year, step = c("low", "dates"), rows = NULL, out_dir = curing_file(cfg = cfg), cfg = load_config()) {
  step <- match.arg(step); s <- cfg$curing; w <- curing_window(year, s); t0 <- Sys.time()
  terra::terraOptions(progress = 0, memmax = 1); terra::gdalCache(s$gdal_cache_mb)
  x <- curing_composites(w, cfg); r <- lapply(x$path, terra::rast); g <- terra::rast(r[[1]], nlyrs = 1)
  rows <- rows %||% c(1, terra::nrow(g)); starts <- seq(rows[1], sum(rows) - 1, by = s$block_rows)
  if (step == "dates") {
    dry <- terra::rast(file.path(out_dir, "dry_level.tif")); ex <- terra::rast(file.path(out_dir, "exclude.tif"))
    out <- matrix(NA_real_, terra::ncell(g), length(curing_bands), dimnames = list(NULL, curing_bands))
  } else out <- matrix(NA_real_, terra::ncell(g), 2, dimnames = list(NULL, c("low", "seen")))
  for (a in starts) {
    nr <- min(s$block_rows, sum(rows) - a)
    b <- read_block(r, x, a, nr, unlist(cfg$modis$good_reliability))
    if (!length(b$cells)) next
    fit <- fit_curves(b$day, b$z, b$wt, w$nodes, s)
    if (step == "low") {
      v <- row_min(fit$S[, w$nodes >= w$fore & w$nodes <= w$end, drop = FALSE]); v[fit$views < 10] <- NA
      v[v < -0.2 | v > 1] <- NA                                    # not a possible NDVI: almost no clear views that foresummer, so the curve ran off
      out[b$cells, ] <- cbind(v * 1e4, 1)
    } else {
      here <- b$cells - (a - 1) * terra::ncol(g)
      d <- terra::values(dry, row = a, nrows = nr, mat = FALSE)[here] / 1e4; e <- terra::values(ex, row = a, nrows = nr, mat = FALSE)[here]
      v <- curing_dates(fit, b$day, b$wt, w, d, s)
      drop <- e %in% 1; v[drop, ] <- NA; v[drop, "status"] <- 5
      out[b$cells, ] <- v
    }
    rm(b, fit, v); gc(verbose = FALSE)
  }
  if (step == "dates") {                                          # inside the domain, but not one observation this year (open water, mostly)
    none <- which(terra::values(terra::rast(file.path(out_dir, "domain.tif")), mat = FALSE) %in% 1 & is.na(out[, "status"]))
    out[none, "status"] <- ifelse(terra::values(ex, mat = FALSE)[none] %in% 1, 5, 4)
  }
  o <- terra::rast(g, nlyrs = ncol(out)); names(o) <- colnames(out); terra::values(o) <- round(out)
  f <- file.path(out_dir, if (step == "low") "lows" else "dates", paste0(if (step == "low") "low_" else "curing_", year, ".tif"))
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE); part <- sub("\\.tif$", ".part.tif", f)
  terra::writeRaster(o, part, overwrite = TRUE, datatype = "INT2S", NAflag = -32768, names = names(o), gdal = geo_tif("PREDICTOR=2"))
  if (step == "dates") curing_to_4km(out, year, out_dir, cfg)
  file.rename(part, f)                                            # last, so a finished map means its table is there too
  curing_log(sprintf("%d %s: %d composites, %.1f min", year, step, nrow(x), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  f
}

# Usual foresummer low, and the farmland, town and water screen on the MODIS grid
build_dry_level <- function(years, out_dir, cfg = load_config()) {
  s <- cfg$curing; ref <- intersect(years, s$dry_years[[1]]:s$dry_years[[2]])
  if (length(ref) < s$min_dry_years) stop("The usual dry level needs at least ", s$min_dry_years, " of the years ", paste(unlist(s$dry_years), collapse = "-"))
  lows <- file.path(out_dir, "lows", paste0("low_", c(ref, setdiff(years, ref)), ".tif"))
  r <- do.call(c, lapply(lows[seq_along(ref)], terra::rast, lyrs = 1))
  f <- file.path(out_dir, "dry_level.tif"); m <- terra::values(r)
  seen <- which(rowSums(!is.na(m)) >= s$min_dry_years); med <- rep(NA_real_, nrow(m))
  med[seen] <- apply(m[seen, , drop = FALSE], 1, stats::median, na.rm = TRUE)
  o <- terra::rast(r, nlyrs = 1); terra::values(o) <- round(med)
  terra::writeRaster(o, f, overwrite = TRUE, names = "dry_level", datatype = "INT2S", NAflag = -32768, gdal = geo_tif())
  # one footprint for every year: pixels observed in any of them
  seen <- logical(terra::ncell(o)); for (l in lows) seen <- seen | terra::values(terra::rast(l, lyrs = 2), mat = FALSE) %in% 1
  terra::values(o) <- as.integer(seen)
  terra::writeRaster(o, file.path(out_dir, "domain.tif"), overwrite = TRUE, names = "domain", datatype = "INT1U", gdal = geo_tif())
}

build_curing_exclude <- function(template, out_dir, cfg = load_config()) {
  f <- data_path("geo_4km", "nlcd_exclude_240m.tif", cfg = cfg)
  if (!file.exists(f)) stop("Missing the farmland, town and water screen: ", f, "\nIt is made on the ThinkCentre by R/run_geo_layers.R. Copy it from there.", call. = FALSE)
  g <- terra::rast(terra::rast(template), nlyrs = 1); xy <- terra::xyFromCell(g, seq_len(terra::ncell(g)))
  e <- terra::rast(f); v <- integer(nrow(xy))
  for (i in split(seq_len(nrow(xy)), ceiling(seq_len(nrow(xy)) / 1e6))) {
    p <- sf::sf_project(terra::crs(g), terra::crs(e), xy[i, ]); v[i] <- terra::extract(e, p)[, 1] %in% 1
  }
  terra::values(g) <- v
  terra::writeRaster(g, file.path(out_dir, "exclude.tif"), overwrite = TRUE, names = "exclude", datatype = "INT1U", gdal = geo_tif())
}

# PRISM 4 km cell of every pixel (by its centre), kept on disk. Same numbers as geo_4km.csv.
curing_cells <- function(g, out_dir, cfg = load_config()) {
  f <- file.path(out_dir, "prism_cell.tif")
  if (!file.exists(f)) {
    p <- geo_prism_grid(cfg); xy <- terra::xyFromCell(g, seq_len(terra::ncell(g)))
    ll <- sf::sf_project(terra::crs(g), "EPSG:4269", xy)
    o <- terra::rast(g, nlyrs = 1); terra::values(o) <- terra::cellFromXY(p, ll)
    terra::writeRaster(o, f, overwrite = TRUE, names = "cell", datatype = "INT4S", gdal = geo_tif())
  }
  terra::values(terra::rast(f), mat = FALSE)
}

# One row per PRISM cell: pixels (count inside the domain), dated / little / not_cured / unclear / excluded (shares of them),
# medians over the dated pixels (peak_day, half_day with its quartiles, cured_day), amount and low_ndvi (medians over all but
# excluded and unclear pixels), and growth (pixels with spring growth) with by_<mmdd> = share of those half cured by that date.
curing_to_4km <- function(out, year, out_dir, cfg = load_config()) {
  s <- cfg$curing; g <- terra::rast(terra::rast(file.path(out_dir, "exclude.tif")))
  d <- data.table::as.data.table(out); d[, cell := curing_cells(g, out_dir, cfg)]
  d <- d[!is.na(status) & !is.na(cell)]
  jan1 <- as.Date(paste0(year, "-01-01")); by <- unlist(s$report_dates); lim <- as.integer(as.Date(paste0(year, "-", by)) - jan1) + 1L
  med <- function(x, p = 0.5) as.numeric(stats::quantile(x, p, na.rm = TRUE, names = FALSE))
  a <- d[, { ok <- status == 1; g1 <- status %in% c(1, 3); use <- status %in% 1:3
    c(list(pixels = .N, dated = mean(ok), little = mean(status == 2), not_cured = mean(status == 3), unclear = mean(status == 4), excluded = mean(status == 5),
           peak_day = med(peak_day[ok]), half_day = med(half_day[ok]), half_q25 = med(half_day[ok], 0.25), half_q75 = med(half_day[ok], 0.75), cured_day = med(cured_day[ok]),
           amount = med(amount[use]) / 1e4, low_ndvi = med(low_ndvi[use]) / 1e4, growth = sum(g1)),
      stats::setNames(lapply(lim, function(l) sum(half_day[ok] < l) / max(sum(g1), 1)), paste0("by_", sub("-", "", by)))) }, keyby = cell]
  num <- setdiff(names(a), c("cell", "pixels", "growth")); a[, (num) := lapply(.SD, round, 4), .SDcols = num]
  a <- cbind(fire_year = year, a)
  data.table::fwrite(a, file.path(out_dir, paste0("curing_4km_", year, ".csv")))
}

# A few pixels with their observations and curves, for the page: strong, typical and weak spring growth, and one that often stays green
build_curing_examples <- function(years, out_dir, cfg = load_config()) {
  s <- cfg$curing; st <- terra::rast(file.path(out_dir, "dates", paste0("curing_", years, ".tif")))
  set.seed(1); g <- terra::rast(st, nlyrs = 1); ok <- which(terra::values(terra::rast(file.path(out_dir, "exclude.tif")), mat = FALSE) == 0 & !is.na(terra::values(terra::rast(file.path(out_dir, "dry_level.tif")), mat = FALSE)))
  p <- sort(sample(ok, min(3000, length(ok)))); v <- as.matrix(terra::extract(st, p))
  S <- v[, colnames(v) == "status", drop = FALSE]; A <- v[, colnames(v) == "amount", drop = FALSE]
  n1 <- rowSums(S == 1, na.rm = TRUE); am <- apply(A, 1, stats::median, na.rm = TRUE); often <- which(n1 >= 0.6 * length(years))
  near <- function(q) { t <- stats::quantile(am[often], q); often[which.min(abs(am[often] - t))] }
  id <- c("Strong spring growth" = if (length(often)) near(0.95), "Typical" = if (length(often)) near(0.5),
          "Weak spring growth" = which.min(abs(am - stats::median(am, na.rm = TRUE)) + 1e4 * (n1 > 0.4 * length(years) | n1 == 0)),
          "Often still green in July" = which.max(rowSums(S == 3, na.rm = TRUE)))
  cells <- p[id]; ll <- sf::sf_project(terra::crs(g), "EPSG:4326", terra::xyFromCell(g, cells))
  dry <- terra::extract(terra::rast(file.path(out_dir, "dry_level.tif")), cells)[, 1] / 1e4
  out <- lapply(years, function(y) {
    w <- curing_window(y, s); x <- curing_composites(w, cfg)
    q <- lapply(x$path, function(f) as.matrix(terra::extract(terra::rast(f), cells))); get <- function(b) matrix(vapply(q, function(m) m[, b], numeric(length(cells))), length(cells))
    z <- get(1) / 1e4; rel <- get(2); late <- sweep(get(3), 2, x$start_doy); late <- late + rep(x$year_days, each = length(cells)) * (late < 0); day <- sweep(late, 2, x$start, "+")
    wt <- (rel == 0) + 0.5 * (rel == 1); wt[is.na(wt) | is.na(z) | is.na(day)] <- 0; z[wt == 0] <- 0; day[wt == 0] <- 0
    fit <- fit_curves(day, z, wt, w$nodes, s); r <- curing_dates(fit, day, wt, w, dry, s)
    do.call(rbind, lapply(seq_along(cells), function(i) { o <- wt[i, ] > 0
      rbind(data.frame(pixel = names(id)[i], fire_year = y, kind = "seen", day = day[i, o], ndvi = z[i, o]),
            data.frame(pixel = names(id)[i], fire_year = y, kind = "curve", day = w$nodes, ndvi = fit$S[i, ]),
            data.frame(pixel = names(id)[i], fire_year = y, kind = "half", day = r[i, "half_day"], ndvi = NA)) }))
  })
  out <- do.call(rbind, out); out$ndvi <- round(out$ndvi, 4); out$day <- round(out$day, 1)
  i <- match(out$pixel, names(id)); out$lon <- round(ll[i, 1], 2); out$lat <- round(ll[i, 2], 2)
  utils::write.csv(out, file.path(out_dir, "examples.csv"), row.names = FALSE)
}

# ---- Everything --------------------------------------------------------------------------------------------------

# A change in any setting that affects the results redoes everything (settings.txt)
curing_settings <- function(cfg = load_config()) {
  s <- cfg$curing; s <- s[setdiff(names(s), c("workers", "block_rows", "gdal_cache_mb", "fire_years", "check"))]
  v <- load_seasons(); c(paste("seasons", v$version), paste(v$table$key, v$table$start), paste(names(unlist(s)), unlist(s)), paste("good", unlist(cfg$modis$good_reliability)))
}

build_curing <- function(years = NULL, rows = NULL, fresh = FALSE, out_dir = curing_file(cfg = cfg), cfg = load_config()) {
  s <- cfg$curing; all <- curing_years(cfg)
  if (!length(all)) stop("No complete fire year of NDVI in ", data_path("modis_ndvi", cfg = cfg))
  years <- years %||% all; dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  sf <- file.path(out_dir, "settings.txt"); set <- curing_settings(cfg)
  old <- if (file.exists(sf)) readLines(sf) else NULL
  if (fresh || (!is.null(old) && !identical(old, set))) {
    curing_log("Settings changed, or a fresh run was asked for: starting over")
    unlink(file.path(out_dir, c("lows", "dates", "dry_level.tif", "domain.tif", "exclude.tif", "prism_cell.tif")), recursive = TRUE); unlink(Sys.glob(file.path(out_dir, "curing_4km_*.csv")))
  }
  writeLines(set, sf)
  first <- curing_composites(curing_window(all[1], s), cfg)$path[1]
  build_curing_exclude(first, out_dir, cfg); invisible(curing_cells(terra::rast(terra::rast(first), nlyrs = 1), out_dir, cfg))
  cl <- NULL; nw <- min(s$workers, length(years), max(1, parallel::detectCores(logical = FALSE) - 1, na.rm = TRUE)); on.exit(if (!is.null(cl)) parallel::stopCluster(cl))
  if (nw > 1) {
    cl <- parallel::makePSOCKcluster(nw, outfile = "")
    parallel::clusterCall(cl, function(root) { setwd(root); source(file.path(root, "R/build_curing.R")); data.table::setDTthreads(1); NULL }, here::here())
  }
  each <- function(yy, step) {
    if (!length(yy)) return(invisible())
    job <- function(y, step, rows, out_dir, cfg) tryCatch(run_curing_year(y, step, rows, out_dir, cfg), error = function(e) structure(conditionMessage(e), class = "failed"))
    environment(job) <- globalenv()
    r <- if (nw > 1) parallel::parLapplyLB(cl, yy, job, step, rows, out_dir, cfg, chunk.size = 1) else lapply(yy, job, step, rows, out_dir, cfg)
    bad <- vapply(r, inherits, NA, "failed")
    if (any(bad)) stop(sum(bad), " year(s) failed: ", paste(yy[bad], unlist(r[bad]), collapse = "; "), call. = FALSE)
  }
  low <- file.path(out_dir, "lows", paste0("low_", all, ".tif")); new <- all[!file.exists(low)]
  each(new, "low")
  dry_f <- file.path(out_dir, "dry_level.tif")
  if (!file.exists(dry_f) || length(intersect(new, s$dry_years[[1]]:s$dry_years[[2]]))) {
    build_dry_level(all, out_dir, cfg); unlink(file.path(out_dir, "dates", paste0("curing_", all, ".tif")))
  }
  each(years[!file.exists(file.path(out_dir, "dates", paste0("curing_", years, ".tif")))], "dates")
  build_curing_examples(years, out_dir, cfg)
  invisible(years)
}

read_curing_4km <- function(out_dir = curing_file(cfg = cfg), cfg = load_config()) {
  f <- list.files(out_dir, "^curing_4km_[0-9]{4}\\.csv$", full.names = TRUE)
  if (!length(f)) return(NULL)
  as.data.frame(data.table::rbindlist(lapply(f, data.table::fread)))
}

# ---- Check against the USGS weekly maps -----------------------------------------------------------------------------

# USGS day when half of the spring's grass and forb cover had cured: senesced / (green + senesced) in the 4 km files, between
# the middles of the image weeks. Cells already past half in the first week, or never by the monsoon, have no day (when says which).
usgs_half_day <- function(year, cfg = load_config()) {
  s <- cfg$curing; f <- function(k) data_path("rcmap_eag_4km", sprintf("rcmap_%s_4km_%d.tif", k, year), cfg = cfg)
  g <- terra::rast(f("green-herbaceous")); d <- terra::rast(f("senesced-herbaceous"))
  wk <- intersect(names(g), names(d)); day <- 7 * (as.integer(sub("w", "", wk)) - 1) + 4
  k <- day <= curing_window(year, s)$end; wk <- wk[k]; day <- day[k]
  if (length(day) < 4) return(NULL)
  G <- terra::values(g[[wk]]); D <- terra::values(d[[wk]]); total <- G + D; P <- D / total
  use <- which(rowSums(is.na(P)) == 0); P <- P[use, , drop = FALSE]
  j <- max.col((P >= 0.5) * 1, ties.method = "first"); any <- rowSums(P >= 0.5) > 0; r <- seq_along(use); j0 <- pmax(j - 1L, 1L)
  p1 <- P[cbind(r, j)]; p0 <- P[cbind(r, j0)]
  half <- ifelse(any & j > 1, day[j0] + (0.5 - p0) / (p1 - p0) * (day[j] - day[j0]), NA)
  p <- geo_prism_grid(cfg); xy <- terra::xyFromCell(g, use)
  data.frame(fire_year = year, cell = terra::cellFromXY(p, xy), usgs_day = round(half, 1), when = ifelse(!any, "after", ifelse(j == 1, "before", "dated")),
             herb_cover = round(do.call(pmax, as.data.frame(total[use, , drop = FALSE])), 2))
}

build_curing_check <- function(out_dir = curing_file(cfg = cfg), cfg = load_config()) {
  c4 <- read_curing_4km(out_dir, cfg); if (is.null(c4)) stop("No curing dates in ", out_dir)
  f <- list.files(data_path("rcmap_eag_4km", cfg = cfg), "^rcmap_green-herbaceous_4km_[0-9]{4}\\.tif$")
  yy <- intersect(as.integer(sub(".*_([0-9]{4})\\.tif$", "\\1", f)), unique(c4$fire_year))
  if (!length(yy)) { curing_log("No USGS weekly maps on this machine: check skipped"); return(invisible()) }
  u <- do.call(rbind, lapply(yy, usgs_half_day, cfg = cfg))
  m <- terra::rast(data_path("rcmap_eag_4km", "rcmap_mapped_frac_4km.tif", cfg = cfg)); mc <- terra::cellFromXY(geo_prism_grid(cfg), terra::xyFromCell(m, seq_len(terra::ncell(m))))
  u$mapped <- round(terra::values(m, mat = FALSE)[match(u$cell, mc)], 3)
  k <- merge(u, c4[c("fire_year", "cell", "pixels", "dated", "little", "not_cured", "half_day", "amount")], by = c("fire_year", "cell"))
  utils::write.csv(k, file.path(out_dir, "check_usgs.csv"), row.names = FALSE)
  curing_log("USGS comparison: ", nrow(k), " cell-years, ", paste(range(yy), collapse = "-"))
  invisible(k)
}
