# How much grass and forb fuel each year grew and left behind, and how far RAP and RPMS agree about it, from every 30 m
# pixel of the study area. An input for the climate and fire analyses: both products are used as published, and nothing here
# says which one is right. Descriptive only; the comparison with fires is R/build_curing_fire.R.
#
# Definitions (working choices, docs/working_choices.md; settings: config.yml fuel_summary):
#   growth     RAP production of grasses and forbs, annual + perennial (AFG + PFG), lb/acre of new growth in a calendar year
#   usual      the pixel's median growth in normal_years. More or less than usual = above 1.25 or below 0.75 times that
#              (curing_fire: leftover_ratio, the limits of analyses/07)
#   leftover   growth of the calendar year before the fire year, as in R/build_curing_fire.R. What grew, not what still
#              stands: grazing, decay and fires in between are not taken off
#   agreement  do RAP and RPMS put the same years high and low? Rank correlation of the two over the RPMS reference years
#              (rpms: reference_years), and the gap between them with each year as a percent of that product's own average.
#              Amounts are not compared as if they were the same thing: RAP adds up the year's grass and forb growth, RPMS
#              gives the peak of all vegetation, and RPMS units are assumed
# Percentages need an average of at least rpms: min_reference (50 lb/acre). Farmland, towns and water are left out
# (geo_4km/nlcd_exclude_240m.tif), and for the comparison also pixels with 25% or more tree cover (rpms: tree_cover_max).
# RPMS: always the annual layer. Never add up the quarters.
#
# Grid: the RPMS one (EPSG:5070, 30 m). RAP (lon/lat, 30 m) is read at the nearest pixel, so its values are never averaged,
# but the two can be up to about 20 m apart. That is one reason to look at agreement at coarser sizes as well.
#
# Files, in datasets: fuel_summary (processed):
#   usual_30m.tif       usual, usual_annual (median of AFG alone), low_year, high_year (10th and 90th percentile), lb/acre
#   agreement_30m.tif   status (fuel_status below), rank_r (x 100), gap (mean difference, percentage points), rap_mean,
#                       rpms_mean (reference years, lb/acre)
#   growth_4km.csv      cell (as in geo_4km.csv), year, pixels, annual, perennial (mean lb/acre), ge<limit> = share of pixels
#                       with at least that much growth, rated = pixels whose usual growth is at least min_reference, and
#                       more / less = share of those above / below the usual range
#   compare_4km.csv     cell, year, pixels (status 1 and 2), rap, rpms (means), gap, same_side = share of pixels that both
#                       products put on the same side of their own average (50% would be a coin toss)
#   cells_4km.csv       cell, pixels (with RAP data), inside (of these, inside the study area), excluded, and the number of
#                       pixels by status: s1 ... s5
#   r_by_size.csv       how the rank correlation is spread, for pixels and blocks of several sizes inside the study area:
#                       size_m, from (lower end of a 0.05 step), n, agree (how many of them reach agree_r)
#   summary.rds         years, settings, and when it ran
# read_fuel_4km() adds growth, percent of usual, rank, and the leftover fuel of each fire year. fuel_map() gives any year at 30 m.
#
# Run with R/run_fuel_summary.R (ThinkStation). Works in square tiles, all years of a tile at once. Finished tiles are kept.

source(here::here("R/geo_common.R"))
source(here::here("R/download_rpms.R"))      # rpms_cfg(), rpms_file(), rpms_tree_mask_file()

fuel_code <- 1        # raise when a change below alters results
fuel_status <- c("Agree on good and bad years", "No clear agreement", "Too little growth to compare", "Farmland, town, water or trees", "Too few years")
fuel_usual_bands <- c("usual", "usual_annual", "low_year", "high_year")
fuel_agree_bands <- c("status", "rank_r", "gap", "rap_mean", "rpms_mean")

fuel_file <- function(..., cfg = load_config()) data_path("fuel_summary", ..., cfg = cfg)
fuel_log <- function(...) geo_log("fuel_summary", ...)
fuel_settings <- function(cfg = load_config()) {
  s <- cfg$fuel_summary; r <- rpms_cfg(cfg)
  s$normal_years <- seq(s$normal_years[[1]], s$normal_years[[2]]); s$reference_years <- seq(r$reference_years[1], r$reference_years[2])
  s$min_reference <- r$min_reference; s$min_valid_years <- r$min_valid_years; s$limits <- unlist(s$limits); s$block_sizes <- unlist(s$block_sizes)
  s$usual_range <- unlist(cfg$curing_fire$leftover_ratio)
  s
}

# Everything that is read, checked before any work starts
fuel_inputs <- function(cfg = load_config()) {
  s <- fuel_settings(cfg)
  rap <- list.files(data_path("rap", "production", cfg = cfg), "^rap_production_.*_[0-9]{4}\\.tif$", full.names = TRUE)
  years <- as.integer(sub(".*_([0-9]{4})\\.tif$", "\\1", rap))
  rpms <- rpms_file("ppa", s$reference_years, "annual", cfg)
  p <- list(rap = rap, years = years, rpms = rpms, tree = rpms_tree_mask_file(cfg), exclude = data_path("geo_4km", "nlcd_exclude_240m.tif", cfg = cfg),
            area = study_area_file("exploratory", cfg = cfg))
  gone <- c(if (length(setdiff(c(s$normal_years, s$reference_years), years))) paste("RAP production for", paste(setdiff(c(s$normal_years, s$reference_years), years), collapse = ", ")),
            Filter(function(f) !file.exists(f), c(p$rpms, p$tree, p$exclude, p$area)))
  if (length(gone)) stop("Missing:\n  ", paste(gone, collapse = "\n  "), "\nThe ThinkCentre makes these; copy them to the share (docs/workflow.md).", call. = FALSE)
  if (is.unsorted(years) || any(diff(years) != 1)) stop("RAP production has a gap between years: ", paste(years, collapse = " "))
  p
}

# ---- Calculations on a matrix of pixels x years (missing = NA) --------------------------------------------------

# Quantiles of every row, as quantile(type = 7) gives; NA with fewer than min_n values
row_quantile <- function(X, p, min_n = 1) {
  n <- nrow(X); k <- rowSums(!is.na(X)); i <- rep(seq_len(n), ncol(X))
  S <- matrix(X[order(i, as.vector(X), na.last = TRUE, method = "radix")], n, byrow = TRUE)
  out <- vapply(p, function(q) { h <- (pmax(k, 1) - 1) * q + 1; lo <- floor(h); hi <- pmin(lo + 1, pmax(k, 1)); r <- seq_len(n)
    a <- S[cbind(r, lo)]; a + (h - lo) * (S[cbind(r, hi)] - a) }, numeric(n))
  out <- matrix(out, n); out[k < min_n, ] <- NA
  out
}

# Rank correlation of each row of X with the same row of Y, over the years both have. NA when either never changes.
row_rank_r <- function(X, Y) {
  no <- is.na(X) | is.na(Y); ok <- !no; n <- rowSums(ok)
  ranks <- function(M) { M[no] <- NA
    R <- vapply(seq_len(ncol(M)), function(j) { v <- M[, j]; s <- rowSums(M < v, na.rm = TRUE) + (rowSums(M == v, na.rm = TRUE) + 1) / 2; s[is.na(v)] <- 0; s }, numeric(nrow(M)))
    R <- matrix(R, nrow(M)); R <- R - (n + 1) / 2; R[no] <- 0; R }
  a <- ranks(X); b <- ranks(Y); d <- sqrt(rowSums(a^2) * rowSums(b^2))
  ifelse(d > 0, rowSums(a * b) / d, NA_real_)
}

# RAP against RPMS: averages, agreement and gap of every row, and the two products as a percent of their own average
compare_products <- function(rap, rpms, s) {
  no <- is.na(rap) | is.na(rpms); rap[no] <- NA; rpms[no] <- NA; n <- rowSums(!no)
  ma <- rowMeans(rap, na.rm = TRUE); mb <- rowMeans(rpms, na.rm = TRUE)
  few <- n < s$min_valid_years; little <- !few & (ma < s$min_reference | mb < s$min_reference)
  r <- rep(NA_real_, nrow(rap)); i <- which(!few & !little); if (length(i)) r[i] <- row_rank_r(rap[i, , drop = FALSE], rpms[i, , drop = FALSE])
  pa <- 100 * rap / ma; pb <- 100 * rpms / mb; gap <- abs(pa - pb)
  list(status = ifelse(few, 5L, ifelse(little, 3L, ifelse(!is.na(r) & r >= s$agree_r, 1L, 2L))), r = r, gap = gap, same = (pa > 100) == (pb > 100),
       rap = rap, rpms = rpms, rap_mean = ma, rpms_mean = mb)
}

# ---- Reading ----------------------------------------------------------------------------------------------------

# A window of a raster as a matrix pixels x layers
read_window <- function(r, row, nrows, col, ncols) { terra::readStart(r); on.exit(terra::readStop(r)); terra::readValues(r, row, nrows, col, ncols, mat = TRUE) }

# RAP at points: the pixel each falls in. ll = lon/lat. Returns a list of integer matrices, points x years: annual, perennial
rap_at <- function(files, ll) {
  g <- terra::rast(files[1]); col <- terra::colFromX(g, ll[, 1]); row <- terra::rowFromY(g, ll[, 2]); ok <- !is.na(col) & !is.na(row)
  out <- list(annual = matrix(NA_integer_, nrow(ll), length(files)), perennial = matrix(NA_integer_, nrow(ll), length(files)))
  if (!any(ok)) return(out)
  r0 <- min(row[ok]); nr <- max(row[ok]) - r0 + 1; c0 <- min(col[ok]); nc <- max(col[ok]) - c0 + 1
  i <- (row[ok] - r0) * nc + col[ok] - c0 + 1
  for (k in seq_along(files)) {
    r <- terra::rast(files[k])
    if (!identical(names(r), c("AFG", "PFG")) || !isTRUE(terra::compareGeom(r, g, stopOnError = FALSE))) stop(basename(files[k]), " has other bands or another grid than ", basename(files[1]))
    v <- read_window(r, r0, nr, c0, nc)
    out$annual[ok, k] <- as.integer(v[i, 1]); out$perennial[ok, k] <- as.integer(v[i, 2])
  }
  out
}

# ---- Tiles ------------------------------------------------------------------------------------------------------

# Square tiles of the RPMS grid that touch the buffered study area, with the share of each inside the area itself
fuel_tiles <- function(p, cfg = load_config()) {
  s <- fuel_settings(cfg); g <- terra::rast(p$rpms[1]); z <- s$tile_pixels; e <- as.vector(terra::ext(g)); d <- terra::res(g)
  t <- expand.grid(col = seq(1, terra::ncol(g), z), row = seq(1, terra::nrow(g), z))
  t$ncols <- pmin(z, terra::ncol(g) - t$col + 1); t$nrows <- pmin(z, terra::nrow(g) - t$row + 1)
  x0 <- e[1] + (t$col - 1) * d[1]; y1 <- e[4] - (t$row - 1) * d[2]
  box <- sf::st_sfc(lapply(seq_len(nrow(t)), function(i) { x <- x0[i] + c(0, t$ncols[i] * d[1]); y <- y1[i] - c(t$nrows[i] * d[2], 0)
    sf::st_polygon(list(cbind(x[c(1, 2, 2, 1, 1)], y[c(1, 1, 2, 2, 1)]))) }), crs = 5070)
  a <- sf::st_union(study_area_sf("exploratory", cfg = cfg)); near <- lengths(sf::st_intersects(box, sf::st_buffer(a, (cfg$rpms$buffer_km %||% 5) * 1000 + 100))) > 0
  t <- t[near, ]; box <- box[near]; t$inside <- 0
  for (i in which(lengths(sf::st_intersects(box, a)) > 0)) t$inside[i] <- sum(as.numeric(sf::st_area(sf::st_intersection(box[i], a)))) / as.numeric(sf::st_area(box[i]))
  t$name <- sprintf("r%05d_c%05d", t$row, t$col); rownames(t) <- NULL
  t
}

fuel_tile <- function(t, p, out_dir, cfg = load_config()) {
  s <- fuel_settings(cfg); part <- function(x) file.path(out_dir, "parts", paste0(t$name, x))
  terra::terraOptions(progress = 0); terra::gdalCache(256)
  g <- terra::rast(p$rpms[1]); win <- list(t$row, t$nrows, t$col, t$ncols)
  one <- function(f) do.call(read_window, c(list(terra::rast(f)), win))[, 1]
  e <- terra::ext(c(terra::xFromCol(g, t$col) - terra::res(g)[1] / 2, terra::xFromCol(g, t$col + t$ncols - 1) + terra::res(g)[1] / 2,
                    terra::yFromRow(g, t$row + t$nrows - 1) - terra::res(g)[2] / 2, terra::yFromRow(g, t$row) + terra::res(g)[2] / 2))
  h <- terra::rast(e, nrows = t$nrows, ncols = t$ncols, crs = terra::crs(g)); xy <- terra::xyFromCell(h, seq_len(terra::ncell(h)))
  ll <- sf::sf_project("EPSG:5070", "EPSG:4269", xy)               # NAD83 and RAP's WGS84 differ by about 1 m here
  if (anyNA(ll) || any(!is.finite(ll))) stop("Coordinates could not be converted")
  A <- rap_at(p$rap, ll); G <- A$annual + A$perennial
  have <- which(rowSums(!is.na(G)) > 0)
  if (!length(have)) { saveRDS(list(empty = TRUE), part(".rds")); return(invisible()) }
  ll <- ll[have, , drop = FALSE]; xy <- xy[have, , drop = FALSE]; G <- G[have, , drop = FALSE]; A <- lapply(A, function(m) m[have, , drop = FALSE])
  x <- terra::rast(p$exclude); ex <- terra::extract(x, sf::sf_project("EPSG:5070", terra::crs(x), xy))[, 1] %in% 1
  area <- terra::rasterize(terra::vect(study_area_sf("exploratory", cfg = cfg)), h, field = 1, background = 0); inside <- terra::values(area, mat = FALSE)[have] == 1
  cell <- terra::cellFromXY(geo_prism_grid(cfg), ll)

  # usual growth
  ny <- match(s$normal_years, p$years); need <- ceiling(s$min_share_years * length(ny))
  q <- row_quantile(G[, ny, drop = FALSE], c(0.5, 0.1, 0.9), need); U <- cbind(q[, 1], row_quantile(A$annual[, ny, drop = FALSE], 0.5, need)[, 1], q[, 2], q[, 3])
  U[ex, ] <- NA; usual <- U[, 1]

  # the two products
  B <- vapply(p$rpms, one, numeric(terra::ncell(h)))[have, , drop = FALSE]; B[B < 0] <- NA
  if (!isTRUE(terra::compareGeom(terra::rast(p$tree), g, stopOnError = FALSE))) stop("The tree cover mask is not on the RPMS grid")
  drop <- ex | !one(p$tree)[have] %in% 1                           # the same screen as rpms_screen()
  k <- compare_products(G[, match(s$reference_years, p$years), drop = FALSE], B, s); k$status[drop] <- 4L
  cmp <- k$status %in% 1:2
  V <- cbind(k$status, 100 * k$r, rowMeans(k$gap, na.rm = TRUE), k$rap_mean, k$rpms_mean); V[!cmp, 2:3] <- NA; V[drop, 4:5] <- NA

  # 4 km sums. They are added up over tiles later, so sums and counts only
  per_cell <- function(M, use) { M <- M[use, , drop = FALSE]; M[is.na(M)] <- 0; rowsum(M * 1, cell[use], reorder = TRUE) }
  long <- function(L, years) { id <- as.integer(rownames(L[[1]])); cbind(data.table(cell = rep(id, length(years)), year = rep(years, each = length(id))), as.data.table(lapply(L, as.vector))) }
  use <- which(!ex & !is.na(cell)); rated <- !is.na(usual) & usual >= s$min_reference; R <- G / usual; R[!rated, ] <- NA
  L <- c(list(pixels = !is.na(G), annual = A$annual, perennial = A$perennial), stats::setNames(lapply(s$limits, function(v) G >= v), paste0("ge", s$limits)),
         list(rated = !is.na(R), more = R > s$usual_range[2], less = R < s$usual_range[1]))
  grow <- if (length(use)) long(lapply(L, per_cell, use), p$years)
  use <- which(cmp & !is.na(cell))
  comp <- if (length(use)) long(lapply(list(pixels = !is.na(k$gap), rap = k$rap, rpms = k$rpms, gap = k$gap, same_side = k$same), per_cell, use), s$reference_years)
  cells <- data.table(cell, inside, ex, status = k$status)[!is.na(cell), c(list(pixels = .N, inside = sum(inside), excluded = sum(ex)), stats::setNames(lapply(1:5, function(j) sum(status == j)), paste0("s", 1:5))), by = cell]

  # agreement at coarser sizes: blocks with enough comparable pixels, inside the study area
  brk <- seq(-1, 1, 0.05); count <- function(r) tabulate(findInterval(r, brk, rightmost.closed = TRUE), length(brk) - 1)
  i <- which(cmp & inside); pc <- (have[i] - 1) %% t$ncols; pr <- (have[i] - 1) %/% t$ncols
  size <- rbindlist(lapply(s$block_sizes, function(b) {
    if (!length(i)) return(NULL)
    if (b == 1) r <- k$r[i] else {
      id <- pr %/% b * 1e5 + pc %/% b; n <- rowsum((!is.na(k$gap[i, , drop = FALSE])) * 1, id); S <- function(M) { M <- M[i, , drop = FALSE]; M[is.na(M)] <- 0; rowsum(M, id) / n }
      full <- do.call(pmin, as.data.frame(n)) >= s$min_block_share * b^2; r <- row_rank_r(S(k$rap)[full, , drop = FALSE], S(k$rpms)[full, , drop = FALSE])
    }
    r <- r[!is.na(r)]; data.table(size_m = b * 30, from = round(brk[-length(brk)], 2), n = count(r), agree = count(r[r >= s$agree_r]))
  }))

  put <- function(M, bands, f) { o <- matrix(NA_real_, terra::ncell(h), length(bands)); o[have, ] <- pmin(round(M), 32767)
    r <- terra::rast(h, nlyrs = length(bands)); terra::values(r) <- o
    terra::writeRaster(r, f, overwrite = TRUE, names = bands, datatype = "INT2S", NAflag = -32768, gdal = geo_tif("PREDICTOR=2")) }
  put(U, fuel_usual_bands, part("_usual.tif")); put(V, fuel_agree_bands, part("_agree.tif"))
  saveRDS(list(empty = FALSE, grow = grow, comp = comp, cells = cells, size = size), part(".part")); file.rename(part(".part"), part(".rds"))      # last: a finished tile has its maps
  invisible()
}

# ---- Everything -------------------------------------------------------------------------------------------------

# A change in settings, screens or input files redoes everything
fuel_fingerprint <- function(p, cfg = load_config()) {
  s <- fuel_settings(cfg); s <- s[setdiff(names(s), "workers")]; f <- c(p$rap, p$rpms, p$tree, p$exclude, p$area)
  c(paste("code", fuel_code), paste(names(unlist(s)), unlist(s)), paste(basename(f), file.size(f)))
}

fuel_workers <- function(s, n) {
  free <- tryCatch({ m <- readLines("/proc/meminfo"); as.numeric(gsub("[^0-9]", "", grep("^MemAvailable", m, value = TRUE))) / 1024^2 }, error = function(e) 8)
  max(1, min(s$workers, n, parallel::detectCores(logical = FALSE) - 1, floor(free / s$worker_gb), na.rm = TRUE))
}

build_fuel_summary <- function(tiles = NULL, fresh = FALSE, out_dir = fuel_file(cfg = cfg), cfg = load_config()) {
  s <- fuel_settings(cfg); p <- fuel_inputs(cfg); parts <- file.path(out_dir, "parts"); whole <- is.null(tiles); tiles <- tiles %||% fuel_tiles(p, cfg)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE); sf <- file.path(out_dir, "settings.txt"); set <- fuel_fingerprint(p, cfg)
  same <- file.exists(sf) && identical(readLines(sf), set); final <- file.path(out_dir, "summary.rds")
  if (same && !fresh && whole && file.exists(final)) { fuel_log("Already done with these settings and data. Use fresh to redo it."); return(invisible(FALSE)) }
  if (!same || fresh) unlink(parts, recursive = TRUE)
  unlink(final); dir.create(parts, showWarnings = FALSE); writeLines(set, sf)
  todo <- tiles[!file.exists(file.path(parts, paste0(tiles$name, ".rds"))), ]; nw <- fuel_workers(s, nrow(todo)); t0 <- Sys.time()
  fuel_log(nrow(todo), " of ", nrow(tiles), " tiles to do, ", nw, " at a time")
  job <- function(t, p, out_dir, cfg) tryCatch({ fuel_tile(t, p, out_dir, cfg); NULL }, error = function(e) paste0(t$name, ": ", conditionMessage(e)))
  environment(job) <- globalenv(); todo <- split(todo, seq_len(nrow(todo))); todo <- todo[order(-vapply(todo, `[[`, 0, "inside"))]
  cl <- NULL
  if (nw > 1) {
    cl <- parallel::makePSOCKcluster(nw, outfile = ""); on.exit(if (!is.null(cl)) parallel::stopCluster(cl))
    parallel::clusterCall(cl, function(root) { setwd(root); source(file.path(root, "R/build_fuel_summary.R")); data.table::setDTthreads(1); NULL }, here::here())
  }
  for (b in split(todo, ceiling(seq_along(todo) / (4 * nw)))) {      # in rounds, so the log shows how far it is
    bad <- unlist(if (nw > 1) parallel::parLapplyLB(cl, b, job, p, out_dir, cfg, chunk.size = 1) else lapply(b, job, p, out_dir, cfg))
    if (length(bad)) stop(length(bad), " tile(s) failed; the others are kept, so a rerun picks up from here. First: ", bad[1], call. = FALSE)
    fuel_log(sprintf("%d of %d tiles done, %.1f min", sum(file.exists(file.path(parts, paste0(tiles$name, ".rds")))), nrow(tiles), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  if (!is.null(cl)) { parallel::stopCluster(cl); cl <- NULL }
  fuel_merge(tiles, p, s, out_dir)
  if (whole) unlink(parts, recursive = TRUE)
  invisible(TRUE)
}

fuel_merge <- function(tiles, p, s, out_dir) {
  x <- lapply(file.path(out_dir, "parts", paste0(tiles$name, ".rds")), readRDS); full <- !vapply(x, `[[`, NA, "empty"); x <- x[full]
  if (!length(x)) stop("No RAP data in any tile")
  add <- function(k, by) { d <- rbindlist(lapply(x, `[[`, k)); d <- d[, lapply(.SD, sum), by = by]; setkeyv(d, by); d }
  save <- function(d, f) { fwrite(d, file.path(out_dir, paste0(f, ".part"))); file.rename(file.path(out_dir, paste0(f, ".part")), file.path(out_dir, f)) }
  share <- function(d, cols, n, digits) d[, (cols) := lapply(.SD, function(v) round(ifelse(n > 0, v / n, NA), digits)), .SDcols = cols]
  g <- add("grow", c("cell", "year")); n <- g$pixels; share(g, c("annual", "perennial"), n, 1); share(g, paste0("ge", s$limits), n, 4); share(g, c("more", "less"), g$rated, 4)
  k <- add("comp", c("cell", "year")); n <- k$pixels; share(k, c("rap", "rpms", "gap"), n, 1); share(k, "same_side", n, 4)
  save(g[pixels > 0], "growth_4km.csv"); save(k[pixels > 0], "compare_4km.csv"); save(add("cells", "cell"), "cells_4km.csv"); save(add("size", c("size_m", "from")), "r_by_size.csv")
  e <- as.vector(terra::ext(terra::rast(p$rpms[1])))
  for (m in c("usual", "agree")) {
    f <- file.path(out_dir, c(usual = "usual_30m.tif", agree = "agreement_30m.tif")[[m]]); v <- tempfile(tmpdir = file.path(out_dir, "parts"), fileext = ".vrt")
    r <- terra::vrt(file.path(out_dir, "parts", paste0(tiles$name[full], "_", m, ".tif")), v, options = c("-te", e[1], e[3], e[2], e[4]))
    part <- sub("\\.tif$", ".part.tif", f); bands <- list(usual = fuel_usual_bands, agree = fuel_agree_bands)[[m]]
    terra::writeRaster(r, part, overwrite = TRUE, names = bands, datatype = "INT2S", NAflag = -32768, gdal = geo_tif("PREDICTOR=2"))
    file.rename(part, f)
  }
  write_data_readme(out_dir, dataset = "Fuel growth, leftover fuel and agreement of RAP and RPMS", source_url = "derived from datasets: rap and rpms", version = "see settings.txt",
                    call = "R/build_fuel_summary.R :: build_fuel_summary()", notes = "Files and columns are described at the top of R/build_fuel_summary.R and on the catalog page.")
  saveRDS(list(years = p$years, settings = s, tiles = nrow(tiles), made = Sys.time()), file.path(out_dir, "summary.rds"))      # last: marks a finished run
}

# ---- Using the results ------------------------------------------------------------------------------------------

# One row per cell and year. growth = annual + perennial; usual = the cell's median over the normal years; pct = percent of
# it (only where usual is at least min_reference); rank = percent of the normal years with less growth (ties count half).
# leftover, leftover_pct, leftover_ge<limit>: the same for the calendar year before, so they go with `year` as the fire year.
# The last fire year has leftover fuel but no growth yet.
read_fuel_4km <- function(out_dir = fuel_file(cfg = cfg), cfg = load_config()) {
  s <- fuel_settings(cfg); d <- fread(file.path(out_dir, "growth_4km.csv")); d[, growth := annual + perennial]
  d[, `:=`(usual = as.numeric(stats::median(growth[year %in% s$normal_years]))), by = cell]
  d[, `:=`(pct = ifelse(usual >= s$min_reference, 100 * growth / usual, NA_real_), rank = { n <- growth[year %in% s$normal_years]; vapply(growth, function(v) 100 * mean((n < v) + 0.5 * (n == v)), 0) }), by = cell]
  ge <- grep("^ge", names(d), value = TRUE); l <- d[, c("cell", "year", "growth", "pct", ge), with = FALSE]; l[, year := year + 1L]
  setnames(l, c("growth", "pct", ge), c("leftover", "leftover_pct", paste0("leftover_", ge)))
  d <- merge(d, l, by = c("cell", "year"), all = TRUE)
  c1 <- fread(file.path(out_dir, "cells_4km.csv")); d[c1, inside := i.inside / i.pixels, on = "cell"]
  setkey(d, cell, year); d[]
}

# Agreement of the two products in each 4 km cell, from the cell averages: rank correlation, mean gap, years
fuel_agreement_4km <- function(out_dir = fuel_file(cfg = cfg), cfg = load_config()) {
  s <- fuel_settings(cfg); d <- fread(file.path(out_dir, "compare_4km.csv")); a <- dcast(d, cell ~ year, value.var = "rap"); b <- dcast(d, cell ~ year, value.var = "rpms")
  k <- compare_products(as.matrix(a[, -1]), as.matrix(b[, -1]), s)
  data.table(cell = a$cell, r = k$r, gap = rowMeans(k$gap, na.rm = TRUE), status = k$status, pixels = d[, max(pixels), keyby = cell]$V1)
}

# Any year at 30 m for a piece of the study area (sf polygon or point with a buffer): growth, leftover, and both as a percent
# of usual. Reads the RAP files, so it runs where they are. Use it for places, not for the whole area.
#   m <- fuel_map(2020, sf::st_buffer(sf::st_transform(sf::st_sfc(sf::st_point(c(-111.9, 33.8)), crs = 4326), 5070), 5000)); terra::plot(m)
fuel_map <- function(year, area, cfg = load_config()) {
  s <- fuel_settings(cfg); u <- terra::rast(fuel_file("usual_30m.tif", cfg = cfg))[["usual"]]; area <- sf::st_transform(sf::st_union(area), 5070)
  u <- terra::crop(u, terra::vect(area), snap = "out"); if (terra::ncell(u) > 2e7) stop("Too large an area for one map: choose a smaller one")
  ll <- sf::sf_project("EPSG:5070", "EPSG:4269", terra::xyFromCell(u, seq_len(terra::ncell(u)))); v <- terra::values(u, mat = FALSE)
  total <- function(y) { f <- list.files(data_path("rap", "production", cfg = cfg), sprintf("^rap_production_.*_%d\\.tif$", y), full.names = TRUE)
    if (!length(f)) return(rep(NA_real_, length(v))); a <- rap_at(f, ll); x <- as.numeric(a$annual + a$perennial); x[is.na(v)] <- NA; x }
  g <- total(year); l <- total(year - 1); few <- is.na(v) | v < s$min_reference; pct <- function(x) ifelse(few, NA, 100 * x / v)
  o <- terra::rast(u, nlyrs = 4); terra::values(o) <- cbind(g, l, pct(g), pct(l)); names(o) <- c("growth", "leftover", "growth_pct", "leftover_pct")
  o
}
