# Data steps behind the season definitions (settings: seasons.yml, analysis). Run with R/run_seasons.R.
#
#   build_season_zones()   each daily file -> daily means per zone, and 5-day values per grid cell for maps
#   build_season_cells()   5-day values -> normal year of every cell, and its monsoon onset each year
#   build_season_dates()   each year's own season starts, and a calendar of every day, for one version
#
# Everything goes to <processed_dir>/seasons/. Files are made once and remade only when their source
# is newer, so after new data arrive a rerun does only the new part. One file is read at a time
# (about 1 GB of memory).
#
# A new dataset: add it to seasons.yml (analysis: datasets). If its files fit none of the kinds there,
# write CSVs for kind "table" from its own script, or add a kind to build_season_zones().

source(here::here("R/seasons.R"))
suppressPackageStartupMessages({ library(terra); library(sf) })
invisible(sf::sf_proj_network(FALSE))   # no downloads of datum grids: needless at 4 km, and a blocked host gives NaN

season_settings <- function() load_seasons()$analysis
seasons_dir <- function(...) processed_path("seasons", ...)
season_log <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)

pentad <- function(date) pmin((doy365(date) - 1L) %/% 5L + 1L, 73L)      # 73 five-day periods; 1 = Jan 1-5
pentad_start <- function(p) (p - 1L) * 5L + 1L
is_newer <- function(out, src) all(file.exists(out)) && min(file.mtime(out)) >= max(file.mtime(src))

# ---- Zones ------------------------------------------------------------------------------

# Polygons that daily means are made for (EPSG:5070): the study area, its Arizona and California
# parts, and the official boundaries that are on this machine.
season_zone_polygons <- function() {
  one <- function(...) { a <- study_area_sf(..., fallback = FALSE); if (is.null(a)) NULL else st_union(st_geometry(a)) }
  z <- list(`Study area` = one("exploratory"))
  if (is.null(z[[1]])) stop("The exploratory polygon is missing: ", study_area_file("exploratory"))
  if (requireNamespace("maps", quietly = TRUE)) {
    az <- st_as_sf(maps::map("state", "arizona", plot = FALSE, fill = TRUE))
    az <- st_union(st_make_valid(st_transform(az, 5070)))
    z$`Arizona part` <- st_intersection(z[[1]], az)
    z$`California part` <- st_difference(z[[1]], az)
  }
  z$`Official <4000 ft` <- tryCatch(one("official", 4000), error = function(e) NULL)
  z$`Official <3000 ft` <- tryCatch(one("official", 3000), error = function(e) NULL)
  Filter(Negate(is.null), z)
}

# Cells of a grid whose centre is in each zone
season_zone_cells <- function(r) {
  xy <- st_as_sf(as.data.frame(terra::crds(terra::rast(r, nlyrs = 1), na.rm = FALSE)), coords = 1:2, crs = st_crs(terra::crs(r)))
  xy <- st_transform(xy, 5070)
  lapply(season_zone_polygons(), function(p) which(lengths(st_intersects(xy, p)) > 0))
}

# ---- Daily files -> zones and 5-day values -----------------------------------------------------

season_files <- function(key, var) {
  f <- list.files(data_path(key, var), "_[0-9]{4}\\.nc$", full.names = TRUE)
  f <- f[!grepl("\\.part\\.nc$", f)]
  y <- as.integer(sub(".*_([0-9]{4})\\.nc$", "\\1", f))
  k <- y >= season_settings()$start_year
  data.frame(file = f[k], year = y[k])[order(y[k]), ]
}

season_zone_file <- function(key, var, year) seasons_dir("zones", sprintf("%s_%s_%d.csv", key, var, year))
season_pentad_file <- function(key, var, year) seasons_dir("pentads", sprintf("%s_%s_%d.tif", key, var, year))

file_dates <- function(r, year) {
  d <- tryCatch(as.Date(terra::time(r)), error = function(e) NULL)
  if (length(d) != nlyr(r) || anyNA(d)) d <- as.Date(names(r), optional = TRUE)
  if (length(d) != nlyr(r) || anyNA(d)) stop("no dates in ", basename(terra::sources(r)[1]))
  if (any(format(d, "%Y") != year)) stop("dates outside ", year, " in ", basename(terra::sources(r)[1]))
  d
}

# A yearly NetCDF as a matrix, cells x days, cells in terra's order (rows from the north-west corner).
# Read with ncdf4 in one piece: terra reads these files layer by layer, which took close to a minute
# a file in a test (2026-12-22) because each layer unpacks the same compressed blocks again.
read_daily_matrix <- function(file, r = terra::rast(file)) {
  nc <- ncdf4::nc_open(file); on.exit(ncdf4::nc_close(nc))
  nd <- vapply(nc$var, function(x) x$ndims, 0)
  if (sum(nd == 3) != 1) stop("expected one daily variable in ", basename(file))
  x <- nc$var[[which(nd == 3)]]
  if (!identical(as.integer(x$varsize), as.integer(c(ncol(r), nrow(r), nlyr(r))))) stop("unexpected dimension order in ", basename(file))
  v <- ncdf4::ncvar_get(nc, x, collapse_degen = FALSE)
  if (x$dim[[2]]$vals[1] < x$dim[[2]]$vals[2]) v <- v[, rev(seq_len(nrow(r))), , drop = FALSE]
  dim(v) <- c(ncell(r), nlyr(r))
  v
}

build_season_zones <- function(overwrite = FALSE) {
  a <- season_settings()
  for (d in c("zones", "pentads")) dir.create(seasons_dir(d), recursive = TRUE, showWarnings = FALSE)
  bnd <- c(study_area_file("exploratory"), vapply(c(4000, 3000), function(k) study_area_file("official", k), ""))
  bnd <- bnd[file.exists(bnd)]
  for (key in names(a$datasets)) {
    ds <- a$datasets[[key]]
    if (ds$kind != "daily_nc") next
    cells <- NULL
    for (var in names(ds$vars)) {
      fs <- season_files(key, var)
      if (!nrow(fs)) { season_log(key, " ", var, ": no files here, skipped"); next }
      done <- 0
      for (i in seq_len(nrow(fs))) {
        y <- fs$year[i]
        out <- c(season_zone_file(key, var, y), if (isTRUE(ds$maps)) season_pentad_file(key, var, y))
        # zones depend on the boundary files too
        if (!overwrite && is_newer(out, fs$file[i]) && is_newer(out[1], bnd)) next
        r <- terra::rast(fs$file[i])
        if (is.null(cells) || !identical(attr(cells, "grid"), as.vector(ext(r)))) {
          cells <- season_zone_cells(r)
          attr(cells, "grid") <- as.vector(ext(r))
        }
        d <- file_dates(r, y)
        v <- read_daily_matrix(fs$file[i], r)
        z <- do.call(rbind, lapply(names(cells), function(n)
          data.frame(date = format(d), zone = n, value = signif(colMeans(v[cells[[n]], , drop = FALSE], na.rm = TRUE), 6))))
        z$value[is.nan(z$value)] <- NA
        if (isTRUE(ds$maps)) {
          # mean of each 5-day period; a period with fewer than 4 days of data is missing
          g <- factor(pentad(d), levels = 1:73)
          ok <- !is.na(v); v[!ok] <- 0
          n <- t(rowsum(t(ok + 0), g, reorder = FALSE)); s <- t(rowsum(t(v), g, reorder = FALSE))
          m <- s / n; m[n < 4] <- NA
          p <- terra::rast(r, nlyrs = 73)
          full <- matrix(NA_real_, ncell(r), 73); full[, as.integer(colnames(s))] <- m
          p <- terra::setValues(p, full)
          names(p) <- sprintf("p%02d", 1:73)
          tmp <- sub("\\.tif$", ".part.tif", out[2])
          terra::writeRaster(p, tmp, overwrite = TRUE, datatype = "INT2S", scale = 0.01, gdal = "COMPRESS=DEFLATE")
          file.rename(tmp, out[2])
        }
        tmp <- paste0(out[1], ".part")
        utils::write.csv(z, tmp, row.names = FALSE); file.rename(tmp, out[1])
        done <- done + 1
        if (done %% 10 == 0) season_log(key, " ", var, ": ", y)
      }
      season_log(key, " ", var, ": ", done, " year(s) read, ", nrow(fs) - done, " already done")
    }
  }
  invisible(TRUE)
}

# Daily zone means of one variable, all years: date, zone, value (NULL if there are none)
read_season_zones <- function(key, var) {
  f <- list.files(seasons_dir("zones"), sprintf("^%s_%s_[0-9]{4}\\.csv$", key, var), full.names = TRUE)
  if (!length(f)) return(NULL)
  z <- do.call(rbind, lapply(f, utils::read.csv, stringsAsFactors = FALSE))
  z$date <- as.Date(z$date)
  z[order(z$zone, z$date), ]
}

# ---- Every grid cell --------------------------------------------------------------------------

season_normal_file <- function(key, var) seasons_dir("cells", sprintf("%s_%s_normal.tif", key, var))
season_onset_file <- function(version = load_seasons()$version) seasons_dir("cells", sprintf("monsoon_onset_%s.tif", version))

build_season_cells <- function(overwrite = FALSE) {
  a <- season_settings()
  dir.create(seasons_dir("cells"), recursive = TRUE, showWarnings = FALSE)
  ny <- a$normal_years[1]:a$normal_years[2]
  for (key in names(a$datasets)) {
    ds <- a$datasets[[key]]
    if (!isTRUE(ds$maps)) next
    for (var in names(ds$vars)) {
      f <- season_pentad_file(key, var, ny); f <- f[file.exists(f)]
      out <- season_normal_file(key, var)
      if (!length(f)) next
      if (length(f) < length(ny)) season_log(key, " ", var, ": normal year from ", length(f), " of ", length(ny), " years")
      # the list of years used is kept with the file, so a normal made from fewer years is remade
      lst <- sub("\\.tif$", "_years.txt", out)
      if (!overwrite && is_newer(out, f) && file.exists(lst) && identical(readLines(lst), basename(f))) next
      s <- n <- 0
      for (x in f) { v <- terra::values(terra::rast(x)); ok <- !is.na(v); v[!ok] <- 0; s <- s + v; n <- n + ok }
      m <- s / n; m[n < length(f) / 2] <- NA
      r <- terra::setValues(terra::rast(f[1]), m); names(r) <- sprintf("p%02d", 1:73)
      terra::writeRaster(r, out, overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=DEFLATE")
      writeLines(basename(f), lst)
      season_log(key, " ", var, ": normal year of every cell")
    }
  }
  build_season_onset()
}

# Monsoon onset of every cell and year at 5-day steps, with the active version's rule and each cell's
# own threshold: the first 5-day period (starting in from-to) whose mean is past it.
build_season_onset <- function(version = NULL) {
  v <- load_seasons(version); rule <- v$moving$monsoon
  key <- season_var_key(rule$var)
  nf <- season_normal_file(key, rule$var)
  f <- list.files(seasons_dir("pentads"), sprintf("^%s_%s_[0-9]{4}\\.tif$", key, rule$var), full.names = TRUE)
  if (!file.exists(nf) || !length(f)) { season_log("monsoon onset by cell: no 5-day ", rule$var, " yet"); return(invisible(NULL)) }
  nrm <- terra::values(terra::rast(nf))
  nrm <- t(apply(nrm, 1, function(x) if (anyNA(x)) x * NA else smooth_circular(x, 5)))
  start <- v$table$doy[v$table$key == "monsoon"]
  thr <- season_threshold(rule, nrm, pentad_start(1:73), start)
  p <- which(pentad_start(1:73) >= md_doy(rule$from) & pentad_start(1:73) <= md_doy(rule$to))
  up <- rule$direction == "up"
  on <- vapply(f, function(x) {
    w <- terra::values(terra::rast(x))[, p, drop = FALSE]
    hit <- if (up) w >= thr else w <= thr
    hit[is.na(hit)] <- FALSE
    i <- max.col(hit, ties.method = "first")
    ifelse(rowSums(hit) > 0, pentad_start(p[i]), NA_real_)
  }, numeric(nrow(nrm)))
  on[is.na(thr), ] <- NA
  r <- terra::setValues(terra::rast(terra::rast(nf), nlyrs = length(f)), on)
  names(r) <- sub(".*_([0-9]{4})\\.tif$", "\\1", f)
  terra::writeRaster(r, season_onset_file(v$version), overwrite = TRUE, datatype = "INT2S", gdal = "COMPRESS=DEFLATE")
  season_log("monsoon onset of every cell, ", length(f), " years")
  invisible(season_onset_file(v$version))
}

# ---- Each year's own dates -------------------------------------------------------------------------

# Dataset that holds a variable (first in seasons.yml with it)
season_var_key <- function(var) {
  ds <- season_settings()$datasets
  k <- names(ds)[vapply(ds, function(d) var %in% names(d$vars), TRUE)]
  if (!length(k)) stop("seasons.yml: no dataset has the variable '", var, "'")
  k[1]
}

# Normal value of a daily series for each day of a 365-day year (1..365), smoothed
season_normal <- function(date, value, years = season_settings()$normal_years, smooth = 31) {
  y <- as.integer(format(date, "%Y")); i <- y >= years[1] & y <= years[2] & !is.na(value)
  if (!any(i)) i <- !is.na(value)
  m <- tapply(value[i], factor(doy365(date[i]), levels = 1:365), mean)
  if (anyNA(m)) stop("no normal year: some calendar days have no data")
  smooth_circular(as.numeric(m), smooth)
}

# Threshold of a rule from a normal year (vector, or cells x time) sampled on days `doy`
season_threshold <- function(rule, normal, doy, start_doy) {
  if (is.null(dim(normal))) normal <- matrix(normal, 1)
  t <- rule$threshold
  if (is.numeric(t)) return(rep(t, nrow(normal)))
  if (is.list(t) && !is.null(t$frac)) {
    lo <- apply(normal, 1, min); hi <- apply(normal, 1, max)
    return(lo + t$frac * (hi - lo))
  }
  if (identical(t, "start")) return(normal[, max(which(doy <= start_doy))])
  stop("seasons.yml: threshold must be a number, \"start\" or { frac: x }")
}

# Starts of each season in each year for one zone. min_days keeps a season from starting right after the
# one before it. Returns season, year, date (NA = the year never crossed), threshold, days = later (+)
# or earlier (-) than the calendar start.
season_year_dates <- function(version = NULL, zone = "Study area", min_days = 14) {
  v <- load_seasons(version); k <- v$table
  out <- list()
  for (s in intersect(k$key, names(v$moving))) {
    rule <- v$moving[[s]]
    z <- read_season_zones(season_var_key(rule$var), rule$var)
    if (is.null(z)) stop("No daily ", rule$var, " yet: run Rscript R/run_seasons.R")
    z <- z[z$zone == zone, ]
    if (!nrow(z)) stop("no zone '", zone, "' in the daily means")
    full <- data.frame(date = seq(min(z$date), max(z$date), by = "day"))
    x <- z$value[match(full$date, z$date)]
    nrm <- season_normal(full$date, x)
    start <- k$doy[k$key == s]
    thr <- season_threshold(rule, nrm, 1:365, start)
    x <- if (rule$smooth > 1) as.numeric(stats::filter(x, rep(1 / rule$smooth, rule$smooth))) else x
    yrs <- as.integer(format(min(full$date), "%Y")):as.integer(format(max(full$date), "%Y"))
    # only years with data through the whole search window
    yrs <- yrs[as.Date(paste0(yrs, "-", rule$from)) >= min(full$date) &
                 as.Date(paste0(yrs, "-", rule$to)) + rule$hold + rule$smooth %/% 2 <= max(full$date)]
    out[[s]] <- data.frame(season = s, year = yrs, date = as.Date(NA), threshold = round(thr, 2))
    attr(out[[s]], "series") <- list(date = full$date, x = x)
  }
  res <- do.call(rbind, lapply(names(out), function(s) { o <- out[[s]]; attr(o, "series") <- NULL; o }))
  for (y in sort(unique(res$year))) {
    prev <- as.Date(NA)
    for (s in k$key[order(k$doy)]) {
      i <- which(res$season == s & res$year == y)
      cal <- as.Date(paste0(y, "-", k$start[k$key == s]))
      if (length(i)) {
        rule <- v$moving[[s]]; ser <- attr(out[[s]], "series")
        from <- max(as.Date(paste0(y, "-", rule$from)), prev + min_days, na.rm = TRUE)
        res$date[i] <- first_crossing(ser$date, ser$x, res$threshold[i], rule$direction, from,
                                      as.Date(paste0(y, "-", rule$to)), rule$hold)
        # a calendar date kept for a missing year must still come after the season before it
        if (is.na(res$date[i]) && !is.na(prev) && cal < prev + min_days) res$date[i] <- prev + min_days
      }
      prev <- if (length(i) && !is.na(res$date[i])) res$date[i] else cal
    }
  }
  res$days <- as.integer(res$date - as.Date(paste0(res$year, "-", k$start[match(res$season, k$key)])))
  res
}

# Writes season_dates_<version>.csv, and season_calendar_<version>.csv: one row per day with its season
# under both definitions and its fire year, for use from any language.
build_season_dates <- function(version = NULL) {
  v <- load_seasons(version)
  d <- season_year_dates(v$version)
  dir.create(seasons_dir(), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(d, season_dates_file(v$version), row.names = FALSE)
  yrs <- range(d$year)
  days <- seq(as.Date(sprintf("%d-01-01", yrs[1])), as.Date(sprintf("%d-12-31", yrs[2])), by = "day")
  w <- season_windows(yrs[1]:(yrs[2] + 1), moving = TRUE, version = v$version, dates = d)
  cal <- data.frame(date = days, season = season_of(days, v$version), season_year = season_year(days, v$version),
                    season_moving = season_of(days, v$version, windows = w),
                    fire_year = fire_year(days, v$fire_year_start))
  utils::write.csv(cal, seasons_dir(paste0("season_calendar_", v$version, ".csv")), row.names = FALSE)
  season_log("season dates of ", length(unique(d$year)), " years, version ", v$version)
  invisible(d)
}

# ---- Fires ----------------------------------------------------------------------------------------

# Fires in the study area from one dataset: date, acres, cause (lightning, human, unknown; NA if the
# dataset has none), state part. NULL if the file is not on this machine.
read_season_fires <- function(key) {
  f <- switch(key,
              fpa_fod = data_path("fpa_fod", "fpa_fod_studybox.gpkg"),
              mtbs_fires = data_path("mtbs_fires", "mtbs_fires.gpkg"),
              stop("read_season_fires() does not know '", key, "'"))
  if (!file.exists(f)) return(NULL)
  x <- st_read(f, quiet = TRUE)
  if (key == "fpa_fod") {
    cl <- as.character(x$NWCG_CAUSE_CLASSIFICATION)
    d <- data.frame(date = as.Date(sprintf("%d-01-01", as.integer(x$FIRE_YEAR))) + as.integer(x$DISCOVERY_DOY) - 1,
                    acres = as.numeric(x$FIRE_SIZE),
                    cause = ifelse(cl %in% "Natural", "lightning", ifelse(cl %in% "Human", "human", "unknown")))
  } else {
    d <- data.frame(date = as.Date(x$ig_date), acres = as.numeric(x$acres), cause = NA_character_)
    keep <- grepl("^wild", x$incid_type, ignore.case = TRUE)      # leaves out prescribed fires
    x <- x[keep, ]; d <- d[keep, ]
  }
  p <- suppressWarnings(st_point_on_surface(st_geometry(st_transform(x, 5070))))
  z <- season_zone_polygons()
  inside <- vapply(z, function(a) lengths(st_intersects(p, a)) > 0, logical(length(p)))
  d <- cbind(d, as.data.frame(matrix(inside, nrow = length(p), dimnames = list(NULL, names(z))), check.names = FALSE))
  d <- d[d$`Study area` & !is.na(d$date), ]
  rownames(d) <- NULL
  d
}

# How cleanly each day of the year separates one fire year from the next: the share of all fires (or
# acres) within `half` days either side of it. Low = few fires near the boundary. Returns 365 values.
boundary_share <- function(doy, weight = rep(1, length(doy)), half = 30) {
  w <- as.numeric(tapply(weight, factor(doy, levels = 1:365), sum)); w[is.na(w)] <- 0
  # the boundary falls between day d - 1 and day d: half days before it, half from it on
  y <- c(w, w, w); cs <- c(0, cumsum(y)); d <- 1:365 + 365
  (cs[d + half] - cs[d - half]) / sum(w)
}
