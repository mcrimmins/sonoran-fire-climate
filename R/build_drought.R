# Daily drought indices on the PRISM 4 km grid: SPI, SPEI and EDDI for the windows in config.yml (drought:).
# Run with R/run_drought.R. The formulas are in R/drought_indices.R.
#
#   SPI   PRISM rain, from 1981
#   SPEI  PRISM rain minus gridMET grass reference evapotranspiration (pet), from 1981
#   EDDI  gridMET pet, from 1979
# gridMET's grid is offset from PRISM's, so pet is interpolated to PRISM cells (bilinear) first.
#
# Output, in data_path("drought"):
#   <index>_<window>d/<index>_<window>d_<year>.nc   a value for every day and cell, x 0.001 as 16-bit integers;
#                                                   a day's value covers the `window` days ending that day
#   zones/<index>_<window>d.csv                     date, zone, mean, share_low (index <= -1), share_high (>= 1)
#   settings.txt                                    what the files were made with; a change there redoes them
#
# For fires or other points and dates: drought_at(lon, lat, date).
#
# Memory: the daily files are first cut into blocks of cells (scratch files), then each block is worked through for
# all years at once. A block needs roughly 1.5 GB with the default 2,500 cells; config.yml drought: workers and
# block_cells control the total.

source(here::here("R/build_seasons.R"))      # read_daily_matrix(), file_dates(), season_zone_cells(), is_newer()
source(here::here("R/drought_indices.R"))

drought_settings <- function() load_config()$drought
drought_name <- function(index, window) sprintf("%s_%03dd", index, as.integer(window))
drought_file <- function(index, window, year) {
  v <- drought_name(index, window)
  data_path("drought", v, sprintf("%s_%d.nc", v, as.integer(year)))
}
drought_log <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)

# ---- Inputs --------------------------------------------------------------------------------

drought_sources <- function(years = NULL) {
  one <- function(key, var) {
    f <- list.files(data_path(key, var), "_[0-9]{4}\\.nc$", full.names = TRUE)
    f <- f[!grepl("\\.part\\.nc$", f)]
    y <- as.integer(sub(".*_([0-9]{4})\\.nc$", "\\1", f))
    d <- data.frame(file = f, year = y)[order(y), ]
    if (!is.null(years)) d <- d[d$year %in% years, ]
    if (!nrow(d)) stop("No ", key, " ", var, " files in ", data_path(key, var))
    if (any(diff(d$year) != 1)) stop(key, " ", var, ": years missing between ", min(d$year), " and ", max(d$year))
    d
  }
  list(ppt = one("prism", "ppt"), pet = one("gridmet", "pet"))
}

# Bilinear weights from the cells of grid `from` to the cell centres of grid `to`: up to 4 cells each
bilinear_weights <- function(from, to) {
  xy <- terra::crds(terra::rast(to, nlyrs = 1), na.rm = FALSE)
  fx <- (xy[, 1] - terra::xmin(from)) / terra::xres(from) + 0.5       # position in columns, centre of column 1 = 1
  fy <- (terra::ymax(from) - xy[, 2]) / terra::yres(from) + 0.5
  c0 <- floor(fx); r0 <- floor(fy); u <- fx - c0; v <- fy - r0
  pick <- function(r, c, w) {
    out <- r < 1 | r > nrow(from) | c < 1 | c > ncol(from)
    list(cell = ifelse(out, NA, (r - 1) * ncol(from) + c), w = w)
  }
  list(pick(r0, c0, (1 - u) * (1 - v)), pick(r0, c0 + 1, u * (1 - v)),
       pick(r0 + 1, c0, (1 - u) * v), pick(r0 + 1, c0 + 1, u * v))
}

# Values of a cells x days matrix at the new cells; neighbours without data are left out of the mean
# (at coasts), and a cell with less than half of the weight available is missing.
bilinear_apply <- function(m, wt, cells) {
  s <- matrix(0, length(cells), ncol(m)); w <- s
  for (p in wt) {
    v <- m[p$cell[cells], , drop = FALSE]
    ok <- !is.na(v); v[!ok] <- 0
    s <- s + v * p$w[cells]; w <- w + ok * p$w[cells]
  }
  out <- s / w; out[w < 0.5] <- NA
  out
}

# Cut the daily files into blocks of cells: scratch/<var>_<block>.bin, 4-byte numbers, one day after another.
# Returns the grid, the cells with rain data, the blocks and each variable's dates.
drought_blocks <- function(src, scratch, block_cells) {
  dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
  grid <- terra::rast(terra::rast(src$ppt$file[1]), nlyrs = 1)
  same_grid <- function(r) isTRUE(all.equal(as.vector(terra::ext(r)), as.vector(terra::ext(grid)), tolerance = 1e-7)) &&
    all(dim(r)[1:2] == dim(grid)[1:2])
  first <- read_daily_matrix(src$ppt$file[1])
  cells <- which(rowSums(!is.na(first)) > 0)
  blocks <- split(cells, (seq_along(cells) - 1) %/% block_cells + 1)
  out <- list(grid = grid, cells = cells, blocks = blocks)
  gm <- terra::rast(src$pet$file[1]); gm_ext <- as.vector(terra::ext(gm))
  wt <- bilinear_weights(gm, grid)
  for (var in c("ppt", "pet")) {
    con <- lapply(seq_along(blocks), function(b) file(file.path(scratch, sprintf("%s_%d.bin", var, b)), "wb"))
    dates <- list()
    tryCatch(for (i in seq_len(nrow(src[[var]]))) {
      r <- terra::rast(src[[var]]$file[i]); y <- src[[var]]$year[i]
      d <- file_dates(r, y)
      if (var == "ppt" && !same_grid(r)) stop("PRISM grid changed in ", basename(src$ppt$file[i]))
      if (var == "pet" && !isTRUE(all.equal(as.vector(terra::ext(r)), gm_ext, tolerance = 1e-7))) stop("gridMET grid changed in ", basename(src$pet$file[i]))
      m <- read_daily_matrix(src[[var]]$file[i], r)
      # every day of the year up to the file's last one; days left out of the file are missing values
      all_days <- seq(as.Date(sprintf("%d-01-01", y)), if (i < nrow(src[[var]])) as.Date(sprintf("%d-12-31", y)) else max(d), by = "day")
      if (length(d) < length(all_days)) drought_log(var, " ", y, ": ", length(all_days) - length(d), " day(s) missing from the file")
      m <- m[, match(all_days, d), drop = FALSE]
      for (b in seq_along(blocks))
        writeBin(as.numeric(if (var == "ppt") m[blocks[[b]], ] else bilinear_apply(m, wt, blocks[[b]])), con[[b]], size = 4)
      dates[[i]] <- all_days
    }, finally = lapply(con, close))
    out[[var]] <- do.call(c, dates)
    drought_log(var, " read, ", format(min(out[[var]])), " to ", format(max(out[[var]])))
  }
  out
}

read_block <- function(scratch, var, b, n_cells, n_days) {
  v <- readBin(file.path(scratch, sprintf("%s_%d.bin", var, b)), "numeric", n_cells * n_days, size = 4)
  if (length(v) != n_cells * n_days) stop("scratch file for ", var, " block ", b, " is incomplete")
  v[is.nan(v)] <- NA
  matrix(v, n_cells)
}

# ---- Index values ---------------------------------------------------------------------------------

missing_int <- -32768L

# All indices and windows of one block -> scratch/<index_window>_<block>.bin, 16-bit integers (x 1000)
drought_block <- function(b, k, s, scratch) {
  n <- length(k$blocks[[b]])
  days <- list(spi = k$ppt, spei = drought_spei_days(k), eddi = k$pet)
  for (ix in s$indices) {
    x <- if (ix == "eddi") read_block(scratch, "pet", b, n, length(k$pet)) else read_block(scratch, "ppt", b, n, length(k$ppt))
    if (ix == "spei") {
      pet <- read_block(scratch, "pet", b, n, length(k$pet))
      x <- x[, match(days$spei, k$ppt), drop = FALSE] - pet[, match(days$spei, k$pet), drop = FALSE]
      rm(pet)
    }
    for (w in s$windows) {
      z <- round(1000 * drought_index(ix, x, days[[ix]], w, s$baseline_years, s$pool_days))
      z[is.na(z)] <- missing_int
      writeBin(as.integer(z), file.path(scratch, sprintf("%s_%d.bin", drought_name(ix, w), b)), size = 2)
      rm(z)
    }
  }
  TRUE
}

# Days with both rain and evapotranspiration
drought_spei_days <- function(k) k$ppt[k$ppt %in% k$pet]

# One year of one index, cells x days (all grid cells), from the scratch files
collect_year <- function(name, k, dates, year, scratch) {
  j <- which(format(dates, "%Y") == year)
  m <- matrix(NA_real_, terra::ncell(k$grid), length(j))
  for (b in seq_along(k$blocks)) {
    n <- length(k$blocks[[b]])
    con <- file(file.path(scratch, sprintf("%s_%d.bin", name, b)), "rb")
    seek(con, (j[1] - 1) * n * 2)
    v <- readBin(con, "integer", n * length(j), size = 2); close(con)
    v[v == missing_int] <- NA
    m[k$blocks[[b]], ] <- v / 1000
  }
  m
}

# Same layout as the PRISM files: lon, lat (north to south), time; readable by terra, ncdf4 and Python
write_drought_nc <- function(m, grid, dates, file, name, longname) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  lon <- ncdf4::ncdim_def("longitude", "degrees_east", terra::xFromCol(grid, seq_len(ncol(grid))))
  lat <- ncdf4::ncdim_def("latitude", "degrees_north", terra::yFromRow(grid, seq_len(nrow(grid))))
  time <- ncdf4::ncdim_def("time", "days since 1970-01-01", as.integer(dates), calendar = "standard")
  v <- ncdf4::ncvar_def(name, "1", list(lon, lat, time), missval = missing_int, longname = longname, prec = "short",
                        compression = 5, chunksizes = c(ncol(grid), nrow(grid), min(31, length(dates))))
  crs <- ncdf4::ncvar_def("crs", "", list(), prec = "integer")
  part <- sub("\\.nc$", ".part.nc", file)
  nc <- ncdf4::nc_create(part, list(v, crs), force_v4 = TRUE)
  m <- round(m * 1000); m[is.na(m)] <- missing_int
  ncdf4::ncvar_put(nc, v, array(as.integer(m), c(ncol(grid), nrow(grid), length(dates))))
  ncdf4::ncatt_put(nc, v, "scale_factor", 0.001, prec = "double")
  ncdf4::ncatt_put(nc, v, "grid_mapping", "crs")
  ncdf4::ncatt_put(nc, "crs", "grid_mapping_name", "latitude_longitude")
  ncdf4::ncatt_put(nc, "crs", "crs_wkt", terra::crs(grid))
  ncdf4::ncatt_put(nc, "crs", "spatial_ref", terra::crs(grid))
  ncdf4::nc_close(nc)
  file.rename(part, file)
}

drought_label <- function(ix, w, s) sprintf("%s, %d days ending on the date, baseline %d-%d", toupper(ix), w, s$baseline_years[1], s$baseline_years[2])

# ---- The build -----------------------------------------------------------------------------------------

build_drought <- function(overwrite = FALSE, years = NULL) {
  s <- drought_settings()
  src <- drought_sources(years)
  out_dir <- data_path("drought"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  by <- s$baseline_years
  for (v in names(src)) if (min(src[[v]]$year) > by[1] || max(src[[v]]$year) < by[2]) stop(v, ": the files don't cover the baseline years ", by[1], "-", by[2])

  # done already? same settings, and every output newer than every input
  stamp <- c(paste("indices:", paste(s$indices, collapse = " ")), paste("windows:", paste(s$windows, collapse = " ")),
             paste("baseline:", by[1], by[2]), paste("pool_days:", s$pool_days),
             vapply(names(src), function(v) sprintf("%s: %d-%d", v, min(src[[v]]$year), max(src[[v]]$year)), ""))
  sf <- file.path(out_dir, "settings.txt")
  bnd <- c(study_area_file("exploratory"), vapply(c(4000, 3000), function(k) study_area_file("official", k), ""))
  if (!overwrite && file.exists(sf) && identical(readLines(sf), unname(stamp)) &&
      file.mtime(sf) >= max(file.mtime(c(src$ppt$file, src$pet$file, bnd[file.exists(bnd)])))) {
    drought_log("Drought indices are up to date"); return(invisible(FALSE))
  }
  unlink(sf)                                           # written last, so an interrupted run starts over

  scratch <- file.path(s$scratch_dir %||% out_dir, "scratch")
  unlink(scratch, recursive = TRUE); on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  k <- drought_blocks(src, scratch, s$block_cells)
  drought_log(length(k$cells), " cells in ", length(k$blocks), " blocks")
  workers <- if (.Platform$OS.type == "windows") 1 else min(s$workers, length(k$blocks))
  one <- function(b) { r <- drought_block(b, k, s, scratch); drought_log("  block ", b, " of ", length(k$blocks)); r }
  ok <- parallel::mclapply(seq_along(k$blocks), one, mc.cores = workers, mc.preschedule = FALSE)
  bad <- !vapply(ok, isTRUE, TRUE)
  if (any(bad)) stop("block ", which(bad)[1], " failed: ", paste(as.character(ok[[which(bad)[1]]]), collapse = " "),
                     " (out of memory? lower drought: workers or block_cells in config_local.yml)")

  zc <- season_zone_cells(k$grid)
  dir.create(file.path(out_dir, "zones"), showWarnings = FALSE)
  for (ix in s$indices) for (w in s$windows) {
    name <- drought_name(ix, w)
    dates <- switch(ix, spi = k$ppt, spei = drought_spei_days(k), eddi = k$pet)
    z <- list()
    for (y in unique(format(dates, "%Y"))) {
      m <- collect_year(name, k, dates, y, scratch); d <- dates[format(dates, "%Y") == y]
      write_drought_nc(m, k$grid, d, drought_file(ix, w, y), name, drought_label(ix, w, s))
      for (zone in names(zc)) {
        v <- m[zc[[zone]], , drop = FALSE]; n <- colSums(!is.na(v)); n[n < length(zc[[zone]]) / 2] <- NA
        z[[length(z) + 1]] <- data.frame(date = format(d), zone = zone, mean = round(colSums(v, na.rm = TRUE) / n, 3),
                                         share_low = round(colSums(v <= -1, na.rm = TRUE) / n, 3),
                                         share_high = round(colSums(v >= 1, na.rm = TRUE) / n, 3))
      }
    }
    utils::write.csv(do.call(rbind, z), file.path(out_dir, "zones", paste0(name, ".csv")), row.names = FALSE)
    drought_log(name, " written")
  }
  writeLines(stamp, sf)
  write_data_readme(out_dir, "Drought indices (SPI, SPEI, EDDI), daily, PRISM 4 km grid", "derived: PRISM ppt and gridMET pet",
                    paste("baseline", by[1], "to", by[2]), call = "R/run_drought.R",
                    notes = "One NetCDF per index, window and year. A day's value covers the window ending that day. SPI and SPEI: positive = wet. EDDI: positive = dry.")
  invisible(TRUE)
}

# ---- Reading the results ---------------------------------------------------------------------------------

# Index values at points and dates, one row per point, one column per index and window.
# days_before = 1 (default) reads the value of the day before, so the weather of the day itself is not in it. A PRISM day
# ends at 5 am on its date, so use 0 to include rain up to the morning of the date.
drought_at <- function(lon, lat, date, names = NULL, days_before = 1) {
  s <- drought_settings()
  if (is.null(names)) names <- as.vector(outer(s$windows, s$indices, function(w, i) drought_name(i, w)))
  day <- as.Date(date) - days_before
  if (length(lon) != length(day) || length(lat) != length(day)) stop("drought_at: lon, lat and date must have the same length")
  yr <- as.integer(format(day, "%Y"))
  out <- as.data.frame(matrix(NA_real_, length(day), length(names), dimnames = list(NULL, names)))
  cell <- NULL
  for (n in names) for (y in sort(unique(yr))) {
    f <- data_path("drought", n, sprintf("%s_%d.nc", n, y))
    if (!file.exists(f)) next
    r <- terra::rast(f)
    if (is.null(cell)) cell <- terra::cellFromXY(r, cbind(lon, lat))
    i <- which(yr == y & !is.na(cell))
    out[[n]][i] <- read_daily_matrix(f, r)[cbind(cell[i], match(day[i], file_dates(r, y)))]
  }
  out
}

# Daily means of one index over the zones (Study area, Arizona part, ...): date, zone, mean, share_low, share_high
read_drought_zones <- function(index, window) {
  f <- data_path("drought", "zones", paste0(drought_name(index, window), ".csv"))
  if (!file.exists(f)) return(NULL)
  z <- utils::read.csv(f, stringsAsFactors = FALSE); z$date <- as.Date(z$date); z
}
