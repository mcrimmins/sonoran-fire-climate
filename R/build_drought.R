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

# The yearly files of one variable: file, year
yearly_files <- function(key, var, years = NULL) {
  f <- list.files(data_path(key, var), "_[0-9]{4}\\.nc$", full.names = TRUE)
  f <- f[!grepl("\\.part\\.nc$", f)]
  y <- as.integer(sub(".*_([0-9]{4})\\.nc$", "\\1", f))
  d <- data.frame(file = f, year = y)[order(y), ]
  if (!is.null(years)) d <- d[d$year %in% years, ]
  if (!nrow(d)) stop("No ", key, " ", var, " files in ", data_path(key, var))
  if (any(diff(d$year) != 1)) stop(key, " ", var, ": years missing between ", min(d$year), " and ", max(d$year))
  d
}

drought_sources <- function(years = NULL) list(ppt = yearly_files("prism", "ppt", years), pet = yearly_files("gridmet", "pet", years))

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

# ---- Temporary files --------------------------------------------------------------------------

scratch_file <- function(scratch, name, b) file.path(scratch, sprintf("%s_%d.bin", name, b))

# R only warns when a write fails, for example on a full disk, and carries on. Stop at once instead.
scratch_failed <- function(scratch) {
  free <- free_gb(scratch)
  stop("could not write the temporary files in ", scratch, if (!is.na(free)) sprintf(" (%.1f GB free there now)", free),
       ". If the disk is full, make room or set drought: scratch_dir in config_local.yml to a folder on a larger disk", call. = FALSE)
}
write_scratch <- function(x, con, size, scratch) withCallingHandlers(writeBin(x, con, size = size), warning = function(w) scratch_failed(scratch))
check_scratch <- function(scratch, name, b, bytes) if (!isTRUE(file.size(scratch_file(scratch, name, b)) == bytes)) scratch_failed(scratch)

# Free space (GB) on the disk that holds `dir`; NA where df isn't available (Windows)
free_gb <- function(dir) {
  x <- tryCatch(suppressWarnings(system2("df", c("-Pk", shQuote(dir)), stdout = TRUE, stderr = FALSE)), error = function(e) character())
  if (length(x) < 2) return(NA_real_)
  as.numeric(strsplit(x[length(x)], " +")[[1]][4]) / 1024^2
}
same_disk <- function(a, b) {
  disk <- function(d) tail(suppressWarnings(system2("df", c("-Pk", shQuote(d)), stdout = TRUE, stderr = FALSE)), 1)
  identical(sub(".*% +", "", disk(a)), sub(".*% +", "", disk(b)))
}

# Space (GB) for n_cells cells: temporary files, and at most this much for the finished files (they are compressed)
drought_space <- function(src, s, n_cells) {
  days <- vapply(src, function(d) 365.25 * nrow(d), 0)
  idx <- sum(ifelse(s$indices == "eddi", days[["pet"]], days[["ppt"]])) * length(s$windows) * 2
  c(scratch = n_cells * (sum(days) * 4 + idx), output = n_cells * idx) / 1024^3
}

# Stop before starting when the disk is too small. Returns what the check found, as text.
check_space <- function(need_gb, dir, what) {
  free <- free_gb(dir)
  txt <- sprintf("%s: up to %.1f GB in %s, %s", what, need_gb, dir, if (is.na(free)) "free space unknown" else sprintf(if (free < 10) "%.1f GB free" else "%.0f GB free", free))
  if (!is.na(free) && free < need_gb) stop("Not enough disk space. ", txt, ". Make room, or set drought: scratch_dir in config_local.yml to a folder on a larger disk", call. = FALSE)
  txt
}

# Where the temporary files go. Not R's own temporary folder: that is often small, or in memory.
drought_scratch <- function(s, name = "scratch") {
  top <- s$scratch_dir %||% data_path("drought")
  dir.create(top, recursive = TRUE, showWarnings = FALSE)
  file.path(top, name)
}

# The PRISM grid, its cells with rain data, and those cells in blocks
drought_cells <- function(src, block_cells) {
  grid <- terra::rast(terra::rast(src$ppt$file[1]), nlyrs = 1)
  cells <- which(rowSums(!is.na(read_daily_matrix(src$ppt$file[1]))) > 0)
  list(grid = grid, cells = cells, blocks = split(cells, (seq_along(cells) - 1) %/% block_cells + 1))
}

# Cut the daily files into blocks of cells: scratch/<var>_<block>.bin, 4-byte numbers, one day after another.
# k is from drought_cells(); `only` = the block numbers to write (the test needs just one). Returns k with each variable's
# dates, and the seconds spent on the blocks themselves (the rest of the time is reading, the same for any number of blocks).
drought_blocks <- function(k, src, scratch, only = seq_along(k$blocks)) {
  dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
  out <- k; grid <- k$grid; blocks <- k$blocks; out$block_seconds <- 0
  same_grid <- function(r) isTRUE(all.equal(as.vector(terra::ext(r)), as.vector(terra::ext(grid)), tolerance = 1e-7)) &&
    all(dim(r)[1:2] == dim(grid)[1:2])
  gm <- terra::rast(src$pet$file[1]); gm_ext <- as.vector(terra::ext(gm))
  wt <- bilinear_weights(gm, grid)
  for (var in c("ppt", "pet")) {
    con <- lapply(only, function(b) file(scratch_file(scratch, var, b), "wb"))
    dates <- list()
    tryCatch(for (i in seq_len(nrow(src[[var]]))) {
      r <- terra::rast(src[[var]]$file[i]); y <- src[[var]]$year[i]
      d <- file_dates(r, y)
      if (var == "ppt" && !same_grid(r)) stop("PRISM grid changed in ", basename(src$ppt$file[i]))
      if (var == "pet" && !isTRUE(all.equal(as.vector(terra::ext(r)), gm_ext, tolerance = 1e-7))) stop("gridMET grid changed in ", basename(src$pet$file[i]))
      m <- read_daily_matrix(src[[var]]$file[i], r)
      # every day of the year up to the file's last one; days left out of the file are missing values
      all_days <- seq(as.Date(sprintf("%d-01-01", y)), if (i < nrow(src[[var]])) as.Date(sprintf("%d-12-31", y)) else max(d), by = "day")
      gap <- format(all_days[!all_days %in% d])
      if (length(gap)) drought_log(var, " ", y, ": ", length(gap), " day(s) missing from the file: ",
                                   paste(utils::head(gap, 5), collapse = ", "), if (length(gap) > 5) ", ...")
      m <- m[, match(all_days, d), drop = FALSE]
      t0 <- proc.time()[["elapsed"]]
      for (j in seq_along(only)) {
        cells <- blocks[[only[j]]]
        write_scratch(as.numeric(if (var == "ppt") m[cells, ] else bilinear_apply(m, wt, cells)), con[[j]], 4, scratch)
      }
      out$block_seconds <- out$block_seconds + proc.time()[["elapsed"]] - t0
      dates[[i]] <- all_days
    }, finally = suppressWarnings(lapply(con, close)))
    out[[var]] <- do.call(c, dates)
    for (b in only) check_scratch(scratch, var, b, length(blocks[[b]]) * length(out[[var]]) * 4)
    drought_log(var, " read, ", format(min(out[[var]])), " to ", format(max(out[[var]])))
  }
  out
}

read_block <- function(scratch, var, b, n_cells, n_days) {
  v <- readBin(scratch_file(scratch, var, b), "numeric", n_cells * n_days, size = 4)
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
      name <- drought_name(ix, w); con <- file(scratch_file(scratch, name, b), "wb")
      tryCatch(write_scratch(as.integer(z), con, 2, scratch), finally = suppressWarnings(close(con)))
      check_scratch(scratch, name, b, length(z) * 2)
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
    con <- file(scratch_file(scratch, name, b), "rb")
    seek(con, (j[1] - 1) * n * 2)
    v <- readBin(con, "integer", n * length(j), size = 2); close(con)
    v[v == missing_int] <- NA
    m[k$blocks[[b]], ] <- v / 1000
  }
  m
}

# Same layout as the PRISM files: lon, lat (north to south), time; readable by terra, ncdf4 and Python
# scale = size of one step of the 16-bit integers the values are stored as
write_drought_nc <- function(m, grid, dates, file, name, longname, units = "1", scale = 0.001) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  lon <- ncdf4::ncdim_def("longitude", "degrees_east", terra::xFromCol(grid, seq_len(ncol(grid))))
  lat <- ncdf4::ncdim_def("latitude", "degrees_north", terra::yFromRow(grid, seq_len(nrow(grid))))
  time <- ncdf4::ncdim_def("time", "days since 1970-01-01", as.integer(dates), calendar = "standard")
  v <- ncdf4::ncvar_def(name, units, list(lon, lat, time), missval = missing_int, longname = longname, prec = "short",
                        compression = 5, chunksizes = c(ncol(grid), nrow(grid), min(31, length(dates))))
  crs <- ncdf4::ncvar_def("crs", "", list(), prec = "integer")
  part <- sub("\\.nc$", ".part.nc", file)
  nc <- ncdf4::nc_create(part, list(v, crs), force_v4 = TRUE)
  m <- round(m / scale)
  if (any(abs(m) > 32767, na.rm = TRUE)) stop(basename(file), ": values too large for a step of ", scale)
  m[is.na(m)] <- missing_int
  ncdf4::ncvar_put(nc, v, array(as.integer(m), c(ncol(grid), nrow(grid), length(dates))))
  ncdf4::ncatt_put(nc, v, "scale_factor", scale, prec = "double")
  ncdf4::ncatt_put(nc, v, "grid_mapping", "crs")
  ncdf4::ncatt_put(nc, "crs", "grid_mapping_name", "latitude_longitude")
  ncdf4::ncatt_put(nc, "crs", "crs_wkt", terra::crs(grid))
  ncdf4::ncatt_put(nc, "crs", "spatial_ref", terra::crs(grid))
  ncdf4::nc_close(nc)
  file.rename(part, file)
}

drought_label <- function(ix, w, s) sprintf("%s, %d days ending on the date, baseline %d-%d", toupper(ix), w, s$baseline_years[1], s$baseline_years[2])

# Room for the full run, on the disk with the temporary files and the one with the results
check_full_space <- function(src, s, k) {
  gb <- drought_space(src, s, length(k$cells)); top <- dirname(drought_scratch(s)); out <- data_path("drought")
  if (is.na(free_gb(top)) || same_disk(top, out)) return(check_space(sum(gb), top, "Space for the full run"))
  c(check_space(gb[["scratch"]], top, "Space for the temporary files"), "; ", check_space(gb[["output"]], out, "for the results"))
}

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

  scratch <- drought_scratch(s)
  unlink(scratch, recursive = TRUE); on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  k <- drought_cells(src, s$block_cells)
  drought_log(length(k$cells), " cells in ", length(k$blocks), " blocks")
  drought_log(check_full_space(src, s, k))
  k <- drought_blocks(k, src, scratch)
  workers <- if (.Platform$OS.type == "windows") 1 else min(s$workers, length(k$blocks))
  one <- function(b) { r <- drought_block(b, k, s, scratch); drought_log("  block ", b, " of ", length(k$blocks)); r }
  ok <- parallel::mclapply(seq_along(k$blocks), one, mc.cores = workers, mc.preschedule = FALSE)
  bad <- !vapply(ok, isTRUE, TRUE)
  if (any(bad)) {
    why <- trimws(paste(as.character(ok[[which(bad)[1]]]), collapse = " "))
    memory <- why %in% c("", "NULL") || grepl("allocate", why)      # a worker killed by the system returns nothing
    stop("block ", which(bad)[1], " failed: ", why, if (memory) " (out of memory? lower drought: workers or block_cells in config_local.yml)")
  }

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
  daily_values_at("drought", names, lon, lat, as.Date(date) - days_before)
}

# The same for any dataset with files <name>/<name>_<year>.nc on the PRISM grid
daily_values_at <- function(key, names, lon, lat, day) {
  if (length(lon) != length(day) || length(lat) != length(day)) stop("lon, lat and date must have the same length")
  yr <- as.integer(format(day, "%Y"))
  out <- as.data.frame(matrix(NA_real_, length(day), length(names), dimnames = list(NULL, names)))
  cell <- NULL
  for (n in names) for (y in sort(unique(yr))) {
    f <- data_path(key, n, sprintf("%s_%d.nc", n, y))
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
