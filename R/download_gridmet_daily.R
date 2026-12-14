# Download gridMET daily grids (~4 km, 1/24 deg), clip to the study box, and save one
# NetCDF per variable per year:
#   <raw_dir>/gridmet/<var>/gridmet_<var>_daily_<year>.nc
#
# Source: Climatology Lab gridMET (Abatzoglou 2013), yearly files <var>_<year>.nc (1979-) at
#   https://www.northwestknowledge.net/metdata/data/ . Mirrors are listed in config.yml
#   (gridmet: file_bases); the script tries each in turn and remembers the one that works.
#   A host with a bad SSL certificate is skipped, never trusted.
# Each variable-year is one CONUS NetCDF (~50-150 MB). Like PRISM, the script downloads the
# full file, crops it to cfg$bbox locally and deletes it, keeping the native gridMET grid
# (not resampled). Optional (use_ncss: true in config.yml): ask the server's NetCDF Subset
# Service for just the study box first (a few MB per file), falling back to full files.
#
# Resumable: finished years are skipped. Files are written to *.part.nc and renamed only when
# complete, so an interrupted run never leaves a file that looks finished. The current year
# is partial on the server; it is re-downloaded on each run (set refresh_current = FALSE to skip).
#
# Usage:
#   source("R/download_gridmet_daily.R")
#   get_gridmet_year("erc", 2024)
#   get_gridmet_range(vars = c("erc", "bi"), years = 1979:2025)
# Headless: Rscript R/run_gridmet_download.R  (see that file)

source(here::here("R/setup.R"))
suppressPackageStartupMessages(library(terra))

# gridMET short name -> variable name inside the yearly file (needed for NCSS requests)
gridmet_vars <- c(
  pr     = "precipitation_amount",                      # mm
  tmmx   = "air_temperature",                           # K
  tmmn   = "air_temperature",                           # K
  rmax   = "relative_humidity",                         # %
  rmin   = "relative_humidity",                         # %
  sph    = "specific_humidity",                         # kg/kg
  vpd    = "mean_vapor_pressure_deficit",               # kPa
  vs     = "wind_speed",                                # m/s at 10 m
  th     = "wind_from_direction",                       # deg
  srad   = "surface_downwelling_shortwave_flux_in_air", # W/m2
  pet    = "potential_evapotranspiration",              # mm, grass reference
  etr    = "potential_evapotranspiration",              # mm, alfalfa reference
  erc    = "energy_release_component-g",                # NFDRS fuel model G
  bi     = "burning_index_g",                           # NFDRS fuel model G
  fm100  = "dead_fuel_moisture_100hr",                  # %
  fm1000 = "dead_fuel_moisture_1000hr"                  # %
)

# Timestamped progress log: to the console and appended to <raw_dir>/gridmet/download_log.txt
gridmet_log <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste0(...))
  message(line)
  log_file <- data_path("gridmet", "download_log.txt")
  dir.create(dirname(log_file), recursive = TRUE, showWarnings = FALSE)
  cat(line, "\n", file = log_file, append = TRUE, sep = "")
}

# All download routes, in order: server-side subsets (small) first, then full CONUS files.
# Each route is a URL plus what it is; endpoints come from cfg$gridmet (config.yml).
gridmet_routes <- function(var, year, cfg) {
  b <- cfg$bbox
  # temporal=all is required: without a time request NCSS returns only the last day.
  # Each file holds one year, so "all" = that year (or year-to-date for the current year).
  q <- sprintf(paste0("?var=%s&north=%s&south=%s&west=%s&east=%s",
                      "&disableProjSubset=on&horizStride=1&temporal=all",
                      "&timeStride=1&accept=netcdf"),
               utils::URLencode(gridmet_vars[[var]], reserved = TRUE),
               b$ymax, b$ymin, b$xmin, b$xmax)
  fill <- function(base) sub("/$", "", gsub("<var>", var, base, fixed = TRUE))
  ncss <- if (isTRUE(cfg$gridmet$use_ncss)) unlist(cfg$gridmet$ncss_bases) else character(0)
  fb <- unlist(cfg$gridmet$file_bases)
  data.frame(
    base = c(ncss, fb),
    url = c(sprintf("%s/%s/%s_%d.nc%s", vapply(ncss, fill, ""), var, var, year, rep(q, length(ncss))),
            sprintf("%s/%s_%d.nc", vapply(unlist(cfg$gridmet$file_bases), fill, ""), var, year)),
    kind = c(rep("subset", length(ncss)), rep("full file", length(unlist(cfg$gridmet$file_bases)))),
    stringsAsFactors = FALSE)
}

# Remember which route worked so later files try it first (per R session).
.gridmet_state <- new.env()

# Errors that retrying the same server will not fix (bad certificate, unknown host, refused).
is_fatal_error <- function(msg) {
  grepl("SSL|certificate|resolve host|Could not resolve|Connection refused|404|Not Found|Timeout was reached|timed out",
        msg, ignore.case = TRUE)
}

# Download url to dest with retries. Returns TRUE if a plausible NetCDF arrived.
# timeout (s) caps each attempt: short for subsets so an unreachable host fails fast.
download_with_retry <- function(url, dest, cfg, min_bytes = 10000, timeout = 3600) {
  op <- options(timeout = timeout); on.exit(options(op), add = TRUE)
  for (attempt in seq_len(cfg$gridmet$retries)) {
    err <- NULL
    tryCatch(utils::download.file(url, dest, mode = "wb", quiet = TRUE, method = "libcurl"),
             error = function(e) err <<- conditionMessage(e),
             warning = function(w) err <<- conditionMessage(w))
    Sys.sleep(cfg$gridmet$pause_seconds)
    if (is.null(err) && file.exists(dest) && file.size(dest) >= min_bytes) return(TRUE)
    unlink(dest)
    if (is.null(err)) err <- "file too small (server error page?)"
    gridmet_log("    attempt ", attempt, " failed: ", sub("\\?.*?'", "?...'", err))
    if (is_fatal_error(err)) { gridmet_log("    not retrying this server"); break }
    if (attempt < cfg$gridmet$retries) Sys.sleep(30 * attempt)   # back off: 30 s, 60 s, ...
  }
  FALSE
}

# Dates from the file's time axis ("day", units "days since 1900-01-01"), read with ncdf4.
gridmet_dates <- function(path) {
  nc <- ncdf4::nc_open(path)
  on.exit(ncdf4::nc_close(nc))
  for (dm in nc$dim) {
    m <- regmatches(dm$units, regexec("^days since ([0-9]{4}-[0-9]{1,2}-[0-9]{1,2})", dm$units))[[1]]
    if (length(m) == 2) return(as.Date(m[2]) + floor(dm$vals))
  }
  as.Date(character(0))
}

# Open a downloaded file, crop to the bbox, load into memory, label layers by date.
read_crop_gridmet <- function(path, cfg) {
  r <- terra::rast(path)
  if (terra::nlyr(r) == 0) stop("no layers in ", basename(path))
  b <- cfg$bbox
  r <- terra::crop(r, terra::ext(b$xmin, b$xmax, b$ymin, b$ymax), snap = "out")
  r <- r * 1   # force into memory (applies scale/offset) before the source file is deleted
  d <- tryCatch(as.Date(terra::time(r)), error = function(e) NULL)
  if (length(d) != terra::nlyr(r) || anyNA(d)) d <- gridmet_dates(path)   # older terra misses the "day" axis
  if (length(d) != terra::nlyr(r)) stop("could not read dates from ", basename(path))
  terra::time(r) <- d
  names(r) <- format(d, "%Y-%m-%d")
  r
}

get_gridmet_year <- function(var, year, overwrite = FALSE, refresh_current = TRUE) {
  cfg <- load_config()
  if (!var %in% names(gridmet_vars)) stop("Unknown gridMET variable: ", var)
  out_dir <- data_path("gridmet", var)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_file <- file.path(out_dir, sprintf("gridmet_%s_daily_%d.nc", var, year))
  this_year <- as.integer(format(Sys.Date(), "%Y"))
  is_current <- year >= this_year
  expected <- if (is_current) NA else as.integer(as.Date(sprintf("%d-12-31", year)) -
                                                  as.Date(sprintf("%d-01-01", year))) + 1L
  if (file.exists(out_file) && !overwrite && !(is_current && refresh_current)) {
    n_have <- tryCatch(terra::nlyr(terra::rast(out_file)), error = function(e) 0L)
    if (is_current || n_have >= expected) {
      message("exists, skipping: ", basename(out_file)); return(invisible(out_file))
    }
    gridmet_log("  ", basename(out_file), " has ", n_have, " of ", expected, " days; downloading again")
  }

  tmp_dir <- file.path(tempdir(), paste0("gridmet_", var, "_", year))
  dir.create(tmp_dir, showWarnings = FALSE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  t0 <- Sys.time()

  # Try routes in order (subset servers, then full files), last working route first
  routes <- gridmet_routes(var, year, cfg)
  good <- .gridmet_state$good
  if (!is.null(good)) {
    first <- which(routes$base == good)
    routes <- routes[c(first, setdiff(seq_len(nrow(routes)), first)), ]
  }
  r <- NULL
  for (i in seq_len(nrow(routes))) {
    u <- routes$url[i]; how <- routes$kind[i]
    host <- sub("^[a-z]+://([^/]*).*", "\\1", u)
    dl <- file.path(tmp_dir, "download.nc")
    if (download_with_retry(u, dl, cfg, min_bytes = if (how == "subset") 1e4 else 1e6,
                            timeout = if (how == "subset") 300 else 3600)) {
      r <- tryCatch(read_crop_gridmet(dl, cfg), error = function(e) {
        gridmet_log("    unreadable from ", host, ": ", conditionMessage(e)); NULL })
      unlink(dl)
      if (!is.null(r) && how == "subset" && !is.na(expected) && terra::nlyr(r) < expected) {
        gridmet_log("    subset from ", host, " had only ", terra::nlyr(r), " of ", expected, " days")
        r <- NULL
      }
      if (!is.null(r)) {
        .gridmet_state$good <- routes$base[i]
        how <- paste(how, "from", host)
        break
      }
    }
    if (i < nrow(routes)) gridmet_log("  ", var, " ", year, ": ", routes$kind[i], " from ", host,
                                      " failed; trying next source")
  }
  if (is.null(r)) stop("gridMET ", var, " ", year, ": all download routes failed")

  # Completeness check: a past year should have every day
  d <- terra::time(r)
  short <- !is.na(expected) && terra::nlyr(r) < expected

  part <- sub("\\.nc$", ".part.nc", out_file)   # renamed when complete
  terra::writeCDF(r, part, varname = var, overwrite = TRUE, compression = 5,
                  longname = paste("gridMET daily", gridmet_vars[[var]]),
                  unit = terra::units(r)[1])
  file.rename(part, out_file)

  mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  gridmet_log(sprintf("  %s %d: %d days (%s to %s) via %s in %s min",
                      var, year, terra::nlyr(r), min(d), max(d), how, mins))
  if (short) {
    warning(var, " ", year, " has ", terra::nlyr(r), " of ", expected, " days")
    notify(sprintf("%s %d saved with %d of %d days", var, year, terra::nlyr(r), expected),
           title = "gridMET download: missing days", priority = "high", tags = "warning",
           important = FALSE)   # counts toward notify$max_per_run
  } else if (isTRUE(cfg$notify$per_year)) {
    notify(sprintf("%s %d done (%d days)", var, year, terra::nlyr(r)),
           title = "gridMET download", priority = "low")
  }
  invisible(out_file)
}

get_gridmet_range <- function(vars = load_config()$gridmet$vars,
                              years = 1979:as.integer(format(Sys.Date(), "%Y")),
                              refresh_current = TRUE) {
  for (v in vars) for (yr in years) get_gridmet_year(v, yr, refresh_current = refresh_current)
  cfg <- load_config()
  write_data_readme(
    data_path("gridmet"),
    dataset = "gridMET daily (~4 km, 1/24 deg), clipped to study bbox",
    source_url = paste0("NCSS subset from ", paste(unlist(cfg$gridmet$ncss_bases), collapse = " or "),
                        "; fallback full files from ", paste(unlist(cfg$gridmet$file_bases), collapse = " or "),
                        " (see download_log.txt for which served each file)"),
    version = "gridMET yearly files as served on download date (current year is provisional)",
    call = "R/download_gridmet_daily.R :: get_gridmet_range()",
    notes = paste0(
      "Clip box: ", paste(unlist(cfg$bbox), collapse = ", "), "\n",
      "One NetCDF per variable per year, native gridMET grid (WGS84 lon/lat), not resampled to PRISM.\n",
      "Units as served: temperatures in K, VPD in kPa, RH and fuel moisture in %, ERC/BI for NFDRS fuel model G.\n",
      "Variables: ", paste(sprintf("%s = %s", names(gridmet_vars), gridmet_vars), collapse = "; "), "\n",
      "Progress log: download_log.txt in this folder.\n",
      "Limitations: PRISM + NLDAS-2 blend; NFDRS indices use fuel model G (timber), not desert grass fuels; ",
      "recent days are provisional and revised; current year re-downloaded on each run."))
}
