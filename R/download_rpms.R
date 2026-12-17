# Rangeland Production Monitoring Service (RPMS), Rigge-based 30 m rasters, as published: a given
# fine-fuel input for climate -> fuel analyses, not something we model or correct ourselves.
#
# Source: https://rpms.fuelcast.net/ (Cloudflare R2, public, no key; HTTP range requests work).
# One CONUS Cloud-Optimized GeoTIFF per product and period, ~9-11 GB each, 2016 onward:
#   rpms-<product>-<year>.tif          annual
#   rpms-<product>-<year>-Q<n>.tif     quarterly (Q1-Q4)
#   rpms-<product>-<year>-Q<n>C.tif    extra quarter versions; so far only 2026 Q2C (meaning not
#                                      documented in the catalog; see the catalog page and README)
# Products: ndvi (NDVI) and ppa ("Peak Production All").
# The list of files is not hard-coded: rpms_inventory() asks the server (HEAD request) for every
# product x year x period in config.yml rpms:, so files added later (e.g. 2026 Q3, posted
# 2026-10-02 and missing from the catalog markdown of 2026-12) are picked up on the next run.
#
# What the files hold (read from the file headers, 2026-12-17):
#   EPSG:5070 (NAD83 / CONUS Albers), 30 m, 115597 x 99344 pixels, one band, Int16, DEFLATE,
#   512 x 512 tiles, 8 overviews. No nodata tag and no scale/offset or units in the metadata;
#   -9999 is used as nodata. NDVI is stored x 10000 (values up to ~9800). PPA values look like
#   lbs/acre (RPMS convention), not confirmed by the provider.
#
# The script never downloads whole files: GDAL reads only the tiles over our area through
# /vsicurl/ (HTTP range requests), like R/download_rap.R. Pixels are copied on the native
# Albers grid, never resampled. Area (config rpms: domain):
#   exploratory (default): window around the exploratory polygon + rpms: buffer_km, pixels
#     outside that buffered polygon set to nodata.
#   bbox: the whole download box (config bbox), no mask.
# The exploratory polygon must be on the machine (datasets: study_area).
#
# Files, in datasets: rpms (raw):
#   <product>/rpms_<product>_<year>_<period>.tif   period = annual, Q1..Q4, Q2C, ...; Int16, nodata -9999,
#                                                  values as published (NDVI x 10000)
#   remote_files.csv    size and Last-Modified of each remote file read (catches later revisions)
#   inventory.csv       what the server had at the last run
#   download_log.txt, README.md
# and in datasets: rpms_4km (processed), a convenience copy on the PRISM 4 km grid:
#   rpms_<product>_4km_<year>_<period>.tif   band value (NDVI as a real NDVI, i.e. / 10000; PPA as
#     published) = mean of valid 30 m pixels per PRISM cell, and valid_frac.
#
# Where files go: data_path("rpms"). On nimbus put it on the Seagate in config_local.yml
# (under default: datasets:):
#     rpms: { dir: "/mnt/seagate/sonoran-fire-climate/rpms" }
#
# Usage (on nimbus or the laptop; the cloud sandbox can't reach rpms.fuelcast.net):
#   source("R/download_rpms.R")
#   rpms_inventory()                                   # what is on the server (no download)
#   get_rpms(years = 2024, periods = "annual")         # quick test: 2 files
#   get_rpms()                                         # everything (resumes; skips finished files)
#   get_rpms(update = TRUE)                            # also re-read files revised on the server
#   build_rpms_4km()                                   # PRISM-grid copy
# Headless: Rscript R/run_rpms_download.R (see that file).

source(here::here("R/setup.R"))
suppressPackageStartupMessages({
  library(terra)
  library(sf)
})

rpms_products <- list(
  ndvi = list(label = "NDVI", scale = 1e-4, units = "NDVI (stored x 10000)"),
  ppa  = list(label = "Peak production (all)", scale = 1, units = "lbs/acre (assumed)")
)
rpms_nodata <- -9999

rpms_cfg <- function(cfg = load_config()) {
  r <- cfg$rpms %||% list()
  r$base_url <- sub("/$", "", r$base_url %||% "https://rpms.fuelcast.net")
  r$products <- unlist(r$products %||% c("ndvi", "ppa"))
  r$periods <- unlist(r$periods %||% c("annual", "Q1", "Q2", "Q3", "Q4", "Q1C", "Q2C", "Q3C", "Q4C"))
  r$start_year <- r$start_year %||% 2016
  r$domain <- r$domain %||% "exploratory"
  r$buffer_km <- r$buffer_km %||% 5
  r$retries <- r$retries %||% 4
  r$workers <- r$workers %||% 4
  r$gdal_cache_mb <- r$gdal_cache_mb %||% 1024
  r
}

rpms_log <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste0(...))
  message(line)
  f <- data_path("rpms", "download_log.txt")
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  cat(line, "\n", file = f, append = TRUE, sep = "")
}

rpms_url <- function(product, year, period, rc = rpms_cfg()) {
  sfx <- if (period == "annual") "" else paste0("-", period)
  sprintf("%s/rpms-%s-%d%s.tif", rc$base_url, product, year, sfx)
}

rpms_file <- function(product, year, period, cfg = load_config()) {
  data_path("rpms", product, sprintf("rpms_%s_%d_%s.tif", product, year, period), cfg = cfg)
}

# Last-Modified and size of a remote file (HEAD request); NA if it doesn't exist.
rpms_remote_info <- function(url) {
  h <- tryCatch(curlGetHeaders(url, timeout = 60), error = function(e) character(0))
  st <- attr(h, "status") %||% NA
  get <- function(k) {
    v <- grep(paste0("^", k, ":"), h, ignore.case = TRUE, value = TRUE)
    if (length(v)) trimws(sub("^[^:]+:", "", v[length(v)])) else NA_character_
  }
  if (is.na(st) || st != 200) return(list(size = NA_real_, modified = NA_character_))
  list(size = as.numeric(get("Content-Length")), modified = get("Last-Modified"))
}

# Every product x year x period on the server (HEAD requests, ~200 for 2016-2026, < 1 min).
rpms_inventory <- function(products = NULL, years = NULL, periods = NULL, cfg = load_config()) {
  rc <- rpms_cfg(cfg)
  products <- products %||% rc$products
  years <- years %||% seq(rc$start_year, as.integer(format(Sys.Date(), "%Y")))
  periods <- periods %||% rc$periods
  g <- expand.grid(period = periods, year = years, product = products, stringsAsFactors = FALSE)
  g <- g[c("product", "year", "period")]
  g$url <- mapply(rpms_url, g$product, g$year, g$period, MoreArgs = list(rc = rc))
  info <- lapply(g$url, rpms_remote_info)
  g$remote_size <- vapply(info, function(i) i$size, 0)
  g$remote_modified <- vapply(info, function(i) i$modified, "")
  g <- g[!is.na(g$remote_size), ]
  rownames(g) <- NULL
  f <- data_path("rpms", "inventory.csv", cfg = cfg)
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(g, f, row.names = FALSE)
  if (nrow(g)) {
    rpms_log(sprintf("Server inventory: %d files (%s), %.0f GB in total on the server",
                     nrow(g), paste(table(g$product), names(table(g$product)), collapse = ", "),
                     sum(g$remote_size) / 1e9))
  } else rpms_log("Server inventory: no files found at ", rc$base_url)
  g
}

# GDAL settings for windowed reads of big remote GeoTIFFs (same as RAP).
# GDAL stays single-threaded inside R: with GDAL_NUM_THREADS, a warning raised on a GDAL thread
# calls back into R (sf's error handler) and R aborts with "C stack usage ... too close to the
# limit", then the worker hangs (nimbus, 2026-12-16, RAP download). Speed comes from rpms: workers.
rpms_gdal_options <- function(rc = rpms_cfg()) {
  c(GDAL_DISABLE_READDIR_ON_OPEN = "EMPTY_DIR",
    CPL_VSIL_CURL_ALLOWED_EXTENSIONS = ".tif",
    GDAL_HTTP_MULTIRANGE = "YES",
    GDAL_HTTP_MERGE_CONSECUTIVE_RANGES = "YES",
    GDAL_HTTP_MULTIPLEX = "YES",
    GDAL_HTTP_VERSION = "2",
    GDAL_CACHEMAX = as.character(rc$gdal_cache_mb),
    CPL_VSIL_CURL_CHUNK_SIZE = "1048576",
    GDAL_HTTP_MAX_RETRY = "5",
    GDAL_HTTP_RETRY_DELAY = "15",
    GDAL_HTTP_TIMEOUT = "300",
    GDAL_HTTP_LOW_SPEED_TIME = "120",
    GDAL_HTTP_LOW_SPEED_LIMIT = "1000",
    VSI_CACHE = "TRUE", VSI_CACHE_SIZE = "100000000")
}

# Mask polygon and read window, in the files' CRS (EPSG:5070).
rpms_domain <- function(cfg = load_config(), rc = rpms_cfg(cfg)) {
  b <- cfg$bbox
  box <- sf::st_as_sfc(sf::st_bbox(c(xmin = b$xmin, ymin = b$ymin, xmax = b$xmax, ymax = b$ymax), crs = 4326))
  box <- sf::st_transform(sf::st_segmentize(box, 0.05), 5070)
  if (identical(rc$domain, "bbox")) {
    w <- sf::st_bbox(box)
    return(list(window = c(xmin = w[["xmin"]], ymin = w[["ymin"]], xmax = w[["xmax"]], ymax = w[["ymax"]]),
                mask = NULL, label = "download box"))
  }
  a <- study_area_sf("exploratory", cfg = cfg)
  if (is.null(a)) {
    stop("Exploratory polygon not found: ", study_area_file("exploratory", cfg = cfg),
         "\nCopy Sonoran_Fire_Study_Area.gpkg there (no script downloads it), or set rpms: domain: bbox.",
         call. = FALSE)
  }
  m <- sf::st_transform(sf::st_union(a), 5070)
  if (rc$buffer_km > 0) m <- sf::st_buffer(m, rc$buffer_km * 1000)
  w <- sf::st_bbox(m)
  list(window = c(xmin = w[["xmin"]], ymin = w[["ymin"]], xmax = w[["xmax"]], ymax = w[["ymax"]]),
       mask = m, label = sprintf("exploratory polygon + %s km buffer", rc$buffer_km))
}

# TRUE if a finished file covers the expected read window (within 2 pixels)
rpms_file_matches <- function(f, window) {
  r <- tryCatch(terra::rast(f), error = function(e) NULL)
  if (is.null(r)) return(FALSE)
  e <- as.vector(terra::ext(r))
  all(abs(e - c(window[["xmin"]], window[["xmax"]], window[["ymin"]], window[["ymax"]])) < 2 * max(terra::res(r)))
}

# One file: window read over HTTP into a local temp file, then mask and write.
get_rpms_file <- function(product, year, period, overwrite = FALSE, cfg = load_config()) {
  rc <- rpms_cfg(cfg)
  out <- rpms_file(product, year, period, cfg)
  dom <- rpms_domain(cfg, rc)
  if (file.exists(out) && !overwrite) {
    if (rpms_file_matches(out, dom$window)) return(invisible(list(out = out)))
    rpms_log(product, " ", year, " ", period, ": file on disk covers a different area (old settings); reading again")
  }
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  url <- rpms_url(product, year, period, rc)
  info <- rpms_remote_info(url)
  if (is.na(info$size)) stop("RPMS ", product, " ", year, " ", period, " not found at ", url)
  tmpdir <- data_path("rpms", "tmp", cfg = cfg)
  dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)
  terra::terraOptions(tempdir = tmpdir, progress = 0)   # not /tmp (small RAM disk on nimbus)
  rpms_log(product, " ", year, " ", period, ": reading")
  w <- dom$window
  tmp <- tempfile(sprintf("rpms_%s_%d_%s_", product, year, period), tmpdir = dirname(out), fileext = ".tif")
  on.exit(unlink(tmp), add = TRUE)
  t0 <- Sys.time()
  ok <- FALSE
  for (i in seq_len(rc$retries)) {
    ok <- tryCatch({
      src <- if (grepl("^https?://", url)) paste0("/vsicurl/", url) else url   # local path: tests
      unlink(tmp)
      # -projwin selects whole source pixels: a straight copy on the native 30 m grid.
      # The source has no nodata tag; -a_nodata marks -9999 as nodata.
      sf::gdal_utils("translate", source = src, destination = tmp,
                     options = c("-projwin", w[["xmin"]], w[["ymax"]], w[["xmax"]], w[["ymin"]],
                                 "-a_nodata", as.character(rpms_nodata),
                                 "-co", "COMPRESS=DEFLATE", "-co", "PREDICTOR=2", "-co", "TILED=YES",
                                 "-co", "BIGTIFF=IF_SAFER"),
                     config_options = rpms_gdal_options(rc))
      if (!file.exists(tmp) || file.size(tmp) == 0) stop("GDAL wrote no file")
      TRUE
    }, error = function(e) { rpms_log("  ", product, " ", year, " ", period, " attempt ", i, " failed: ",
                                      conditionMessage(e)); FALSE })
    if (ok) break
    Sys.sleep(60 * i)
  }
  if (!ok) stop("Could not read ", url)
  r <- terra::rast(tmp)
  if (terra::nlyr(r) != 1) stop(url, " has ", terra::nlyr(r), " bands, expected 1")
  names(r) <- product
  part <- sub("\\.tif$", ".part.tif", out)
  wopt <- list(datatype = "INT2S", NAflag = rpms_nodata, names = product,
               gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2", "TILED=YES", "BIGTIFF=IF_SAFER"))
  if (is.null(dom$mask)) {
    terra::writeRaster(r, part, overwrite = TRUE, wopt = wopt)
  } else {
    terra::mask(r, terra::vect(dom$mask), filename = part, overwrite = TRUE, wopt = wopt)
  }
  file.rename(part, out)
  rpms_log(sprintf("%s %d %s: %.2f GB in %.1f min (%s)", product, year, period, file.size(out) / 2^30,
                   as.numeric(difftime(Sys.time(), t0, units = "mins")), dom$label))
  invisible(list(out = out, product = product, year = year, period = period, url = url, info = info))
}

rpms_remote_log <- function(res, cfg = load_config()) {
  res <- Filter(function(r) is.list(r) && !is.null(r$info), res)
  if (!length(res)) return(invisible())
  f <- data_path("rpms", "remote_files.csv", cfg = cfg)
  old <- if (file.exists(f)) utils::read.csv(f, stringsAsFactors = FALSE) else NULL
  new <- do.call(rbind, lapply(res, function(r) data.frame(
    product = r$product, year = r$year, period = r$period, url = r$url, remote_size = r$info$size,
    remote_modified = r$info$modified, read_on = format(Sys.time(), "%Y-%m-%d %H:%M"),
    stringsAsFactors = FALSE)))
  if (!is.null(old)) old <- old[!paste(old$product, old$year, old$period) %in% paste(new$product, new$year, new$period), ]
  out <- rbind(old, new)
  utils::write.csv(out[order(out$product, out$year, out$period), ], f, row.names = FALSE)
}

# Files on disk whose remote copy changed (size or Last-Modified) since we read them.
rpms_changed <- function(inv, cfg = load_config()) {
  f <- data_path("rpms", "remote_files.csv", cfg = cfg)
  if (!file.exists(f) || nrow(inv) == 0) return(inv[0, ])
  x <- utils::read.csv(f, stringsAsFactors = FALSE)
  m <- merge(inv, x[c("product", "year", "period", "remote_size", "remote_modified")],
             by = c("product", "year", "period"), suffixes = c("", "_read"))
  m[m$remote_size != m$remote_size_read | m$remote_modified != m$remote_modified_read, names(inv)]
}

# One job (a row of the jobs table); errors are logged and returned, not raised.
rpms_job <- function(j, cfg = load_config()) {
  tryCatch(get_rpms_file(j$product, j$year, j$period, overwrite = j$overwrite, cfg = cfg),
           error = function(e) {
             rpms_log("FAILED ", j$product, " ", j$year, " ", j$period, ": ", conditionMessage(e))
             list(error = conditionMessage(e))
           })
}

# Read every file on the server for the given products/years/periods. Resumable: finished files
# are skipped. update = TRUE also re-reads files the provider revised since we read them (the
# current year's files are revised as the season goes on, e.g. 2026 Q2 on 2026-10-02).
get_rpms <- function(products = NULL, years = NULL, periods = NULL, update = FALSE, cfg = load_config()) {
  rc <- rpms_cfg(cfg)
  dom <- rpms_domain(cfg, rc)   # fails early if the polygon is missing
  inv <- rpms_inventory(products, years, periods, cfg)
  if (nrow(inv) == 0) stop("No RPMS files found on the server for this selection")
  changed <- rpms_changed(inv, cfg)
  ch_key <- paste(changed$product, changed$year, changed$period)
  if (nrow(changed) && !update)
    rpms_log(nrow(changed), " file(s) revised on the server since we read them (",
             paste(ch_key, collapse = ", "), "); run the update step to re-read them")
  done <- vapply(seq_len(nrow(inv)), function(i) {
    f <- rpms_file(inv$product[i], inv$year[i], inv$period[i], cfg)
    file.exists(f) && rpms_file_matches(f, dom$window) &&
      !(update && paste(inv$product[i], inv$year[i], inv$period[i]) %in% ch_key)
  }, TRUE)
  jobs <- inv[!done, , drop = FALSE]
  if (nrow(jobs) == 0) { rpms_log("Nothing to read: all ", nrow(inv), " files on disk"); rpms_write_readme(cfg); return(invisible(TRUE)) }
  jobs$overwrite <- paste(jobs$product, jobs$year, jobs$period) %in% ch_key
  nw <- min(rc$workers, nrow(jobs))
  rpms_log(nrow(jobs), " files to read (", nrow(inv) - nrow(jobs), " already on disk), ", nw, " at a time")
  # PSOCK workers (fresh R processes), not fork: GDAL's state doesn't survive forking.
  # outfile = "": workers' log lines show in this console as each file finishes.
  res <- if (nw > 1) {
    cl <- parallel::makePSOCKcluster(nw, outfile = "")
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, function(root) { setwd(root); source(file.path(root, "R/download_rpms.R")); NULL },
                          here::here())
    parallel::clusterApplyLB(cl, split(jobs, seq_len(nrow(jobs))), rpms_job, cfg = cfg)
  } else lapply(split(jobs, seq_len(nrow(jobs))), rpms_job, cfg = cfg)
  rpms_remote_log(res, cfg)
  failed <- Filter(function(r) !is.list(r) || !is.null(r$error), res)
  rpms_write_readme(cfg)
  if (length(failed)) stop(length(failed), " of ", nrow(jobs), " files failed (see download_log.txt); run again to retry them")
  invisible(TRUE)
}

# ---- PRISM 4 km convenience copy -------------------------------------------------------

# PRISM template grid: a PRISM file on this machine if there is one, else the PRISM 4 km
# lattice (1/24 deg, NAD83) cropped to the download box.
rpms_prism_template <- function(cfg = load_config()) {
  f <- list.files(data_path("prism", cfg = cfg), "\\.nc$", recursive = TRUE, full.names = TRUE)
  if (length(f)) return(terra::rast(f[1], lyrs = 1))
  g <- terra::rast(xmin = -125.0208333333, xmax = -66.4791666667, ymin = 24.0625, ymax = 49.9375,
                   resolution = 1 / 24, crs = "EPSG:4269")
  b <- cfg$bbox
  terra::crop(g, terra::ext(b$xmin, b$xmax, b$ymin, b$ymax), snap = "out")
}

# Mean of valid 30 m pixels per PRISM cell (NDVI scaled to real NDVI), plus valid_frac.
# Pixels are first averaged in Albers to ~990 m blocks (33 x 33 pixels, keeping counts), then
# projected to the PRISM grid with area weighting; much faster than projecting 30 m directly.
build_rpms_4km <- function(overwrite = FALSE, cfg = load_config()) {
  tmpdir <- data_path("rpms", "tmp", cfg = cfg)
  dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)
  terra::terraOptions(tempdir = tmpdir, progress = 0)
  on.exit(terra::tmpFiles(current = TRUE, remove = TRUE), add = TRUE)
  tmpl <- rpms_prism_template(cfg)
  out_dir <- data_path("rpms_4km", cfg = cfg)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fs <- list.files(data_path("rpms", cfg = cfg), "^rpms_[a-z]+_[0-9]{4}_[A-Za-z0-9]+\\.tif$",
                   recursive = TRUE, full.names = TRUE)
  for (f in fs) {
    nm <- sub("^rpms_([a-z]+)_([0-9]{4})_([A-Za-z0-9]+)\\.tif$", "\\1 \\2 \\3", basename(f))
    p <- strsplit(nm, " ")[[1]]
    out <- file.path(out_dir, sprintf("rpms_%s_4km_%s_%s.tif", p[1], p[2], p[3]))
    if (file.exists(out) && !overwrite && file.mtime(out) > file.mtime(f)) next
    r <- terra::rast(f) * (rpms_products[[p[1]]]$scale %||% 1)
    v <- !is.na(r)
    s <- terra::aggregate(terra::ifel(v, r, 0), fact = 33, fun = "sum")
    n <- terra::aggregate(v, fact = 33, fun = "sum")
    t <- terra::crop(tmpl, terra::project(terra::ext(r), terra::crs(r), terra::crs(tmpl)), snap = "out")
    s4 <- terra::project(s, t, method = "sum")
    n4 <- terra::project(n, t, method = "sum")
    full <- terra::project(terra::aggregate(v * 0 + 1, fact = 33, fun = "sum"), t, method = "sum")
    m <- s4 / n4
    vf <- n4 / full
    x <- c(m, vf)
    names(x) <- c(p[1], "valid_frac")
    x <- terra::mask(x, terra::classify(n4, cbind(0, NA)))
    terra::writeRaster(x, out, overwrite = TRUE,
                       wopt = list(datatype = "FLT4S", names = names(x), gdal = "COMPRESS=DEFLATE"))
    rpms_log("4 km: ", basename(out))
  }
  write_data_readme(
    out_dir, dataset = "RPMS NDVI and peak production on the PRISM 4 km grid (convenience copy)",
    source_url = "derived from datasets: rpms (R/download_rpms.R)",
    version = "RPMS (Rigge-based, rpms.fuelcast.net), as published",
    call = "R/download_rpms.R :: build_rpms_4km()",
    notes = paste0("Bands: value (mean of valid 30 m pixels in each PRISM cell; NDVI as real NDVI = stored / 10000; ",
                   "ppa as published, assumed lbs/acre) and valid_frac (share of the cell's 30 m pixels with data).\n",
                   "Cells with no RPMS data are NA."))
  invisible(out_dir)
}

rpms_write_readme <- function(cfg = load_config()) {
  rc <- rpms_cfg(cfg)
  dom <- tryCatch(rpms_domain(cfg, rc)$label, error = function(e) rc$domain)
  write_data_readme(
    data_path("rpms", cfg = cfg),
    dataset = "Rangeland Production Monitoring Service (RPMS), Rigge-based 30 m: NDVI and peak production, annual and quarterly",
    source_url = paste0(rc$base_url, "/ (catalog: docs/data_manifest.csv; files listed in inventory.csv)"),
    version = "as served; remote Last-Modified dates in remote_files.csv",
    call = "R/download_rpms.R :: get_rpms()",
    notes = paste0(
      "Area: ", dom, ". 30 m pixels copied as published on the native grid (EPSG:5070 NAD83 / CONUS Albers), not resampled.\n",
      "ndvi/: NDVI x 10000, Int16, nodata -9999. ppa/: peak production (all), assumed lbs/acre, Int16, nodata -9999.\n",
      "Periods: annual, Q1-Q4 (calendar quarters), and Q2C (2026 only; meaning not documented in the provider's catalog).\n",
      "The source files have no nodata, scale or units metadata; the values above were inferred from the data (2026-12-17).\n",
      "Current-year files are revised as the season goes on; run the update step to re-read them."))
}
