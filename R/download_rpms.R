# Rangeland Production Monitoring Service (RPMS), Rigge-based 30 m rasters, as published: a given
# fine-fuel input for climate -> fuel analyses, not something we model or correct ourselves.
#
# Source: https://rpms.fuelcast.net/ (Cloudflare R2, public, no key; HTTP range requests work).
# One CONUS Cloud-Optimized GeoTIFF per product and period, ~9-11 GB each, 2016 onward:
#   rpms-<product>-<year>.tif          annual
#   rpms-<product>-<year>-Q<n>.tif     quarterly (Q1-Q4): the peak value within each calendar quarter.
#                                      Annual = max(Q1-Q4) (exact at 100% of pixels, every year 2016-2025);
#                                      never sum quarters (catalog/rpms.qmd, "How to use")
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
#   masks/rap_tree_lt25pct_2022-2024.tif   tree-cover screen on the RPMS grid (build_rpms_tree_mask()):
#                       1 = RAP tree cover < 25% (keep), 0 = >= 25% (drop), NA = no RAP data
#   checks/<product>_quarters_vs_annual_*.csv   do the quarters add up to the annual layer? (rpms_quarter_check())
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
#   build_rpms_tree_mask()                             # < 25% tree cover screen (needs RAP cover 2022-2024)
#   rpms_quarter_check("ppa")                          # quarters vs annual
#   build_rpms_4km()                                   # PRISM-grid copy (screened)
#
# Screening for summaries (not applied to the raw files, which stay as published): negative and
# non-finite values are missing; pixels with >= 25% RAP tree cover are dropped (Reeves et al.
# 2025: production estimates unreliable under more canopy). Reference period for anomalies
# 2016-2025, a cell needs >= 8 valid years, percent of average only where the reference is
# >= 50 lbs/acre (config rpms:; same choices as Mike's Kaibab pilot).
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
  r$verify_points <- r$verify_points %||% 150
  r$tree_cover_max <- r$tree_cover_max %||% 25     # set to null in config to switch the screen off
  if (identical(r$tree_cover_max, "none")) r$tree_cover_max <- NULL
  r$tree_years <- unlist(r$tree_years %||% c(2022, 2024))
  r$reference_years <- unlist(r$reference_years %||% c(2016, 2025))
  r$min_valid_years <- r$min_valid_years %||% 8
  r$min_reference <- r$min_reference %||% 50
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
  # Box edges densified by hand (every 0.05 deg) so they stay correct after projecting to
  # Albers; sf::st_segmentize() on lon/lat needs the lwgeom package.
  ex <- seq(b$xmin, b$xmax, length.out = ceiling((b$xmax - b$xmin) / 0.05) + 1)
  ey <- seq(b$ymin, b$ymax, length.out = ceiling((b$ymax - b$ymin) / 0.05) + 1)
  ring <- rbind(cbind(ex, b$ymin), cbind(b$xmax, ey[-1]), cbind(rev(ex)[-1], b$ymax), cbind(b$xmin, rev(ey)[-1]))
  box <- sf::st_transform(sf::st_sfc(sf::st_polygon(list(unname(ring))), crs = 4326), 5070)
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
  gdal_warn <- character(0)
  for (i in seq_len(rc$retries)) {
    # From the 2nd attempt: HTTP/1.1 and no HEAD request (workarounds for range-request trouble)
    opts <- rpms_gdal_options(rc)
    if (i > 1) opts[c("GDAL_HTTP_VERSION", "CPL_VSIL_CURL_USE_HEAD")] <- c("1.1", "NO")
    ok <- tryCatch({
      src <- if (grepl("^https?://", url)) paste0("/vsicurl/", url) else url   # local path: tests
      unlink(tmp)
      gdal_warn <- character(0)
      # -projwin selects whole source pixels: a straight copy on the native 30 m grid.
      # The source has no nodata tag; -a_nodata marks -9999 as nodata.
      # GDAL errors during the read arrive as R warnings: keep them (logged below).
      withCallingHandlers(
        sf::gdal_utils("translate", source = src, destination = tmp,
                       options = c("-projwin", w[["xmin"]], w[["ymax"]], w[["xmax"]], w[["ymin"]],
                                   "-a_nodata", as.character(rpms_nodata),
                                   "-co", "COMPRESS=DEFLATE", "-co", "PREDICTOR=2", "-co", "TILED=YES",
                                   "-co", "BIGTIFF=IF_SAFER"),
                       config_options = opts),
        warning = function(w) { gdal_warn <<- c(gdal_warn, conditionMessage(w)); invokeRestart("muffleWarning") })
      if (!file.exists(tmp) || file.size(tmp) == 0) stop("GDAL wrote no file")
      if (length(gdal_warn)) {
        rpms_log("  ", product, " ", year, " ", period, " attempt ", i, ": GDAL warned (",
                 paste(unique(trimws(gdal_warn)), collapse = " | "), "); checking the file against the server")
        v <- rpms_verify_file(tmp, url, dom, n = rc$verify_points)
        if (!isTRUE(v$ok)) stop(v$msg)
        rpms_log("  ", product, " ", year, " ", period, ": ", v$msg)
      }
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

# Compare a local copy with the server at n random points inside the buffered polygon (each point
# reads one remote tile, ~0.4 MB). A failed range request inside gdal_translate can leave a tile
# empty or zero, so local and remote values must match exactly (local nodata = -9999 on the server).
rpms_verify_file <- function(local, url, dom = rpms_domain(), n = 150, rc = rpms_cfg()) {
  r <- terra::rast(local)
  e <- terra::ext(r)
  set.seed(1)
  xy <- cbind(stats::runif(n * 3, e$xmin, e$xmax), stats::runif(n * 3, e$ymin, e$ymax))
  xy <- terra::xyFromCell(r, terra::cellFromXY(r, xy))   # pixel centres (masking is by centre)
  if (!is.null(dom$mask)) {
    inside <- lengths(sf::st_intersects(sf::st_as_sf(as.data.frame(xy), coords = 1:2, crs = 5070), dom$mask)) > 0
    xy <- xy[inside, , drop = FALSE]
  }
  xy <- xy[seq_len(min(n, nrow(xy))), , drop = FALSE]
  lv <- terra::extract(r, xy)[, 1]
  lv[is.na(lv)] <- rpms_nodata
  src <- if (grepl("^https?://", url)) paste0("/vsicurl/", url) else url
  # Set (and leave) the HTTP options for terra's GDAL. Don't try to restore earlier values:
  # terra turns "KEY=" (an unset option) into the string "NA", which broke every later GDAL
  # call in the process (VSI_CACHE_SIZE / GDAL_CACHEMAX = NA; nimbus, 2026-12-17).
  terra::setGDALconfig(paste0(names(rpms_gdal_options(rc)), "=", rpms_gdal_options(rc)))
  rv <- NULL
  for (k in 1:3) {   # the server read itself can fail now and then: try again before giving up
    rv <- tryCatch(suppressWarnings(terra::extract(terra::rast(src), xy)[, 1]), error = function(e) NULL)
    if (!is.null(rv) && length(rv) == length(lv) && !anyNA(rv)) break
    rv <- NULL
    Sys.sleep(30 * k)
  }
  # ok = NA: not checked (server unreadable); the file is kept, not judged bad
  if (is.null(rv)) return(list(ok = NA, msg = "NOT CHECKED: could not read check points from the server (file kept)"))
  rv[is.na(rv)] <- rpms_nodata
  bad <- sum(lv != rv)
  list(ok = bad == 0, bad = bad, n = length(lv),
       msg = sprintf("%s: %d of %d check points differ from the server", if (bad == 0) "verified" else "VERIFY FAILED",
                     bad, length(lv)))
}

# Check files already on disk against the server (e.g. after GDAL warnings in an earlier run).
# Files that differ are deleted, so the next download step reads them again.
verify_rpms <- function(products = NULL, years = NULL, periods = NULL, n = 150, cfg = load_config()) {
  rc <- rpms_cfg(cfg)
  dom <- rpms_domain(cfg, rc)
  fs <- list.files(data_path("rpms", cfg = cfg), "^rpms_[a-z]+_[0-9]{4}_[A-Za-z0-9]+\\.tif$", recursive = TRUE, full.names = TRUE)
  p <- do.call(rbind, strsplit(sub("^rpms_([a-z]+)_([0-9]{4})_([A-Za-z0-9]+)\\.tif$", "\\1 \\2 \\3", basename(fs)), " "))
  keep <- (is.null(products) | p[, 1] %in% products) & (is.null(years) | as.integer(p[, 2]) %in% years) &
    (is.null(periods) | p[, 3] %in% periods)
  bad <- character(0); unchecked <- character(0)
  for (i in which(keep)) {
    v <- rpms_verify_file(fs[i], rpms_url(p[i, 1], as.integer(p[i, 2]), p[i, 3], rc), dom, n = n, rc = rc)
    rpms_log(basename(fs[i]), ": ", v$msg)
    if (is.na(v$ok)) unchecked <- c(unchecked, basename(fs[i]))
    else if (!v$ok) { unlink(fs[i]); bad <- c(bad, basename(fs[i])) }
  }
  rpms_log("Verify: ", sum(keep) - length(bad) - length(unchecked), " of ", sum(keep), " files match the server",
           if (length(bad)) paste0("; DELETED (differ from the server, run the download step again): ", paste(bad, collapse = ", ")) else "",
           if (length(unchecked)) paste0("; NOT CHECKED (server unreadable, run verify again): ", paste(unchecked, collapse = ", ")) else "")
  invisible(length(bad) == 0 && length(unchecked) == 0)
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

# ---- Screening: tree cover and invalid values ------------------------------------------

# Reeves et al. (2025, Land 14:140, sec. 2.9): remotely sensed production is unreliable at or above
# 25% tree cover. Mask on the RPMS 30 m grid: 1 = mean RAP tree cover below rpms: tree_cover_max,
# 0 = at or above it, NA = no RAP data. Built from RAP v3 30 m annual cover (TRE band, already
# downloaded by R/download_rap.R; median of rpms: tree_years), averaged onto the RPMS grid.
# (Mike's Kaibab pilot used RAP 10 m tree cover 2022-2024; RAP 30 m is what we have here.)
rpms_tree_mask_file <- function(cfg = load_config()) {
  rc <- rpms_cfg(cfg)
  data_path("rpms", "masks", sprintf("rap_tree_lt%gpct_%d-%d.tif", rc$tree_cover_max,
                                     min(rc$tree_years), max(rc$tree_years)), cfg = cfg)
}

# An RPMS file on disk to use as the grid template (all files share one grid)
rpms_template_file <- function(cfg = load_config()) {
  f <- list.files(data_path("rpms", cfg = cfg), "^rpms_[a-z]+_[0-9]{4}_[A-Za-z0-9]+\\.tif$",
                  recursive = TRUE, full.names = TRUE)
  if (!length(f)) stop("No RPMS files on disk yet: run get_rpms() first")
  f[1]
}

build_rpms_tree_mask <- function(overwrite = FALSE, cfg = load_config()) {
  rc <- rpms_cfg(cfg)
  if (is.null(rc$tree_cover_max)) return(invisible(NULL))
  out <- rpms_tree_mask_file(cfg)
  if (file.exists(out) && !overwrite) return(invisible(out))
  yrs <- seq(min(rc$tree_years), max(rc$tree_years))
  fs <- data_path("rap", "cover", sprintf("rap_cover_v3_%d.tif", yrs), cfg = cfg)
  if (!all(file.exists(fs))) {
    rpms_log("Tree-cover mask NOT built: RAP cover missing for ", paste(yrs[!file.exists(fs)], collapse = ", "),
             " (datasets: rap). RPMS summaries run unscreened until it exists.")
    return(invisible(NULL))
  }
  tmpdir <- data_path("rpms", "tmp", cfg = cfg)
  dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)
  terra::terraOptions(tempdir = tmpdir, progress = 0)
  on.exit(terra::tmpFiles(current = TRUE, remove = TRUE), add = TRUE)
  t0 <- Sys.time()
  tre <- terra::rast(lapply(fs, function(f) terra::rast(f)[["TRE"]]))
  med <- terra::app(tre, "median", na.rm = TRUE)
  tmpl <- terra::rast(rpms_template_file(cfg))
  tp <- terra::project(med, tmpl, method = "average")   # mean RAP tree cover per RPMS cell
  m <- terra::ifel(tp < rc$tree_cover_max, 1, 0)
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  terra::writeRaster(m, out, overwrite = TRUE,
                     wopt = list(datatype = "INT1U", NAflag = 255, names = "eligible",
                                 gdal = c("COMPRESS=DEFLATE", "TILED=YES", "BIGTIFF=IF_SAFER")))
  f <- terra::freq(m)
  rpms_log(sprintf("Tree-cover mask: %s (%.1f min); share of cells kept (< %g%% tree cover): %.3f",
                   basename(out), as.numeric(difftime(Sys.time(), t0, units = "mins")), rc$tree_cover_max,
                   sum(f$count[f$value == 1]) / sum(f$count)))
  invisible(out)
}

# Screened values: negative and non-finite as missing; cells failing the tree screen as missing.
# r = RPMS raster(s) as published (NDVI still x 10000); mask = tree mask on the same grid or NULL.
rpms_screen <- function(r, mask = NULL) {
  r <- terra::ifel(r < 0, NA, r)
  if (!is.null(mask)) r <- terra::mask(r, terra::ifel(mask == 1, 1, NA))
  r
}

rpms_tree_mask <- function(cfg = load_config()) {
  f <- rpms_tree_mask_file(cfg)
  if (is.null(rpms_cfg(cfg)$tree_cover_max) || !file.exists(f)) return(NULL)
  terra::rast(f)
}

# ---- Check: do the quarters add up to the annual layer? -------------------------------

# For each year with an annual file and all four quarters, sample pixels on a regular lattice
# (exact 30 m values, same pixels in every file), screen them (negatives missing, tree cover
# < 25%), and compare the annual value with: the sum of the quarters (quarters = production in
# each quarter), the max of the quarters (quarters = peak so far, or annual = peak quarter), Q4
# (quarters = year-to-date estimates), and each quarter alone. Also reports how often
# Q1 <= Q2 <= Q3 <= Q4 (expected if quarters are year-to-date). Writes, in datasets: rpms:
#   checks/<product>_quarters_vs_annual_summary.csv  one row per year and comparison
#   checks/<product>_quarters_vs_annual_samples.csv  the sampled pixels (for plots)
rpms_quarter_check <- function(product = "ppa", n = 200000, years = NULL, cfg = load_config()) {
  per <- c("annual", "Q1", "Q2", "Q3", "Q4")
  fs <- list.files(data_path("rpms", product, cfg = cfg), sprintf("^rpms_%s_[0-9]{4}_[A-Za-z0-9]+\\.tif$", product),
                   full.names = TRUE)
  info <- data.frame(path = fs, year = as.integer(sub(".*_([0-9]{4})_.*", "\\1", basename(fs))),
                     period = sub(".*_[0-9]{4}_([A-Za-z0-9]+)\\.tif$", "\\1", basename(fs)), stringsAsFactors = FALSE)
  info <- info[info$period %in% per, ]
  ok <- tapply(info$period, info$year, function(p) all(per %in% p))
  yrs <- as.integer(names(ok)[ok])
  if (!is.null(years)) yrs <- intersect(yrs, years)
  if (!length(yrs)) stop("No year has the annual file and all four quarters on disk for ", product)
  mask <- rpms_tree_mask(cfg)
  if (is.null(mask)) rpms_log("Quarter check: no tree-cover mask on disk; pixels are not screened for tree cover")
  sc <- rpms_products[[product]]$scale %||% 1
  samp <- do.call(rbind, lapply(yrs, function(y) {
    p <- info$path[info$year == y][match(per, info$period[info$year == y])]
    s <- terra::rast(p)
    names(s) <- per
    if (!is.null(mask)) s <- c(s, mask)
    # sample first, screen the sampled values (screening whole 30 m rasters would be slow)
    v <- terra::spatSample(s, n, method = "regular", xy = TRUE, na.rm = FALSE)
    for (k in per) v[[k]][!is.finite(v[[k]]) | v[[k]] < 0] <- NA
    if (!is.null(mask)) v <- v[!is.na(v$eligible) & v$eligible == 1, setdiff(names(v), "eligible")]
    v <- v[stats::complete.cases(v), ]
    v[per] <- v[per] * sc
    cbind(year = y, v)
  }))
  q <- as.matrix(samp[c("Q1", "Q2", "Q3", "Q4")])
  samp$sum_q <- rowSums(q)
  samp$max_q <- apply(q, 1, max)
  samp$monotone <- q[, 1] <= q[, 2] & q[, 2] <= q[, 3] & q[, 3] <= q[, 4]
  cmp <- c(sum_q = "Sum of Q1-Q4", max_q = "Max of Q1-Q4", Q4 = "Q4", Q3 = "Q3", Q2 = "Q2", Q1 = "Q1")
  tol <- 0.10
  summ <- do.call(rbind, lapply(yrs, function(y) {
    d <- samp[samp$year == y & samp$annual > 0, ]
    do.call(rbind, lapply(names(cmp), function(k) data.frame(
      year = y, comparison = cmp[[k]], pixels = nrow(d),
      median_ratio = stats::median(d[[k]] / d$annual),
      within_10pct = mean(abs(d[[k]] / d$annual - 1) <= tol),
      exact = mean(d[[k]] == d$annual),
      r = suppressWarnings(stats::cor(d[[k]], d$annual)),
      share_monotone = mean(d$monotone), stringsAsFactors = FALSE)))
  }))
  od <- data_path("rpms", "checks", cfg = cfg)
  dir.create(od, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(summ, file.path(od, sprintf("%s_quarters_vs_annual_summary.csv", product)), row.names = FALSE)
  keep <- unlist(lapply(split(seq_len(nrow(samp)), samp$year), function(i) if (length(i) > 20000) sample(i, 20000) else i))
  utils::write.csv(samp[sort(keep), ], file.path(od, sprintf("%s_quarters_vs_annual_samples.csv", product)), row.names = FALSE)
  best <- summ[order(summ$year, -summ$within_10pct), ]
  best <- best[!duplicated(best$year), ]
  rpms_log(sprintf("Quarter check (%s, %s): best match to the annual layer by year: %s; Q1<=Q2<=Q3<=Q4 in %.0f%% of pixels",
                   product, if (is.null(mask)) "no tree screen" else "tree cover screened",
                   paste(sprintf("%d %s (%.0f%% within 10%%)", best$year, best$comparison, 100 * best$within_10pct), collapse = "; "),
                   100 * mean(samp$monotone)))
  invisible(summ)
}

# ---- PRISM 4 km convenience copy -------------------------------------------------------

# Mean of valid 30 m pixels per PRISM cell (NDVI scaled to real NDVI), plus valid_frac.
# Screened first: negatives missing, and (when the mask exists) cells with >= 25% RAP tree cover
# removed. Pixels are averaged in Albers to ~990 m blocks (33 x 33 pixels, keeping counts), then
# projected to the PRISM grid with area weighting; much faster than projecting 30 m directly.
build_rpms_4km <- function(overwrite = FALSE, cfg = load_config()) {
  tmpdir <- data_path("rpms", "tmp", cfg = cfg)
  dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)
  terra::terraOptions(tempdir = tmpdir, progress = 0)
  on.exit(terra::tmpFiles(current = TRUE, remove = TRUE), add = TRUE)
  tmpl <- rpms_prism_template(cfg)
  mask <- rpms_tree_mask(cfg)
  mask_time <- if (is.null(mask)) -Inf else file.mtime(terra::sources(mask))
  if (is.null(mask)) rpms_log("4 km: no tree-cover mask on disk (build_rpms_tree_mask()); values not screened for tree cover")
  out_dir <- data_path("rpms_4km", cfg = cfg)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fs <- list.files(data_path("rpms", cfg = cfg), "^rpms_[a-z]+_[0-9]{4}_[A-Za-z0-9]+\\.tif$",
                   recursive = TRUE, full.names = TRUE)
  for (f in fs) {
    p <- strsplit(sub("^rpms_([a-z]+)_([0-9]{4})_([A-Za-z0-9]+)\\.tif$", "\\1 \\2 \\3", basename(f)), " ")[[1]]
    out <- file.path(out_dir, sprintf("rpms_%s_4km_%s_%s.tif", p[1], p[2], p[3]))
    if (file.exists(out) && !overwrite && file.mtime(out) > max(file.mtime(f), mask_time)) next
    r0 <- terra::rast(f)
    r <- rpms_screen(r0, mask) * (rpms_products[[p[1]]]$scale %||% 1)
    v <- !is.na(r)
    s <- terra::aggregate(terra::ifel(v, r, 0), fact = 33, fun = "sum")
    n <- terra::aggregate(v, fact = 33, fun = "sum")
    t <- terra::crop(tmpl, terra::project(terra::ext(r), terra::crs(r), terra::crs(tmpl)), snap = "out")
    s4 <- terra::project(s, t, method = "sum")
    n4 <- terra::project(n, t, method = "sum")
    full <- terra::project(terra::aggregate(!is.na(r0), fact = 33, fun = "sum"), t, method = "sum")
    x <- c(s4 / n4, n4 / full)
    names(x) <- c(p[1], "valid_frac")
    x <- terra::mask(x, terra::classify(n4, cbind(0, NA)))
    terra::writeRaster(x, out, overwrite = TRUE,
                       wopt = list(datatype = "FLT4S", names = names(x), gdal = "COMPRESS=DEFLATE"))
    rpms_log("4 km: ", basename(out))
  }
  rc <- rpms_cfg(cfg)
  write_data_readme(
    out_dir, dataset = "RPMS NDVI and peak production on the PRISM 4 km grid (convenience copy)",
    source_url = "derived from datasets: rpms (R/download_rpms.R)",
    version = "RPMS (Rigge-based, rpms.fuelcast.net), as published",
    call = "R/download_rpms.R :: build_rpms_4km()",
    notes = paste0("Bands: value (mean of valid, screened 30 m pixels in each PRISM cell; NDVI as real NDVI = stored / 10000; ",
                   "ppa as published, lbs/acre) and valid_frac (share of the cell's RPMS pixels that passed the screen).\n",
                   "Screen: negative values missing; ",
                   if (is.null(mask)) "NO tree-cover screen (mask not built when this was made)"
                   else sprintf("pixels with >= %g%% RAP tree cover (median %d-%d) removed (Reeves et al. 2025)",
                                rc$tree_cover_max, min(rc$tree_years), max(rc$tree_years)),
                   ".\nCells with no valid pixels are NA."))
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
      "Quarters vs annual (confirmed for 2016-2025, 2026-12-18): annual = max(Q1-Q4); each quarter is the peak within that quarter, not ",
      "cumulative; never sum quarters. The quarter holding the max gives the timing of peak production.\n",
      "The source files have no nodata, scale or units metadata; the values above were inferred from the data (2026-12-17).\n",
      "Current-year files are revised as the season goes on; run the update step to re-read them.\n",
      "masks/: tree-cover screen (1 = RAP tree cover < ", rc$tree_cover_max %||% "-", "%, keep). checks/: quarters vs annual ",
      "comparison (rpms_quarter_check()). Summaries treat negative values as missing and drop screened pixels."))
}
