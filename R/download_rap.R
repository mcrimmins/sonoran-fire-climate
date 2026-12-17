# Rangeland Analysis Platform (RAP) vegetation, version 3, as published: a given input for
# climate -> fine-fuel analyses, not something we model or correct ourselves.
#
# Three products:
#   1. Annual cover (%), 30 m, 1986 to last year. Bands: AFG annual forb and grass,
#      BGR bare ground, LTR litter, PFG perennial forb and grass, SHR shrub, TRE tree.
#   2. Annual production = new aboveground herbaceous biomass (lbs/acre), 30 m, 1986 to last
#      year. Bands: AFG, PFG. (Herbaceous total HER = AFG + PFG.)
#   3. 16-day production (lbs/acre per 16-day period, AFG, PFG, HER), 1986 to last year, from the
#      RAP tabular API as area means over polygons. RAP publishes 16-day production as
#      rasters only inside Google Earth Engine (npp-partitioned-16day-v3), not as files, so we
#      take area means for (a) each grid cell of rap: cells_deg (default 0.25 deg) clipped to
#      the exploratory polygon and (b) each whole study-area polygon.
#
# Sources (no key needed):
#   Annual rasters: one CONUS GeoTIFF per year per product (~35 GB each, EPSG:4326, ~30 m,
#     256x256 tiles), https://rangeland.ntsg.umt.edu/data/rap/rap-vegetation-cover/v3/ and
#     .../rap-vegetation-biomass/v3/ (READMEs there). The script never downloads the whole file:
#     GDAL reads only the tiles over our area through /vsicurl/ (HTTP range requests).
#   16-day: POST https://us-central1-rap-data-365417.cloudfunctions.net/production16dayV3
#     (https://rangelands.app/support/71-api-documentation). mask = true drops cropland,
#     development and water inside RAP. All years in one call, ~5 s per polygon (tested
#     2026-12-16 with 0.25, 0.5 and 1 deg squares).
#
# Area (config.yml rap: domain):
#   exploratory (default): read the window around the exploratory polygon + rap: buffer_km,
#     and set pixels outside that buffered polygon to nodata. ~29% of the download box, so
#     about 0.35 GB (cover) + 0.3 GB (production) per year, ~26 GB for 1986-2025.
#   bbox: the whole download box (config.yml bbox), no mask. About 1.2 + 1.1 GB per year,
#     ~90 GB for 1986-2025. Put datasets: rap on a big disk (e.g. the Seagate) for this.
#   The exploratory polygon must be on the machine (datasets: study_area; no script downloads
#   it); without it the script stops rather than read the whole box.
# Pixels are copied, never resampled (same 30 m grid as RAP).
# Speed: rap: workers product-years are read at once (separate R processes), each fetching
# tiles in parallel (rap: gdal_threads). A file on disk that covers a different area (e.g.
# made with other settings) is read again.
#
# Files, in datasets: rap (raw):
#   cover/rap_cover_v3_<year>.tif            6 bands, uint8, nodata 255
#   production/rap_production_v3_<year>.tif  2 bands, uint16 lbs/acre, nodata 65535
#   production16day/rap_16day_cells.gpkg     the polygons queried (feature_id, kind, area_km2)
#   production16day/parts/<feature_id>.csv   one API answer per polygon (resume cache)
#   production16day/rap_production16day.csv  all polygons: feature_id, date, year, doy, AFG, PFG, HER
# and in datasets: rap_16day_grid (processed), the cell series as map stacks (build_rap_16day_grid()):
#   rap_production16day_<afg|pfg|her>_0.25deg.nc   one layer per 16-day period
#   tmp/                                      terra scratch files (safe to delete between runs)
#   remote_files.csv                          Last-Modified and size of each remote file used
#   download_log.txt, README.md
# and in datasets: rap_4km (processed), a convenience copy on the PRISM 4 km grid:
#   rap_cover_4km_<year>.tif, rap_production_4km_<year>.tif   mean of valid 30 m pixels per
#     PRISM cell, plus a last band valid_frac (share of the cell with RAP data).
#
# RAP updates old years now and then (2024-2025 production was revised 2026-10-01). Run
# rap_check_updates() to list years whose remote file is newer than ours; get_rap_annual(update = TRUE)
# re-reads them.
#
# Where files go: data_path("rap") = <raw_dir>/rap unless datasets: rap: dir says otherwise. On
# nimbus put it on the Seagate in config_local.yml (under default: datasets:):
#     rap: { dir: "/mnt/seagate/sonoran-fire-climate/rap" }
#
# Usage (on nimbus; the cloud sandbox can't reach the RAP hosts):
#   source("R/download_rap.R")
#   get_rap_annual("cover", 2024)            # one year, quick test (~0.35 GB)
#   get_rap_annual(c("cover", "production")) # all years
#   get_rap_16day()                          # 16-day polygon means
#   build_rap_16day_grid()                   # ... as 0.25 deg map stacks (NetCDF)
#   build_rap_4km()                          # PRISM-grid convenience copy
# Headless: Rscript R/run_rap_download.R (see that file).

source(here::here("R/setup.R"))
suppressPackageStartupMessages({
  library(terra)
  library(sf)
})

rap_products <- list(
  cover = list(remote = "vegetation-cover", bands = c("AFG", "BGR", "LTR", "PFG", "SHR", "TRE"),
               datatype = "INT1U", nodata = 255, units = "%"),
  production = list(remote = "vegetation-biomass", bands = c("AFG", "PFG"),
                    datatype = "INT2U", nodata = 65535, units = "lbs/acre")
)

# terra's temporary files go next to the data, not to /tmp (a small RAM disk on nimbus):
# masking and 4 km aggregation write full-size intermediate rasters.
rap_terra_tmp <- function(cfg = load_config()) {
  d <- data_path("rap", "tmp", cfg = cfg)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  terra::terraOptions(tempdir = d, progress = 0)
  invisible(d)
}

rap_cfg <- function(cfg = load_config()) {
  r <- cfg$rap %||% list()
  r$base_url <- sub("/$", "", r$base_url %||% "https://rangeland.ntsg.umt.edu/data/rap")
  r$version <- r$version %||% "v3"
  r$domain <- r$domain %||% "exploratory"
  r$buffer_km <- r$buffer_km %||% 5
  r$start_year <- r$start_year %||% 1986
  r$api_url <- r$api_url %||% "https://us-central1-rap-data-365417.cloudfunctions.net/production16dayV3"
  r$cells_deg <- r$cells_deg %||% 0.25
  r$api_pause_seconds <- r$api_pause_seconds %||% 1
  r$retries <- r$retries %||% 4
  r$workers <- r$workers %||% 4
  r$gdal_threads <- r$gdal_threads %||% 8
  r$gdal_cache_mb <- r$gdal_cache_mb %||% 1024
  r
}

rap_log <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste0(...))
  message(line)
  f <- data_path("rap", "download_log.txt")
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  cat(line, "\n", file = f, append = TRUE, sep = "")
}

rap_url <- function(product, year, rc = rap_cfg()) {
  p <- rap_products[[product]]$remote
  sprintf("%s/rap-%s/%s/%s-%s-%d.tif", rc$base_url, p, rc$version, p, rc$version, year)
}

# Last year RAP has published (newest file in the listing), cached per session.
.rap_state <- new.env()
rap_last_year <- function(rc = rap_cfg()) {
  if (!is.null(.rap_state$last_year)) return(.rap_state$last_year)
  y <- as.integer(format(Sys.Date(), "%Y")) - 1L
  while (y > 2020 && is.na(rap_remote_info(rap_url("production", y, rc))$size)) y <- y - 1L
  .rap_state$last_year <- y
  y
}

# Last-Modified and size of a remote file (HEAD request), NA if it doesn't exist.
rap_remote_info <- function(url) {
  h <- tryCatch(curlGetHeaders(url, timeout = 60), error = function(e) character(0))
  st <- attr(h, "status") %||% NA
  get <- function(k) {
    v <- grep(paste0("^", k, ":"), h, ignore.case = TRUE, value = TRUE)
    if (length(v)) trimws(sub("^[^:]+:", "", v[length(v)])) else NA_character_
  }
  if (is.na(st) || st != 200) return(list(size = NA_real_, modified = NA_character_))
  list(size = as.numeric(get("Content-Length")), modified = get("Last-Modified"))
}

# GDAL settings for reading big remote GeoTIFFs over HTTP. Speed comes from fetching many tiles
# at once: GDAL_NUM_THREADS lets the GTiff driver request and decode the tiles of each chunk in
# parallel (GDAL >= 3.6), and a large block cache means each chunk covers many tile rows.
rap_gdal_options <- function(rc = rap_cfg()) {
  c(GDAL_DISABLE_READDIR_ON_OPEN = "EMPTY_DIR",
    CPL_VSIL_CURL_ALLOWED_EXTENSIONS = ".tif",
    GDAL_HTTP_MULTIRANGE = "YES",
    GDAL_HTTP_MERGE_CONSECUTIVE_RANGES = "YES",
    GDAL_HTTP_MULTIPLEX = "YES",
    GDAL_HTTP_VERSION = "2",
    GDAL_NUM_THREADS = as.character(rc$gdal_threads),
    GDAL_CACHEMAX = as.character(rc$gdal_cache_mb),
    CPL_VSIL_CURL_CHUNK_SIZE = "1048576",
    GDAL_HTTP_MAX_RETRY = "5",
    GDAL_HTTP_RETRY_DELAY = "15",
    GDAL_HTTP_TIMEOUT = "300",
    # abort a transfer that stalls (< 1 KB/s for 2 min) so GDAL retries instead of hanging
    GDAL_HTTP_LOW_SPEED_TIME = "120",
    GDAL_HTTP_LOW_SPEED_LIMIT = "1000",
    VSI_CACHE = "TRUE", VSI_CACHE_SIZE = "100000000")
}
rap_gdal_config <- function(rc = rap_cfg()) do.call(Sys.setenv, as.list(rap_gdal_options(rc)))

# Mask polygon (EPSG:4326) and read window for the configured domain.
rap_domain <- function(cfg = load_config(), rc = rap_cfg(cfg)) {
  b <- cfg$bbox
  box <- c(xmin = b$xmin, ymin = b$ymin, xmax = b$xmax, ymax = b$ymax)
  if (identical(rc$domain, "bbox")) return(list(window = box, mask = NULL, label = "download box"))
  a <- study_area_sf("exploratory", cfg = cfg)
  if (is.null(a)) {
    stop("Exploratory polygon not found: ", study_area_file("exploratory", cfg = cfg),
         "\nCopy Sonoran_Fire_Study_Area.gpkg there (no script downloads it), or set rap: domain: bbox ",
         "to read the whole download box.", call. = FALSE)
  }
  m <- sf::st_union(a)
  if (rc$buffer_km > 0) m <- sf::st_buffer(m, rc$buffer_km * 1000)
  m <- sf::st_transform(m, 4326)
  w <- sf::st_bbox(m)
  w <- c(xmin = max(w[["xmin"]], box[["xmin"]]), ymin = max(w[["ymin"]], box[["ymin"]]),
         xmax = min(w[["xmax"]], box[["xmax"]]), ymax = min(w[["ymax"]], box[["ymax"]]))
  list(window = w, mask = m,
       label = sprintf("exploratory polygon + %s km buffer", rc$buffer_km))
}

rap_file <- function(product, year, cfg = load_config()) {
  data_path("rap", product, sprintf("rap_%s_%s_%d.tif", product, rap_cfg(cfg)$version, year), cfg = cfg)
}

rap_remote_log <- function(product, year, url, info, cfg = load_config()) {
  f <- data_path("rap", "remote_files.csv", cfg = cfg)
  old <- if (file.exists(f)) utils::read.csv(f, stringsAsFactors = FALSE) else NULL
  new <- data.frame(product = product, year = year, url = url, remote_size = info$size,
                    remote_modified = info$modified,
                    read_on = format(Sys.time(), "%Y-%m-%d %H:%M"), stringsAsFactors = FALSE)
  if (!is.null(old)) old <- old[!(old$product == product & old$year == year), ]
  out <- rbind(old, new)
  utils::write.csv(out[order(out$product, out$year), ], f, row.names = FALSE)
}

# One product-year: window read over HTTP into a local temp file, then mask and write.
get_rap_year <- function(product, year, overwrite = FALSE, cfg = load_config()) {
  rc <- rap_cfg(cfg)
  p <- rap_products[[product]]
  if (is.null(p)) stop("product must be one of: ", paste(names(rap_products), collapse = ", "))
  out <- rap_file(product, year, cfg)
  dom <- rap_domain(cfg, rc)
  if (file.exists(out) && !overwrite) {
    if (rap_file_matches(out, dom$window)) return(invisible(list(out = out)))
    rap_log(product, " ", year, ": file on disk covers a different area (old settings); reading again")
  }
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  url <- rap_url(product, year, rc)
  info <- rap_remote_info(url)
  if (is.na(info$size)) stop("RAP ", product, " ", year, " not found at ", url)
  rap_terra_tmp(cfg)
  rap_log(product, " ", year, ": reading")
  w <- dom$window
  tmp <- tempfile(sprintf("rap_%s_%d_", product, year), tmpdir = dirname(out), fileext = ".tif")
  on.exit(unlink(tmp), add = TRUE)
  t0 <- Sys.time()
  # -projwin snaps to the source pixels: a straight copy, no resampling
  ok <- FALSE
  for (i in seq_len(rc$retries)) {
    ok <- tryCatch({
      src <- if (grepl("^https?://", url)) paste0("/vsicurl/", url) else url   # local path: tests
      unlink(tmp)
      sf::gdal_utils("translate", source = src, destination = tmp,
                     options = c("-projwin", w[["xmin"]], w[["ymax"]], w[["xmax"]], w[["ymin"]],
                                 "-co", "COMPRESS=DEFLATE", "-co", "PREDICTOR=2", "-co", "TILED=YES",
                                 "-co", "BIGTIFF=IF_SAFER", "-co", "NUM_THREADS=ALL_CPUS"),
                     config_options = rap_gdal_options(rc))
      # gdal_utils only warns on some read failures, so check for the file
      if (!file.exists(tmp) || file.size(tmp) == 0) stop("GDAL wrote no file")
      TRUE
    }, error = function(e) { rap_log("  ", product, " ", year, " attempt ", i, " failed: ", conditionMessage(e)); FALSE })
    if (ok) break
    Sys.sleep(60 * i)
  }
  if (!ok) stop("Could not read ", url)
  r <- terra::rast(tmp)
  if (terra::nlyr(r) != length(p$bands)) stop(url, " has ", terra::nlyr(r), " bands, expected ", length(p$bands))
  names(r) <- p$bands
  part <- sub("\\.tif$", ".part.tif", out)
  wopt <- list(datatype = p$datatype, NAflag = p$nodata, names = p$bands,
               gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2", "TILED=YES", "BIGTIFF=IF_SAFER"))
  if (is.null(dom$mask)) {
    terra::writeRaster(r, part, overwrite = TRUE, wopt = wopt)
  } else {
    terra::mask(r, terra::vect(dom$mask), filename = part, overwrite = TRUE, wopt = wopt)
  }
  file.rename(part, out)
  rap_log(sprintf("%s %d: %.2f GB in %.1f min (%s)", product, year, file.size(out) / 2^30,
                  as.numeric(difftime(Sys.time(), t0, units = "mins")), dom$label))
  invisible(list(out = out, product = product, year = year, url = url, info = info))
}

# TRUE if a finished file covers the expected read window (within 2 of its pixels)
rap_file_matches <- function(f, window) {
  r <- tryCatch(terra::rast(f), error = function(e) NULL)
  if (is.null(r)) return(FALSE)
  e <- as.vector(terra::ext(r))
  tol <- 2 * max(terra::res(r))
  all(abs(e - c(window[["xmin"]], window[["xmax"]], window[["ymin"]], window[["ymax"]])) < tol)
}

# All years of one or more products. Resumable (finished years are skipped).
# update = TRUE also re-reads years whose remote file changed since we read it.
get_rap_annual <- function(products = c("cover", "production"), years = NULL, update = FALSE,
                           cfg = load_config()) {
  rc <- rap_cfg(cfg)
  years <- years %||% seq(rc$start_year, rap_last_year(rc))
  redo <- if (update) rap_check_updates(cfg) else NULL
  dom <- rap_domain(cfg, rc)   # fails early if the polygon is missing
  jobs <- expand.grid(year = years, product = products, stringsAsFactors = FALSE)
  # skip finished files here, so workers only start for real work
  done <- vapply(seq_len(nrow(jobs)), function(i) {
    f <- rap_file(jobs$product[i], jobs$year[i], cfg)
    file.exists(f) && rap_file_matches(f, dom$window) &&
      !(!is.null(redo) && any(redo$product == jobs$product[i] & redo$year == jobs$year[i]))
  }, TRUE)
  jobs <- jobs[!done, , drop = FALSE]
  if (nrow(jobs) == 0) { rap_write_readme(cfg); return(invisible(TRUE)) }
  rap_log(nrow(jobs), " product-years to read, ", min(rc$workers, nrow(jobs)), " at a time")
  run <- function(i) {
    pr <- jobs$product[i]; y <- jobs$year[i]
    ow <- !is.null(redo) && any(redo$product == pr & redo$year == y)
    tryCatch(get_rap_year(pr, y, overwrite = ow, cfg = cfg), error = function(e) {
      rap_log("FAILED ", pr, " ", y, ": ", conditionMessage(e))
      list(error = conditionMessage(e), product = pr, year = y)
    })
  }
  # rap: workers product-years at a time, each in a fresh R process (PSOCK, not fork: GDAL's
  # thread pools don't survive forking and the workers hang).
  nw <- min(rc$workers, nrow(jobs))
  res <- if (nw > 1) {
    # outfile = "": workers' messages (rap_log lines) show in this console as each file finishes
    cl <- parallel::makePSOCKcluster(nw, outfile = "")
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, function(root) { setwd(root); source(file.path(root, "R/download_rap.R")); NULL },
                          here::here())
    parallel::clusterExport(cl, c("jobs", "redo", "cfg"), envir = environment())
    parallel::clusterApplyLB(cl, seq_len(nrow(jobs)), function(i) {
      pr <- jobs$product[i]; y <- jobs$year[i]
      ow <- !is.null(redo) && any(redo$product == pr & redo$year == y)
      tryCatch(get_rap_year(pr, y, overwrite = ow, cfg = cfg), error = function(e) {
        rap_log("FAILED ", pr, " ", y, ": ", conditionMessage(e))
        list(error = conditionMessage(e), product = pr, year = y)
      })
    })
  } else lapply(seq_len(nrow(jobs)), run)
  for (r in res) if (is.list(r) && !is.null(r$info)) rap_remote_log(r$product, r$year, r$url, r$info, cfg)
  failed <- Filter(function(r) !is.list(r) || !is.null(r$error), res)
  rap_write_readme(cfg)
  if (length(failed)) stop(length(failed), " product-years failed (see download_log.txt); run again to retry them")
  invisible(TRUE)
}

# Years on disk whose remote file has a newer Last-Modified (or new size) than when read.
rap_check_updates <- function(cfg = load_config()) {
  f <- data_path("rap", "remote_files.csv", cfg = cfg)
  if (!file.exists(f)) return(data.frame())
  x <- utils::read.csv(f, stringsAsFactors = FALSE)
  now <- lapply(x$url, rap_remote_info)
  x$now_size <- vapply(now, function(i) i$size, 0)
  x$now_modified <- vapply(now, function(i) i$modified, "")
  ch <- x[!is.na(x$now_size) & (x$now_size != x$remote_size | x$now_modified != x$remote_modified), ]
  if (nrow(ch)) message("Updated on the server: ", paste(ch$product, ch$year, collapse = ", "))
  ch
}

# ---- 16-day production (tabular API) -------------------------------------------------

# Polygons to query: whole boundaries + grid cells clipped to the exploratory polygon.
rap_16day_features <- function(cfg = load_config(), rc = rap_cfg(cfg)) {
  old <- suppressMessages(sf::sf_use_s2(FALSE))
  on.exit(suppressMessages(sf::sf_use_s2(old)), add = TRUE)
  whole <- list(exploratory = study_area_sf("exploratory", cfg = cfg),
                official_4000 = study_area_sf("official", 4000, fallback = FALSE, cfg = cfg),
                official_3000 = study_area_sf("official", 3000, fallback = FALSE, cfg = cfg))
  whole <- whole[!vapply(whole, is.null, TRUE)]
  if (!"exploratory" %in% names(whole)) stop("Exploratory polygon not found (datasets: study_area)")
  # simplify (250 m) so request bodies stay small; the API returns area means anyway
  feats <- lapply(names(whole), function(k) {
    g <- sf::st_simplify(sf::st_union(whole[[k]]), dTolerance = 250)
    sf::st_sf(feature_id = k, kind = "boundary", geometry = g)
  })
  b <- cfg$bbox
  d <- rc$cells_deg
  grid <- sf::st_make_grid(sf::st_as_sfc(sf::st_bbox(c(xmin = b$xmin, ymin = b$ymin, xmax = b$xmax,
                                                       ymax = b$ymax), crs = 4326)),
                           cellsize = d, offset = c(b$xmin, b$ymin))
  expl <- sf::st_transform(sf::st_union(whole$exploratory), 4326)
  cells <- sf::st_intersection(sf::st_sf(geometry = grid), expl)
  cells <- sf::st_collection_extract(cells, "POLYGON")
  cells <- sf::st_transform(sf::st_simplify(sf::st_transform(cells, 5070), dTolerance = 100), 4326)
  cells <- cells[as.numeric(sf::st_area(sf::st_transform(cells, 5070))) > 1e6, ]   # drop slivers < 1 km2
  # id from the cell's lower-left corner, e.g. c-111.50_32.25
  bb <- t(vapply(sf::st_geometry(cells), function(g) as.numeric(sf::st_bbox(g))[1:2], numeric(2)))
  ll <- cbind(floor((bb[, 1] - b$xmin) / d + 1e-6) * d + b$xmin, floor((bb[, 2] - b$ymin) / d + 1e-6) * d + b$ymin)
  cells <- sf::st_sf(feature_id = sprintf("c%.2f_%.2f", ll[, 1], ll[, 2]), kind = "cell",
                     geometry = sf::st_geometry(cells))
  if (anyDuplicated(cells$feature_id))   # a cell split into pieces: one multi-part feature
    cells <- stats::aggregate(cells["kind"], by = list(feature_id = cells$feature_id),
                              FUN = function(x) x[1])[, c("feature_id", "kind")]
  out <- do.call(rbind, c(lapply(feats, sf::st_transform, 4326), list(cells)))
  out$area_km2 <- round(as.numeric(sf::st_area(sf::st_transform(out, 5070))) / 1e6, 1)
  out
}

# One API call for one single polygon (list of rings, lon/lat). Returns a data.frame or NULL.
rap_api_polygon <- function(rings, rc = rap_cfg()) {
  body <- list(type = "Feature",
               geometry = list(type = "Polygon", coordinates = rings),
               properties = list(mask = TRUE, year = NULL))
  json <- jsonlite::toJSON(body, auto_unbox = TRUE, null = "null", digits = 6)
  for (i in seq_len(rc$retries)) {
    res <- tryCatch({
      tf <- tempfile(fileext = ".json"); on.exit(unlink(tf), add = TRUE)
      h <- curl::new_handle(post = TRUE, postfields = json, timeout = 300)
      curl::handle_setheaders(h, "Content-Type" = "application/json")
      r <- curl::curl_fetch_memory(rc$api_url, handle = h)
      if (r$status_code != 200) stop("HTTP ", r$status_code)
      j <- jsonlite::fromJSON(rawToChar(r$content))
      m <- j$properties$production16day
      df <- as.data.frame(m[-1, , drop = FALSE], stringsAsFactors = FALSE)
      names(df) <- m[1, ]
      df[] <- lapply(df, utils::type.convert, as.is = TRUE)
      df
    }, error = function(e) e)
    if (!inherits(res, "error")) return(res)
    rap_log("  API attempt ", i, " failed: ", conditionMessage(res))
    Sys.sleep(30 * i)
  }
  NULL
}

# Area means for one feature (multi-part polygons: one call per part, area-weighted).
rap_api_feature <- function(geom, rc = rap_cfg()) {
  parts <- sf::st_cast(sf::st_sfc(geom, crs = 4326), "POLYGON")
  w <- as.numeric(sf::st_area(sf::st_transform(parts, 5070)))
  keep <- w > 1e6
  parts <- parts[keep]; w <- w[keep]
  res <- list()
  for (k in seq_along(parts)) {
    rings <- lapply(unclass(parts[[k]]), function(m) unname(split(round(m, 6), seq_len(nrow(m)))))
    d <- rap_api_polygon(rings, rc)
    if (is.null(d)) return(NULL)
    d$w <- w[k]
    res[[k]] <- d
    Sys.sleep(rc$api_pause_seconds)
  }
  vars <- c("AFG", "PFG", "HER")
  res <- lapply(res, function(d) { d[vars] <- lapply(d[vars], function(v) ifelse(v < 0, NA, v)); d })  # API nodata = -99
  if (length(res) == 1) return(res[[1]][c("date", "year", "doy", vars)])
  d <- do.call(rbind, res)
  key <- paste(d$date, d$year, d$doy)
  out <- d[!duplicated(key), c("date", "year", "doy")]
  for (v in vars) {
    ok <- !is.na(d[[v]])
    num <- tapply(d[[v]][ok] * d$w[ok], key[ok], sum)
    den <- tapply(d$w[ok], key[ok], sum)
    out[[v]] <- as.numeric((num / den)[paste(out$date, out$year, out$doy)])
  }
  out[order(out$date), ]
}

get_rap_16day <- function(overwrite = FALSE, cfg = load_config()) {
  rc <- rap_cfg(cfg)
  dir <- data_path("rap", "production16day", cfg = cfg)
  dir.create(file.path(dir, "parts"), recursive = TRUE, showWarnings = FALSE)
  feats <- rap_16day_features(cfg, rc)
  sf::st_write(feats, file.path(dir, "rap_16day_cells.gpkg"), layer = "rap_16day_cells",
               delete_dsn = TRUE, quiet = TRUE)
  rap_log("16-day: ", nrow(feats), " polygons (", sum(feats$kind == "cell"), " cells of ",
          rc$cells_deg, " deg)")
  failed <- character(0)
  for (i in seq_len(nrow(feats))) {
    id <- feats$feature_id[i]
    f <- file.path(dir, "parts", paste0(id, ".csv"))
    if (file.exists(f) && !overwrite) next
    d <- rap_api_feature(sf::st_geometry(feats)[[i]], rc)
    if (is.null(d)) { failed <- c(failed, id); next }
    d$feature_id <- id
    utils::write.csv(d[c("feature_id", "date", "year", "doy", "AFG", "PFG", "HER")], f, row.names = FALSE)
    if (i %% 50 == 0) rap_log("16-day: ", i, " of ", nrow(feats), " polygons")
  }
  parts <- list.files(file.path(dir, "parts"), "\\.csv$", full.names = TRUE)
  all <- do.call(rbind, lapply(parts, utils::read.csv, stringsAsFactors = FALSE))
  all <- all[all$feature_id %in% feats$feature_id, ]
  utils::write.csv(all, file.path(dir, "rap_production16day.csv"), row.names = FALSE)
  rap_log("16-day: wrote ", nrow(all), " rows for ", length(unique(all$feature_id)), " polygons",
          if (length(failed)) paste0("; FAILED: ", paste(failed, collapse = ", ")) else "")
  rap_write_readme(cfg)
  if (length(failed)) stop(length(failed), " polygons failed; run get_rap_16day() again to retry them")
  invisible(all)
}

# 16-day production as map stacks: one NetCDF per variable (AFG, PFG, HER) on the cells_deg grid,
# one layer per 16-day period (time = period date). Cells that are only partly inside the
# exploratory polygon hold the mean of the part inside. Written to datasets: rap_16day_grid
# (processed). Cell values only: no interpolation between cells.
build_rap_16day_grid <- function(cfg = load_config()) {
  rc <- rap_cfg(cfg)
  f <- data_path("rap", "production16day", "rap_production16day.csv", cfg = cfg)
  if (!file.exists(f)) stop("Run get_rap_16day() first")
  d <- utils::read.csv(f, stringsAsFactors = FALSE)
  d <- d[grepl("^c", d$feature_id), ]
  ll <- do.call(rbind, strsplit(sub("^c", "", d$feature_id), "_"))
  d$x <- as.numeric(ll[, 1]) + rc$cells_deg / 2
  d$y <- as.numeric(ll[, 2]) + rc$cells_deg / 2
  b <- cfg$bbox
  g <- terra::rast(xmin = b$xmin, xmax = b$xmax, ymin = b$ymin, ymax = b$ymax,
                   resolution = rc$cells_deg, crs = "EPSG:4326")
  dates <- sort(unique(as.Date(d$date)))
  cell <- terra::cellFromXY(g, cbind(d$x, d$y))
  ti <- match(as.Date(d$date), dates)
  out_dir <- data_path("rap_16day_grid", cfg = cfg)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (v in c("AFG", "PFG", "HER")) {
    m <- matrix(NA_real_, terra::ncell(g), length(dates))
    m[cbind(cell, ti)] <- d[[v]]
    r <- terra::rast(g, nlyrs = length(dates))
    terra::values(r) <- m
    terra::time(r) <- dates
    names(r) <- paste0(v, "_", format(dates))
    terra::units(r) <- "lbs/acre"
    out <- file.path(out_dir, sprintf("rap_production16day_%s_%sdeg.nc", tolower(v), rc$cells_deg))
    terra::writeCDF(r, out, varname = v, unit = "lbs/acre", overwrite = TRUE, compression = 5,
                    longname = paste("RAP v3 16-day production,", v, "(area mean of cell inside the exploratory polygon)"))
    rap_log("16-day grid: ", basename(out), " (", length(dates), " periods)")
  }
  invisible(out_dir)
}

# ---- PRISM 4 km convenience copy -------------------------------------------------------

# Template grid: a PRISM file on this machine if there is one, else the PRISM 4 km CONUS
# lattice (1/24 deg, NAD83) cropped to the download box.
rap_prism_template <- function(cfg = load_config()) {
  f <- list.files(data_path("prism", cfg = cfg), "\\.nc$", recursive = TRUE, full.names = TRUE)
  if (length(f)) return(terra::rast(f[1], lyrs = 1))
  g <- terra::rast(xmin = -125.0208333333, xmax = -66.4791666667, ymin = 24.0625, ymax = 49.9375,
                   resolution = 1 / 24, crs = "EPSG:4269")
  b <- cfg$bbox
  terra::crop(g, terra::ext(b$xmin, b$xmax, b$ymin, b$ymax), snap = "out")
}

# Mean of valid 30 m pixels per PRISM cell, plus valid_frac. WGS84 and NAD83 differ by ~1 m
# here, far below 30 m, so the 30 m data are treated as on the PRISM datum.
build_rap_4km <- function(products = c("cover", "production"), overwrite = FALSE, cfg = load_config()) {
  rap_terra_tmp(cfg)
  on.exit(terra::tmpFiles(current = TRUE, remove = TRUE), add = TRUE)
  tmpl <- rap_prism_template(cfg)
  out_dir <- data_path("rap_4km", cfg = cfg)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (pr in products) {
    fs <- list.files(data_path("rap", pr, cfg = cfg), "^rap_.*_[0-9]{4}\\.tif$", full.names = TRUE)
    for (f in fs) {
      y <- as.integer(sub(".*_([0-9]{4})\\.tif$", "\\1", f))
      out <- file.path(out_dir, sprintf("rap_%s_4km_%d.tif", pr, y))
      if (file.exists(out) && !overwrite && file.mtime(out) > file.mtime(f)) next
      r <- terra::rast(f)
      terra::crs(r) <- terra::crs(tmpl)
      t <- terra::crop(tmpl, r, snap = "out")
      m <- terra::resample(r, t, method = "average")
      v <- terra::resample(terra::ifel(is.na(r[[1]]), 0, 1), t, method = "average")
      names(v) <- "valid_frac"
      x <- c(m, v)
      x <- terra::mask(x, terra::classify(v, cbind(0, NA)))
      terra::writeRaster(x, out, overwrite = TRUE,
                         wopt = list(datatype = "FLT4S", names = names(x), gdal = c("COMPRESS=DEFLATE")))
      rap_log("4 km: ", basename(out))
    }
  }
  write_data_readme(
    out_dir, dataset = "RAP v3 cover and production on the PRISM 4 km grid (convenience copy)",
    source_url = "derived from datasets: rap (R/download_rap.R)",
    version = "RAP v3, as published",
    call = "R/download_rap.R :: build_rap_4km()",
    notes = paste0("Bands: RAP bands (mean of valid 30 m pixels in each PRISM cell; cover %, production ",
                   "lbs/acre) and valid_frac (share of the cell with RAP data). Cells with no RAP data are NA.\n",
                   "RAP is not masked for cropland, development or water: cells with farms or towns mix ",
                   "them in. Use valid_frac and a land-cover mask when that matters."))
  invisible(out_dir)
}

rap_write_readme <- function(cfg = load_config()) {
  rc <- rap_cfg(cfg)
  dom <- tryCatch(rap_domain(cfg, rc)$label, error = function(e) rc$domain)
  write_data_readme(
    data_path("rap", cfg = cfg),
    dataset = "Rangeland Analysis Platform (RAP) v3: annual cover, annual and 16-day production",
    source_url = paste0(rc$base_url, " (annual rasters); ", rc$api_url, " (16-day API); https://rangelands.app"),
    version = paste0("RAP ", rc$version, "; remote file dates in remote_files.csv"),
    call = "R/download_rap.R :: get_rap_annual(), get_rap_16day()",
    notes = paste0(
      "Area: ", dom, ". 30 m pixels copied as published (EPSG:4326), not resampled.\n",
      "cover/: bands AFG, BGR, LTR, PFG, SHR, TRE (%), nodata 255. production/: bands AFG, PFG ",
      "(lbs/acre new aboveground biomass that year), nodata 65535.\n",
      "production16day/: area means (lbs/acre per 16-day period; AFG, PFG, HER) from the RAP API with ",
      "mask = true (no cropland, development, water), for grid cells of ", rc$cells_deg,
      " deg clipped to the exploratory polygon and for each whole boundary (rap_16day_cells.gpkg).\n",
      "Limitations: Landsat-based model output, least certain in sparse low desert vegetation; ",
      "annual rasters are not masked for cropland or development; production counts only that ",
      "year's new growth (no carryover of standing dead fuel); Landsat 7 SLC-off (2003-2012) and ",
      "sensor changes add noise. Cite Allred et al. 2021 (cover) and Jones et al. 2021 (production)."))
}
