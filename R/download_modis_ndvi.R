# MODIS 250 m NDVI (MOD13Q1 Terra + MYD13Q1 Aqua, Collection 6.1), as published: a wall-to-wall
# greenness record for green-up and curing timing, used as a given input next to climate and fire
# data (not something this project models or corrects).
#
# Why this product: 16-day composites from each satellite, offset by 8 days, so Terra + Aqua give a
# value every 8 days from 2000 (Terra) / mid-2002 (Aqua) to the present, at 250 m. Yearly and
# quarterly products (RAP, RPMS) can't show when fuels greened up or cured within a season; this can,
# including the two Sonoran seasons (winter-spring and monsoon).
# End of record: Terra stopped taking new data on 2026-12-01 (NASA Earthdata notice, 2026-11-17);
# Aqua MODIS is near the end of its mission too. VIIRS (VNP13 / VJ113, 500 m, 2012 on) is NASA's
# continuation; add it later if the record must run past MODIS.
#
# Source: Microsoft Planetary Computer, STAC collection "modis-13Q1-061" (both satellites), public,
# no login. Files are Cloud-Optimized GeoTIFFs on Azure blob storage, one per tile, date and layer;
# reading needs a short-lived anonymous access token, fetched automatically from
#   https://planetarycomputer.microsoft.com/api/sas/v1/token/<storage account>/<container>
# (the per-collection token endpoint returned tokens that the blob store refused, 2026-12-18).
# Tiles over the study area: h08v05 and h09v05 (sinusoidal grid).
# Gaps: the Planetary Computer catalog lacks some composites (23 of ~1,170 on 2026-12-18: Jul-Nov 2025
# for both satellites, a few single dates in 2022-2025, and one with a tile missing). Those are read
# from NASA LP DAAC instead (same granules, HDF4 files found through the public CMR search), which
# needs a NASA Earthdata login in a netrc file (config modis: fallback, netrc). Without the login they
# are skipped and logged. inventory.csv says where each composite came from (source column).
#
# Layers kept per composite (as published, Int16):
#   ndvi          NDVI x 10000 (valid -2000..10000)
#   reliability   pixel reliability: 0 good, 1 marginal, 2 snow/ice, 3 cloudy
#   doy           day of year each pixel's value was observed (within the 16-day window)
# Raw files are not screened: screening (reliability, land cover) happens in the 4 km step.
#
# Pixels are copied on the native MODIS sinusoidal 250 m grid (231.656 m), never resampled: tiles are
# mosaicked with -tap on the global MODIS lattice, so every file shares one grid. Area (config modis:
# domain): exploratory (default; window around the exploratory polygon + buffer_km, pixels outside
# set to nodata) or bbox (the whole download box, no mask).
#
# Files, in datasets: modis_ndvi (raw):
#   <year>/modis_ndvi_<year>_<doy>_<sensor>.tif   3 bands (ndvi, reliability, doy), Int16, nodata -32768;
#        <doy> = first day of the 16-day composite (Terra 001, 017, ...; Aqua 009, 025, ...),
#        <sensor> = terra or aqua
#   inventory.csv       composites on the server at the last run (item ids, tiles, source)
#   remote_files.csv    item ids of each composite read (an id changes when NASA reprocesses a
#                       composite; the update step re-reads those)
#   download_log.txt, README.md
# and in datasets: modis_ndvi_4km (processed), on the PRISM 4 km grid:
#   modis_ndvi_4km_<year>.tif        one layer per composite (Terra and Aqua interleaved by date), named
#                                    <start date>_<sensor>; mean NDVI of screened 250 m pixels (real NDVI)
#   modis_validfrac_4km_<year>.tif   same layers: share of the cell's 250 m pixels that passed the screen
#   modis_layers_4km_<year>.csv      layer, sensor, start, end, mid (composite centre date)
#   greenness/modis_rg_4km_<year>.tif         relative greenness, 0-100 (see build_modis_greenness())
#   greenness/modis_ndvianom_4km_<year>.tif   NDVI minus the reference mean for the same composite period
#   greenness/reference_*.tif                 per-cell low/high NDVI and per-period mean NDVI
#
# Usage (nimbus or the laptop; reaches planetarycomputer.microsoft.com, *.blob.core.windows.net,
# cmr.earthdata.nasa.gov and data.lpdaac.earthdatacloud.nasa.gov):
#   source("R/download_modis_ndvi.R")
#   modis_inventory(years = 2024)                  # what is on the server (no download)
#   get_modis(years = 2024)                        # one year, both satellites (~46 composites)
#   get_modis()                                    # everything (resumes; skips finished files)
#   get_modis(update = TRUE)                       # also re-read composites NASA reprocessed
#   build_modis_4km()                              # PRISM-grid stacks
#   build_modis_greenness()                        # relative greenness + NDVI anomalies (4 km)
# Headless: Rscript R/run_modis_download.R (see that file).

source(here::here("R/setup.R"))
suppressPackageStartupMessages({
  library(terra)
  library(sf)
})

modis_layers <- c(ndvi = "250m_16_days_NDVI", reliability = "250m_16_days_pixel_reliability",
                  doy = "250m_16_days_composite_day_of_the_year")
modis_nodata <- -32768L
# MODIS sinusoidal grid (sphere R = 6371007.181 m); 250 m product pixel = 231.656358263889 m.
modis_crs <- "+proj=sinu +lon_0=0 +x_0=0 +y_0=0 +R=6371007.181 +units=m +no_defs"
modis_res <- 231.656358263889

modis_cfg <- function(cfg = load_config()) {
  m <- cfg$modis %||% list()
  m$stac_url <- sub("/$", "", m$stac_url %||% "https://planetarycomputer.microsoft.com/api/stac/v1")
  m$sas_url <- sub("/$", "", m$sas_url %||% "https://planetarycomputer.microsoft.com/api/sas/v1")
  m$collection <- m$collection %||% "modis-13Q1-061"
  m$fallback <- m$fallback %||% "lpdaac"           # "none" = Planetary Computer only
  m$cmr_url <- sub("/$", "", m$cmr_url %||% "https://cmr.earthdata.nasa.gov/search")
  m$sensors <- unlist(m$sensors %||% c("terra", "aqua"))
  m$start_year <- m$start_year %||% 2000
  m$domain <- m$domain %||% "exploratory"
  m$buffer_km <- m$buffer_km %||% 5
  m$retries <- m$retries %||% 4
  m$workers <- m$workers %||% 6
  # The 4 km step is CPU-bound (downloads mostly wait on the network): its own, smaller worker count,
  # never more than the machine's cores minus one.
  m$workers_4km <- min(m$workers_4km %||% 2, max(1, parallel::detectCores(logical = FALSE) - 1, na.rm = TRUE))
  m$gdal_cache_mb <- m$gdal_cache_mb %||% 512
  m$good_reliability <- unlist(m$good_reliability %||% c(0, 1))
  m$exclude_mask <- m$exclude_mask %||% NULL
  m$reference_years <- unlist(m$reference_years %||% c(2003, 2022))
  m$rg_percentiles <- unlist(m$rg_percentiles %||% c(0.02, 0.98))
  m$min_valid_frac <- m$min_valid_frac %||% 0.5
  m
}

modis_log <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste0(...))
  message(line)
  f <- data_path("modis_ndvi", "download_log.txt")
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  cat(line, "\n", file = f, append = TRUE, sep = "")
}

modis_file <- function(year, doy, sensor, cfg = load_config()) {
  data_path("modis_ndvi", year, sprintf("modis_ndvi_%d_%03d_%s.tif", as.integer(year), as.integer(doy), sensor),
            cfg = cfg)
}

# Parse composite file names: year, doy, sensor (also for the 4 km layer names)
parse_modis_file <- function(f) {
  m <- regmatches(basename(f), regexec("^modis_ndvi_([0-9]{4})_([0-9]{3})_(terra|aqua)\\.tif$", basename(f)))
  data.frame(year = as.integer(vapply(m, `[`, "", 2)), doy = as.integer(vapply(m, `[`, "", 3)),
             sensor = vapply(m, `[`, "", 4), stringsAsFactors = FALSE)
}

http_json <- function(url, retries = 4, timeout = 120) {
  for (i in seq_len(retries)) {
    r <- tryCatch(curl::curl_fetch_memory(url, handle = curl::new_handle(timeout = timeout)),
                  error = function(e) list(status_code = 0, content = charToRaw(conditionMessage(e))))
    if (r$status_code == 200) return(jsonlite::fromJSON(rawToChar(r$content), simplifyVector = FALSE))
    if (i < retries) Sys.sleep(10 * i)
  }
  stop("HTTP ", r$status_code, " from ", url, ": ", substr(rawToChar(r$content), 1, 200))
}

# ---- Access token (anonymous, ~45 min; cached per storage container) ----------------------------
.modis_tokens <- new.env()

modis_sign <- function(href, mc = modis_cfg()) {
  m <- regmatches(href, regexec("^https://([^.]+)\\.blob\\.core\\.windows\\.net/([^/]+)/", href))[[1]]
  if (length(m) != 3) return(href)
  key <- paste(m[2], m[3], sep = "/")
  tk <- .modis_tokens[[key]]
  if (is.null(tk) || Sys.time() > tk$expiry - 600) {
    j <- http_json(sprintf("%s/token/%s/%s", mc$sas_url, m[2], m[3]))
    exp <- as.POSIXct(sub("Z$", "", j[["msft:expiry"]]), format = "%Y-%m-%dT%H:%M:%S", tz = "UTC")
    if (is.na(exp)) exp <- Sys.time() + 1800
    tk <- list(token = j$token, expiry = exp)
    assign(key, tk, envir = .modis_tokens)
  }
  paste0(href, "?", tk$token)
}

# ---- Area ----------------------------------------------------------------------------------
# Read window (MODIS sinusoidal metres) and mask polygon; ll = lon/lat box for the STAC search.
modis_domain <- function(cfg = load_config(), mc = modis_cfg(cfg)) {
  b <- cfg$bbox
  ex <- seq(b$xmin, b$xmax, length.out = ceiling((b$xmax - b$xmin) / 0.05) + 1)
  ey <- seq(b$ymin, b$ymax, length.out = ceiling((b$ymax - b$ymin) / 0.05) + 1)
  ring <- rbind(cbind(ex, b$ymin), cbind(b$xmax, ey[-1]), cbind(rev(ex)[-1], b$ymax), cbind(b$xmin, rev(ey)[-1]))
  box <- sf::st_sfc(sf::st_polygon(list(unname(ring))), crs = 4326)
  if (identical(mc$domain, "bbox")) {
    m <- NULL
    area <- sf::st_transform(box, modis_crs)
    label <- "download box"
  } else {
    a <- study_area_sf("exploratory", cfg = cfg)
    if (is.null(a)) {
      stop("Exploratory polygon not found: ", study_area_file("exploratory", cfg = cfg),
           "\nCopy Sonoran_Fire_Study_Area.gpkg there (no script downloads it), or set modis: domain: bbox.",
           call. = FALSE)
    }
    m <- sf::st_union(a)                                   # EPSG:5070
    if (mc$buffer_km > 0) m <- sf::st_buffer(m, mc$buffer_km * 1000)
    m <- sf::st_transform(m, modis_crs)
    area <- m
    label <- sprintf("exploratory polygon + %s km buffer", mc$buffer_km)
  }
  w <- sf::st_bbox(area)
  # snap outward to the MODIS lattice (multiples of the pixel size from the grid origin at 0)
  snap <- function(v, f) f(v / modis_res) * modis_res
  window <- c(xmin = snap(w[["xmin"]], floor), ymin = snap(w[["ymin"]], floor),
              xmax = snap(w[["xmax"]], ceiling), ymax = snap(w[["ymax"]], ceiling))
  ll <- sf::st_bbox(sf::st_transform(area, 4326))
  list(window = window, mask = m, label = label,
       ll = round(c(ll[["xmin"]], ll[["ymin"]], ll[["xmax"]], ll[["ymax"]]), 4))
}

# ---- What is on the server -----------------------------------------------------------------
# STAC items (one per tile x composite) for one year, as a data frame.
modis_search_year <- function(year, dom, mc = modis_cfg()) {
  url <- sprintf("%s/search?collections=%s&bbox=%s&datetime=%d-01-01T00:00:00Z/%d-12-31T23:59:59Z&limit=500",
                 mc$stac_url, mc$collection, paste(dom$ll, collapse = ","), year, year)
  feats <- list()
  while (!is.null(url)) {
    j <- http_json(url, retries = mc$retries)
    feats <- c(feats, j$features)
    nxt <- Filter(function(l) identical(l$rel, "next"), j$links)
    url <- if (length(nxt)) nxt[[1]]$href else NULL
  }
  if (!length(feats)) return(NULL)
  x <- do.call(rbind, lapply(feats, function(f) {
    id <- f$id   # e.g. MOD13Q1.A2024001.h08v05.061.2024022142319
    p <- regmatches(id, regexec("^(MOD|MYD)13Q1\\.A([0-9]{4})([0-9]{3})\\.(h[0-9]{2}v[0-9]{2})\\.", id))[[1]]
    if (length(p) != 5) return(NULL)
    href <- vapply(modis_layers, function(a) f$assets[[a]]$href %||% NA_character_, "")
    data.frame(id = id, sensor = if (p[2] == "MOD") "terra" else "aqua", year = as.integer(p[3]),
               doy = as.integer(p[4]), tile = p[5],
               start = substr(f$properties$start_datetime %||% NA, 1, 10),
               end = substr(f$properties$end_datetime %||% NA, 1, 10),
               href_ndvi = href[["ndvi"]], href_reliability = href[["reliability"]], href_doy = href[["doy"]],
               stringsAsFactors = FALSE)
  }))
  x <- x[x$year == year & x$sensor %in% mc$sensors, ]
  # The catalog sometimes lists two productions of one tile-composite (NASA reprocessed it, e.g.
  # MOD13Q1.A2024129.h08v05 produced 2024148 and 2024153): keep the newest (last id field).
  x <- x[order(sub(".*\\.", "", x$id), decreasing = TRUE), ]
  x <- x[!duplicated(paste(x$sensor, x$doy, x$tile)), ]
  x[order(x$doy, x$sensor, x$tile), ]
}

# Composite start days each satellite should have in a year (Terra from 2000-049, Aqua from 2002-185)
modis_expected <- function(years, sensors = c("terra", "aqua")) {
  do.call(rbind, lapply(years, function(y) do.call(rbind, lapply(sensors, function(s) {
    d <- if (s == "terra") seq(1, 353, 16) else seq(9, 361, 16)
    if (s == "terra") d <- d[y > 2000 | d >= 49]
    if (s == "aqua") d <- if (y < 2002) integer(0) else d[y > 2002 | d >= 185]
    if (!length(d)) return(NULL)
    data.frame(sensor = s, year = y, doy = d, stringsAsFactors = FALSE)
  }))))
}

# Fallback for composites the Planetary Computer catalog lacks (2026-12-18: 17 of ~1,170, mostly
# Jul-Nov 2025, plus terra 2023-049, 2024-225, 2024-353 and aqua 2022-345, 2023-297, 2024-361):
# the same granules from NASA LP DAAC (HDF4 files, ~100-250 MB per tile). Needs a NASA Earthdata
# login in a netrc file (machine urs.earthdata.nasa.gov login <user> password <password>), at
# modis: netrc, else ~/.netrc or ~/_netrc. CMR search is public; downloads need the login.
modis_cmr_year <- function(year, sensor, dom, mc = modis_cfg()) {
  sn <- if (sensor == "terra") "MOD13Q1" else "MYD13Q1"
  url <- sprintf(paste0("%s/granules.json?short_name=%s&version=061&temporal=%d-01-01T00:00:00Z,%d-12-31T23:59:59Z",
                        "&bounding_box=%s&page_size=2000"), mc$cmr_url, sn, year, year, paste(dom$ll, collapse = ","))
  e <- http_json(url, retries = mc$retries)$feed$entry
  if (!length(e)) return(NULL)
  x <- do.call(rbind, lapply(e, function(g) {
    id <- sub("\\.hdf$", "", g$producer_granule_id %||% g$title %||% "")
    p <- regmatches(id, regexec("^(MOD|MYD)13Q1\\.A([0-9]{4})([0-9]{3})\\.(h[0-9]{2}v[0-9]{2})\\.", id))[[1]]
    href <- Filter(function(l) grepl("data#$", l$rel %||% "") && grepl("^https://.*\\.hdf$", l$href), g$links)
    if (length(p) != 5 || !length(href)) return(NULL)
    data.frame(id = id, sensor = sensor, year = as.integer(p[3]), doy = as.integer(p[4]), tile = p[5],
               start = substr(g$time_start, 1, 10), end = substr(g$time_end, 1, 10),
               href_ndvi = NA_character_, href_reliability = NA_character_, href_doy = NA_character_,
               href_hdf = href[[1]]$href, stringsAsFactors = FALSE)
  }))
  x <- x[x$year == year, ]
  x <- x[order(sub(".*\\.", "", x$id), decreasing = TRUE), ]
  x[!duplicated(paste(x$doy, x$tile)), ]
}

modis_netrc <- function(mc = modis_cfg()) {
  cands <- c(mc$netrc %||% "", path.expand(c("~/.netrc", "~/_netrc")),
             file.path(Sys.getenv("USERPROFILE"), c(".netrc", "_netrc")))
  cands <- cands[nzchar(cands) & file.exists(cands)]
  for (f in cands) if (any(grepl("urs.earthdata.nasa.gov", readLines(f, warn = FALSE), fixed = TRUE))) return(f)
  NULL
}

# Composites (sensor x year x doy) on the server, with their tiles and item ids. Also returns the
# per-tile items (attr "items") for the download step. Composites missing from the Planetary
# Computer are looked up at NASA LP DAAC (modis: fallback: lpdaac; source column). Writes inventory.csv.
modis_inventory <- function(years = NULL, cfg = load_config()) {
  mc <- modis_cfg(cfg)
  dom <- modis_domain(cfg, mc)
  years <- years %||% seq(mc$start_year, as.integer(format(Sys.Date(), "%Y")))
  items <- do.call(rbind, lapply(years, function(y) modis_search_year(y, dom, mc)))
  if (!is.null(items)) items$href_hdf <- NA_character_
  if (identical(mc$fallback, "lpdaac")) {
    # expected composites that should exist by now (NASA posts a composite ~1-3 weeks after it ends)
    exp <- modis_expected(years, mc$sensors)
    exp <- exp[as.Date(sprintf("%d-01-01", exp$year)) + exp$doy - 1 <= Sys.Date() - 25, ]
    # also composites the Planetary Computer has with a tile missing
    ik <- paste(items$sensor, items$year, items$doy)
    nt <- table(ik)
    part <- names(nt)[nt < length(unique(items$tile))]
    miss <- exp[!paste(exp$sensor, exp$year, exp$doy) %in% setdiff(ik, part), ]
    if (nrow(miss)) {
      got <- do.call(rbind, lapply(split(miss, paste(miss$sensor, miss$year)), function(m) {
        x <- tryCatch(modis_cmr_year(m$year[1], m$sensor[1], dom, mc), error = function(e) {
          modis_log("LP DAAC search failed for ", m$sensor[1], " ", m$year[1], ": ", conditionMessage(e)); NULL })
        if (is.null(x)) NULL else x[x$doy %in% m$doy, ]
      }))
      if (!is.null(got) && nrow(got)) {
        gk <- paste(got$sensor, got$year, got$doy)
        gn <- table(gk)
        # take LP DAAC only where it has more tiles than the Planetary Computer
        better <- names(gn)[gn > as.vector(nt[match(names(gn), names(nt))]) | !names(gn) %in% names(nt)]
        got <- got[gk %in% better, ]
        items <- rbind(items[!ik %in% better, , drop = FALSE], got[names(items) %||% names(got)])
      }
      found <- unique(paste(got$sensor, got$year, sprintf("%03d", got$doy)))
      modis_log(sprintf("Not on the Planetary Computer: %d composite(s); found at LP DAAC: %d (%s)", nrow(miss),
                        length(found), paste(found, collapse = ", ")))
    }
  }
  if (is.null(items) || !nrow(items)) {
    modis_log("Server inventory: no composites found for ", min(years), "-", max(years))
    return(structure(data.frame(), items = items))
  }
  all_tiles <- sort(unique(items$tile))
  key <- paste(items$sensor, items$year, items$doy)
  inv <- do.call(rbind, lapply(split(items, key), function(d) {
    d <- d[order(d$tile), ]
    data.frame(sensor = d$sensor[1], year = d$year[1], doy = d$doy[1], start = d$start[1], end = d$end[1],
               tiles = paste(d$tile, collapse = " "), n_tiles = nrow(d), item_ids = paste(d$id, collapse = " "),
               source = if (all(is.na(d$href_hdf))) "planetary_computer" else "lpdaac",
               stringsAsFactors = FALSE)
  }))
  inv <- inv[order(inv$year, inv$doy, inv$sensor), ]
  rownames(inv) <- NULL
  inv$complete <- inv$n_tiles == length(all_tiles)
  f <- data_path("modis_ndvi", "inventory.csv", cfg = cfg)
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  # keep rows for years not searched this time
  if (file.exists(f)) {
    old <- utils::read.csv(f, stringsAsFactors = FALSE)
    old <- old[!old$year %in% years, intersect(names(old), names(inv)), drop = FALSE]
    if (nrow(old)) inv_all <- rbind(old, inv[names(old)]) else inv_all <- inv
  } else inv_all <- inv
  utils::write.csv(inv_all[order(inv_all$year, inv_all$doy, inv_all$sensor), ], f, row.names = FALSE)
  modis_log(sprintf("Server inventory %d-%d: %d composites (%s), tiles %s; %d incomplete (missing a tile)",
                    min(years), max(years), nrow(inv),
                    paste(table(inv$sensor), names(table(inv$sensor)), collapse = ", "),
                    paste(all_tiles, collapse = " "), sum(!inv$complete)))
  structure(inv, items = items)
}

# ---- Read one composite --------------------------------------------------------------------
modis_gdal_options <- function(mc = modis_cfg()) {
  c(GDAL_DISABLE_READDIR_ON_OPEN = "EMPTY_DIR",
    GDAL_HTTP_MULTIRANGE = "YES",
    GDAL_HTTP_MERGE_CONSECUTIVE_RANGES = "YES",
    GDAL_CACHEMAX = as.character(mc$gdal_cache_mb),
    GDAL_HTTP_MAX_RETRY = "5",
    GDAL_HTTP_RETRY_DELAY = "10",
    GDAL_HTTP_TIMEOUT = "300",
    VSI_CACHE = "TRUE", VSI_CACHE_SIZE = "50000000")
}

modis_file_matches <- function(f, window) {
  r <- tryCatch(terra::rast(f), error = function(e) NULL)
  if (is.null(r) || terra::nlyr(r) != 3) return(FALSE)
  e <- as.vector(terra::ext(r))
  all(abs(e - c(window[["xmin"]], window[["xmax"]], window[["ymin"]], window[["ymax"]])) < modis_res)
}

# items: the per-tile STAC rows for one composite (same sensor, year, doy)
get_modis_composite <- function(items, overwrite = FALSE, cfg = load_config()) {
  mc <- modis_cfg(cfg)
  dom <- modis_domain(cfg, mc)
  s <- items$sensor[1]; y <- items$year[1]; d <- items$doy[1]
  tag <- sprintf("%s %d-%03d", s, y, d)
  out <- modis_file(y, d, s, cfg)
  if (file.exists(out) && !overwrite && modis_file_matches(out, dom$window)) return(invisible(list(out = out)))
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  tmpdir <- data_path("modis_ndvi", "tmp", cfg = cfg)
  dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)
  terra::terraOptions(tempdir = tmpdir, progress = 0)
  w <- dom$window
  t0 <- Sys.time()
  tmp <- setNames(file.path(tmpdir, sprintf("%s_%d_%03d_%s.tif", s, y, d, names(modis_layers))), names(modis_layers))
  on.exit(unlink(tmp), add = TRUE)
  lpdaac <- !all(is.na(items$href_hdf %||% NA))
  # Fill values: COGs (Planetary Computer) store reliability as Byte with 255; the NASA HDF files as int8 with -1.
  srcnodata <- c(ndvi = "-3000", reliability = if (lpdaac) "-1" else "255", doy = "-1")
  if (lpdaac) {
    hdf <- modis_fetch_hdf(items$href_hdf, tmpdir, mc)
    on.exit(unlink(hdf), add = TRUE)
    sds <- c(ndvi = "250m 16 days NDVI", reliability = "250m 16 days pixel reliability",
             doy = "250m 16 days composite day of the year")
  }
  for (k in names(modis_layers)) {
    ok <- FALSE
    for (i in seq_len(mc$retries)) {
      ok <- tryCatch({
        src <- if (lpdaac) sprintf('HDF4_EOS:EOS_GRID:"%s":MODIS_Grid_16DAY_250m_500m_VI:"%s"', hdf, sds[[k]])
               else paste0("/vsicurl/", vapply(items[[paste0("href_", k)]], modis_sign, "", mc = mc))   # fresh token if near expiry
        unlink(tmp[[k]])
        # Same sinusoidal lattice in and out (-tap, native pixel size, nearest): a straight copy.
        sf::gdal_utils("warp", source = src, destination = tmp[[k]],
                       options = c("-t_srs", modis_crs, "-te", w[["xmin"]], w[["ymin"]], w[["xmax"]], w[["ymax"]],
                                   "-tr", modis_res, modis_res, "-r", "near", "-ot", "Int16",
                                   "-srcnodata", srcnodata[[k]], "-dstnodata", as.character(modis_nodata),
                                   "-co", "COMPRESS=DEFLATE", "-co", "TILED=YES", "-overwrite"),
                       config_options = modis_gdal_options(mc))
        if (!file.exists(tmp[[k]]) || file.size(tmp[[k]]) == 0) stop("GDAL wrote no file")
        TRUE
      }, error = function(e) { modis_log("  ", tag, " ", k, " attempt ", i, " failed: ", conditionMessage(e)); FALSE })
      if (ok) break
      Sys.sleep(30 * i)
    }
    if (!ok) stop("Could not read ", tag, " ", k)
  }
  r <- terra::rast(unname(tmp))
  names(r) <- names(modis_layers)
  part <- sub("\\.tif$", ".part.tif", out)
  wopt <- list(datatype = "INT2S", NAflag = modis_nodata, names = names(r),
               gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2", "TILED=YES"))
  if (is.null(dom$mask)) terra::writeRaster(r, part, overwrite = TRUE, wopt = wopt)
  else terra::mask(r, terra::vect(dom$mask), filename = part, overwrite = TRUE, wopt = wopt)
  file.rename(part, out)
  modis_log(sprintf("%s: %.0f MB in %.1f min (%d tiles%s)", tag, file.size(out) / 2^20,
                    as.numeric(difftime(Sys.time(), t0, units = "mins")), nrow(items), if (lpdaac) ", LP DAAC" else ""))
  invisible(list(out = out, sensor = s, year = y, doy = d, item_ids = paste(sort(items$id), collapse = " "),
                 source = if (lpdaac) "lpdaac" else "planetary_computer"))
}

# Download LP DAAC HDF granules with the Earthdata login from netrc (curl follows the login redirect
# and keeps the session cookie). Returns local paths; the caller deletes them.
modis_fetch_hdf <- function(hrefs, dir, mc = modis_cfg()) {
  nr <- modis_netrc(mc)
  if (is.null(nr)) stop("Composite only at NASA LP DAAC, which needs an Earthdata login: no netrc file with ",
                        "'machine urs.earthdata.nasa.gov login <user> password <password>' (modis: netrc, ~/.netrc)")
  cookies <- tempfile("urs_cookies_", tmpdir = dir)
  on.exit(unlink(cookies), add = TRUE)
  vapply(hrefs, function(u) {
    out <- file.path(dir, basename(u))
    for (i in seq_len(mc$retries)) {
      code <- suppressWarnings(system2("curl", c("-s", "-L", "--fail", "--netrc-file", shQuote(nr), "-c", shQuote(cookies),
                                                 "-b", shQuote(cookies), "-m", "1800", "-o", shQuote(out), shQuote(u)),
                                       stdout = FALSE, stderr = FALSE))
      if (identical(as.integer(code), 0L) && file.exists(out) && file.size(out) > 1e6) return(out)
      unlink(out)
      Sys.sleep(30 * i)
    }
    stop("LP DAAC download failed (check the Earthdata login in ", nr, "): ", u)
  }, "", USE.NAMES = FALSE)
}

modis_remote_log <- function(res, cfg = load_config()) {
  res <- Filter(function(r) is.list(r) && !is.null(r$item_ids), res)
  if (!length(res)) return(invisible())
  f <- data_path("modis_ndvi", "remote_files.csv", cfg = cfg)
  old <- if (file.exists(f)) utils::read.csv(f, stringsAsFactors = FALSE) else NULL
  new <- do.call(rbind, lapply(res, function(r) data.frame(
    sensor = r$sensor, year = r$year, doy = r$doy, item_ids = r$item_ids, source = r$source %||% NA,
    read_on = format(Sys.time(), "%Y-%m-%d %H:%M"), stringsAsFactors = FALSE)))
  if (!is.null(old)) old <- old[!paste(old$sensor, old$year, old$doy) %in% paste(new$sensor, new$year, new$doy), ]
  out <- rbind(old, new)
  utils::write.csv(out[order(out$year, out$doy, out$sensor), ], f, row.names = FALSE)
}

modis_job <- function(items, overwrite, cfg = load_config()) {
  tryCatch(get_modis_composite(items, overwrite = overwrite, cfg = cfg),
           error = function(e) {
             modis_log("FAILED ", items$sensor[1], " ", items$year[1], "-", sprintf("%03d", items$doy[1]), ": ",
                       conditionMessage(e))
             list(error = conditionMessage(e))
           })
}

# Read every composite on the server for the given years. Resumable: finished files are skipped.
# update = TRUE also re-reads composites whose item ids changed (NASA reprocessing or a late tile).
# Composites missing a tile on the server are read anyway (the gap is nodata) and logged; they are
# re-read automatically once the missing tile appears (the item ids change).
get_modis <- function(years = NULL, update = FALSE, cfg = load_config()) {
  mc <- modis_cfg(cfg)
  dom <- modis_domain(cfg, mc)   # fails early if the polygon is missing
  inv <- modis_inventory(years, cfg)
  items <- attr(inv, "items")
  if (!nrow(inv)) stop("No MODIS composites found on the server for this selection")
  rf <- data_path("modis_ndvi", "remote_files.csv", cfg = cfg)
  read <- if (file.exists(rf)) utils::read.csv(rf, stringsAsFactors = FALSE) else NULL
  key <- paste(inv$sensor, inv$year, inv$doy)
  changed <- if (is.null(read)) rep(FALSE, nrow(inv)) else {
    old <- read$item_ids[match(key, paste(read$sensor, read$year, read$doy))]
    !is.na(old) & old != vapply(strsplit(inv$item_ids, " "), function(v) paste(sort(v), collapse = " "), "")
  }
  if (any(changed) && !update)
    modis_log(sum(changed), " composite(s) changed on the server since we read them (",
              paste(key[changed], collapse = ", "), "); run the update step to re-read them")
  done <- vapply(seq_len(nrow(inv)), function(i) {
    f <- modis_file(inv$year[i], inv$doy[i], inv$sensor[i], cfg)
    file.exists(f) && modis_file_matches(f, dom$window) && !(update && changed[i])
  }, TRUE)
  if (any(!inv$complete[!done]))
    modis_log("Missing a tile on the server (read anyway, gap = nodata): ",
              paste(key[!done & !inv$complete], collapse = ", "))
  todo <- which(!done)
  if (length(todo) && is.null(modis_netrc(mc)) && any(inv$source[todo] == "lpdaac")) {
    lp <- todo[inv$source[todo] == "lpdaac"]
    modis_log("SKIPPED ", length(lp), " composite(s) only at NASA LP DAAC (no Earthdata login in a netrc file; see ",
              "config modis: netrc): ", paste(key[lp], collapse = ", "))
    todo <- setdiff(todo, lp)
  }
  if (!length(todo)) { modis_log("Nothing to read: all ", nrow(inv), " composites on disk"); modis_write_readme(cfg); return(invisible(TRUE)) }
  ikey <- paste(items$sensor, items$year, items$doy)
  jobs <- lapply(todo, function(i) items[ikey == key[i], ])
  ow <- changed[todo]
  nw <- min(mc$workers, length(jobs))
  modis_log(length(jobs), " composites to read (", nrow(inv) - length(jobs), " already on disk), ", nw, " at a time")
  res <- if (nw > 1) {
    cl <- parallel::makePSOCKcluster(nw, outfile = "")
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, function(root) { setwd(root); source(file.path(root, "R/download_modis_ndvi.R")); NULL },
                          here::here())
    parallel::clusterMap(cl, modis_job, jobs, ow, MoreArgs = list(cfg = cfg), .scheduling = "dynamic")
  } else Map(modis_job, jobs, ow, MoreArgs = list(cfg = cfg))
  modis_remote_log(res, cfg)
  failed <- Filter(function(r) !is.list(r) || !is.null(r$error), res)
  modis_write_readme(cfg)
  if (length(failed)) stop(length(failed), " of ", length(jobs), " composites failed (see download_log.txt); run again to retry them")
  invisible(TRUE)
}

# ---- PRISM 4 km stacks ---------------------------------------------------------------------

# PRISM template grid: a PRISM file on this machine if there is one, else the PRISM 4 km
# lattice (1/24 deg, NAD83) cropped to the download box.
modis_prism_template <- function(cfg = load_config()) {
  f <- list.files(data_path("prism", cfg = cfg), "\\.nc$", recursive = TRUE, full.names = TRUE)
  g <- if (length(f)) terra::rast(f[1], lyrs = 1) else
    terra::rast(xmin = -125.0208333333, xmax = -66.4791666667, ymin = 24.0625, ymax = 49.9375,
                resolution = 1 / 24, crs = "EPSG:4269")
  b <- cfg$bbox
  terra::crop(g, terra::ext(b$xmin, b$xmax, b$ymin, b$ymax), snap = "out")
}

# Optional land-cover screen (config modis: exclude_mask): a raster of any grid where 1 marks pixels
# to drop (e.g. irrigated cropland, developed land, water). Resampled to the MODIS grid (nearest).
modis_exclude <- function(tmpl, cfg = load_config(), mc = modis_cfg(cfg)) {
  f <- mc$exclude_mask
  if (is.null(f) || !nzchar(f)) return(NULL)
  if (!is_abs_path(f)) f <- file.path(cfg$raw_dir, f)
  if (!file.exists(f)) { modis_log("4 km: exclude_mask ", f, " not found; no land-cover screen"); return(NULL) }
  m <- terra::project(terra::rast(f)[[1]], tmpl, method = "near")
  terra::ifel(m == 1, 1, NA)
}

# Mean NDVI of screened 250 m pixels per PRISM cell, and the share of the cell's pixels kept.
# Screen: reliability in modis: good_reliability (default 0 good + 1 marginal), NDVI -0.2..1.0,
# and the optional exclude_mask. 250 m pixels are summed into ~1 km blocks (4 x 4, keeping counts)
# in the sinusoidal grid, then projected to the PRISM grid with area weighting ("sum").
build_modis_4km <- function(years = NULL, overwrite = FALSE, cfg = load_config()) {
  mc <- modis_cfg(cfg)
  fs <- list.files(data_path("modis_ndvi", cfg = cfg), "^modis_ndvi_[0-9]{4}_[0-9]{3}_(terra|aqua)\\.tif$",
                   recursive = TRUE, full.names = TRUE)
  if (!length(fs)) stop("No MODIS composites on disk: run get_modis() first")
  info <- cbind(path = fs, parse_modis_file(fs), stringsAsFactors = FALSE)
  if (!is.null(years)) info <- info[info$year %in% years, ]
  out_dir <- data_path("modis_ndvi_4km", cfg = cfg)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  yrs <- sort(unique(info$year))
  todo <- yrs[vapply(yrs, function(y) {
    o <- file.path(out_dir, sprintf("modis_ndvi_4km_%d.tif", y))
    overwrite || !file.exists(o) || file.mtime(o) < max(file.mtime(info$path[info$year == y])) ||
      nrow(utils::read.csv(sub("ndvi_4km_(\\d+)\\.tif$", "layers_4km_\\1.csv", o))) != sum(info$year == y)
  }, TRUE)]
  if (!length(todo)) { modis_log("4 km: all years up to date"); return(invisible(out_dir)) }
  nw <- min(mc$workers_4km, length(todo))
  modis_log("4 km: ", length(todo), " year(s) to build, ", nw, " at a time")
  run <- function(y) tryCatch(build_modis_4km_year(y, info[info$year == y, ], cfg), error = function(e) {
    modis_log("4 km FAILED ", y, ": ", conditionMessage(e)); list(error = conditionMessage(e)) })
  res <- if (nw > 1) {
    cl <- parallel::makePSOCKcluster(nw, outfile = "")
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, function(root) { setwd(root); source(file.path(root, "R/download_modis_ndvi.R")); NULL },
                          here::here())
    parallel::clusterExport(cl, c("info", "cfg"), envir = environment())
    parallel::parLapplyLB(cl, todo, run)
  } else lapply(todo, run)
  modis_write_readme_4km(cfg)
  bad <- Filter(function(r) is.list(r) && !is.null(r$error), res)
  if (length(bad)) stop(length(bad), " year(s) failed in the 4 km step (see download_log.txt)")
  invisible(out_dir)
}

build_modis_4km_year <- function(y, info, cfg = load_config()) {
  mc <- modis_cfg(cfg)
  tmpdir <- data_path("modis_ndvi", "tmp", cfg = cfg)
  dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)
  # terra otherwise uses up to 60% of RAM per process (4.2 GB peak for one year in a test, 2026-12-19),
  # so several workers can exhaust memory (the first nimbus run died at the start of this step).
  terra::terraOptions(tempdir = tmpdir, progress = 0, memmax = mc$memmax_gb_4km %||% 1)
  on.exit(terra::tmpFiles(current = TRUE, remove = TRUE), add = TRUE)
  t0 <- Sys.time()
  info$start <- as.Date(sprintf("%d-01-01", info$year)) + info$doy - 1
  info <- info[order(info$start, info$sensor), ]
  r1 <- terra::rast(info$path[1])
  tmpl <- modis_prism_template(cfg)
  t <- terra::crop(tmpl, terra::project(terra::ext(r1), terra::crs(r1), terra::crs(tmpl)), snap = "out")
  excl <- modis_exclude(r1[[1]], cfg, mc)
  # pixels inside the study domain (the denominator of valid_frac)
  dom <- modis_domain(cfg, mc)
  inside <- if (is.null(dom$mask)) terra::init(r1[[1]], 1) else terra::rasterize(terra::vect(dom$mask), r1[[1]], field = 1, background = 0)
  full <- terra::project(terra::aggregate(inside, fact = 4, fun = "sum"), t, method = "sum")
  # Edge cells with less than ~1 km2 of the domain (16 pixels) are left out: the area-weighted
  # projection leaks tiny fractions there, which make shares meaningless.
  full[full < 16] <- NA
  nd <- vf <- vector("list", nrow(info))
  for (i in seq_len(nrow(info))) {
    r <- terra::rast(info$path[i])
    ok <- (r[["reliability"]] %in% mc$good_reliability) & r[["ndvi"]] >= -2000 & r[["ndvi"]] <= 10000
    if (!is.null(excl)) ok <- ok & is.na(excl)
    v <- terra::ifel(ok, r[["ndvi"]] / 10000, NA)
    valid <- !is.na(v)
    s <- terra::aggregate(terra::ifel(valid, v, 0), fact = 4, fun = "sum")
    n <- terra::aggregate(valid, fact = 4, fun = "sum")
    s4 <- terra::project(s, t, method = "sum")
    n4 <- terra::project(n, t, method = "sum")
    n4[n4 < 1e-6] <- NA
    nd[[i]] <- terra::mask(s4 / n4, full)
    vf[[i]] <- terra::clamp(terra::ifel(is.na(n4), 0, n4) / full, 0, 1)
    inmem <- function(x) terra::setValues(terra::rast(x), terra::values(x))   # small 4 km grids, held in RAM
    nd[[i]] <- inmem(nd[[i]]); vf[[i]] <- inmem(vf[[i]])
    rm(r, ok, v, valid, s, n, s4, n4); gc(verbose = FALSE)                     # free the 250 m temporaries
  }
  lyr <- sprintf("%s_%s", format(info$start), info$sensor)
  nd <- terra::rast(nd); names(nd) <- lyr
  vf <- terra::rast(vf); names(vf) <- lyr
  out_dir <- data_path("modis_ndvi_4km", cfg = cfg)
  o1 <- file.path(out_dir, sprintf("modis_ndvi_4km_%d.tif", y))
  o2 <- file.path(out_dir, sprintf("modis_validfrac_4km_%d.tif", y))
  terra::writeRaster(nd, o1, overwrite = TRUE, wopt = list(datatype = "FLT4S", names = lyr, gdal = "COMPRESS=DEFLATE"))
  terra::writeRaster(vf, o2, overwrite = TRUE, wopt = list(datatype = "FLT4S", names = lyr, gdal = "COMPRESS=DEFLATE"))
  utils::write.csv(data.frame(layer = lyr, sensor = info$sensor, year = info$year, doy = info$doy,
                              start = format(info$start), end = format(info$start + 15),
                              mid = format(info$start + 8)),
                   file.path(out_dir, sprintf("modis_layers_4km_%d.csv", y)), row.names = FALSE)
  modis_log(sprintf("4 km %d: %d composites in %.1f min", y, nrow(info), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  invisible(o1)
}

# All 4 km layers on disk, in date order: list(ndvi = SpatRaster, valid = SpatRaster, layers = data.frame)
modis_4km_stack <- function(years = NULL, cfg = load_config()) {
  d <- data_path("modis_ndvi_4km", cfg = cfg)
  fs <- list.files(d, "^modis_ndvi_4km_[0-9]{4}\\.tif$", full.names = TRUE)
  yy <- as.integer(sub(".*_([0-9]{4})\\.tif$", "\\1", fs))
  if (!is.null(years)) { fs <- fs[yy %in% years]; yy <- yy[yy %in% years] }
  if (!length(fs)) stop("No 4 km MODIS stacks on disk: run build_modis_4km() first")
  o <- order(yy); fs <- fs[o]; yy <- yy[o]
  lay <- do.call(rbind, lapply(yy, function(y) utils::read.csv(file.path(d, sprintf("modis_layers_4km_%d.csv", y)),
                                                             stringsAsFactors = FALSE)))
  list(ndvi = terra::rast(fs), valid = terra::rast(file.path(d, sub("^modis_ndvi_4km", "modis_validfrac_4km", basename(fs)))), layers = lay)
}

# ---- Simple greenness indices at 4 km -------------------------------------------------------
# Two indices most fire managers already know, both from the 4 km NDVI stacks (cells with
# valid_frac >= modis: min_valid_frac only):
#   Relative greenness (RG, Burgan & Hartford 1993, the USFS fire-danger "relative greenness"):
#     RG = 100 * (NDVI - NDVI_low) / (NDVI_high - NDVI_low), where NDVI_low / NDVI_high are the cell's
#     2nd / 98th percentiles of all composites in the reference years (percentiles, not min/max, so
#     one bad composite doesn't set the scale). 0 = as brown as the cell gets, 100 = as green.
#     Clamped to 0-100.
#   NDVI anomaly: NDVI minus the cell's reference mean for the same composite period (sensor + start
#     day), i.e. greener or browner than usual for that time of year.
# Neither is smoothed or gap-filled. Composite dates are 16-day windows (see the doy band of the
# raw files for the actual observation day of each 250 m pixel).
build_modis_greenness <- function(cfg = load_config()) {
  mc <- modis_cfg(cfg)
  st <- modis_4km_stack(cfg = cfg)
  lay <- st$layers
  ref <- lay$year >= mc$reference_years[1] & lay$year <= mc$reference_years[2]
  span <- diff(mc$reference_years) + 1
  if (length(unique(lay$year[ref])) < ceiling(span / 2))
    stop("Only ", length(unique(lay$year[ref])), " of the ", span, " reference years (",
         paste(mc$reference_years, collapse = "-"), ") are on disk at 4 km: run build_modis_4km() first")
  out_dir <- data_path("modis_ndvi_4km", "greenness", cfg = cfg)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  tmpdir <- data_path("modis_ndvi", "tmp", cfg = cfg)
  terra::terraOptions(tempdir = tmpdir, progress = 0)
  on.exit(terra::tmpFiles(current = TRUE, remove = TRUE), add = TRUE)
  t0 <- Sys.time()
  screened <- function(idx) terra::ifel(st$valid[[idx]] >= mc$min_valid_frac, st$ndvi[[idx]], NA)
  rs <- screened(which(ref))
  q <- terra::app(rs, function(v) stats::quantile(v, mc$rg_percentiles, na.rm = TRUE, names = FALSE))
  names(q) <- c("ndvi_low", "ndvi_high")
  per <- sprintf("%s_%03d", lay$sensor, lay$doy)
  rper <- per[ref]
  clim <- terra::rast(lapply(sort(unique(rper)), function(p) terra::app(rs[[which(rper == p)]], "mean", na.rm = TRUE)))
  names(clim) <- sort(unique(rper))
  yrs <- paste(mc$reference_years, collapse = "-")
  terra::writeRaster(q, file.path(out_dir, sprintf("reference_ndvi_low_high_%s.tif", yrs)), overwrite = TRUE,
                     wopt = list(datatype = "FLT4S", gdal = "COMPRESS=DEFLATE"))
  terra::writeRaster(clim, file.path(out_dir, sprintf("reference_ndvi_period_mean_%s.tif", yrs)), overwrite = TRUE,
                     wopt = list(datatype = "FLT4S", names = names(clim), gdal = "COMPRESS=DEFLATE"))
  rng <- q[["ndvi_high"]] - q[["ndvi_low"]]
  rng[rng <= 0] <- NA
  for (y in sort(unique(lay$year))) {
    i <- which(lay$year == y)
    x <- screened(i)
    rg <- terra::clamp((x - q[["ndvi_low"]]) / rng * 100, 0, 100)
    an <- x - clim[[match(per[i], names(clim))]]
    names(rg) <- names(an) <- lay$layer[i]
    terra::writeRaster(rg, file.path(out_dir, sprintf("modis_rg_4km_%d.tif", y)), overwrite = TRUE,
                       wopt = list(datatype = "FLT4S", names = names(rg), gdal = "COMPRESS=DEFLATE"))
    terra::writeRaster(an, file.path(out_dir, sprintf("modis_ndvianom_4km_%d.tif", y)), overwrite = TRUE,
                       wopt = list(datatype = "FLT4S", names = names(an), gdal = "COMPRESS=DEFLATE"))
  }
  modis_log(sprintf("Greenness (RG + NDVI anomaly, reference %s): %d years in %.1f min", yrs,
                    length(unique(lay$year)), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  invisible(out_dir)
}

# ---- READMEs -------------------------------------------------------------------------------
modis_write_readme <- function(cfg = load_config()) {
  mc <- modis_cfg(cfg)
  dom <- tryCatch(modis_domain(cfg, mc)$label, error = function(e) mc$domain)
  write_data_readme(
    data_path("modis_ndvi", cfg = cfg),
    dataset = "MODIS 250 m 16-day NDVI, Terra (MOD13Q1) + Aqua (MYD13Q1), Collection 6.1",
    source_url = paste0(mc$stac_url, " (Microsoft Planetary Computer STAC, collection ", mc$collection, ")"),
    version = "C6.1 as served; item ids (with NASA production dates) in remote_files.csv",
    call = "R/download_modis_ndvi.R :: get_modis()",
    notes = paste0(
      "Area: ", dom, ". Native MODIS sinusoidal 250 m grid (231.656 m), tiles mosaicked, not resampled.\n",
      "<year>/modis_ndvi_<year>_<doy>_<sensor>.tif: 3 bands, Int16, nodata -32768:\n",
      "  ndvi = NDVI x 10000; reliability = 0 good, 1 marginal, 2 snow/ice, 3 cloudy; doy = observation day of year.\n",
      "<doy> = first day of the 16-day composite (Terra 001, 017, ...; Aqua 009, 025, ...). Not screened.\n",
      "Terra ceased new observations 2026-12-01; Aqua MODIS is near end of mission."))
}

modis_write_readme_4km <- function(cfg = load_config()) {
  mc <- modis_cfg(cfg)
  write_data_readme(
    data_path("modis_ndvi_4km", cfg = cfg),
    dataset = "MODIS 250 m NDVI on the PRISM 4 km grid (convenience copy) + relative greenness",
    source_url = "derived from datasets: modis_ndvi (R/download_modis_ndvi.R)",
    version = "MOD13Q1 / MYD13Q1 C6.1 as published",
    call = "R/download_modis_ndvi.R :: build_modis_4km(), build_modis_greenness()",
    notes = paste0(
      "modis_ndvi_4km_<year>.tif: one layer per composite, named <start date>_<sensor>, Terra and Aqua interleaved ",
      "by date (every 8 days); mean NDVI (real NDVI) of screened 250 m pixels.\n",
      "modis_validfrac_4km_<year>.tif: share of the cell's 250 m pixels that passed the screen.\n",
      "modis_layers_4km_<year>.csv: layer, sensor, start, end, mid (composite centre) per layer.\n",
      "Screen: pixel reliability in {", paste(mc$good_reliability, collapse = ", "), "}, NDVI -0.2 to 1",
      if (!is.null(mc$exclude_mask)) paste0(", land-cover mask ", mc$exclude_mask) else ", no land-cover mask (irrigated fields and towns included)",
      ".\ngreenness/: relative greenness (0-100) and NDVI anomaly vs the ", paste(mc$reference_years, collapse = "-"),
      " reference, cells with valid_frac >= ", mc$min_valid_frac, " (build_modis_greenness())."))
}
