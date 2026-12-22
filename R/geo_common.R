# Shared helpers for the map layers that describe the land rather than the weather: land cover, fuels,
# wildland-urban interface (WUI), roads, power lines, railroads, terrain and land ownership.
# Used by R/download_nlcd.R, download_landfire.R, download_wui.R, download_infrastructure.R,
# download_terrain.R, download_ownership.R and build_geo_4km.R. Run them with R/run_geo_layers.R.

source(here::here("R/setup.R"))
suppressPackageStartupMessages({
  library(terra)
  library(sf)
  library(data.table)
})

# Loading terra switches on PROJ's download of datum grids. When that download fails, the first coordinate change
# of the session returns NaN without an error. The grids only shift NAD83 / WGS84 by about 1 m here, so switch it off.
invisible(sf::sf_proj_network(FALSE))

geo_log <- function(key, ...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste0(...))
  message(line)
  f <- data_path(key, "download_log.txt")
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  cat(line, "\n", file = f, append = TRUE, sep = "")
}

# ---- Downloads -------------------------------------------------------------------------------

# Large file by curl: resumes a partial file, HTTP/1.1 because mrlc.gov drops long HTTP/2 transfers.
geo_download <- function(url, dest, tries = 5) {
  if (file.exists(dest)) return(invisible(dest))
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  part <- paste0(dest, ".part")
  for (i in seq_len(tries)) {
    code <- system2("curl", c("-fsSL", "--http1.1", "-C", "-", "--connect-timeout", "60", "--speed-limit", "1000",
                              "--speed-time", "300", "-o", shQuote(part), shQuote(url)))
    if (code == 0) break
    if (code %in% c(22, 33, 36)) unlink(part)   # HTTP error, or the server can't resume: start over
    if (i == tries) stop("Download failed (curl exit ", code, "): ", url, call. = FALSE)
    Sys.sleep(30 * i)
  }
  if (!file.rename(part, dest)) stop("Could not write ", dest)
  invisible(dest)
}

# Extract the members of a zip that match `pattern`. System unzip first: R's own can't write files
# over 4 GB. Sizes are checked against the zip's table of contents.
geo_unzip <- function(zip, pattern, exdir) {
  toc <- utils::unzip(zip, list = TRUE)
  toc <- toc[grepl(pattern, toc$Name, ignore.case = TRUE) & !grepl("/$", toc$Name), ]
  if (nrow(toc) == 0) stop("Nothing matching ", pattern, " in ", basename(zip))
  dir.create(exdir, recursive = TRUE, showWarnings = FALSE)
  how <- if (nzchar(Sys.which("unzip"))) Sys.which("unzip") else "internal"
  utils::unzip(zip, files = toc$Name, exdir = exdir, unzip = how)
  out <- file.path(exdir, toc$Name)
  if (!all(file.exists(out)) || any(file.size(out) != toc$Length))
    stop("Files extracted from ", basename(zip), " are incomplete; install the system 'unzip' tool", call. = FALSE)
  out
}

# Every feature of an ArcGIS layer that touches the download box, as sf in lon/lat. Pages through the
# service and checks the number of features against the service's own count. simplify_deg: outlines may be
# simplified by this much, for polygons too detailed for the service to send whole.
arcgis_features <- function(layer_url, where = "1=1", fields = "*", page = 1000, simplify_deg = 0, cfg = load_config()) {
  b <- cfg$bbox
  ask <- function(...) {
    q <- list(where = where, geometry = paste(b$xmin, b$ymin, b$xmax, b$ymax, sep = ","),
              geometryType = "esriGeometryEnvelope", inSR = 4326, spatialRel = "esriSpatialRelIntersects", ...)
    q <- paste(names(q), vapply(q, function(v) utils::URLencode(as.character(v), reserved = TRUE), ""), sep = "=", collapse = "&")
    f <- tempfile(fileext = ".geojson")
    for (i in 1:5) {
      code <- system2("curl", c("-fsSL", "-m", "300", "-o", shQuote(f), shQuote(paste0(layer_url, "/query?", q))))
      # ArcGIS reports errors with HTTP 200 and an "error" object
      if (code == 0 && !grepl('^\\s*\\{\\s*"error"', readChar(f, 200, useBytes = TRUE))) return(f)
      Sys.sleep(10 * i)
    }
    stop("ArcGIS query failed: ", layer_url, call. = FALSE)
  }
  meta <- tempfile(fileext = ".json")
  if (system2("curl", c("-fsSL", "-m", "120", "-o", shQuote(meta), shQuote(paste0(layer_url, "?f=json")))) != 0)
    stop("ArcGIS layer not reachable: ", layer_url, call. = FALSE)
  meta <- jsonlite::fromJSON(meta)
  oid <- meta$objectIdField %||% meta$fields$name[meta$fields$type == "esriFieldTypeOID"][1]
  n <- jsonlite::fromJSON(ask(returnCountOnly = "true", f = "json"))$count
  if (is.null(n) || n == 0) stop("No features in the box: ", layer_url, call. = FALSE)
  got <- list(); have <- 0
  while (have < n) {
    x <- sf::st_read(ask(outFields = fields, returnGeometry = "true", outSR = 4326, orderByFields = oid,
                         resultOffset = have, resultRecordCount = page,
                         maxAllowableOffset = simplify_deg, geometryPrecision = 6, f = "geojson"), quiet = TRUE)
    if (nrow(x) == 0) break
    got[[length(got) + 1]] <- x
    have <- have + nrow(x)
  }
  if (have != n) stop(sprintf("ArcGIS returned %d of %d features: %s", have, n, layer_url), call. = FALSE)
  out <- sf::st_as_sf(data.table::rbindlist(got, fill = TRUE))
  sf::st_crs(out) <- 4326
  edited <- meta$editingInfo$dataLastEditDate %||% meta$editingInfo$lastEditDate
  attr(out, "edited") <- if (is.null(edited)) "date not given" else
    format(as.POSIXct(edited / 1000, origin = "1970-01-01", tz = "UTC"), "%Y-%m-%d")
  out
}

# ---- Grids -----------------------------------------------------------------------------------

# Download box in another CRS. Edges are densified because a parallel is curved in Albers: projecting
# only the corners would cut off part of the southern edge.
geo_box <- function(crs = 5070, cfg = load_config()) {
  b <- cfg$bbox
  ex <- seq(b$xmin, b$xmax, length.out = 200); ey <- seq(b$ymin, b$ymax, length.out = 200)
  ring <- rbind(cbind(ex, b$ymin), cbind(b$xmax, ey), cbind(rev(ex), b$ymax), cbind(b$xmin, rev(ey)))
  sf::st_transform(sf::st_sfc(sf::st_polygon(list(rbind(ring, ring[1, ]))), crs = 4326), crs)
}

# PRISM 4 km grid over the download box (from a PRISM file on this machine, else the known lattice)
geo_prism_grid <- function(cfg = load_config()) {
  f <- list.files(data_path("prism", cfg = cfg), "\\.nc$", recursive = TRUE, full.names = TRUE)
  g <- if (length(f)) terra::rast(f[1], lyrs = 1) else
    terra::rast(xmin = -125.0208333333, xmax = -66.4791666667, ymin = 24.0625, ymax = 49.9375,
                resolution = 1 / 24, crs = "EPSG:4269")
  b <- cfg$bbox
  g <- terra::rast(terra::crop(g, terra::ext(b$xmin, b$xmax, b$ymin, b$ymax), snap = "out"), nlyrs = 1)
  terra::crs(g) <- "EPSG:4269"
  g
}

# 30 m CONUS Albers grid over the box, for layers that have no 30 m grid of their own
geo_grid30 <- function(cfg = load_config()) {
  e <- sf::st_bbox(geo_box(5070, cfg))
  terra::rast(xmin = floor(e[["xmin"]] / 30) * 30, xmax = ceiling(e[["xmax"]] / 30) * 30,
              ymin = floor(e[["ymin"]] / 30) * 30, ymax = ceiling(e[["ymax"]] / 30) * 30,
              resolution = 30, crs = "EPSG:5070")
}

geo_tif <- function(...) c("COMPRESS=DEFLATE", "TILED=YES", "BIGTIFF=IF_SAFER", ...)

# Copy the part of a big raster over the box, on its own pixels (no resampling)
geo_clip <- function(src, dest, cfg = load_config()) {
  r <- terra::rast(src)
  e <- sf::st_bbox(geo_box(sf::st_crs(terra::crs(r)), cfg))
  part <- sub("\\.tif$", ".part.tif", dest)
  sf::gdal_utils("translate", src, part, quiet = TRUE,
                 options = c("-projwin", e[["xmin"]], e[["ymax"]], e[["xmax"]], e[["ymin"]],
                             as.vector(rbind("-co", geo_tif("PREDICTOR=2")))))
  if (!file.exists(part)) stop("GDAL could not clip ", basename(src))
  if (!file.rename(part, dest)) stop("Could not write ", dest)
  invisible(dest)
}

# PRISM cell number (on geo_prism_grid()) of every pixel of a 30 m raster; 0 = outside the box. Kept on
# disk, one file per 30 m grid.
geo_cell_ids <- function(r, cfg = load_config()) {
  r <- terra::rast(r)[[1]]
  g <- geo_prism_grid(cfg)
  key <- paste(c(round(as.vector(terra::ext(r))), dim(r)[1:2], round(as.vector(terra::ext(g)), 4)), collapse = "_")
  f <- data_path("geo_4km", "cell_ids", paste0(gsub("[^0-9_]", "m", key), ".tif"), cfg = cfg)
  if (!file.exists(f)) {
    dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
    terra::values(g) <- seq_len(terra::ncell(g))
    src <- tempfile(fileext = ".tif"); srs <- tempfile(fileext = ".wkt"); on.exit(unlink(c(src, srs)))
    terra::writeRaster(g, src, datatype = "INT4S")
    writeLines(terra::crs(r), srs)
    part <- sub("\\.tif$", ".part.tif", f); unlink(part)
    e <- as.vector(terra::ext(r))
    # One GDAL thread: a warning raised on another thread crashes R ("C stack usage ... too close to the limit")
    sf::gdal_utils("warp", src, part, quiet = TRUE,
                   options = c("-t_srs", srs, "-te", e[1], e[3], e[2], e[4], "-ts", terra::ncol(r), terra::nrow(r), "-r", "near",
                               "-dstnodata", "0", "-ot", "Int32", "-wm", "500", as.vector(rbind("-co", geo_tif()))))
    if (!file.exists(part)) stop("GDAL could not make the cell numbers for this grid")
    file.rename(part, f)
  }
  terra::rast(f)
}

# Pixels per PRISM cell and value of a 30 m raster of whole numbers >= 0: data.table(cell, value, n).
# Missing pixels come back as value NA, so that shares can be taken of all pixels or of mapped ones.
geo_tally <- function(r, cfg = load_config()) {
  r <- terra::rast(r)[[1]]
  id <- geo_cell_ids(r, cfg)
  terra::readStart(r); terra::readStart(id)
  on.exit({ terra::readStop(r); terra::readStop(id) })
  step <- max(1, floor(2e7 / terra::ncol(r)))
  out <- lapply(seq(1, terra::nrow(r), by = step), function(row) {
    n <- min(step, terra::nrow(r) - row + 1)
    d <- data.table(cell = as.integer(terra::readValues(id, row, n)), value = as.integer(terra::readValues(r, row, n)))
    d[cell > 0, .(n = .N), by = .(cell, value)]
  })
  rbindlist(out)[, .(n = sum(n)), keyby = .(cell, value)]
}

# Polygons -> 30 m raster of their row numbers (0 = none), so that any attribute can be looked up per
# pixel. A pixel takes the polygon at its centre; where polygons overlap the later row wins.
geo_burn_rows <- function(x, dest, cfg = load_config()) {
  x <- sf::st_transform(x, 5070)
  src <- tempfile(fileext = ".gpkg"); on.exit(unlink(src))
  sf::st_write(sf::st_sf(row = seq_len(nrow(x)), geometry = sf::st_geometry(x)), src, layer = "x", quiet = TRUE)
  g <- geo_grid30(cfg); e <- as.vector(terra::ext(g))
  part <- sub("\\.tif$", ".part.tif", dest); unlink(part)
  sf::gdal_utils("rasterize", src, part, quiet = TRUE,
                 options = c("-l", "x", "-a", "row", "-ot", "Int32", "-init", "0", "-tr", "30", "30",
                             "-te", e[1], e[3], e[2], e[4], as.vector(rbind("-co", geo_tif()))))
  if (!file.exists(part)) stop("GDAL could not rasterize ", basename(dest))
  file.rename(part, dest)
  invisible(dest)
}

# Length (km) of lines in each PRISM cell: data.table(cell, group, km). Lines are cut into pieces of at
# most 100 m and each piece counts where its middle falls. TIGER repeats a road once per name and county, so
# a segment with the same two end points is counted once, in the first of `groups` that has it.
geo_line_km <- function(x, group, groups = unique(group), cfg = load_config()) {
  g <- match(group, groups)
  x <- sf::st_zm(sf::st_transform(sf::st_geometry(x), 4269))
  if (!inherits(x, c("sfc_LINESTRING", "sfc_MULTILINESTRING"))) x <- sf::st_cast(x, "MULTILINESTRING")
  xy <- sf::st_coordinates(x)
  i <- if (inherits(x, "sfc_LINESTRING")) xy[, "L1"] else xy[, "L2"]   # row number of the line
  p <- data.table(x = xy[, "X"], y = xy[, "Y"], line = i * 1e4 + if (inherits(x, "sfc_LINESTRING")) 0 else xy[, "L1"], g = g[i])
  p[, `:=`(x2 = shift(x, -1), y2 = shift(y, -1), same = line == shift(line, -1))]
  s <- p[same %in% TRUE & !is.na(g)]
  s[, swap := x > x2 | (x == x2 & y > y2)]
  s[swap == TRUE, `:=`(x = x2, y = y2, x2 = x, y2 = y)]
  k <- c("kx", "ky", "kx2", "ky2")
  s[, (k) := lapply(.SD, function(v) as.integer(round(v * 1e6))), .SDcols = c("x", "y", "x2", "y2")]
  setorder(s, g)
  s <- unique(s, by = k)
  # metres per degree on the GRS80 ellipsoid at the segment's latitude
  lat <- (s$y + s$y2) / 2 * pi / 180
  s[, m := sqrt(((x2 - x) * (111412.84 * cos(lat) - 93.5 * cos(3 * lat)))^2 +
                  ((y2 - y) * (111132.92 - 559.82 * cos(2 * lat) + 1.175 * cos(4 * lat)))^2)]
  s <- s[m > 0][, pieces := pmax(1L, as.integer(ceiling(m / 100)))]
  i <- rep(seq_len(nrow(s)), s$pieces)
  at <- (sequence(s$pieces) - 0.5) / s$pieces[i]
  d <- data.table(cell = terra::cellFromXY(geo_prism_grid(cfg), cbind(s$x[i] + at * (s$x2 - s$x)[i], s$y[i] + at * (s$y2 - s$y)[i])),
                  group = groups[s$g[i]], km = s$m[i] / s$pieces[i] / 1000)
  d[!is.na(cell), .(km = sum(km)), keyby = .(cell, group)]
}
