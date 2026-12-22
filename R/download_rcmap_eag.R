# USGS RCMAP weekly herbaceous and exotic annual grass cover (RCMAP-EAG), 30 m, 2016 on: how much grass and
# forb cover was green, and how much had cured, each week from early March to late September. Used as published.
#
# Source: https://www.mrlc.gov/data/type/rcmap-weekly-herbaceous-and-exotic-annual-grass, doi:10.5066/P13QWBFH, public
# domain. No bulk files are offered: each week is read from the MRLC map server (WCS), cut to our area on
# the product's own 30 m Albers pixels. No login.
#
# Components (config rcmap_eag: components), percent of the pixel, whole numbers 0-100:
#   green-herbaceous      grasses, forbs and cacti that were green in the week
#   senesced-herbaceous   those that had been green earlier in the same year and no longer were
#   total-eag             exotic annual grasses: 11 bromes incl. red brome and cheatgrass, medusahead, ventenata
# Total herbaceous = green + senesced at every pixel, so it is not downloaded (check_rcmap_total() compares
# with the server's own layer). Other components on the server: cheatgrass, fieldbrome, medusahead, sandberg.
#
# Things to know:
# - Senesced cover starts each year at zero: standing dead grass from last year is not in it.
# - Weeks 10-38 only (about March 5 to September 23), so fall curing of monsoon grass is not covered.
# - Weeks count from January 1. The server labels each week with a Monday up to 6 days after the week's first
#   image day. Use image_start / image_end in weeks.csv for timing, never the label.
# - Farmland, towns and water are not mapped (no data). US only.
# - Buffelgrass and Schismus are not among the exotic annual grasses.
# - Published error (RMSE, all test sites): total herbaceous 12.7, exotic annual grass 8.5 percentage points.
#
# Files, in datasets: rcmap_eag (raw), pixels outside the exploratory polygon + buffer_km set to no data:
#   <component>/rcmap_<component>_<year>_w<week>.tif    8-bit, 255 = no data
#   weeks.csv            week number, image dates and the server's label
#   download_log.txt, README.md
# and in datasets: rcmap_eag_4km (processed), on the PRISM 4 km grid:
#   rcmap_<component>_4km_<year>.tif    one band per week (w10 ... w38), mean of the mapped 30 m pixels;
#                                       also written for total-herbaceous (green + senesced)
#   rcmap_mapped_frac_4km.tif           share of each cell that is mapped and inside the buffered polygon
#
# Usage:  source("R/download_rcmap_eag.R"); get_rcmap_eag(2024, weeks = c(10, 24)); get_rcmap_eag(); build_rcmap_4km()
# Headless: Rscript R/run_rcmap_eag_download.R (see that file).

source(here::here("R/geo_common.R"))

rcmap_components <- function(cfg = load_config()) unlist(cfg$rcmap_eag$components)
rcmap_log <- function(...) geo_log("rcmap_eag", ...)

rcmap_file <- function(component, year, week, cfg = load_config())
  data_path("rcmap_eag", component, sprintf("rcmap_%s_%d_w%02d.tif", component, year, week), cfg = cfg)

# Layer names on the server. "native" = the product's own Albers grid (the others are in web map projection).
rcmap_layer <- function(component) {
  l <- paste0(component, "-native_westernconus_week_data")
  list(workspace = paste0("mrlc_", l), layer = l)
}

# Weeks on the server for a component: year, week, image dates and label. A label is the first Monday on or
# after the first image day (checked against the USGS date table for every week of 2016-2026).
rcmap_weeks <- function(component = "green-herbaceous", cfg = load_config()) {
  l <- rcmap_layer(component)
  f <- tempfile(fileext = ".xml"); on.exit(unlink(f))
  url <- paste0(cfg$rcmap_eag$server, "/ows?service=WCS&version=2.0.1&request=DescribeCoverage&coverageId=",
                l$workspace, "__", l$layer)
  for (i in seq_len(cfg$rcmap_eag$retries)) {
    if (system2("curl", c("-fsSL", "-m", cfg$rcmap_eag$timeout_seconds, "-o", shQuote(f), shQuote(url))) == 0) break
    if (i == cfg$rcmap_eag$retries) stop("The USGS map server is not answering: ", cfg$rcmap_eag$server, call. = FALSE)
    Sys.sleep(cfg$rcmap_eag$retry_wait_seconds * i)
  }
  x <- paste(readLines(f, warn = FALSE), collapse = " ")
  x <- regmatches(x, gregexpr("<gml:timePosition>[0-9]{4}-[0-9]{2}-[0-9]{2}", x))[[1]]
  label <- sort(unique(as.Date(sub(".*>", "", x))))
  if (!length(label)) stop("No weeks found on the server for ", component, call. = FALSE)
  year <- as.integer(format(label, "%Y"))
  jan1 <- as.Date(paste0(year, "-01-01"))
  week <- as.integer(label - jan1) %/% 7L + 1L
  start <- jan1 + 7 * (week - 1L)
  monday <- start + (8L - as.integer(format(start, "%u"))) %% 7L
  if (any(monday != label)) stop("Week labels no longer follow the USGS date table: ",
                                 paste(utils::head(label[monday != label]), collapse = ", "), call. = FALSE)
  data.frame(year = year, week = week, image_start = start, image_end = start + 6, label = label)
}

# Area read (EPSG:5070): the buffered exploratory polygon, and its window snapped to the product's pixels
rcmap_domain <- function(cfg = load_config()) {
  a <- study_area_sf("exploratory", cfg = cfg)
  if (is.null(a)) stop("Exploratory polygon not found: ", study_area_file("exploratory", cfg = cfg), call. = FALSE)
  m <- sf::st_buffer(sf::st_union(a), cfg$rcmap_eag$buffer_km * 1000)
  b <- sf::st_bbox(m)
  # pixel edges of the product lie at 15 m + a multiple of 30 m
  lo <- function(v) floor((v - 15) / 30) * 30 + 15
  hi <- function(v) ceiling((v - 15) / 30) * 30 + 15
  list(mask = m, window = c(xmin = lo(b[["xmin"]]), ymin = lo(b[["ymin"]]), xmax = hi(b[["xmax"]]), ymax = hi(b[["ymax"]])))
}

# TRUE if a raster has exactly the window's pixels
rcmap_on_grid <- function(f, w) {
  r <- tryCatch(terra::rast(f), error = function(e) NULL)
  !is.null(r) && all(abs(terra::res(r) - 30) < 1e-6) && all(abs(as.vector(terra::ext(r)) - w[c("xmin", "xmax", "ymin", "ymax")]) < 0.01)
}

# Blocks of the window (config rcmap_eag: tile_pixels on a side) that touch the area read. Blocks keep requests
# short, so that one the server never answers costs little.
rcmap_tiles <- function(dom, cfg = load_config()) {
  w <- dom$window
  size <- cfg$rcmap_eag$tile_pixels * 30
  g <- expand.grid(xmin = seq(w[["xmin"]], w[["xmax"]] - 30, by = size), ymin = seq(w[["ymin"]], w[["ymax"]] - 30, by = size))
  g$xmax <- pmin(g$xmin + size, w[["xmax"]])
  g$ymax <- pmin(g$ymin + size, w[["ymax"]])
  box <- lapply(seq_len(nrow(g)), function(i) sf::st_as_sfc(sf::st_bbox(unlist(g[i, ]), crs = 5070)))
  g[lengths(sf::st_intersects(do.call(c, box), dom$mask)) > 0, ]
}

# One block of one component-week, checked for size and grid
rcmap_fetch_tile <- function(component, label, w, dest, cfg = load_config()) {
  rc <- cfg$rcmap_eag
  l <- rcmap_layer(component)
  url <- sprintf(paste0("%s/%s/wcs?service=WCS&version=1.0.0&request=GetCoverage&coverage=%s:%s&CRS=EPSG:5070",
                        "&BBOX=%.0f,%.0f,%.0f,%.0f&RESX=30&RESY=30&FORMAT=GeoTIFF&TIME=%sT00:00:00.000Z"),
                 rc$server, l$workspace, l$workspace, l$layer, w[["xmin"]], w[["ymin"]], w[["xmax"]], w[["ymax"]],
                 format(as.Date(label)))
  n <- (w[["xmax"]] - w[["xmin"]]) / 30 * (w[["ymax"]] - w[["ymin"]]) / 30
  for (i in seq_len(rc$retries)) {
    unlink(dest)
    code <- system2("curl", c("-fsSL", "--compressed", "--connect-timeout", "60", "-m", rc$timeout_seconds,
                              "-o", shQuote(dest), shQuote(url)))
    # The server reports errors as a short XML file with HTTP 200; a cut-off transfer is smaller than its pixels
    size <- if (file.exists(dest)) file.size(dest) else 0
    if (code == 0 && size >= n && rcmap_on_grid(dest, w)) {
      Sys.sleep(rc$pause_seconds)
      return(dest)
    }
    why <- if (code != 0) paste("curl exit", code) else if (size > 0 && size < 5000)
      substr(gsub("\\s+", " ", gsub("<[^>]*>", " ", paste(readLines(dest, warn = FALSE), collapse = " "))), 1, 200) else
        "file incomplete or on another grid"
    rcmap_log("  ", component, " ", format(as.Date(label)), " attempt ", i, " failed: ", why)
    if (i < rc$retries) Sys.sleep(rc$retry_wait_seconds * i)
  }
  stop("could not read ", component, " ", format(as.Date(label)), call. = FALSE)
}

# One component-week over the window: its blocks in `dir`, joined as one raster (blocks left out = no data)
rcmap_fetch <- function(component, label, dom, dir, cfg = load_config()) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  tiles <- rcmap_tiles(dom, cfg)
  f <- vapply(seq_len(nrow(tiles)), function(i)
    rcmap_fetch_tile(component, label, unlist(tiles[i, ]), file.path(dir, sprintf("tile%02d.tif", i)), cfg), "")
  w <- dom$window
  terra::vrt(f, file.path(dir, "week.vrt"), overwrite = TRUE,
             options = c("-te", format(w[c("xmin", "ymin", "xmax", "ymax")], scientific = FALSE, trim = TRUE)))
}

# Mask of the area read (1 = inside, 0 = outside), so that the polygon is burned in once and not for every week
rcmap_mask_file <- function(cfg = load_config()) data_path("rcmap_eag", "domain_mask.tif", cfg = cfg)

build_rcmap_mask <- function(cfg = load_config()) {
  dom <- rcmap_domain(cfg)
  f <- rcmap_mask_file(cfg)
  if (file.exists(f) && rcmap_on_grid(f, dom$window)) return(invisible(dom))
  if (length(list.files(data_path("rcmap_eag", cfg = cfg), "^rcmap_.*\\.tif$", recursive = TRUE)))
    stop("The study area or rcmap_eag: buffer_km changed since the weeks on disk were read. Move or delete ",
         "the component folders and domain_mask.tif, then run again.", call. = FALSE)
  w <- dom$window
  g <- terra::rast(xmin = w[["xmin"]], xmax = w[["xmax"]], ymin = w[["ymin"]], ymax = w[["ymax"]], resolution = 30, crs = "EPSG:5070")
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  part <- sub("\\.tif$", ".part.tif", f)
  terra::rasterize(terra::vect(dom$mask), g, background = 0, filename = part, overwrite = TRUE,
                   wopt = list(datatype = "INT1U", gdal = geo_tif()))
  if (!file.rename(part, f)) stop("Could not write ", f)
  invisible(dom)
}

get_rcmap_week <- function(component, year, week, label, dom, overwrite = FALSE, cfg = load_config()) {
  out <- rcmap_file(component, year, week, cfg)
  if (file.exists(out) && !overwrite) return(invisible(out))
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  tmp <- data_path("rcmap_eag", "tmp", sprintf("%s_%d_w%02d", component, year, week), cfg = cfg)
  on.exit(unlink(tmp, recursive = TRUE))
  t0 <- Sys.time()
  r <- rcmap_fetch(component, label, dom, tmp, cfg)
  terra::terraOptions(tempdir = tmp, progress = 0)
  terra::coltab(r) <- NULL
  part <- sub("\\.tif$", ".part.tif", out)
  x <- terra::mask(r, terra::rast(rcmap_mask_file(cfg)), maskvalues = 0, filename = part, overwrite = TRUE,
                   wopt = list(datatype = "INT1U", NAflag = 255, names = component, gdal = geo_tif()))
  rng <- unlist(terra::global(x, "range", na.rm = TRUE))
  if (anyNA(rng) || !all(is.finite(rng)) || rng[1] < 0 || rng[2] > 100) {
    unlink(part)
    stop(component, " ", year, " week ", week, ": no data or values outside 0-100", call. = FALSE)
  }
  if (!file.rename(part, out)) stop("Could not write ", out)
  rcmap_log(sprintf("%s %d week %d: %.0f MB, %.1f min", component, year, week, file.size(out) / 1e6,
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  invisible(out)
}

# Every week of the chosen years. Finished files are skipped, so a stopped run carries on, and new weeks of
# the current season are picked up. overwrite = TRUE reads again (if USGS revises a year).
get_rcmap_eag <- function(years = NULL, weeks = NULL, components = NULL, overwrite = FALSE, cfg = load_config()) {
  components <- components %||% rcmap_components(cfg)
  dom <- build_rcmap_mask(cfg)
  jobs <- do.call(rbind, lapply(components, function(k) cbind(component = k, rcmap_weeks(k, cfg))))
  utils::write.csv(unique(jobs[c("year", "week", "image_start", "image_end", "label")]),
                   data_path("rcmap_eag", "weeks.csv", cfg = cfg), row.names = FALSE)
  if (!is.null(years)) jobs <- jobs[jobs$year %in% years, ]
  if (!is.null(weeks)) jobs <- jobs[jobs$week %in% weeks, ]
  if (!nrow(jobs)) stop("Nothing on the server for these years and weeks", call. = FALSE)
  total <- nrow(jobs)
  jobs$file <- mapply(rcmap_file, jobs$component, jobs$year, jobs$week, MoreArgs = list(cfg = cfg))
  if (!overwrite) jobs <- jobs[!file.exists(jobs$file), ]
  jobs <- jobs[order(jobs$year, jobs$week), ]
  rcmap_log(nrow(jobs), " of ", total, " component-weeks to read, into ", data_path("rcmap_eag", cfg = cfg))
  # One request at a time: this is a shared public server. After max_failures weeks in a row the server is
  # taken to be down, and the run stops instead of asking for every remaining week.
  failed <- 0; in_a_row <- 0
  for (i in seq_len(nrow(jobs))) {
    j <- jobs[i, ]
    ok <- tryCatch({ get_rcmap_week(j$component, j$year, j$week, j$label, dom, overwrite, cfg); TRUE },
                   error = function(e) { rcmap_log("FAILED ", conditionMessage(e)); FALSE })
    failed <- failed + !ok
    in_a_row <- if (ok) 0 else in_a_row + 1
    if (in_a_row >= cfg$rcmap_eag$max_failures)
      stop("Stopped after ", in_a_row, " failed weeks in a row: the USGS map server looks down. Run again later; finished weeks are kept.", call. = FALSE)
  }
  unlink(data_path("rcmap_eag", "tmp", cfg = cfg), recursive = TRUE)
  write_data_readme(
    data_path("rcmap_eag", cfg = cfg), dataset = "USGS RCMAP weekly herbaceous and exotic annual grass cover (RCMAP-EAG)",
    source_url = "https://www.mrlc.gov/data/type/rcmap-weekly-herbaceous-and-exotic-annual-grass (doi:10.5066/P13QWBFH)",
    version = "as served by the MRLC map server on the download date", call = "R/download_rcmap_eag.R :: get_rcmap_eag()",
    notes = paste0("Percent cover per 30 m pixel, EPSG:5070, 255 = no data (farmland, towns, water, or outside the area read).\n",
                   "Total herbaceous = green + senesced. Week dates are in weeks.csv; use the image dates, not the label."))
  if (failed) stop(failed, " of ", nrow(jobs), " component-weeks failed (see download_log.txt); run again to retry them", call. = FALSE)
  invisible(TRUE)
}

# Is green + senesced still the server's own total herbaceous layer? Compares every pixel of one week.
check_rcmap_total <- function(year, week, cfg = load_config()) {
  dom <- build_rcmap_mask(cfg)
  wk <- rcmap_weeks("total-herbaceous", cfg)
  label <- wk$label[wk$year == year & wk$week == week]
  tmp <- data_path("rcmap_eag", "tmp", "total", cfg = cfg)
  on.exit(unlink(tmp, recursive = TRUE))
  r <- rcmap_fetch("total-herbaceous", label, dom, tmp, cfg)
  terra::terraOptions(tempdir = tmp, progress = 0)
  g <- terra::rast(rcmap_file("green-herbaceous", year, week, cfg))
  s <- terra::rast(rcmap_file("senesced-herbaceous", year, week, cfg))
  # differences, and pixels inside the area read that are mapped in one but not in the other
  bad <- 0; gap <- 0; n <- 0
  for (row in seq(1, terra::nrow(g), by = 1000)) {
    rows <- min(1000, terra::nrow(g) - row + 1)
    v <- lapply(list(r, g, s, terra::rast(rcmap_mask_file(cfg))), function(x) terra::values(x, mat = FALSE, row = row, nrows = rows))
    here <- v[[4]] == 1
    tot <- v[[1]][here]; sum_gs <- v[[2]][here] + v[[3]][here]
    n <- n + sum(!is.na(tot))
    bad <- bad + sum(sum_gs != tot, na.rm = TRUE)
    gap <- gap + sum(is.na(sum_gs) != is.na(tot))
  }
  rcmap_log(sprintf("Total check %d week %d: of %.0f million pixels, %g differ from green + senesced, %g mapped in only one",
                    year, week, n / 1e6, bad, gap))
  if (bad + gap > 0) stop("Total herbaceous is no longer green + senesced: add total-herbaceous to rcmap_eag: components", call. = FALSE)
  invisible(TRUE)
}

# Mean of 30 m pixels per PRISM cell (GDAL average, pixels without data left out)
rcmap_to_4km <- function(src, dest, cfg = load_config()) {
  g <- geo_prism_grid(cfg)
  e <- as.vector(terra::ext(g))
  sf::gdal_utils("warp", src, dest, quiet = TRUE,
                 options = c("-t_srs", "EPSG:4269", "-te", e[1], e[3], e[2], e[4], "-ts", terra::ncol(g), terra::nrow(g),
                             "-r", "average", "-ot", "Float32", "-dstnodata", "-9999", "-wm", "500", "-overwrite"))
  if (!file.exists(dest)) stop("GDAL could not average ", basename(src))
  dest
}

# Yearly stacks on the PRISM grid. A year is rebuilt when weeks were added or read again.
build_rcmap_4km <- function(years = NULL, cfg = load_config()) {
  comps <- rcmap_components(cfg)
  out_dir <- data_path("rcmap_eag_4km", cfg = cfg)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  tmp <- data_path("rcmap_eag", "tmp_4km", cfg = cfg)
  dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(tmp, recursive = TRUE))
  terra::terraOptions(tempdir = tmp, progress = 0)
  save <- function(r, f) {
    part <- sub("\\.tif$", ".part.tif", f)
    terra::writeRaster(r, part, overwrite = TRUE, datatype = "FLT4S", gdal = geo_tif("PREDICTOR=3"))
    if (!file.rename(part, f)) stop("Could not write ", f)
  }
  fs <- list.files(data_path("rcmap_eag", comps, cfg = cfg), "^rcmap_.*_[0-9]{4}_w[0-9]{2}\\.tif$", full.names = TRUE)
  if (!length(fs)) stop("No weeks on disk yet: run get_rcmap_eag() first", call. = FALSE)
  info <- data.frame(file = fs, component = basename(dirname(fs)), year = as.integer(sub(".*_([0-9]{4})_w.*", "\\1", fs)),
                     band = sub(".*_(w[0-9]{2})\\.tif$", "\\1", fs))
  if (!is.null(years)) info <- info[info$year %in% years, ]

  # The mapped area is the same in every week, so one file gives the share of each cell that is mapped
  frac <- file.path(out_dir, "rcmap_mapped_frac_4km.tif")
  if (!file.exists(frac)) {
    m <- file.path(tmp, "mapped.tif")
    terra::writeRaster(!is.na(terra::rast(fs[1])), m, datatype = "INT1U", overwrite = TRUE, gdal = geo_tif())
    r <- terra::rast(rcmap_to_4km(m, file.path(tmp, "mapped_4km.tif"), cfg))
    save(setNames(terra::subst(r, NA, 0), "mapped_frac"), frac)
  }
  for (y in sort(unique(info$year))) {
    stack <- function(k) file.path(out_dir, sprintf("rcmap_%s_4km_%d.tif", k, y))
    changed <- FALSE
    for (k in comps) {
      d <- info[info$year == y & info$component == k, ]
      d <- d[order(d$band), ]
      if (!nrow(d)) next
      f <- stack(k)
      if (file.exists(f) && identical(names(terra::rast(f)), d$band) && all(file.mtime(d$file) <= file.mtime(f))) next
      r <- terra::rast(vapply(d$file, function(s) rcmap_to_4km(s, file.path(tmp, basename(s)), cfg), ""))
      names(r) <- d$band
      save(r, f)
      changed <- TRUE
      rcmap_log("4 km ", k, " ", y, ": ", nrow(d), " weeks")
    }
    gs <- stack(c("green-herbaceous", "senesced-herbaceous"))
    if (all(file.exists(gs)) && (changed || !file.exists(stack("total-herbaceous")))) {
      g <- terra::rast(gs[1]); s <- terra::rast(gs[2])
      both <- intersect(names(g), names(s))
      if (length(both)) save(setNames(g[[both]] + s[[both]], both), stack("total-herbaceous"))
    }
  }
  invisible(TRUE)
}
